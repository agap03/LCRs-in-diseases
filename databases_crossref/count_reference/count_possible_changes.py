"""
Count every possible single-nucleotide change in MANE Select coding sequences,
by consequence, inside and outside LCRs. Run from ~/data/lcr.

Usage:
    python3 count_possible_changes.py ~/data/mane lcr_regions.tsv [~/data/genome/hg38.fa]

With the genome (and gnomad/gnomad_mane_variants.tsv.gz from map_gnomad.py)
it also compares observed gnomAD variants with a CpG-corrected expectation.

Why: the number of variants a region can carry depends on its length AND its
codons (a GCN alanine has three synonymous options at the third position, a
CAG glutamine only one). Observed counts (gnomAD, ClinVar) must therefore be
compared with the number of possible changes, not with the number of residues.

What it does:
  - takes each coding sequence (only the first 3 x protein-length bases, so
    stop codons are never included), changes every base to the three other
    bases and translates the new codon (mitochondrial code on chrM)
  - classes each change: synonymous, missense, lof (new stop codon, or loss
    of an ATG start), other (changes at non-AUG start codons and at
    selenocysteine UGA codons)
  - also counts the CpG transitions (C>T at CpG, G>A at CpG) in each class,
    because they mutate about ten times faster than other changes and will
    be needed for a mutation-rate model
  - sums the counts per protein, inside and outside the LCRs of each method,
    and per LCR
  - gnomAD comparison (needs the genome): marks each observed gnomAD SNV as
    CpG transition or not (from the neighbouring bases in hg38), takes the
    observed / possible rate of each class at CpG and non-CpG sites OUTSIDE
    LCRs, and uses those rates to predict how many synonymous and missense
    variants the LCRs should carry given their composition:
        expected = CpG possible x CpG rate + non-CpG possible x non-CpG rate
    observed / expected (o/e) then shows mutability (synonymous) and
    tolerance (missense o/e relative to synonymous o/e) with composition
    removed

Outputs:
  possible_region_counts.tsv  per protein, method, in/out of LCR: residues and
                              possible changes per class (+ CpG transitions)
  possible_per_lcr.tsv        the same counts for every LCR
  gnomad_observed_cpg.tsv     per protein, method, in/out of LCR: observed
                              gnomAD synonymous and missense SNVs, CpG / non-CpG
  possible_summary.txt        possible changes per residue inside vs outside
                              LCRs, and the CpG-corrected gnomAD o/e
"""
import sys
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

mane, lcr_file = Path(sys.argv[1]), sys.argv[2]
METHODS = ["SEG_strict", "SEG_intermediate", "CAST", "fLPS_strict"]
CLASSES = ["synonymous", "missense", "lof", "other"]
COLS = [f"possible_{c}" for c in CLASSES] + [f"cpg_ts_{c}" for c in CLASSES]
BASES = "ACGT"


def translate(codon, table):
    return str(Seq(codon).translate(table=table))


def context_table(table):
    """For every prev-base + codon + next-base, the possible changes per class
    and how many of them are CpG transitions. Index order follows COLS."""
    out = {}
    for prev, codon, nxt in product(BASES + "N", ["".join(c) for c in product(BASES, repeat=3)], BASES + "N"):
        ref_aa = translate(codon, table)
        counts = np.zeros(len(COLS), dtype=np.int32)
        ctx = prev + codon + nxt
        for i in range(3):
            ref = codon[i]
            for alt in BASES:
                if alt == ref:
                    continue
                new_aa = translate(codon[:i] + alt + codon[i + 1:], table)
                if new_aa == ref_aa:
                    k = 0
                elif new_aa == "*":
                    k = 2
                elif ref_aa == "*":
                    k = 3
                else:
                    k = 1
                counts[k] += 1
                cpg = (ref == "C" and alt == "T" and ctx[i + 2] == "G") or \
                      (ref == "G" and alt == "A" and ctx[i] == "C")
                if cpg:
                    counts[4 + k] += 1
        out[ctx] = counts
    return out


TABLES = {1: context_table(1), 2: context_table(2)}

m = pd.read_csv(mane / "mane_select_map_pc.tsv", sep="\t")
tx2prot = dict(zip(m["Ensembl_nuc"], m["Ensembl_prot"]))
tx2chr = dict(zip(m["Ensembl_nuc"], m["chrom"]))
prot = {r.id: str(r.seq) for r in SeqIO.parse(mane / "mane_select_protein.fasta", "fasta")}

# per-residue possible counts for every protein
per_res = {}
for r in SeqIO.parse(mane / "mane_select_cds.fasta", "fasta"):
    p = tx2prot.get(r.id)
    if p is None or p not in prot:
        continue
    aa = prot[p]
    s = str(r.seq).upper()[: 3 * len(aa)]
    if len(s) < 3 * len(aa):
        continue
    tab = TABLES[2 if tx2chr[r.id] == "chrM" else 1]
    arr = np.zeros((len(aa), len(COLS)), dtype=np.int32)
    for k in range(len(aa)):
        codon = s[3 * k:3 * k + 3]
        if set(codon) - set(BASES):
            continue
        prev = s[3 * k - 1] if k else "N"
        nxt = s[3 * k + 3] if 3 * k + 3 < len(s) else "N"
        c = tab[prev + codon + nxt].copy()
        if k == 0 or aa[k] == "U":
            # start codon: any change of ATG loses the start (lof);
            # non-AUG starts and selenocysteine codons: 'other'
            n_all, n_cpg = c[:4].sum(), c[4:].sum()
            c[:] = 0
            j = 2 if (k == 0 and codon == "ATG") else 3
            c[j], c[4 + j] = n_all, n_cpg
        arr[k] = c
    per_res[p] = arr
print(f"Proteins with possible-change counts: {len(per_res)}")

lcr = pd.read_csv(lcr_file, sep="\t")
region_rows, lcr_rows = [], []
for meth in METHODS:
    sub = lcr[lcr["method"] == meth]
    by_prot = {p: list(zip(g["start"], g["end"], g["lcr_id"])) for p, g in sub.groupby("protein")}
    for p, arr in per_res.items():
        mask = np.zeros(len(arr), dtype=bool)
        for s, e, lid in by_prot.get(p, []):
            mask[s - 1:e] = True
            lcr_rows.append({"lcr_id": lid, "method": meth, "protein": p, "residues": e - s + 1,
                             **dict(zip(COLS, arr[s - 1:e].sum(axis=0).tolist()))})
        for flag in (True, False):
            sel = arr[mask] if flag else arr[~mask]
            region_rows.append({"protein": p, "method": meth, "in_lcr": flag,
                                "residues": int(sel.shape[0]),
                                **dict(zip(COLS, sel.sum(axis=0).tolist()))})

reg = pd.DataFrame(region_rows)
reg.to_csv("possible_region_counts.tsv", sep="\t", index=False)
pd.DataFrame(lcr_rows).to_csv("possible_per_lcr.tsv", sep="\t", index=False)

# --- Summary --------------------------------------------------------------------
L = ["Possible changes per residue (all analysed proteins):",
     f"{'method':17s} {'where':5s} {'residues':>10s} {'syn':>6s} {'mis':>6s} {'lof':>6s} {'CpG%':>6s}"]
for meth in METHODS:
    for flag, name in ((True, "LCR"), (False, "rest")):
        t = reg[(reg["method"] == meth) & (reg["in_lcr"] == flag)].sum(numeric_only=True)
        n = t["residues"]
        cpg = t[[f"cpg_ts_{c}" for c in CLASSES]].sum() / t[[f"possible_{c}" for c in CLASSES]].sum()
        L.append(f"{meth:17s} {name:5s} {int(n):10d} {t['possible_synonymous'] / n:6.3f} "
                 f"{t['possible_missense'] / n:6.3f} {t['possible_lof'] / n:6.3f} {100 * cpg:6.2f}")

gfile = Path("gnomad/gnomad_mane_variants.tsv.gz")
if len(sys.argv) > 3 and gfile.exists():
    from pyfaidx import Fasta
    genome = Fasta(sys.argv[3])
    lcr_cols = [f"lcr_{x}" for x in METHODS]
    v = pd.read_csv(gfile, sep="\t", usecols=["chrom", "pos", "ref", "alt", "protein", "class"]
                    + lcr_cols, dtype={c: str for c in lcr_cols})
    v = v[(v["ref"].str.len() == 1) & (v["alt"].str.len() == 1)
          & v["class"].isin(["synonymous", "missense"])].copy()
    # CpG transition: C>T with G after it, or G>A with C before it (genome strand)
    v["cpg"] = False
    for ch, idx in v.groupby("chrom").groups.items():
        seq = np.frombuffer(str(genome[ch][:]).upper().encode(), dtype="S1")
        pos = v.loc[idx, "pos"].to_numpy()
        nxt = seq[np.minimum(pos, len(seq) - 1)]
        prev = seq[pos - 2]
        ref, alt = v.loc[idx, "ref"].to_numpy(), v.loc[idx, "alt"].to_numpy()
        v.loc[idx, "cpg"] = ((ref == "C") & (alt == "T") & (nxt == b"G")) | \
                            ((ref == "G") & (alt == "A") & (prev == b"C"))

    obs_rows = []
    for meth in METHODS:
        inside = v[f"lcr_{meth}"].fillna("") != ""
        grp = v.assign(in_lcr=inside).groupby(["protein", "in_lcr", "class", "cpg"]).size()
        for (p, flag, cls, cpg), n in grp.items():
            obs_rows.append({"protein": p, "method": meth, "in_lcr": flag,
                             "col": f"obs_{cls}_{'cpg' if cpg else 'noncpg'}", "n": n})
    obs = pd.DataFrame(obs_rows).pivot_table(index=["protein", "method", "in_lcr"], columns="col",
                                             values="n", fill_value=0).reset_index()
    obs.to_csv("gnomad_observed_cpg.tsv", sep="\t", index=False)

    # proteins with gnomAD data: those on the chromosomes present in the variant file
    done = set(v["chrom"].unique())
    on = set(m.loc[m["chrom"].isin(done), "Ensembl_prot"])
    both = reg[reg["protein"].isin(on)].merge(obs, on=["protein", "method", "in_lcr"], how="left").fillna(0)
    for cls in ("synonymous", "missense"):
        for k in ("cpg", "noncpg"):
            if f"obs_{cls}_{k}" not in both:
                both[f"obs_{cls}_{k}"] = 0
        both[f"pos_{cls}_cpg"] = both[f"cpg_ts_{cls}"]
        both[f"pos_{cls}_noncpg"] = both[f"possible_{cls}"] - both[f"cpg_ts_{cls}"]

    L += ["", f"gnomAD observed / expected, CpG-corrected ({len(on & set(reg['protein']))} proteins, "
              f"chromosomes: {', '.join(sorted(done)) or '-'})",
          "Expected = LCR possible changes x rates outside LCRs (CpG and non-CpG separately).",
          f"{'method':17s} {'syn o/e':>8s} {'mis o/e':>8s} {'mis/syn':>8s}   {'CpG rate syn':>12s} {'nonCpG rate syn':>15s}"]
    for meth in METHODS:
        t_in = both[(both["method"] == meth) & both["in_lcr"]].sum(numeric_only=True)
        t_out = both[(both["method"] == meth) & ~both["in_lcr"]].sum(numeric_only=True)
        oe = {}
        for cls in ("synonymous", "missense"):
            exp = sum(t_in[f"pos_{cls}_{k}"] * t_out[f"obs_{cls}_{k}"] / t_out[f"pos_{cls}_{k}"]
                      for k in ("cpg", "noncpg"))
            oe[cls] = (t_in[f"obs_{cls}_cpg"] + t_in[f"obs_{cls}_noncpg"]) / exp
        r_cpg = t_out["obs_synonymous_cpg"] / t_out["pos_synonymous_cpg"]
        r_non = t_out["obs_synonymous_noncpg"] / t_out["pos_synonymous_noncpg"]
        L.append(f"{meth:17s} {oe['synonymous']:8.3f} {oe['missense']:8.3f} "
                 f"{oe['missense'] / oe['synonymous']:8.3f}   {r_cpg:12.3f} {r_non:15.3f}")
    L += ["", "o/e = 1: LCRs behave like the rest of the proteins, given their composition.",
          "syn o/e > 1: LCRs are more mutable than composition predicts.",
          "mis/syn > 1: missense is tolerated in LCRs; < 1: missense is depleted (constraint).",
          "Pooled over proteins; confidence intervals and gene-level tests come next."]
text = "\n".join(L) + "\n"
Path("possible_summary.txt").write_text(text)
print(text)