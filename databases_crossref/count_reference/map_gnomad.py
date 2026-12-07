"""
gnomAD exome variants in MANE coding sequences, placed on proteins and LCRs.
Run from ~/data/lcr.

Usage:
    python3 map_gnomad.py GNOMAD_SOURCE ~/data/mane lcr_regions.tsv [chr21,chr22]

The optional last argument limits the run to some chromosomes (for a test).

GNOMAD_SOURCE is the folder or web address holding the per-chromosome exome
VCFs, e.g.
    https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes
(files gnomad.exomes.v4.1.sites.chrN.vcf.bgz + .tbi; edit FILE_PATTERN below
for another release).

What it does:
  1. reads only PASS variants inside MANE Select coding sequences (bcftools,
     remote or local), with AC, AN, AF and the VEP annotation
  2. keeps the VEP consequence on the MANE Select transcript: protein
     position, amino acids and a consequence class (synonymous, missense,
     inframe, lof, other)
  3. flags low-coverage sites: AN below half the chromosome's maximum
Then, for all chromosomes together:
  4. flags for each LCR method whether the variant lies in an LCR
  5. counts variants per protein inside and outside LCRs

Outputs (folder gnomad/):
  chr/gnomad_<chrom>.tsv.gz   variants per chromosome (step 1-3)
  gnomad_mane_variants.tsv.gz all variants with LCR flags
  gnomad_region_counts.tsv    per protein, method and in/out of LCR: residues
                              and variant counts per consequence class
  gnomad_summary.txt          variants per residue inside vs outside LCRs
"""
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO

FILE_PATTERN = "gnomad.exomes.v4.1.sites.{chrom}.vcf.bgz"
CHROMS = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y"]]
METHODS = ["SEG_strict", "SEG_intermediate", "CAST", "fLPS_strict"]
CLASSES = ["synonymous", "missense", "inframe", "lof", "other"]

src, mane, lcr_file = sys.argv[1].rstrip("/"), Path(sys.argv[2]), sys.argv[3]
if len(sys.argv) > 4:                 # optional: only these chromosomes, e.g. chr21
    CHROMS = sys.argv[4].split(",")
out = Path("gnomad")
(out / "chr").mkdir(parents=True, exist_ok=True)

m = pd.read_csv(mane / "mane_select_map_pc.tsv", sep="\t")
m["tx"] = m["Ensembl_nuc"].str.split(".").str[0]
tx2prot = dict(zip(m["tx"], m["Ensembl_prot"]))
prot_len = {r.id: len(r.seq) for r in SeqIO.parse(mane / "mane_select_protein.fasta", "fasta")}
seg = pd.read_csv(mane / "mane_cds_segments.tsv", sep="\t")


def consequence_class(cons):
    c = set(cons.split("&"))
    if c & {"stop_gained", "frameshift_variant", "start_lost",
            "splice_acceptor_variant", "splice_donor_variant"}:
        return "lof"
    if c & {"inframe_insertion", "inframe_deletion"}:
        return "inframe"
    if "missense_variant" in c:
        return "missense"
    if "synonymous_variant" in c:
        return "synonymous"
    return "other"


def vep_format(path):
    """Field names of the VEP annotation, from the VCF header."""
    hdr = subprocess.run(["bcftools", "view", "-h", path], capture_output=True,
                         text=True, check=True).stdout
    line = next(l for l in hdr.splitlines() if l.startswith("##INFO=<ID=vep,"))
    return line.split("Format: ")[1].split('"')[0].split("|")


def extract(chrom):
    """Steps 1-3 for one chromosome -> chr/gnomad_<chrom>.tsv.gz"""
    done = out / "chr" / f"gnomad_{chrom}.done"
    target = out / "chr" / f"gnomad_{chrom}.tsv.gz"
    if done.exists():
        print(f"{chrom}: already done, skipped")
        return
    s = seg[seg["chrom"] == chrom]
    if s.empty:
        return
    bed = out / "chr" / f"cds_{chrom}.bed"
    s.assign(start0=s["start"] - 1)[["chrom", "start0", "end"]] \
        .sort_values("start0").to_csv(bed, sep="\t", header=False, index=False)
    path = f"{src}/{FILE_PATTERN.format(chrom=chrom)}"
    fields = vep_format(path)
    i_feat, i_cons = fields.index("Feature"), fields.index("Consequence")
    i_pos, i_aa = fields.index("Protein_position"), fields.index("Amino_acids")

    view = subprocess.Popen(["bcftools", "view", "-f", "PASS", "-R", str(bed), path],
                            stdout=subprocess.PIPE)
    query = subprocess.Popen(
        ["bcftools", "query", "-f",
         "%CHROM\t%POS\t%REF\t%ALT\t%INFO/AC\t%INFO/AN\t%INFO/AF\t%INFO/vep\n"],
        stdin=view.stdout, stdout=subprocess.PIPE, text=True)
    rows, seen = [], set()
    for line in query.stdout:
        ch, pos, ref, alt, ac, an, af, vep = line.rstrip("\n").split("\t")
        if (pos, ref, alt) in seen:          # a site can overlap two CDS regions
            continue
        seen.add((pos, ref, alt))
        for ann in vep.split(","):
            f = ann.split("|")
            if len(f) <= max(i_feat, i_cons, i_pos, i_aa):
                continue
            tx = f[i_feat].split(".")[0]
            if tx in tx2prot:
                rows.append((ch, int(pos), ref, alt, ac, an, af, tx2prot[tx],
                             f[i_pos], f[i_aa], f[i_cons]))
    query.wait()
    view.wait()
    if view.returncode or query.returncode:
        sys.exit(f"{chrom}: bcftools failed - check the address and try again")

    d = pd.DataFrame(rows, columns=["chrom", "pos", "ref", "alt", "AC", "AN", "AF", "protein",
                                    "protein_position", "amino_acids", "consequence"])
    for c in ("AC", "AN", "AF"):
        d[c] = pd.to_numeric(d[c], errors="coerce")
    p = d["protein_position"].str.split("-", expand=True)
    d["aa_start"] = pd.to_numeric(p[0], errors="coerce")
    d["aa_end"] = pd.to_numeric(p[1], errors="coerce") if p.shape[1] > 1 else d["aa_start"]
    d["aa_end"] = d["aa_end"].fillna(d["aa_start"])
    d["class"] = d["consequence"].map(consequence_class)
    d["low_AN"] = d["AN"] < 0.5 * d["AN"].max()
    d.to_csv(target, sep="\t", index=False)
    done.write_text("ok\n")
    print(f"{chrom}: {len(d)} variant-transcript rows")


for chrom in CHROMS:
    extract(chrom)

# --- Steps 4-5: LCR flags and counts ---------------------------------------------
files = [out / "chr" / f"gnomad_{c}.tsv.gz" for c in CHROMS]
v = pd.concat([pd.read_csv(f, sep="\t") for f in files if f.exists()], ignore_index=True)
if len(CHROMS) < 24:   # partial run: count only proteins on these chromosomes
    on = set(m.loc[m["chrom"].isin(CHROMS), "Ensembl_prot"])
    prot_len = {p: n for p, n in prot_len.items() if p in on}
v = v[v["aa_start"].notna()].copy()
v["aa_start"] = v["aa_start"].astype(int)
v["aa_end"] = v["aa_end"].astype(int)

# global residue coordinate: protein offset + position, for fast interval lookup
order = sorted(prot_len)
offset = dict(zip(order, np.cumsum([0] + [prot_len[p] for p in order[:-1]])))
v = v[v["protein"].isin(offset)].copy()
v["g"] = v["protein"].map(offset) + v["aa_start"]

lcr = pd.read_csv(lcr_file, sep="\t")
count_rows = []
for meth in METHODS:
    sub = lcr[(lcr["method"] == meth) & lcr["protein"].isin(offset)].copy()
    sub["gs"] = sub["protein"].map(offset) + sub["start"]
    sub["ge"] = sub["protein"].map(offset) + sub["end"]
    sub = sub.sort_values("gs")
    gs, ge, ids = sub["gs"].to_numpy(), sub["ge"].to_numpy(), sub["lcr_id"].to_numpy()
    i = np.searchsorted(gs, v["g"].to_numpy(), side="right") - 1
    ok = (i >= 0) & (v["g"].to_numpy() <= ge[np.clip(i, 0, None)])
    v[f"lcr_{meth}"] = np.where(ok, ids[np.clip(i, 0, None)], "")

    inside = sub.groupby("protein")["length"].sum()
    v_in = v[f"lcr_{meth}"] != ""
    cnt = v.assign(in_lcr=v_in).groupby(["protein", "in_lcr", "class"]).size().unstack(fill_value=0)
    low = v.assign(in_lcr=v_in).groupby(["protein", "in_lcr"])["low_AN"].sum()
    for p, L in prot_len.items():
        for flag in (True, False):
            res = inside.get(p, 0) if flag else L - inside.get(p, 0)
            row = {"protein": p, "method": meth, "in_lcr": flag, "residues": res,
                   "low_AN": int(low.get((p, flag), 0))}
            for c in CLASSES:
                row[c] = int(cnt.loc[(p, flag), c]) if (p, flag) in cnt.index and c in cnt.columns else 0
            count_rows.append(row)

v.drop(columns="g").to_csv(out / "gnomad_mane_variants.tsv.gz", sep="\t", index=False)
counts = pd.DataFrame(count_rows)
counts.to_csv(out / "gnomad_region_counts.tsv", sep="\t", index=False)

L = [f"gnomAD PASS variants on MANE Select proteins: {len(v)}",
     v["class"].value_counts().to_string(), "",
     "Per method, inside vs outside LCRs (all analysed proteins):",
     f"{'method':17s} {'where':7s} {'residues':>10s} {'syn/res':>8s} {'mis/res':>8s} "
     f"{'mis/syn':>8s} {'lowAN%':>7s}"]
for meth in METHODS:
    for flag, name in ((True, "LCR"), (False, "rest")):
        t = counts[(counts["method"] == meth) & (counts["in_lcr"] == flag)].sum(numeric_only=True)
        n = t[CLASSES].sum()
        L.append(f"{meth:17s} {name:7s} {int(t['residues']):10d} "
                 f"{t['synonymous'] / t['residues']:8.4f} {t['missense'] / t['residues']:8.4f} "
                 f"{t['missense'] / max(t['synonymous'], 1):8.2f} {100 * t['low_AN'] / max(n, 1):7.2f}")
L += ["", "Per-residue rates are crude: the number of possible changes per residue",
      "depends on codons (dbNSFP gives the proper denominator)."]
text = "\n".join(L) + "\n"
(out / "gnomad_summary.txt").write_text(text)
print(text)