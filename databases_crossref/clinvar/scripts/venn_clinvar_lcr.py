"""
4-set Venn diagrams of the four LCR methods, counted in two ways:
  - ClinVar variants: which variants fall inside LCRs of which method
  - protein residues: which MANE Select residues lie in LCRs of which method
Run after map_clinvar.py (from any folder).

Usage:
    python3 venn_clinvar_lcr.py [lcr_regions.tsv] [mane_select_protein.fasta]
    (defaults: the files in ../../platoloco_running)

Variants: same variants and filters as clinvar_lcr_table.py (ref_ok, germline
origin, >= 1 review star), so the set sizes equal all_in_LCR in
clinvar_lcr_table.tsv. Counted per row of clinvar_mane_variants.tsv, as in that
table (one row per variant per gene; only variants in overlapping genes have
more than one row).

Residues: every residue of every MANE Select protein, from the merged LCRs of
lcr_regions.tsv (build_lcr_table.py); set sizes equal the residue shares in
lcr_summary.txt. This shows how much the methods agree on the proteome itself,
independent of where ClinVar variants cluster.

The ellipses are the standard 4-set layout: every overlap has its own region,
but region areas are NOT proportional to the counts (the numbers are).

Output:
    plots/ and tables/clinvar_lcr_venn.png/.tsv    variants
    plots/ and tables/lcr_residue_venn.png/.tsv    residues
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import SeqIO
from matplotlib.patches import Ellipse

BASE = Path(__file__).resolve().parent.parent  # the clinvar folder
DATA, TABLES, PLOTS = BASE / "data", BASE / "tables", BASE / "plots"
for d in (DATA, TABLES, PLOTS):
    d.mkdir(exist_ok=True)

PLATO = BASE.parent.parent / "platoloco_running"
LCR_FILE = sys.argv[1] if len(sys.argv) > 1 else f"{PLATO}/lcr_table_results/lcr_regions.tsv"
FASTA = sys.argv[2] if len(sys.argv) > 2 else f"{PLATO}/mane/mane_select_protein.fasta"

# four distinct hues (not the one-blue ramp of plot_clinvar_lcr.py): overlapping
# translucent shades of one blue blend into each other and the sets can't be told apart
METHOD_COLORS = {
    "SEG_strict": "#257de0",        # blue
    "SEG_intermediate": "#f47230",  # orange
    "CAST": "#00b894",              # aqua
    "fLPS_strict": "#6a4ce2",       # violet
}
METHODS = list(METHOD_COLORS)
INK, INK2 = "#191919", "#666666"

# standard 4-ellipse layout (as in pyvenn / VennDiagram); region key: '1010' =
# in the 1st and 3rd method only (character order = METHODS)
ELLIPSES = [((0.350, 0.400), 140), ((0.450, 0.500), 140),
            ((0.544, 0.500), 40), ((0.644, 0.400), 40)]
LABEL_POS = {
    "1000": (0.14, 0.42), "0100": (0.32, 0.72), "0010": (0.68, 0.72), "0001": (0.85, 0.42),
    "1100": (0.23, 0.59), "1010": (0.29, 0.30), "1001": (0.50, 0.17), "0110": (0.50, 0.66),
    "0101": (0.71, 0.30), "0011": (0.77, 0.59), "1110": (0.35, 0.50), "1101": (0.61, 0.24),
    "1011": (0.39, 0.24), "0111": (0.65, 0.50), "1111": (0.50, 0.38),
}
NAME_POS = [(0.10, 0.12), (0.18, 0.88), (0.82, 0.88), (0.90, 0.12)]


def venn(code_counts, unit, title, out):
    """code_counts: counts indexed by int 0..15, bit i set = in METHODS[i]."""
    keys = {c: "".join("1" if c >> i & 1 else "0" for i in range(4)) for c in range(16)}
    regions = {keys[c]: int(code_counts[c]) for c in range(1, 16)}
    outside = int(code_counts[0])
    total = int(sum(code_counts))
    sizes = {m: sum(n for k, n in regions.items() if k[i] == "1") for i, m in enumerate(METHODS)}

    tab = pd.DataFrame([{**{m: k[i] == "1" for i, m in enumerate(METHODS)}, unit: n}
                        for k, n in sorted(regions.items(), key=lambda kv: kv[0][::-1])])
    tab.to_csv(TABLES / f"{out}.tsv", sep="\t", index=False)
    print(f"\n{title}\n{tab.to_string(index=False)}\nin no LCR: {outside:,}")

    fig, ax = plt.subplots(figsize=(8, 7))
    for m, ((x, y), angle) in zip(METHODS, ELLIPSES):
        c = METHOD_COLORS[m]
        ax.add_patch(Ellipse((x, y), 0.72, 0.45, angle=angle, facecolor=c, alpha=0.15))
        ax.add_patch(Ellipse((x, y), 0.72, 0.45, angle=angle, facecolor="none",
                             edgecolor=c, linewidth=2))
    for k, (x, y) in LABEL_POS.items():
        ax.text(x, y, f"{regions[k]:,}", ha="center", va="center", fontsize=9,
                color=INK if regions[k] else INK2)
    for m, (x, y) in zip(METHODS, NAME_POS):
        ax.text(x, y, f"{m}\n{sizes[m]:,} ({100 * sizes[m] / total:.1f}%)",
                ha="left" if x < 0.5 else "right", va="center", fontsize=11,
                color=INK, fontweight="bold")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, color=INK, fontsize=13)
    fig.text(0.5, 0.03,
             f"{total:,} {unit} in total; {total - outside:,} in an LCR of at least one "
             f"method, {outside:,} in none.\nRegion sizes are not proportional to counts.",
             ha="center", fontsize=8, color=INK2)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(PLOTS / f"{out}.png", dpi=200)


# --- residues ----------------------------------------------------------------
lengths = {r.id: len(r.seq) for r in SeqIO.parse(FASTA, "fasta")}
offset = dict(zip(lengths, np.cumsum([0] + list(lengths.values()))[:-1]))
code = np.zeros(sum(lengths.values()), dtype=np.uint8)
lcr = pd.read_csv(LCR_FILE, sep="\t", usecols=["method", "protein", "start", "end"])
missing = set(lcr["protein"]) - set(lengths)
if missing:
    sys.exit(f"{len(missing)} LCR proteins not in {FASTA}, e.g. {sorted(missing)[:3]}")
for i, m in enumerate(METHODS):
    for p, s, e in lcr.loc[lcr["method"] == m, ["protein", "start", "end"]].itertuples(index=False):
        code[offset[p] + s - 1: offset[p] + e] |= 1 << i
venn(np.bincount(code, minlength=16), "residues",
     f"MANE Select residues inside LCRs, by method ({len(lengths):,} proteins)",
     "lcr_residue_venn")

# --- ClinVar variants --------------------------------------------------------
v = pd.read_csv(DATA / "clinvar_mane_variants.tsv", sep="\t",
                usecols=["ref_ok", "origin", "stars"] + [f"lcr_{m}" for m in METHODS],
                dtype={f"lcr_{m}": str for m in METHODS})
v = v[v["ref_ok"] & v["origin"].str.contains("germline", case=False, na=False) & (v["stars"] >= 1)]
vcode = sum((v[f"lcr_{m}"].fillna("") != "").astype(int).to_numpy() << i
            for i, m in enumerate(METHODS))
venn(np.bincount(vcode, minlength=16), "variants",
     "ClinVar variants inside LCRs, by method", "clinvar_lcr_venn")

print("\nsaved: lcr_residue_venn.png/.tsv, clinvar_lcr_venn.png/.tsv")
