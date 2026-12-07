"""
Diseases of ClinVar variants, inside and outside LCRs. Run after map_clinvar.py.

Usage:
    python3 clinvar_diseases.py

Same variants and filters as clinvar_lcr_table.py (ref_ok, germline origin,
>= 1 review star). Diseases come from the ClinVar 'conditions' column (split on
'|' and ';'). Non-informative terms (NON_DISEASE) are dropped. A variant with
several diseases counts once for each.

Disease statistics use P/LP variants only: for B/LB and VUS the condition is
mostly the test indication, not a disease the variant causes.

Per disease and method, Fisher's exact test: are the disease's P/LP variants
inside LCRs more often than all other P/LP variants?
                         inside LCR    outside LCR
    P/LP of disease          a              b
    other P/LP               c              d
OR > 1: the disease's pathogenic variants are concentrated in LCRs. Only
diseases with >= MIN_N P/LP variants; Benjamini-Hochberg FDR per method.
Diseases follow genes, so an enriched disease usually means one LCR-rich gene
(the 'genes' column lists them).

Output:
    tables/clinvar_disease_overview.tsv   per class: variants, with a named disease,
                                          distinct diseases
    tables/clinvar_disease_plp.tsv        per disease: P/LP count, genes, P/LP inside
                                          LCRs per method (count, %, OR, p, FDR), and
                                          how much of the main gene's protein the
                                          method calls LCR (top_gene_LCR_cov, %)
    plots/clinvar_disease_top_counts.png  per method: diseases with most P/LP in LCRs
    plots/clinvar_disease_top_share.png   per method: diseases with the highest share
                                          of P/LP in LCRs (FDR < 0.05, n >= PLOT_MIN_N)
"""
import textwrap
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter
from Bio import SeqIO
from scipy.stats import false_discovery_control, fisher_exact

BASE = Path(__file__).resolve().parent.parent  # the clinvar folder
DATA, TABLES, PLOTS = BASE / "data", BASE / "tables", BASE / "plots"
for d in (DATA, TABLES, PLOTS):
    d.mkdir(exist_ok=True)
PLATO = BASE.parent.parent / "platoloco_running"
LCR_FILE = PLATO / "lcr_table_results" / "lcr_regions.tsv"
FASTA = PLATO / "mane" / "mane_select_protein.fasta"

# same colors as plot_clinvar_lcr.py
METHOD_COLORS = {
    "SEG_strict": "#84b9f3",
    "SEG_intermediate": "#338ced",
    "CAST": "#1b64be",
    "fLPS_strict": "#0e3d7e",
}
METHODS = list(METHOD_COLORS)
NON_DISEASE = {"not specified", "not provided", "Inborn genetic diseases", "See cases", ""}
MIN_N = 20        # min P/LP variants per disease for the test
PLOT_MIN_N = 50   # min P/LP variants per disease in the share plot
TOP = 15          # diseases per panel

INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": AXIS, "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK, "axes.titlecolor": INK,
    "axes.spines.top": False, "axes.spines.right": False,
})

v = pd.read_csv(DATA / "clinvar_mane_variants.tsv", sep="\t",
                usecols=["VariationID", "gene", "class_group", "ref_ok", "origin", "stars",
                         "conditions"] + [f"lcr_{m}" for m in METHODS],
                dtype={f"lcr_{m}": str for m in METHODS}, low_memory=False)
v = v[v["ref_ok"] & v["origin"].str.contains("germline", case=False, na=False) & (v["stars"] >= 1)]
for m in METHODS:
    v[m] = v[f"lcr_{m}"].fillna("") != ""

# one row per variant x disease
d = v.assign(disease=v["conditions"].fillna("").str.split(r"[|;]")).explode("disease")
d["disease"] = d["disease"].str.strip()
d = d[~d["disease"].isin(NON_DISEASE)].drop_duplicates(["VariationID", "gene", "disease"])

# --- overview per class ------------------------------------------------------
named = d.drop_duplicates(["VariationID", "gene"]).groupby("class_group").size()
overview = pd.DataFrame({
    "variants": v.groupby("class_group").size(),
    "with_named_disease": named,
    "distinct_diseases": d.groupby("class_group")["disease"].nunique(),
}).fillna(0).astype(int).sort_values("variants", ascending=False)
overview.loc["all"] = [len(v), len(d.drop_duplicates(["VariationID", "gene"])),
                       d["disease"].nunique()]
overview["pct_with_named_disease"] = (100 * overview["with_named_disease"] / overview["variants"]).round(1)
overview.to_csv(TABLES / "clinvar_disease_overview.tsv", sep="\t")
print(overview.to_string(), "\n")

# --- per disease, P/LP only --------------------------------------------------
plp_all = v[v["class_group"] == "P/LP"]
p = d[d["class_group"] == "P/LP"]


def genes(s, k=3):
    vc = s.value_counts()
    return ", ".join(vc.index[:k]) + (f" +{len(vc) - k}" if len(vc) > k else "")


# share of each gene's MANE protein covered by LCRs, per method: some LCRs
# (mostly CAST) span nearly the whole protein, so 'all P/LP in LCRs' can just
# mean 'the whole protein is called LCR'
lengths = {r.id: len(r.seq) for r in SeqIO.parse(FASTA, "fasta")}
lcr = pd.read_csv(LCR_FILE, sep="\t", usecols=["method", "gene", "protein", "length"])
cov = lcr.groupby(["method", "gene", "protein"])["length"].sum().reset_index()
cov["pct"] = 100 * cov["length"] / cov["protein"].map(lengths)
gene_cov = cov.pivot_table(index="gene", columns="method", values="pct", aggfunc="max")

t = p.groupby("disease").agg(plp=("VariationID", "size"), n_genes=("gene", "nunique"),
                             genes=("gene", genes),
                             top_gene=("gene", lambda s: s.value_counts().index[0]))
for m in METHODS:
    t[f"{m}_top_gene_LCR_cov"] = t["top_gene"].map(gene_cov[m]).fillna(0)
    t[f"{m}_in"] = p.groupby("disease")[m].sum()
    t[f"{m}_pct"] = 100 * t[f"{m}_in"] / t["plp"]
    N, K = len(plp_all), plp_all[m].sum()          # all P/LP, all P/LP in LCRs
    ors, ps = np.full(len(t), np.nan), np.full(len(t), np.nan)
    test = (t["plp"] >= MIN_N).to_numpy()
    for i in np.flatnonzero(test):
        a, n = t[f"{m}_in"].iat[i], t["plp"].iat[i]
        ors[i], ps[i] = fisher_exact([[a, n - a], [K - a, (N - n) - (K - a)]])
    t[f"{m}_OR"], t[f"{m}_p"] = ors, ps
    t[f"{m}_fdr"] = np.nan
    t.loc[test, f"{m}_fdr"] = false_discovery_control(ps[test], method="bh")
t = t.sort_values("plp", ascending=False)
t.to_csv(TABLES / "clinvar_disease_plp.tsv", sep="\t", float_format="%.4g")

print(f"P/LP variants: {len(plp_all):,}; with a named disease: "
      f"{p.drop_duplicates(['VariationID', 'gene']).shape[0]:,}; distinct diseases: {len(t):,}; "
      f"tested (>= {MIN_N} P/LP): {(t['plp'] >= MIN_N).sum():,}")
for m in METHODS:
    sig = t[(t[f"{m}_fdr"] < 0.05)]
    print(f"  {m:17s} overall P/LP in LCRs {100 * plp_all[m].mean():5.2f}% | diseases FDR<0.05: "
          f"{(sig[f'{m}_OR'] > 1).sum()} enriched, {(sig[f'{m}_OR'] < 1).sum()} depleted")


# --- plots -------------------------------------------------------------------
def label(name, g):
    return textwrap.shorten(name, 48, placeholder="…") + f"  ({g})"


def panels(value, select, xlabel, title, out, ref=None, fmt="{:,.0f}"):
    fig, axes = plt.subplots(2, 2, figsize=(17, 11))
    for ax, m in zip(axes.flat, METHODS):
        top = select(m).head(TOP).iloc[::-1]
        y = np.arange(len(top))
        ax.barh(y, top[value(m)], 0.7, color=METHOD_COLORS[m], zorder=2)
        ax.set_yticks(y, [label(n, g) for n, g in zip(top.index, top["genes"])], fontsize=8)
        for yi, val, n, g, c in zip(y, top[value(m)], top["plp"], top["top_gene"],
                                    top[f"{m}_top_gene_LCR_cov"]):
            extra = f" of {n:,}\nLCRs = {c:.0f}% of {g}" if ref else ""
            ax.annotate(fmt.format(val) + extra, (val, yi),
                        xytext=(3, 0), textcoords="offset points", va="center",
                        fontsize=6.5 if ref else 7, color=INK2, linespacing=1.1)
        if ref:
            ax.axvline(ref(m), color=INK2, linewidth=1, linestyle="--", zorder=3)
            ax.annotate(f"all P/LP: {ref(m):.1f}%", (ref(m), len(top) - 0.4),
                        xytext=(3, 0), textcoords="offset points", fontsize=7, color=INK2)
        ax.set_title(m, loc="left", fontsize=11)
        ax.set_xlabel(xlabel)
        ax.xaxis.grid(True, color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
        ax.tick_params(length=0)
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:,.0f}"))
        ax.margins(x=0.45 if ref else 0.25)
    fig.suptitle(title, color=INK, fontsize=13)
    fig.text(0.01, 0.005, "Genes in brackets (most variants first). P/LP germline variants, "
             ">= 1 star; a variant with several diseases counts for each.",
             fontsize=7.5, color=INK2)
    fig.tight_layout(rect=(0, 0.015, 1, 0.98))
    fig.savefig(PLOTS / out, dpi=200)


panels(lambda m: f"{m}_in",
       lambda m: t.sort_values(f"{m}_in", ascending=False),
       "P/LP variants inside LCRs",
       "Diseases with the most pathogenic (P/LP) ClinVar variants inside LCRs",
       "clinvar_disease_top_counts.png")
panels(lambda m: f"{m}_pct",
       lambda m: t[(t[f"{m}_fdr"] < 0.05) & (t[f"{m}_OR"] > 1) & (t["plp"] >= PLOT_MIN_N)]
       .sort_values(f"{m}_pct", ascending=False),
       "% of the disease's P/LP variants inside LCRs",
       f"Diseases whose pathogenic variants are most concentrated in LCRs "
       f"(Fisher FDR < 0.05, >= {PLOT_MIN_N} P/LP variants)",
       "clinvar_disease_top_share.png",
       ref=lambda m: 100 * plp_all[m].mean(), fmt="{:.0f}%")
print("\nsaved: tables/clinvar_disease_overview.tsv, tables/clinvar_disease_plp.tsv, "
      "plots/clinvar_disease_top_counts.png, plots/clinvar_disease_top_share.png")
