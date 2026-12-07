"""
Barplots from clinvar_lcr_table.tsv (run clinvar_lcr_table.py first).

Usage:
    python3 plot_clinvar_lcr.py

Output:
    plots/clinvar_all_in_lcr.png      number of ClinVar variants inside LCRs, per method
    plots/clinvar_blb_plp_in_lcr.png  number of B/LB and of P/LP variants inside LCRs, per method
                                (+ all_variants: all B/LB, all P/LP in ClinVar),
                                with Fisher's exact test inside vs outside LCRs
    tables/clinvar_blb_plp_fisher.tsv  the test results (odds ratio, p, Bonferroni p)
    plots/clinvar_consequences.png    number of variants inside LCRs per consequence type, per
                                method (+ all_variants as reference), log y axis;
                                consequences below OTHER_MAX_PCT in every row are
                                merged into 'other'
All bar heights and labels are raw counts.

Each method always has the same color (METHOD_COLORS).
"""
import re
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

BASE = Path(__file__).resolve().parent.parent  # the clinvar folder
DATA, TABLES, PLOTS = BASE / "data", BASE / "tables", BASE / "plots"
for d in (DATA, TABLES, PLOTS):
    d.mkdir(exist_ok=True)

# One blue, light -> dark in plot order: the two SEG settings (narrow, ~1-3% of
# variants in LCR) are the two light steps, the two broad methods (CAST, fLPS,
# ~20%) the two dark steps.
METHOD_COLORS = {
    "SEG_strict": "#84b9f3",        # light blue
    "SEG_intermediate": "#338ced",  # medium blue
    "CAST": "#1b64be",              # dark blue
    "fLPS_strict": "#0e3d7e",       # navy
    "all_variants": "#b5b5b5",      # gray reference (not a method)
}
OTHER_MAX_PCT = 1.0  # consequence merged into 'other' if below this % in every row

INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
plt.rcParams.update({
    "font.size": 10, "axes.edgecolor": AXIS, "axes.labelcolor": INK2,
    "xtick.color": INK2, "ytick.color": INK2, "axes.titlecolor": INK,
    "axes.spines.top": False, "axes.spines.right": False,
})

raw = pd.read_csv(TABLES / "clinvar_lcr_table.tsv", sep="\t", index_col="method", dtype=str)


def parse(cell):
    """'28353 (0.78%)' -> (28353, 0.78); '3612533' -> (3612533, nan)."""
    m = re.match(r"\s*(\d+)\s*(?:\(([\d.]+)%\))?", str(cell))
    return int(m.group(1)), float(m.group(2)) if m.group(2) else np.nan


counts = raw.apply(lambda col: col.map(lambda c: parse(c)[0]))
pcts = raw.apply(lambda col: col.map(lambda c: parse(c)[1]))
methods = [m for m in METHOD_COLORS if m in raw.index and m != "all_variants"]


def style(ax, ylabel):
    ax.set_ylabel(ylabel)
    ax.yaxis.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))


def grouped(ax, groups, rows, values, labels=None, rotation=0):
    """Bars grouped by `groups` (x), one bar per row in `rows`, colored by row."""
    n = len(rows)
    width = 0.8 / n
    x = np.arange(len(groups))
    for i, r in enumerate(rows):
        pos = x - 0.4 + width * (i + 0.5)
        bars = ax.bar(pos, values.loc[r, groups], width * 0.92,
                      color=METHOD_COLORS[r], label=r, zorder=2)
        if labels is not None:
            for b, lab in zip(bars, labels.loc[r, groups]):
                ax.annotate(lab, (b.get_x() + b.get_width() / 2, b.get_height()),
                            xytext=(0, 2), textcoords="offset points",
                            ha="center", va="bottom", fontsize=7, color=INK2,
                            rotation=rotation)
    ax.set_xticks(x, groups)


# 1: all_in_LCR
fig, ax = plt.subplots(figsize=(6, 4))
vals = counts.loc[methods, "all_in_LCR"]
bars = ax.bar(methods, vals, 0.6, color=[METHOD_COLORS[m] for m in methods], zorder=2)
for b, m in zip(bars, methods):
    ax.annotate(f"{vals[m]:,}", (b.get_x() + b.get_width() / 2, b.get_height()),
                xytext=(0, 2), textcoords="offset points",
                ha="center", va="bottom", fontsize=8, color=INK)
style(ax, "Variants inside LCRs")
ax.set_title("ClinVar variants inside LCRs")
ax.margins(y=0.1)
fig.tight_layout()
fig.savefig(PLOTS / "clinvar_all_in_lcr.png", dpi=200)

# 2: BLB_in_LCR, PLP_in_LCR
# all_variants row = all B/LB and all P/LP in ClinVar (inside + outside LCRs)
#
# Fisher's exact tests per method, inside vs outside LCRs (outside, not all:
# 'all' contains the LCR variants, so it is not independent). Each is a 2x2 table
#                  class A      class B
#   inside LCR       a_in         b_in
#   outside LCR    A - a_in     B - b_in
# test 'BLB_vs_rest' / 'PLP_vs_rest': A = B/LB (or P/LP), B = every other variant
#     (incl. VUS, conflicting). OR > 1: the class is more frequent in LCRs.
# test 'BLB_vs_PLP': only classified variants, A = B/LB, B = P/LP.
#     OR > 1: classified LCR variants are more often benign than outside LCRs.
# p is Bonferroni-corrected over all tests.
cols = ["BLB_in_LCR", "PLP_in_LCR"]
tot = counts.loc["all_variants"]
tests = []


def fisher(m, test, a_in, b_in, A, B):
    odds, p = fisher_exact([[a_in, b_in], [A - a_in, B - b_in]])
    tests.append({"method": m, "test": test, "A_in_LCR": a_in, "B_in_LCR": b_in,
                  "pct_A_in_LCR": 100 * a_in / (a_in + b_in),
                  "pct_A_outside_LCR": 100 * (A - a_in) / (A - a_in + B - b_in),
                  "odds_ratio": odds, "p": p})


for m in methods:
    n_in = counts.loc[m, "all_in_LCR"]
    for c in cols:
        k = counts.loc[m, c]
        fisher(m, c.replace("_in_LCR", "_vs_rest"), k, n_in - k,
               tot[c], tot["all_in_LCR"] - tot[c])
    fisher(m, "BLB_vs_PLP", counts.loc[m, "BLB_in_LCR"], counts.loc[m, "PLP_in_LCR"],
           tot["BLB_in_LCR"], tot["PLP_in_LCR"])
tests = pd.DataFrame(tests)
tests["p_bonferroni"] = (tests["p"] * len(tests)).clip(upper=1)
tests.to_csv(TABLES / "clinvar_blb_plp_fisher.tsv", sep="\t", index=False, float_format="%.4g")
print(tests.to_string(index=False))


def stars(p):
    return "***" if p < 1e-3 else "**" if p < 1e-2 else "*" if p < 0.05 else "ns"


# per bar: <class>_vs_rest; in the legend, per method: BLB_vs_PLP
labels = counts.map(lambda v: f"{v:,}").astype(object)
legend = {}
for t in tests.itertuples():
    odds, sig = f"OR {t.odds_ratio:.2f}", stars(t.p_bonferroni)
    if t.test == "BLB_vs_PLP":
        legend[t.method] = f"{t.method}   B/LB vs P/LP: {odds} {sig}"
    else:
        c = t.test.replace("_vs_rest", "_in_LCR")
        labels.loc[t.method, c] += f"\n{odds}\n{sig}"

fig, ax = plt.subplots(figsize=(8.5, 4.8))
grouped(ax, cols, methods + ["all_variants"], counts, labels=labels)
ax.set_xticks(range(2), ["B/LB", "P/LP"])
style(ax, "Variants")
ax.set_title("Benign vs pathogenic ClinVar variants: inside LCRs vs all")
handles, names = ax.get_legend_handles_labels()
ax.legend(handles, [legend.get(n, n) for n in names], frameon=False, fontsize=8,
          labelcolor=INK2, loc="upper right")
ax.margins(y=0.1)
fig.text(0.01, 0.035,
         "Above bars: OR of the class inside vs outside LCRs, against all other variants "
         "(>1 = more frequent in LCRs).", fontsize=6.5, color=INK2)
fig.text(0.01, 0.01,
         "Legend: OR of B/LB vs P/LP inside vs outside LCRs (>1 = classified LCR variants "
         "more often benign). Fisher's exact test, Bonferroni: *** p<0.001, ** p<0.01, "
         "* p<0.05, ns", fontsize=6.5, color=INK2)
fig.tight_layout(rect=(0, 0.06, 1, 1))
fig.savefig(PLOTS / "clinvar_blb_plp_in_lcr.png", dpi=200)

# 3: consequences, small ones merged into 'other' (log y: counts span 1e2..1e6)
cons = [c for c in raw.columns if c not in ("all_in_LCR", "BLB_in_LCR", "PLP_in_LCR")]
rows = methods + ["all_variants"]
share = pcts.loc[rows, cons]
small = [c for c in cons if c == "other" or (share[c] < OTHER_MAX_PCT).all()]
keep = [c for c in cons if c not in small]
n = counts.loc[rows, keep].assign(other=counts.loc[rows, small].sum(axis=1))
groups = keep + ["other"]
print("merged into 'other':", ", ".join(small))

fig, ax = plt.subplots(figsize=(11, 4.5))
grouped(ax, groups, rows, n, labels=n.map(lambda v: f"{v:,}"), rotation=90)
ax.set_yscale("log")
ax.set_ylim(top=n.values.max() * 20)
ax.set_xticks(range(len(groups)), [g.replace("_", "\n") for g in groups])
style(ax, "Variants (log scale)")
ax.set_title("Consequence types of ClinVar variants inside LCRs")
ax.legend(frameon=False, fontsize=8, labelcolor=INK2, ncol=5, loc="upper right")
fig.text(0.01, 0.01, "other = " + ", ".join(small), fontsize=7, color=INK2)
fig.tight_layout(rect=(0, 0.03, 1, 1))
fig.savefig(PLOTS / "clinvar_consequences.png", dpi=200)
print("saved: clinvar_all_in_lcr.png, clinvar_blb_plp_in_lcr.png, clinvar_consequences.png")
