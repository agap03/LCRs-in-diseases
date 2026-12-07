"""
ClinVar variants in LCRs per method: all variants, B/LB, P/LP and counts per
consequence type. Run after map_clinvar.py (from any folder).

Usage:
    python3 clinvar_lcr_table.py

Filters (same for every row), all consequence types included:
    reference residue matches MANE (ref_ok), germline origin, >= 1 review star

Columns:
    all_in_LCR     variants (any classification) inside LCRs, and % of all variants
    BLB_in_LCR     B/LB variants inside LCRs, and % of all B/LB
    PLP_in_LCR     P/LP variants inside LCRs, and % of all P/LP
    <consequence>  variants inside LCRs with this consequence, and % of all
                   variants inside LCRs (one column per class, most common first)
    last row 'all_variants': the same counts for all variants (inside + outside
                   LCRs), as the reference

Input:  data/clinvar_mane_variants.tsv
Output: tables/clinvar_lcr_table.tsv (also printed)
"""
from pathlib import Path

import pandas as pd

BASE = Path(__file__).resolve().parent.parent  # the clinvar folder
DATA, TABLES, PLOTS = BASE / "data", BASE / "tables", BASE / "plots"
for d in (DATA, TABLES, PLOTS):
    d.mkdir(exist_ok=True)

METHODS = ["SEG_strict", "SEG_intermediate", "CAST", "fLPS_strict"]

v = pd.read_csv(DATA / "clinvar_mane_variants.tsv", sep="\t", low_memory=False,
                dtype={f"lcr_{m}": str for m in METHODS})
v = v[v["ref_ok"] & v["origin"].str.contains("germline", case=False, na=False) & (v["stars"] >= 1)]
cons = v["consequence"].fillna("unknown")
CONS = cons.value_counts().index.tolist()
plp, blb = v["class_group"] == "P/LP", v["class_group"] == "B/LB"


def pct(a, b):
    return f"{a} ({100 * a / b:.2f}%)" if b else f"{a} (-)"


rows = []
for m in METHODS:
    inside = v[f"lcr_{m}"].fillna("") != ""
    rows.append({"method": m,
                 "all_in_LCR": pct(inside.sum(), len(v)),
                 "BLB_in_LCR": pct((blb & inside).sum(), blb.sum()),
                 "PLP_in_LCR": pct((plp & inside).sum(), plp.sum()),
                 **{c: pct(((cons == c) & inside).sum(), inside.sum()) for c in CONS}})

rows.append({"method": "all_variants", "all_in_LCR": str(len(v)),
             "BLB_in_LCR": str(blb.sum()), "PLP_in_LCR": str(plp.sum()),
             **{c: pct((cons == c).sum(), len(v)) for c in CONS}})

t = pd.DataFrame(rows)
t.to_csv(TABLES / "clinvar_lcr_table.tsv", sep="\t", index=False)
print(f"ClinVar, all consequences; filters: ref_ok, germline, >=1 star; n = {len(v)}\n")
print(t.to_string(index=False))