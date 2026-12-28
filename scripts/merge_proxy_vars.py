"""Merge NHANES proxy variables (diet, self-rated health, insurance, food security,
alcohol detail) onto the Direction 3 analytic cohort (n = 30,059)."""
import pyreadstat
import pandas as pd
from pathlib import Path

BASE = Path(r"D:/nhanes_dir3_run/data/nhanes")
OUT = Path(r"D:/nhanes_dir3_run/output/proxy_merged.csv")
COHORT = Path(r"D:/Workbody工作空间/2026-12-25-21-22-32/literature_search/protocol_direction3/output/analysis_df_pilot.csv")
SUFFIX = {2007: "E", 2009: "F", 2011: "G", 2013: "H", 2015: "I", 2017: "J"}

KEEP = {
    "HUQ": ["HUQ010", "HUQ020", "HUQ030", "HUQ071", "HUQ090"],
    "HIQ": ["HIQ011", "HIQ210", "HIQ260"],
    "DR1TOT": ["DR1DRSTZ", "DR1TKCAL", "DR1TPROT", "DR1TCARB", "DR1TFIBE",
               "DR1TSFAT", "DR1TCHOL", "DR1TVD", "DR1TCALC", "DR1TSODI",
               "DR1TCAFF", "DR1TALCO"],
    "FSQ": ["FSD141", "FSD052", "FSD071", "FSD111"],
    "ALQ": ["ALQ101", "ALQ110", "ALQ120Q", "ALQ120U", "ALQ130", "ALQ140Q", "ALQ150"],
}

d = pd.read_csv(COHORT)
parts = []
for year, suf in SUFFIX.items():
    sub = d.loc[d.cycle_start == year, ["SEQN"]].copy()
    for pat, cols in KEEP.items():
        f = BASE / str(year) / f"{pat}_{suf}.xpt"
        x, _ = pyreadstat.read_xport(str(f), encoding="latin1")
        keep = [c for c in ["SEQN"] + cols if c in x.columns]
        sub = sub.merge(x[keep], on="SEQN", how="left")
    sub["cycle_start"] = year
    parts.append(sub)

merged = d.merge(pd.concat(parts, ignore_index=True), on="SEQN", how="left", suffixes=("", "_p"))
# ALQ columns in cohort keep their original values; refresh from XPT to ensure consistency
for c in KEEP["ALQ"]:
    if c + "_p" in merged.columns:
        merged[c] = merged[c + "_p"]
        merged.drop(columns=[c + "_p"], inplace=True)

merged.to_csv(OUT, index=False)
print("saved", OUT, merged.shape)
for pat, cols in KEEP.items():
    print("==", pat, "==")
    for c in cols:
        if c in merged.columns:
            print(f"  {c:12s} nonNA={merged[c].notna().sum():6d} ({100*merged[c].notna().mean():5.1f}%)")
        else:
            print(f"  {c:12s} MISSING FROM FILE")
