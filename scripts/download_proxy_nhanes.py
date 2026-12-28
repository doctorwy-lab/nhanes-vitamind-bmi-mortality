"""Download NHANES 2007-2018 proxy files for missingness mechanism diagnostics."""
import urllib.request
from pathlib import Path

BASE = Path(r"D:/nhanes_dir3_run/data/nhanes")
SUFFIX = {2007: "E", 2009: "F", 2011: "G", 2013: "H", 2015: "I", 2017: "J"}
PATTERNS = ["HUQ", "HIQ", "DR1TOT", "FSQ"]

for year, suf in SUFFIX.items():
    dest = BASE / str(year)
    dest.mkdir(parents=True, exist_ok=True)
    for pat in PATTERNS:
        fname = f"{pat}_{suf}.xpt"
        target = dest / fname
        if target.exists() and target.stat().st_size > 1000:
            print(f"skip {year}/{fname}")
            continue
        url = (f"https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{fname}")
        for attempt in range(3):
            try:
                with urllib.request.urlopen(url, timeout=120) as r, open(target, "wb") as f:
                    f.write(r.read())
                print(f"ok   {year}/{fname} ({target.stat().st_size} bytes)")
                break
            except Exception as e:
                print(f"retry {year}/{fname}: {e}")
                if attempt == 2:
                    raise
print("DONE")
