# -*- coding: utf-8 -*-
"""Download NHANES 2007-2018 XPT files and 2019 Public-use LMF from CDC official servers.

Directory layout:
  data/nhanes/<YYYY>/<FILE>_<SUFFIX>.xpt
  data/lmf/NHANES_<YYYY>_<YYYY>_MORT_2019_PUBLIC.dat
"""
import os
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

BASE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(BASE, "data")
CYCLES = [(2007, "E"), (2009, "F"), (2011, "G"), (2013, "H"), (2015, "I"), (2017, "J")]
FILES = [
    "DEMO", "VID", "BMX", "BPX", "TCHOL", "TRIGLY", "HDL", "GLU", "GHB",
    "SMQ", "ALQ", "PAQ", "DIQ", "BPQ", "MCQ", "BIOPRO", "ALB_CR",
]
CRP_ALT = ["HSCRP", "CRP"]

UA = {"User-Agent": "Mozilla/5.0 (compatible; NHANES-research/1.0)"}


def fetch(url, dest, is_xpt=True):
    if os.path.exists(dest) and os.path.getsize(dest) > 1000:
        if not is_xpt or open(dest, "rb").read(14).startswith(b"HEADER RECORD"):
            return ("SKIP", dest, os.path.getsize(dest))
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    last = None
    for attempt in range(3):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=60) as r:
                content = r.read()
            if is_xpt and not content.startswith(b"HEADER RECORD"):
                raise ValueError("not a SAS XPT file (%d bytes)" % len(content))
            with open(dest, "wb") as f:
                f.write(content)
            return ("OK", dest, len(content))
        except Exception as e:
            last = str(e)[:100]
    return ("FAIL", dest, last)


def tasks():
    for year, suf in CYCLES:
        d = os.path.join(DATA, "nhanes", str(year))
        for nm in FILES:
            url = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%d/DataFiles/%s_%s.xpt" % (year, nm, suf)
            yield url, os.path.join(d, "%s_%s.xpt" % (nm, suf)), True
        # CRP file name varies across cycles
        d = os.path.join(DATA, "nhanes", str(year))
        for nm in CRP_ALT:
            yield ("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%d/DataFiles/%s_%s.xpt"
                   % (year, nm, suf)), os.path.join(d, "%s_%s.xpt" % (nm, suf)), True
    # 2017-2018 liver elastography
    yield ("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/LUX_J.xpt",
           os.path.join(DATA, "nhanes", "2017", "LUX_J.xpt"), True)
    # 2019 Public-use Linked Mortality Files (fixed-width .dat)
    for year, _ in CYCLES:
        fn = "NHANES_%d_%d_MORT_2019_PUBLIC.dat" % (year, year + 1)
        yield ("https://ftp.cdc.gov/pub/health_statistics/nchs/datalinkage/linked_mortality/" + fn,
               os.path.join(DATA, "lmf", fn), False)
    # SAS input program for fixed-width column specification
    yield ("https://ftp.cdc.gov/pub/health_statistics/nchs/datalinkage/linked_mortality/SAS_ReadInProgramAllSurveys.sas",
           os.path.join(DATA, "lmf", "SAS_ReadInProgramAllSurveys.sas"), False)


def main():
    ts = list(tasks())
    ok = skip = fail = 0
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = [ex.submit(fetch, *t) for t in ts]
        for fut in as_completed(futs):
            status, path, info = fut.result()
            if status == "OK":
                ok += 1
            elif status == "SKIP":
                skip += 1
            else:
                fail += 1
                if "CRP" not in os.path.basename(path) and "HSCRP" not in os.path.basename(path):
                    print("FAIL", os.path.basename(path), info, flush=True)
    print("DONE: ok=%d skip=%d fail=%d (total=%d)" % (ok, skip, fail, len(ts)))


if __name__ == "__main__":
    main()
