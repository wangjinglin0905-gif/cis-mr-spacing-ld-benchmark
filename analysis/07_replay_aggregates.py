"""Portable reanalysis of reported slopes and SEs from the shared aggregate tables.

Run: python analysis/07_replay_aggregates.py [path/to/supplement]
Requires only the Python standard library.
"""
import csv
import gzip
import math
import sys
from collections import defaultdict
from pathlib import Path

root=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/"supplement"

def read(file):
    path=root/file
    fn=gzip.open if file.endswith(".gz") else open
    with fn(path,"rt",encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))

candidates={(r["probe"],r["rsid"]):r for r in read("aligned_candidates.tsv.gz")}
sets=defaultdict(list)
for row in read("instruments.tsv"):
    sets[row["probe"],row["strategy"]].append(row["rsid"])
ld={(r["probe"],*sorted((r["rsid1"],r["rsid2"]))):float(r["signed_r"]) for r in read("signed_ld.tsv.gz")}
estimates=read("estimates.tsv")
for row in estimates:
    probe,mode,ep=(row[k] for k in ("probe","strategy","outcome"))
    ids=sets[probe,mode]
    instruments=[candidates[probe,rs] for rs in ids]
    scaled=[float(r["bx"])/float(r[ep+"_s"]) for r in instruments]
    d=sum(x*x for x in scaled)
    independent=1/math.sqrt(d)
    theta=sum(x*float(r[ep+"_b"])/float(r[ep+"_s"]) for x,r in zip(scaled,instruments))/d
    var=d
    for i,a in enumerate(ids):
        for j,b in enumerate(ids[:i]):
            var+=2*scaled[i]*scaled[j]*ld[probe,*sorted((a,b))]
    ref=math.sqrt(var)/d
    for name,observed in (("theta",theta),("se_ind",independent),("se_ref",ref)):
        assert math.isclose(observed,float(row[name]),rel_tol=1e-9,abs_tol=1e-11),(probe,mode,ep,name)
print(f"Reproduced {len(estimates)} strategy-specific slopes and both standard errors from aggregate data.")
