"""Post hoc diagnostic for correlations outside PLINK's primary 1-Mb window.

Evaluates the same candidate sets and r² threshold for every estimable probe.
No outcome coefficient is used here. Compare native index SNPs and retained LD.
"""
from concurrent.futures import ThreadPoolExecutor
import gzip
import numpy as np
from collections import defaultdict
from common import *

def main():
    from importlib import import_module
    load_reference=import_module("02_benchmark").load_reference
    with gzip.open(RESULT/"aligned_candidates.tsv.gz","rt") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    by_probe=defaultdict(list)
    for r in rows:
        by_probe[r["probe"]].append(r)
    primary=defaultdict(set)
    for r in read_tsv(RESULT/"instruments.tsv"):
        if r["strategy"]=="ld":
            primary[r["probe"]].add(r["rsid"])
    meta={r["probe"]:r for r in read_tsv(RESULT/"attrition.tsv")}
    checks=WORK/"clumps10"
    checks.mkdir(exist_ok=True)
    def clump(p):
        assoc=(WORK/"clumps"/p).with_suffix(".assoc.tmp")
        prefix=checks/p
        run([PLINK,"--bfile",WORK/"reference_subset","--clump",assoc,"--clump-kb",10000,
             "--clump-r2",0.001,"--clump-p1",1,"--clump-p2",1,"--memory",256,"--threads",1,
             "--out",prefix],Path(str(prefix)+".stdout"))
        lines=Path(str(prefix)+".clumped").read_text().splitlines()[1:]
        return p,{l.split()[2] for l in lines if l.strip()}
    with ThreadPoolExecutor(max_workers=4) as pool:
        long=dict(pool.map(clump,by_probe))
    ref=load_reference({s for v in long.values() for s in v})
    out=[]
    for probe,indices in long.items():
        assert indices
        ids=sorted(indices)
        maximum=max(((ref[a][4]@ref[b][4])**2 for j,a in enumerate(ids) for b in ids[:j]),default="")
        out.append(dict(cohort=meta[probe]["cohort"],probe=probe,gene=meta[probe]["gene"],
            k_1mb=len(primary[probe]),k_10mb=len(indices),different=int(indices!=primary[probe]),
            max_dosage_r2_10mb=maximum,retained_10mb=",".join(ids)))
    write_tsv(RESULT/"window_check.tsv",out)

if __name__=="__main__":
    main()
