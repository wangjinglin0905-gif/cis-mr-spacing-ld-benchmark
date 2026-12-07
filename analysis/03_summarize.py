from collections import defaultdict,Counter
from statistics import median
import numpy as np
from common import *

def main():
    est=read_tsv(RESULT/"estimates.tsv")
    attr=read_tsv(RESULT/"attrition.tsv")
    sets=defaultdict(set)
    for r in read_tsv(RESULT/"instruments.tsv"):
        sets[r["probe"],r["strategy"]].add(r["rsid"])
    report={}
    comparisons=[]
    lookup={(r["probe"],r["strategy"],r["outcome"]):r for r in est}
    for cohort in ("new","case"):
        a=[r for r in attr if r["cohort"]==cohort]
        e=[r for r in est if r["cohort"]==cohort]
        d=report[cohort]={}
        d["n_sample"]=len(a)
        stages=("strong_records","unique_nonpal_snp","ref_eligible","four_outcomes")
        d["probes_by_stage"]={k:sum(int(r[k])>0 for r in a) for k in stages}
        d["records_by_stage"]={k:sum(int(r[k]) for r in a) for k in stages}
        probes=sorted({r["probe"] for r in e})
        d["chromosomes"]=len({r["chr"] for r in e})
        for mode in ("last","all","lead","ld"):
            subset=[r for r in e if r["strategy"]==mode]
            per_gene=[r for r in subset if r["outcome"]=="migraine"]
            ratios=[float(r["se_ratio"]) for r in subset]
            conditional=[float(r["gaussian_coverage"]) for r in subset]
            d[mode]=dict(k_hist=dict(Counter(int(r["k"]) for r in per_gene)),n=len(ratios),
                over10=sum(x>=1.1 for x in ratios),below90=sum(x<=0.90 for x in ratios),
                se_ratio=list(np.quantile(ratios,[0,.25,.5,.75,1])),
                coverage_range=[min(conditional),max(conditional)],
                close_pairs_genes=sum(int(r["pairs_le_1mb"])>0 for r in per_gene),
                max_dosage_r2=max((float(r["max_dosage_r2"]) for r in per_gene if r["max_dosage_r2"]),default=None))
        for p in probes:
            for ep in ENDPOINTS:
                get=lambda m:lookup[p,m,ep]
                lead_se=float(get("lead")["se_ind"])
                comparisons.append(dict(cohort=cohort,probe=p,gene=get("ld")["gene"],outcome=ep,
                  ld_all_same=int(sets[p,"ld"]==sets[p,"all"]),last_all_same=int(sets[p,"last"]==sets[p,"all"]),
                  abs_delta_lead_se=abs(float(get("ld")["theta"])-float(get("all")["theta"]))/lead_se,
                  ld_all_flip=int(float(get("ld")["theta"])*float(get("all")["theta"])<0),
                  ref_se_ld_over_all=float(get("ld")["se_ref"])/float(get("all")["se_ref"])))
        comp=[r for r in comparisons if r["cohort"]==cohort]
        pre=[r for r in comp if r["outcome"]=="migraine"]
        d["ld_all_different_genes"]=sum(1-r["ld_all_same"] for r in pre)
        d["last_all_different_genes"]=sum(1-r["last_all_same"] for r in pre)
        for same,group in (("all",comp),("different", [r for r in comp if not r["ld_all_same"]])):
            d["ld_vs_all_"+same]=dict(n=len(group),flips=sum(r["ld_all_flip"] for r in group),
                delta=list(np.quantile([r["abs_delta_lead_se"] for r in group],[0,.25,.5,.75,1])) if group else [],
                se=list(np.quantile([r["ref_se_ld_over_all"] for r in group],[0,.25,.5,.75,1])) if group else [])
    write_tsv(RESULT/"contrasts.tsv",comparisons)
    dump(RESULT/"summary.json",report)

if __name__=="__main__":
    main()
