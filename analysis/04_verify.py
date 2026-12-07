"""Verify every estimate using individual genotype projections and independent BED decoding.

Post hoc population check: keep the primary sets fixed and evaluate covariance in FIN.
No individual-level genotypes, reference IDs or GWAS input files are redistributed.
"""
import gzip
import math
from collections import defaultdict,Counter
from statistics import NormalDist
import numpy as np
from common import *

def must_match(actual, target):
    if not math.isclose(actual,float(target),rel_tol=1e-9,abs_tol=1e-11):
        raise ValueError((actual,target))

def main():
    panel=Path(os.getenv("MRM_SAMPLE_MAP","data/integrated_call_samples_v3.20130502.ALL.panel"))
    with panel.open() as f:
        next(f)
        metadata={s[0]:s[1:3] for line in f if (s:=line.split())}
    fam=[s.split()[1] for s in REF.with_suffix(".fam").read_text().splitlines()]
    assert set(fam)=={s for s,(_,superpop) in metadata.items() if superpop=="EUR"}
    fin=np.array([metadata[s][0]=="FIN" for s in fam])
    subset=WORK/"reference_subset"
    assert fam==[s.split()[1] for s in subset.with_suffix(".fam").read_text().splitlines()]
    variants={}
    for i,line in enumerate(subset.with_suffix(".bim").read_text().splitlines()):
        chr_,rs,_,bp,a1,a2=line.split()
        variants[rs]=(i,a1,a2)
    sets=defaultdict(list)
    for r in read_tsv(RESULT/"instruments.tsv"):
        sets[r["probe"],r["strategy"]].append(r["rsid"])
    with gzip.open(RESULT/"aligned_candidates.tsv.gz","rt",encoding="utf-8") as f:
        cand=defaultdict(dict)
        for r in csv.DictReader(f,delimiter="\t"):
            cand[r["probe"]][r["rsid"]]=r
    raw={}
    bytewidth=(len(fam)+3)//4
    with subset.with_suffix(".bed").open("rb") as f:
        assert f.read(3)==bytes([108,27,1])
        for rs in set().union(*[set(v) for v in sets.values()]):
            i,_,_=variants[rs]
            f.seek(3+i*bytewidth)
            chunk=f.read(bytewidth)
            raw[rs]=np.array([(2.,np.nan,1.,0.)[(chunk[j//4]//4**(j%4))%4] for j in range(len(fam))])
    per_strategy=[]
    for (probe,method),ids in sets.items():
        rows=cand[probe]
        ranked=sorted(rows,key=lambda rs:(float(rows[rs]["p"]),rs))
        if method=="all":
            masked=set()
            selected=[]
            for rs in ranked:
                if rs not in masked:
                    selected.append(rs)
                    masked.update(s for s in ranked if abs(int(rows[s]["bp"])-int(rows[rs]["bp"]))<=1_000_000)
            assert ids==selected
        if method=="lead":
            assert ids==ranked[:1]
        if method=="last":
            retained=[]
            for rs in ranked:
                if not retained or abs(int(rows[rs]["bp"])-int(rows[retained[-1]]["bp"]))>1_000_000:
                    retained.append(rs)
            assert ids==retained
        if method=="ld":
            lines=Path(str(WORK/"clumps"/probe)+".clumped").read_text().splitlines()
            assert set(ids)=={s.split()[2] for s in lines[1:] if s.strip()}
    lookup={(r["probe"],r["strategy"],r["outcome"]):r for r in read_tsv(RESULT/"estimates.tsv")}
    fin_unavailable=0
    for (probe,method),ids in sets.items():
        rows=[cand[probe][rs] for rs in ids]
        dosage=np.stack([raw[rs] if variants[rs][1]==r["ea"] else 2-raw[rs] for rs,r in zip(ids,rows)],axis=1)
        def standardized(x):
            centered=x-np.nanmean(x,axis=0)
            centered=np.nan_to_num(centered)
            norms=np.linalg.norm(centered,axis=0)
            if min(norms)<=0:
                return None
            return centered/norms
        eur=standardized(dosage)
        fgeno=standardized(dosage[fin,:])
        for ep in ENDPOINTS:
            r=lookup[probe,method,ep]
            w=np.array([(float(x["bx"])/float(x[ep+"_s"]))**2 for x in rows])
            ratio=np.array([float(x[ep+"_b"])/float(x["bx"]) for x in rows])
            slope=float(np.average(ratio,weights=w))
            projection=np.array([float(x["bx"])/float(x[ep+"_s"]) for x in rows])/sum(w)
            se=float(np.linalg.norm(eur@projection))
            must_match(slope,r["theta"])
            must_match(se,r["se_ref"])
            must_match(1/math.sqrt(sum(w)),r["se_ind"])
            if fgeno is None:
                fin_unavailable+=1
                finse=""
            else:
                finse=float(np.linalg.norm(fgeno@projection))
            per_strategy.append(dict(cohort=r["cohort"],probe=probe,gene=r["gene"],strategy=method,
                outcome=ep,k=r["k"],eur_se=se,fin_se=finse,
                fin_to_ind=(finse/float(r["se_ind"]) if finse!="" else "")))
    attr=read_tsv(RESULT/"attrition.tsv")
    assert len(lookup)==len(sets)*4 and len(sets)==len(cand)*4
    assert sum(int(r["four_outcomes"])>0 for r in attr)==len(cand)
    assert len({x for v in cand.values() for x in v})==len(variants)
    for r in attr:
        assert int(r["strong_records"])>=int(r["unique_nonpal_snp"])>=int(r["ref_eligible"])>=int(r["four_outcomes"])
    write_tsv(RESULT/"population_check.tsv",per_strategy)
    diagnostics=[]
    for (probe,mode),ids in sets.items():
        if mode!="ld" or len(ids)==1: continue
        for j,a in enumerate(ids):
            for b in ids[:j]:
                x,y=raw[a],raw[b]
                imputed=lambda v:np.where(np.isfinite(v),v,np.nanmean(v))
                r2=float(np.corrcoef(imputed(x),imputed(y))[0,1]**2)
                diagnostics.append(dict(probe=probe,gene=cand[probe][a]["gene"],rsid1=a,rsid2=b,
                    distance_bp=abs(int(cand[probe][a]["bp"])-int(cand[probe][b]["bp"])),dosage_r2=r2))
    write_tsv(RESULT/"clump_pair_diagnostic.tsv",diagnostics)
    dump(RESULT/"independent_checks.json",dict(
        n_estimates=len(lookup),n_sets=len(sets),n_common_variants=len(variants),
        reference_membership=dict(Counter(metadata[s][0] for s in fam)),sample_map_sha256=sha(panel),
        checked="All slopes, independence SEs and EUR covariance SEs agree via a separate BED decode and genotype projections; distance and lead lists reconstructed; clump IDs match native output.",
        fin_unavailable_estimations=fin_unavailable))

if __name__=="__main__":
    main()
