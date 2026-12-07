"""Harmonize once, then evaluate all four specified selection strategies."""
import gzip
import math
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from common import *

def exposures():
    by_probe = defaultdict(list)
    for c in range(1,23):
        for r in read_tsv(WORK/f"chr{c}.txt"):
            rs, ea, oa = r["SNP"], r["A1"], r["A2"]
            p,b,s = (float(r[k]) for k in ("p","b","SE"))
            if (r["Chr"] == r["Probe_Chr"] and abs(int(r["BP"])-int(r["Probe_bp"]))<=2_000_000
                    and rs.startswith("rs") and rs[2:].isdigit() and 0<=p<5e-8
                    and math.isfinite(b) and b!=0 and math.isfinite(s) and s>0):
                by_probe[r["Probe"]].append(dict(rsid=rs,chr=r["Chr"],bp=int(r["BP"]),ea=ea,oa=oa,
                    bx=b,sx=s,p=p))
    return by_probe

def load_reference(wanted):
    match, duplicates = {},set()
    with REF.with_suffix(".bim").open() as f:
        for index,line in enumerate(f):
            c,rs,_,bp,a1,a2 = line.split()
            if rs in wanted:
                if rs in match:
                    duplicates.add(rs)
                match[rs]=(index,c,int(bp),a1,a2)
    fam = REF.with_suffix(".fam").read_text().splitlines()
    assert len(fam)==503 and len({r.split()[1] for r in fam})==503
    width=(len(fam)+3)//4
    assert REF.with_suffix(".bed").stat().st_size==3+(index+1)*width
    lookup=np.array([2.0,np.nan,1.0,0.0])
    ref={}
    with REF.with_suffix(".bed").open("rb") as bed:
        assert bed.read(3)==b"\x6c\x1b\x01"
        for rs,(idx,c,bp,a1,a2) in match.items():
            if rs in duplicates:
                continue
            bed.seek(3+idx*width)
            raw=np.frombuffer(bed.read(width),dtype=np.uint8)
            codes=((raw[:,None] >> np.array([0,2,4,6],dtype=np.uint8))&3).ravel()[:len(fam)]
            dose=lookup[codes]
            average=float(np.nanmean(dose))
            if not 0.01<=average/2<=0.99:
                continue
            centered=np.nan_to_num(dose-average)
            norm=np.linalg.norm(centered)
            if norm>0:
                ref[rs]=(c,bp,a1,a2,centered/norm,average/2)
    return ref

def choose(rows, all_previous):
    kept=[]
    for r in rows:
        previous=kept if all_previous else kept[-1:]
        if all(abs(r["bp"]-s["bp"])>1_000_000 for s in previous):
            kept.append(r)
    return kept

def plink_selection(job):
    probe,rows=job
    path=WORK/"clumps"/probe
    path.parent.mkdir(exist_ok=True)
    with path.with_suffix(".assoc.tmp").open("w") as f:
        f.write("SNP P\n")
        for i,r in enumerate(rows,1):
            f.write(f"{r['rsid']} {i/(len(rows)+1):.16g}\n")
    # Versioned ENSG IDs contain a dot. Append suffixes to retain the full ID.
    run([PLINK,"--bfile",WORK/"reference_subset","--clump",path.with_suffix(".assoc.tmp"),
        "--clump-kb",1000,"--clump-r2",0.001,"--clump-p1",1,"--clump-p2",1,
        "--memory",256,"--threads",1,"--out",path], Path(str(path)+".stdout"))
    lines=Path(str(path)+".clumped").read_text().splitlines()
    col=lines[0].split().index("SNP")
    kept={line.split()[col] for line in lines[1:] if line.strip()}
    selected=[r for r in rows if r["rsid"] in kept]
    assert len(kept)==len(selected)>0 and selected[0]==rows[0]
    return probe,selected

def write_gz(path, rows):
    with gzip.open(path,"wt",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def main():
    probes=read_tsv(RESULT/"probes.tsv")
    meta={r["probe"]:r for r in probes}
    source=exposures()
    wanted={r["rsid"] for rows in source.values() for r in rows}
    ref=load_reference(wanted)
    outcomes={}
    for ep in ENDPOINTS:
        gw=defaultdict(list)
        for r in read_tsv(WORK/f"{ep}.tsv"):
            gw[r["rsid"]].append(r)
        outcomes[ep]=gw
    eligible, flow, candidates = {},[],[]
    for p in probes:
        probe=p["probe"]
        raw=source[probe]
        counts=Counter(r["rsid"] for r in raw)
        stages=Counter()
        kept=[]
        for r in raw:
            rs,ea,oa=r["rsid"],r["ea"],r["oa"]
            if counts[rs]!=1 or sorted([ea,oa]) not in (["A","C"],["A","G"],["C","T"],["G","T"]):
                continue
            stages["unique_snp"]+=1
            if rs not in ref:
                continue
            c,bp,a1,a2,vector,af=ref[rs]
            if c!=r["chr"] or bp!=r["bp"] or {ea,oa}!={a1,a2}:
                continue
            stages["reference"]+=1
            row=dict(r)
            row["eur_eaf"]=af if ea==a1 else 1-af
            for ep,gw in outcomes.items():
                matched=[v for v in gw.get(rs,[]) if v["chr"]==c and {v["ref"],v["alt"]}=={ea,oa}]
                if len(matched)!=1:
                    break
                v=matched[0]
                by=float(v["beta"])*(1 if v["alt"]==ea else -1)
                sy=float(v["se"])
                if not math.isfinite(by) or not math.isfinite(sy) or sy<=0:
                    break
                row[ep+"_b"],row[ep+"_s"]=by,sy
            else:
                kept.append(row)
        ordered=sorted(kept,key=lambda r:(r["p"],r["rsid"]))
        flow.append(dict(**p,strong_records=len(raw),unique_nonpal_snp=stages["unique_snp"],
                         ref_eligible=stages["reference"],four_outcomes=len(ordered)))
        if ordered:
            eligible[probe]=ordered
            candidates.extend(dict(probe=probe,gene=p["gene"],**r) for r in ordered)
    write_tsv(RESULT/"attrition.tsv",flow)
    write_gz(RESULT/"aligned_candidates.tsv.gz",candidates)
    subset_ids=sorted({r["rsid"] for r in candidates})
    extract=WORK/"included_rsid.txt"
    extract.write_text("\n".join(subset_ids)+"\n")
    run([PLINK,"--bfile",REF,"--extract",extract,"--make-bed","--keep-allele-order",
         "--memory",512,"--threads",1,"--out",WORK/"reference_subset"], WORK/"subset.stdout")
    with ThreadPoolExecutor(max_workers=4) as pool:
        ld=dict(pool.map(plink_selection,eligible.items()))
    results, retained, pair_data=[],[],[]
    for probe,rows in eligible.items():
        p=meta[probe]
        sets={"last":choose(rows,False),"all":choose(rows,True),"lead":rows[:1],"ld":ld[probe]}
        union={r["rsid"]:r for rr in sets.values() for r in rr}
        geno={rs:ref[rs][4]*(1 if r["ea"]==ref[rs][2] else -1) for rs,r in union.items()}
        names=sorted(union)
        for j,a in enumerate(names):
            for b in names[:j]:
                pair_data.append(dict(probe=probe,rsid1=a,rsid2=b,signed_r=float(geno[a]@geno[b])))
        for mode,rr in sets.items():
            k=len(rr)
            ids=[r["rsid"] for r in rr]
            matrix=np.stack([geno[rs] for rs in ids])
            corr=matrix@matrix.T
            i,j=np.triu_indices(k,1)
            pos=np.array([r["bp"] for r in rr])
            gaps=np.abs(pos[i]-pos[j])
            summary=dict(cohort=p["cohort"],gene=p["gene"],probe=probe,chr=p["chr"],strategy=mode,k=k,
                pairs_le_1mb=int(sum(gaps<=1_000_000)),max_dosage_r2=float(max(corr[i,j]**2)) if k>1 else "")
            retained.extend(dict(probe=probe,strategy=mode,rank=n,rsid=r["rsid"],ea=r["ea"],oa=r["oa"],
                                 bp37=r["bp"]) for n,r in enumerate(rr,1))
            for ep in ENDPOINTS:
                sx=np.array([r["bx"]/r[ep+"_s"] for r in rr])
                y=np.array([r[ep+"_b"]/r[ep+"_s"] for r in rr])
                den=float(sx@sx)
                theta=float(sx@y/den)
                se=1/math.sqrt(den)
                se_r=math.sqrt(max(0,float(sx@corr@sx)))/den
                ratio=se_r/se
                coverage=math.erf(1.959963984540054/(math.sqrt(2)*ratio)) if ratio>0 else 1.
                results.append(dict(**summary,outcome=ep,theta=theta,se_ind=se,se_ref=se_r,
                    se_ratio=ratio,gaussian_coverage=coverage))
    write_tsv(RESULT/"estimates.tsv",results)
    write_tsv(RESULT/"instruments.tsv",retained)
    write_gz(RESULT/"signed_ld.tsv.gz",pair_data)
    dump(RESULT/"run_identity.json",dict(lock=json.loads((WORK/"lock.json").read_text()),numpy=np.__version__,
          ref_files={ext:sha(REF.with_suffix(ext)) for ext in (".bed",".bim",".fam")},
          plink=sha(PLINK),smr=sha(SMR),extracted_unique_source_ids=len(wanted),
          ld_subset_variants=len(subset_ids),estimated_probes=len(eligible)))

if __name__=="__main__":
    main()
