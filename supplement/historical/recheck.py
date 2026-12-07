"""Reproduce the saved implementation, inspect spacing and compute a lead-variant diagnostic.
Run with the directory of the original project and C:/mr_work as the two input arguments."""
import csv, gzip, sys, math, itertools, hashlib
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from statistics import NormalDist
SRC=Path(sys.argv[1])
DATA=Path(sys.argv[2])
OUT=Path("outputs/evidence")
OUT.mkdir(exist_ok=True,parents=True)
PANEL="DRD1 DRD2 DRD3 DRD5 HTR1A HTR2A HTR2B HTR2C HTR7 ACHE BCHE MAOA NFKB1 CASP1 ALOX15 HIF1A CYP2D6 PTGS2 OPRM1 ESR1".split()
def write(name,rows):
    if not rows:return
    with (OUT/name).open("w",encoding="utf-8-sig",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0],delimiter="\t");w.writeheader();w.writerows(rows)
def scan_gw(job):
    filename,ids=job
    rows=defaultdict(list)
    with gzip.open(DATA/filename,"rb") as f:
        next(f)
        for line in f:
            z=line.split(b"\t",5)
            if z[4] in ids:
                v=line.decode().rstrip().split("\t")
                rows[v[4]].append((v[2],v[3],float(v[8]),float(v[9]),v[0]))
    return filename,rows
def ratios(d):
    weights=[]; vals=[]
    for p,snp,pos,b,s,bg,sg,*_ in d:
        vals.append(bg/b);weights.append(1/(sg**2/b**2+bg**2*s**2/b**4))
    b=sum(w*v for w,v in zip(weights,vals))/sum(weights)
    q=sum(w*(v-b)**2 for w,v in zip(weights,vals))
    se=math.sqrt(max(1,q/max(1,len(d)-1))/sum(weights))
    return dict(OR=math.exp(b),lo=math.exp(b-1.96*se),hi=math.exp(b+1.96*se),P=math.erfc(abs(b/se)/math.sqrt(2)))
def select(rows,win,mode):
    kept=[]
    for r in rows:
        if mode=="lead" and kept:break
        prev=kept[-1:] if mode=="archived" else kept
        if not win or all(abs(r[2]-k[2])>win for k in prev):kept.append(r)
    return kept
def adjust(rows):
    order=sorted(rows,key=lambda r:r['P'])
    q=1
    for i in reversed(range(len(order))):
        q=min(q,order[i]['P']*len(order)/(i+1));order[i]['BH_within_outcome']=q
def main():
    brain=list(csv.DictReader((SRC/'mr/brain_eqtl_sig.tsv').open(),delimiter="\t"))
    probes={}; chroms={r["Chr"] for r in brain}; target_probes=defaultdict(list);pos={}
    for f in (DATA/'BrainMeta_cis_eqtl_summary').glob('*.epi'):
        for line in f.open():
            chrom,probe,_,bp,gene,_=line.split()
            probes[probe]=gene
            if gene in PANEL:target_probes[gene].append(probe)
    ids={r['SNP'].encode() for r in brain}
    jobs=[(k,ids) for k in ['g6_migraine.gz','f5_depressio.gz','koa.gz','ra.gz']]
    with ProcessPoolExecutor(4) as pool:
        outcomes=list(pool.map(scan_gw,jobs))
    for c in chroms:
        f=DATA/f'BrainMeta_cis_eqtl_summary/BrainMeta_cis_eQTL_chr{c}.esi'
        for line in f.open('rb'):
            z=line.split()
            if z[1] in ids:pos[(c,z[1].decode())]=int(z[3])
    blood=Counter();strict=Counter()
    with gzip.open(DATA/'eqtl_sig.gz','rb') as f:
        next(f)
        for line in f:
            z=line.split(b'\t');g=z[8].decode()
            if g in PANEL:
                blood[g]+=1
                if float(z[0])<5e-8:strict[g]+=1
    counts=Counter(probes[r["ProbeID"]] for r in brain if float(r['p'])<5e-8)
    write('target_coverage.tsv',[dict(gene=g,blood_release_rows=blood[g],blood_P_lt_5e8=strict[g],brain_probes=';'.join(target_probes[g]),brain_archived_P_lt_5e8=counts[g],brain_interpretation='present in extract' if counts[g] else ('indexed probe; verify complete extraction' if target_probes[g] else 'no indexed probe in distributed autosomes')) for g in PANEL])
    results=[];windows=[]; instruments=[]
    for label,gw in outcomes:
        groups=defaultdict(list)
        for r in brain:
            g=probes[r['ProbeID']]
            for ref,alt,bg,sg,chrom in gw.get(r['SNP'],[]):
                if chrom!=r['Chr']:continue
                a=(r['A1'],r['A2'])
                if a==(ref,alt):bg=-bg
                elif a!=(alt,ref):continue
                groups[g].append((float(r['p']),r['SNP'],pos[r['Chr'],r['SNP']],float(r['b']),float(r['SE']),bg,sg,''.join(sorted(a))))
        for g,rows in groups.items():
            rows.sort(key=lambda a:(a[0],a[1]))
            for mode in ['archived','all_retained','lead']:
                for win in ([0,50000,200000,500000,1000000,2000000,5000000,10000000] if g=='CYP2D6' and label=='g6_migraine.gz' and mode!='lead' else [1000000]):
                    sel=select(rows,win,mode)
                    dist=[abs(a[2]-b[2]) for a,b in itertools.combinations(sel,2)]
                    row=dict(outcome=label,gene=g,algorithm=mode,window_bp=win,aligned=len(rows),k=len(sel),pair_spacing_violations=sum(x<=win for x in dist),min_spacing_bp=min(dist,default=''),**ratios(sel))
                    if win==1000000:
                        results.append(row.copy())
                        for rr in sel:instruments.append(dict(outcome=label,gene=g,algorithm=mode,rsid=rr[1],hg19_bp=rr[2],exposure_p=rr[0],bx=rr[3],sx=rr[4],aligned_by=rr[5],sy=rr[6],allele_pair=rr[7]))
                    if g=='CYP2D6' and label=='g6_migraine.gz':windows.append(row)
        for mode in ['archived','all_retained','lead']:adjust([r for r in results if r['outcome']==label and r['algorithm']==mode])
    write('spacing_and_lead_56_tests.tsv',results);write('CYP2D6_window_diagnostic.tsv',windows);write('selected_variants.tsv',instruments)
    print([r for r in results if r['gene']=='CYP2D6' and r['algorithm']=='lead'])
if __name__=='__main__':main()
