"""Outcome-blind replay of two strictly-greater-than distance rules, eQTLGen.
Python >=3.11. Run: python replay.py INPUT.gz OUTPUT_DIR LOCKED_PLAN.md
"""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
import platform
from collections import Counter
from pathlib import Path
from datetime import datetime, timezone

D = 1_000_000
PANEL = set("DRD1 DRD2 DRD3 DRD5 HTR1A HTR2A HTR2B HTR2C HTR7 ACHE BCHE MAOA NFKB1 CASP1 ALOX15 HIF1A CYP2D6 PTGS2 OPRM1 ESR1".split())

def sha(path):
    with path.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()

def run_rules(ranked):
    previous, history = [], []
    for rec in ranked:
        pos = rec[1]
        if not previous or abs(pos - previous[-1][1]) > D:
            previous.append(rec)
        if all(abs(pos - other[1]) > D for other in history):
            history.append(rec)
    # Independent reconstruction by masking unprocessed neighborhoods around successive leads.
    remaining = list(ranked)
    masked = []
    while remaining:
        lead = remaining[0]
        masked.append(lead)
        remaining = [r for r in remaining[1:] if r[1] < lead[1]-D or r[1] > lead[1]+D]
    assert history == masked
    return previous, history

def diagnostics(kept):
    points = sorted(kept, key=lambda x:(x[1],x[0]))
    if len(points) < 2:
        return 0, None, '', ''
    left = 0
    violations = 0
    for i, rec in enumerate(points):
        while rec[1] - points[left][1] > D:
            left += 1
        violations += i-left
    closest = min(zip(points, points[1:]), key=lambda pair:pair[1][1]-pair[0][1])
    gap = closest[1][1]-closest[0][1]
    assert (gap <= D) == (violations > 0)
    return violations, gap, closest[0][0], closest[1][0]

def write_tsv(path, rows):
    with path.open('w', newline='', encoding='utf-8-sig') as fh:
        w=csv.DictWriter(fh,list(rows[0]),delimiter='\t')
        w.writeheader()
        w.writerows(rows)

def scan(source):
    counts=Counter()
    seen=set()
    outputs=[]
    with gzip.open(source, 'rb') as fh:
        head=next(fh).decode().split()
        assert head[:11] == 'Pvalue SNP SNPChr SNPPos AssessedAllele OtherAllele Zscore Gene GeneSymbol GeneChr GenePos'.split()
        for gene, group in itertools.groupby((line.rstrip().split(b'\t') for line in fh),key=lambda r:r[7]):
            if gene in seen: raise ValueError("Source genes are not contiguous")
            seen.add(gene)
            variants={}
            identities=set()
            for row in group:
                counts['source_rows']+=1
                symbol=row[8].decode()
                identities.add((symbol,row[9],row[10]))
                if symbol in PANEL or row[2]!=row[9] or row[2] not in AUTOSOMES: continue
                p=float(row[0])
                if not 0<=p<5e-8: continue
                snp=row[1].decode()
                pos=int(row[3]); z=abs(float(row[6]))
                if not snp.startswith('rs') or not snp[2:].isdigit() or pos<=0 or not math.isfinite(z):
                    counts['invalid_passing_rows']+=1
                    continue
                rec=(snp,pos,p,z)
                if snp in variants:
                    counts['duplicate_passing_rows']+=1
                    assert variants[snp][1]==pos
                    if (p,-z)>=(variants[snp][2],-variants[snp][3]): continue
                variants[snp]=rec
            if not variants: continue
            assert len(identities)==1
            symbol,chrom,gpos=next(iter(identities))
            positions=[r[1] for r in variants.values()]
            span=max(positions)-min(positions)
            common=dict(gene=gene.decode(),symbol=symbol,chr=int(chrom),gene_bp=int(gpos),candidates=len(variants),span_bp=span,opportunity=int(span>D),in_mhc=int(chrom==b'6' and 25_000_000<=int(gpos)<=34_000_000))
            for ranking in ['P','absZ']:
                order=sorted(variants.values(), key=(lambda r:(r[2],r[0])) if ranking=='P' else (lambda r:(-r[3],r[0])))
                old,new=run_rules(order)
                bad,gap,a,b=diagnostics(old)
                newbad,newgap,_,_=diagnostics(new)
                assert not newbad
                if bad: assert span>D
                outputs.append(dict(**common,ranking=ranking,last_k=len(old),all_k=len(new),last_bad_pairs=bad,all_bad_pairs=newbad,last_min_gap=gap,all_min_gap=newgap,closest_last_a=a,closest_last_b=b))
    counts['source_gene_ids']=len(seen)
    return outputs,counts

AUTOSOMES={str(x).encode() for x in range(1,23)}
def summary(rows, rank, subset):
    r=[g for g in rows if g['ranking']==rank and (subset!='outside_MHC' or not g['in_mhc'])]
    bad=[g for g in r if g['last_bad_pairs']]
    opp=[g for g in r if g['opportunity']]
    return dict(ranking=rank,subset=subset,eligible=len(r),span_gt_1Mb=len(opp),last_failed=len(bad),all_failed=sum(g['all_bad_pairs']>0 for g in r),chromosomes=len({g['chr'] for g in bad}),bad_pairs_gene_summed=sum(g['last_bad_pairs'] for g in bad))

def main():
    ap=argparse.ArgumentParser()
    for k in ['source','output','lock']: ap.add_argument(k,type=Path)
    a=ap.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    started=datetime.now(timezone.utc).isoformat()
    lock_sha=sha(a.lock)
    rows, counts=scan(a.source)
    write_tsv(a.output/'nonpanel_genes.tsv',rows)
    summaries=[summary(rows,rank,sub) for rank in ['P','absZ'] for sub in ['all','outside_MHC']]
    write_tsv(a.output/'summary.tsv',summaries)
    chrs=[]
    for c in range(1,23):
        chrs.append(dict(chromosome=c,**summary([g for g in rows if g['chr']==c],'P','all')))
    write_tsv(a.output/'chromosomes.tsv',chrs)
    assert sum(x['last_failed'] for x in chrs)==summaries[0]['last_failed']
    positive={r:{g['gene'] for g in rows if g['ranking']==r and g['last_bad_pairs']} for r in ['P','absZ']}
    info=dict(start_utc=started,end_utc=datetime.now(timezone.utc).isoformat(),python=platform.python_version(),source=str(a.source),source_bytes=a.source.stat().st_size,source_sha256=sha(a.source),plan_sha256=lock_sha,script_sha256=sha(Path(__file__)),counts=dict(counts),positive_in_both=len(positive['P']&positive['absZ']),positive_P_only=len(positive['P']-positive['absZ']),positive_Z_only=len(positive['absZ']-positive['P']))
    assert sha(a.lock)==lock_sha
    (a.output/'run.json').write_text(json.dumps(info,indent=2),encoding='utf8')
    print(summaries, info)
if __name__=='__main__':
    main()

