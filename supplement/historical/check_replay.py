"""Independent verification against the blood source, with exact-decimal P ordering.
Usage: python check_replay.py INPUT.gz SUPPLEMENT_DIR
"""
import csv, gzip, hashlib, itertools, json, sys
from decimal import Decimal
from pathlib import Path
from collections import Counter
from math import isfinite
src, out=map(Path,sys.argv[1:3])
def read(name):
    with (out/name).open(encoding='utf-8-sig') as f: return list(csv.DictReader(f,delimiter='\t'))
rows={r['gene']:r for r in read('nonpanel_genes.tsv') if r['ranking']=='P'}
tested=set()
seenwhilezero=0
minp=None
counter=Counter()
examples=[]
for gid,group in itertools.groupby((r.split(b'\t') for r in itertools.islice(gzip.open(src,'rb'),1,None)),lambda r:r[7].decode()):
    if gid not in rows: continue
    r=rows[gid]; candidates={}
    for line in group:
        if line[2]!=line[9] or not (line[1].startswith(b'rs') and line[1][2:].isdigit()): continue
        p=Decimal(line[0].decode())
        if not (p<Decimal('5e-8') and p>=0 and int(line[3])>0 and isfinite(float(line[6]))): continue
        x=line[1].decode(); z=abs(float(line[6]))
        if p==0:counter['reported_zero']+=1
        if p>0 and float(p)==0:counter['positive_rounded_to_zero']+=1
        if minp is None or p<minp:minp=p
        if x not in candidates or (p,-z)<candidates[x][:2]: candidates[x]=(p,-z,int(line[3]))
    assert len(candidates)==int(r['candidates'])
    points=[candidates[k][2] for k in sorted(candidates,key=lambda k:(candidates[k][0],k))]
    pos=[]
    for x in points:
        if not pos or x<pos[-1]-1000000 or x>pos[-1]+1000000:pos.append(x)
    pos.sort()
    assert len(pos)==int(r['last_k'])
    smallest=min((b-a for a,b in zip(pos,pos[1:])),default=None)
    assert smallest==(int(r['last_min_gap']) if r['last_min_gap'] else None)
    if smallest is not None and smallest<=1000000:
        counter['verified_failing_genes']+=1
        if len(examples)<3:
            a,b=r['closest_last_a'],r['closest_last_b']
            assert abs(candidates[a][2]-candidates[b][2])==smallest
            examples.append(dict(gene=gid,symbol=r['symbol'],rsid1=a,bp1=candidates[a][2],rsid2=b,bp2=candidates[b][2],gap=smallest))
    tested.add(gid)
assert tested==set(rows)
report=dict(exact_decimal_gene_counts_and_min_distance_match=len(tested),smallest_reported_P=str(minp),counts=dict(counter),example_pairs=examples,primary_source_sha256=hashlib.file_digest(src.open('rb'),'sha256').hexdigest())
(out/'independent_check.json').write_text(json.dumps(report,indent=2))
print(report)

