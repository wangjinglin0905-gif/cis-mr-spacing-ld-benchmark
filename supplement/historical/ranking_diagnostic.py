"""Post hoc diagnostic among genes with discordant spacing-failure classifications.
Usage: python ranking_diagnostic.py INPUT.gz SUPPLEMENT_DIR
"""
from pathlib import Path
import csv, gzip, itertools, json, sys
from collections import defaultdict,Counter
from decimal import Decimal
from math import isfinite
src,out=map(Path,sys.argv[1:3])
catalog=defaultdict(dict)
with (out/'nonpanel_genes.tsv').open(encoding='utf-8-sig') as fh:
    for row in csv.DictReader(fh,delimiter='\t'):
        catalog[row['gene']][row['ranking']]=int(row['last_bad_pairs'])>0
target={g:v for g,v in catalog.items() if v['P']!=v['absZ']}
def fails(points):
    accepted=[]
    for x in points:
        if not accepted or abs(accepted[-1]-x)>1_000_000:accepted.append(x)
    s=sorted(accepted)
    return any(b-a<=1_000_000 for a,b in zip(s,s[1:]))
stats=Counter()
for gid,block in itertools.groupby(itertools.islice(gzip.open(src,'rb'),1,None),lambda line:line.split(b'\t',8)[7].decode()):
    if gid not in target:continue
    records={}
    for line in block:
        a=line.split(b'\t')
        if a[2]!=a[9] or not (a[1].startswith(b'rs') and a[1][2:].isdigit()):continue
        p=Decimal(a[0].decode())
        z=abs(float(a[6])); pos=int(a[3]); rid=a[1].decode()
        if p<0 or p>=Decimal('5e-8') or not isfinite(z) or pos<=0:continue
        if rid not in records or (p,-z)<records[rid][:2]:records[rid]=(p,-z,pos)
    primary=sorted(records,key=lambda r:(records[r][0],r))
    with_z_tiebreak=sorted(records,key=lambda r:(records[r][0],records[r][1],r))
    by_z=sorted(records,key=lambda r:(records[r][1],r))
    result=lambda order:fails([records[r][2] for r in order])
    assert target[gid]=={'P':result(primary),'absZ':result(by_z)}
    stats['genes_evaluated']+=1
    stats['P_then_absZ_matches_Z_classification']+=result(with_z_tiebreak)==result(by_z)
    stats['P_then_absZ_order_equals_Z_order']+=with_z_tiebreak==by_z
    stats['P_then_absZ_order_changes']+=primary!=with_z_tiebreak
    stats['genes_with_tied_reported_P']+=len({r[0] for r in records.values()})<len(records)
(out/'ranking_diagnostic.json').write_text(json.dumps(dict(scope='Post hoc; restricted to discordant genes',**stats),indent=2))
print(stats)

