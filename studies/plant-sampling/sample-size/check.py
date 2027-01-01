"""Reconstruct all reported metrics directly from integer counts, using the standard library."""
import csv
import gzip
import math
from pathlib import Path
from statistics import mean

root=Path(__file__).resolve().parent
counts={}
for name in ['Flavia','Iris','Shape']:
    with gzip.open(root/(name.lower()+'.csv.gz'),'rt') as f:
        reader=csv.reader(f)
        names=next(reader)[6:]
        for ds,seed,rep,model,size,rule,*values in reader:
            assert name==ds and len(values)==len(names)
            key=(ds,model,size,rule)
            counts.setdefault(key,{})[int(seed),int(rep)]=dict(zip(names,map(int,values)))
assert len(counts)==120 and all(len(v)==400 for v in counts.values())

def read(name):
    with open(root/(name+'.csv')) as f:
        return list(csv.DictReader(f))

def get(r,m,rule):
    return counts[r['dataset'],r['model'],m,rule]

def same(r,k,x):
    assert abs(float(r[k])-x)<0.0000006, (r,k,x)

def percentile(x,p):
    t=(len(x)-1)*p
    i=math.floor(t)
    return x[i]+(t-i)*(x[math.ceil(t)]-x[i])

for kind in ['summary','contrasts']:
    rows=read(kind)
    assert len(rows)==(360 if kind=='summary' else 126)
    for r in rows:
        m=r['size']
        a=get(r,m,r.get('rule','spread'))
        b=get(r,r.get('reference_size',m),r.get('reference','random'))
        pairs=[k for k in a if r['batch'] in ('both','A' if k[0]==1701 else 'B')]
        names=a[pairs[0]].keys()
        den=len(names)
        diff=sorted((sum(a[k].values())-sum(b[k].values()))*10/den for k in pairs)
        same(r,'delta_pp',mean(diff))
        same(r,'p05',percentile(diff,.05))
        same(r,'p95',percentile(diff,.95))
        for label,fn in [('wins',lambda d:d>0),('ties',lambda d:d==0),('losses',lambda d:d<0)]:
            same(r,label,sum(map(fn,diff)))
        if kind=='summary':
            same(r,'accuracy_pct',10*mean(sum(a[k].values()) for k in pairs)/den)
            change=[mean(a[k][s]-b[k][s] for k in pairs)*10 for s in names]
            same(r,'worst_delta_pp',min(change))
            same(r,'species_below_random',sum(v<0 for v in change))
detail=read('species')
assert len(detail)==2680
for r in detail:
    s=r['species']
    def avg(rule):
        return mean(row[s] for row in get(r,r['size'],rule).values())*10
    same(r,'recall_pct',avg(r['rule']))
    same(r,'delta_pp',avg(r['rule'])-avg('random'))
print('All 48,000 fits accounted for. Checked 360 summaries, 126 contrasts and 2,680 species rows.')
