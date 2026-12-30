"""Independent check of the published tables using per-repeat correct counts."""
from pathlib import Path
import csv, gzip
import numpy as np

root = Path(__file__).resolve().parent


def read(name):
    path = root / name
    if path.exists():
        handle = path.open()
    else:
        handle = gzip.open(str(path)+'.gz','rt')
    with handle:
        return list(csv.DictReader(handle))


def key(row):
    return tuple(row[k] for k in ('dataset','model','phase','long_n'))


tab = {key(r): r for r in read('summary.csv')}
sp = {(*key(r),r['species']):r for r in read('species.csv')}
assert len(tab)==264 and len(sp)==4620
for ds,n in [('Iris',3),('Flavia',32)]:
    rows = read(ds.lower()+'_counts.csv')
    cols = list(rows[0])[8:]
    assert len(cols)==n and len(rows)==17600
    obs = {(r['model'],int(r['seed']),int(r['rep']),r['long_n']):
           [int(r[c]) for c in list(r)[5:]] for r in rows}
    assert len(obs)==len(rows)
    for model in ['LDA','5NN']:
        for phase,seeds in [('A',[20261229]),('B',[20261230]),('pooled',[20261229,20261230])]:
            def counts(p):
                return np.array([obs[model,s,i,p] for s in seeds for i in range(200)])
            ref = counts('random')
            for p in ['random','spread']+list(map(str,range(20))):
                x = counts(p)
                assert (x[:,1]==ref[:,1]).all()
                assert (x[:,0]==x[:,3:].sum(1)).all()
                assert (x>=0).all() and (x[:,3:]<=10).all() and (x[:,2]<=x[:,1]).all()
                assert (x[:,0]-x[:,2]>=0).all() and (x[:,0]-x[:,2]<=10*n-x[:,1]).all()
                a,b,c = x[:,:3].sum(0)
                delta = (x[:,0]-ref[:,0])*10/n
                recall = x[:,3:].sum(0)*10/len(x)
                shift = (x[:,3:]-ref[:,3:]).sum(0)*10/len(x)
                expected = [recall.mean(),shift.mean(),*np.percentile(delta,[5,95]),
                            100*c/b,100*(a-c)/(10*n*len(x)-b),min(shift),
                            *[sum(shift<=-t) for t in (5,10,15)],
                            int(sum(x[:,0]-ref[:,0])*10 >= -n*len(x) and min(shift)>-10)]
                ident = ds,model,phase,p
                actual = list(map(float,list(tab[ident].values())[4:]))
                np.testing.assert_allclose(actual,expected,atol=0.0000006,rtol=0)
                for k,s in enumerate(cols):
                    r = sp[(*ident,s)]
                    assert abs(float(r['recall'])-recall[k])<1e-6
                    assert abs(float(r['delta_pp'])-shift[k])<1e-6

for phase in ['A','B','pooled']:
    for limit in (5,10,15):
        ok = [k for k in range(20) if all(
            float(r['delta_pp']) >= -1 and float(r['worst_pp']) > -limit
            for (d,m,h,p),r in tab.items() if h==phase and p==str(k))]
        print(phase,limit,ok)
print('Verified 35,200 fits, 264 summary rows and 4,620 species rows.')
