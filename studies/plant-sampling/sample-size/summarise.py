"""Compute paired comparisons from held-out counts. No trained models required."""
from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parent
SIZES = [5,10,15,19]
RULES = ['random','short','long','halves','spread']
rows, detail, contrasts = [], [], []


def metrics(diff, n):
    pp = diff * (10/n)
    return [pp.mean(), *np.quantile(pp,[.05,.95]), (diff>0).sum(), (diff==0).sum(), (diff<0).sum()]


for dataset in ['Flavia','Iris','Shape']:
    d = pd.read_csv(ROOT/(dataset.lower()+'.csv.gz'))
    species = d.columns[6:]
    n = len(species)
    assert n == (3 if dataset=='Iris' else 32)
    assert len(d)==16000 and (d.dataset==dataset).all()
    assert d[species].min().min()>=0 and d[species].max().max()<=10
    for model in ['LDA','5NN']:
        for batch,seeds in [('A',[1701]),('B',[1702]),('both',[1701,1702])]:
            g = d[(d.model==model)&d.seed.isin(seeds)]
            def read(m, rule):
                a = g[(g['size']==m)&(g.rule==rule)].set_index(['seed','repeat']).sort_index()
                assert a.index.equals(pd.MultiIndex.from_product([seeds,range(200)]))
                return a[species].to_numpy()
            for i,m in enumerate(SIZES):
                k = [dataset,model,batch,m]
                ref = read(m,'random')
                for rule in RULES:
                    hits = read(m,rule)
                    diff = (hits-ref).sum(axis=1)
                    change = (hits-ref).mean(axis=0)*10
                    rows.append([*k,rule,hits.mean()*10,*metrics(diff,n),min(change),sum(change<0)])
                    if batch=='both':
                        for s,r,delta in zip(species,hits.mean(axis=0)*10,change):
                            detail.append([dataset,model,m,rule,s,r,delta])
                for base,mb in [('halves',m)]+([('random',SIZES[i+1])] if i<3 else []):
                    diff = (read(m,'spread')-read(mb,base)).sum(axis=1)
                    contrasts.append([*k,base,mb,*metrics(diff,n)])

fields = 'dataset model batch size '.split()
scores = 'delta_pp p05 p95 wins ties losses'.split()
for file,records,cols in [
    ('summary',rows,fields+['rule','accuracy_pct']+scores+['worst_delta_pp','species_below_random']),
    ('contrasts',contrasts,fields+['reference','reference_size']+scores),
    ('species',detail,'dataset model size rule species recall_pct delta_pp'.split())]:
    pd.DataFrame(records, columns=cols).to_csv(ROOT/(file+'.csv'),index=False,float_format='%.6f')
