"""Check the numeric tables independently of classification and fitting."""
from pathlib import Path
import numpy as np
import pandas as pd
root = Path(__file__).resolve().parent
folder = root / 'results'
df = pd.read_csv(folder/'runs.csv')
s = pd.read_csv(folder/'summary.csv')
counts = pd.read_csv(folder/'confusion.csv')
rec = pd.read_csv(folder/'recall.csv').set_index(['dataset','model','species']).sort_index()
assert len(df)==7200 and len(s)==36 and len(rec)==134
for _,r in s.iterrows():
    data = df[(df.dataset==r.dataset)&(df.model==r.model)]
    a = data[data.rule==r.rule].set_index('repeat').accuracy_pct
    b = data[data.rule=='random'].set_index('repeat').accuracy_pct
    assert len(a)==len(b)==200 and a.index.is_unique and b.index.is_unique
    assert np.isclose(a.mean(),r.accuracy_pct)
    assert np.isclose((a-b).mean(),r.delta_pp)
    cm = counts[(counts.dataset==r.dataset)&(counts.model==r.model)&(counts.rule==r.rule)]
    assert cm.groupby('species')['count'].sum().eq(2000).all()
    assert np.isclose(cm[cm.species==cm.prediction]['count'].sum()/cm['count'].sum()*100,a.mean())
    assert np.isclose(rec.loc[(r.dataset,r.model),r.rule].mean(),a.mean())
d = pd.read_csv(root/'rhododendron.csv')
for _,r in pd.read_csv(folder/'climate.csv').iterrows():
    g = d[d.region==r.region].sort_values('corolla_mm')
    rho = lambda v: v[r.axis].rank().corr(v.corolla_mm.rank())
    k = len(g)//3
    assert np.allclose([rho(g),rho(g.iloc[k:]),rho(g.iloc[:-k])],[r.rho,r.drop_short_third,r.drop_long_third])
print('PASS: 7200 evaluations, 36 summaries, 134 class records and 4 climate summaries')
