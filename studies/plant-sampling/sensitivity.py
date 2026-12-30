"""Post hoc checks for region-specific climate associations and model controls."""
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from threadpoolctl import threadpool_limits
from study import ROOT, OUT, SEED, draw, inputs, predict


def ranking(x,y):
    # Pearson correlation of average ranks, allowing ties.
    a = rankdata(x, axis=-1)
    b = rankdata(y, axis=-1)
    a -= a.mean(axis=-1,keepdims=True)
    b -= b.mean(axis=-1,keepdims=True)
    return (a*b).sum(-1) / np.sqrt((a*a).sum(-1)*(b*b).sum(-1))


def climate():
    d = pd.read_csv(ROOT/'rhododendron.csv')
    rows = []
    for reg,g in d.groupby('region'):
        g = g.sort_values('corolla_mm')
        n = len(g)
        ix = np.array(list(combinations(range(n), n-n//3)))
        for col in ['climate_pc1','climate_pc2']:
            a,b = g[col].to_numpy(),g.corolla_mm.to_numpy()
            rho = ranking(a[ix],b[ix])
            rows.append([reg,col,len(ix),np.sum(rho>1e-10),np.sum(rho< -1e-10),
                         *np.quantile(rho,[.05,.5,.95]),rho[-1],rho[0]])
    r = pd.DataFrame(rows,columns='region axis subsets positive negative p05 median p95 drop_short drop_long'.split())
    r.to_csv(OUT/'climate_subsets.csv',index=False)
    print(r.round(3).to_string(index=False))


def control():
    scores = []
    for name,x,y,idx in inputs():
        keep = ~pd.DataFrame(x).duplicated().to_numpy()
        x = x[keep]
        names,y = np.unique(y[keep],return_inverse=True)
        groups = [np.where(y==c)[0] for c in range(len(names))]
        rng = np.random.default_rng(SEED)
        perm = np.random.default_rng(57578)
        for rep in range(100):
            test, sets = draw(groups,x[:,idx],rng)
            train = sets['random']
            for model,pred in predict(x[train], x[test],perm.permutation(y[train]),len(names)):
                scores.append([name,model,rep,100*np.mean(pred==y[test]),100/len(names)])
    r = pd.DataFrame(scores,columns='dataset model rep score chance'.split())
    r.to_csv(OUT/'shuffled.csv',index=False)
    print(r.groupby(['dataset','model'])[['score','chance']].mean())


if __name__=='__main__':
    with threadpool_limits(limits=1):
        climate()
        control()
