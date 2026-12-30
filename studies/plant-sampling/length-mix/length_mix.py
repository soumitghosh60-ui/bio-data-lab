"""Paired training-length experiment. Run with the parent study.py alongside or one directory above."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys
import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
if not (HERE / "study.py").exists():
    sys.path.insert(0, str(HERE.parent))
from study import inputs, predict

SEEDS = [20261229, 20261230]
POLICIES = list(map(str,range(20))) + ["random","spread"]
REPEATS = 200


def batch(job):
    name, x, labels, col, seed = job
    keep = ~pd.DataFrame(x).duplicated().to_numpy()
    assert (~keep).sum() == 1
    for i in np.flatnonzero(~keep):
        assert len(set(labels[(x == x[i]).all(1)])) == 1
    x = x[keep]
    species, y = np.unique(labels[keep], return_inverse=True)
    n = len(species)
    groups = [np.where(y == j)[0] for j in range(n)]
    assert np.isfinite(x).all() and min(map(len,groups)) >= 48
    length = x[:,col]
    rng = np.random.default_rng(seed)
    rows = []
    with threadpool_limits(limits=1):
        for r in range(REPEATS):
            pool = np.stack([rng.permutation(ids)[:48] for ids in groups])
            test, cand = pool[:,:10], pool[:,10:]
            order = np.argsort(length[cand],axis=1,kind="stable")
            ranked = np.take_along_axis(cand,order,axis=1)
            mid = length[ranked[:,18:20]].mean(axis=1)
            short_test = (length[test] <= mid[:,None]).ravel()
            test = test.ravel()
            a = rng.permuted(ranked[:,:19], axis=1)
            b = rng.permuted(ranked[:,19:], axis=1)
            choices = [np.column_stack([a[:,:19-k],b[:,:k]]) for k in range(20)]
            idx = 2*np.arange(19) + rng.integers(2,size=(n,19))
            choices.extend([cand[:,:19],np.take_along_axis(ranked,idx,axis=1)])
            assert np.all(y[test] == np.repeat(np.arange(n),10))
            # Keep relative training order stable across policies.
            priority = rng.permutation(len(x))
            for label, ids in zip(POLICIES, choices, strict=True):
                train = ids.ravel()
                train = train[np.argsort(priority[train])]
                assert len(np.unique(train)) == 19*n and not np.intersect1d(train,test).size
                assert np.all(np.bincount(y[train]) == 19)
                for model, pred in predict(x[train],x[test],y[train],n):
                    ok = pred == y[test]
                    counts = ok.reshape(n,10).sum(axis=1)
                    rows.append([name,seed,r,model,label,int(ok.sum()),int(short_test.sum()),
                                 int(ok[short_test].sum()),*counts])
    return pd.DataFrame(rows, columns=['dataset','seed','rep','model','long_n','correct',
                                      'short_test_n','short_correct',*species])


def summarise(d):
    names = d.columns[8:]
    out, byspecies = [], []
    for (ds,model),g in d.groupby(['dataset','model']):
        for phase, group in [('A',g[g.seed==SEEDS[0]]),('B',g[g.seed==SEEDS[1]]),('pooled',g)]:
            t = group.set_index(['long_n','seed','rep']).sort_index()
            base = t.loc['random']
            assert len(base) == REPEATS*(2 if phase == 'pooled' else 1)
            for p in POLICIES:
                z = t.loc[p]
                assert z.index.equals(base.index) and z.short_test_n.equals(base.short_test_n)
                assert (z[names].sum(axis=1)==z.correct).all()
                den = 10*len(names)
                diff = 100*(z.correct-base.correct)/den
                loss = (z[names]-base[names]).sum()*10/len(z)
                small = 100*z.short_correct.sum()/z.short_test_n.sum()
                big = 100*(z.correct-z.short_correct).sum()/(len(z)*den-z.short_test_n.sum())
                key = [ds,model,phase,p]
                out.append([*key,100*z.correct.mean()/den,diff.mean(),*diff.quantile([.05,.95]),
                            small,big,loss.min(),*((loss<=-a).sum() for a in (5,10,15)),
                            int(diff.mean()>=-1-1e-10 and loss.min()>-10)])
                for s in names:
                    byspecies.append([*key,s,10*z[s].mean(),loss[s]])
    return out,byspecies


def main():
    jobs = [(*d,seed) for d in inputs() for seed in SEEDS]
    out, detail = [], []
    with ProcessPoolExecutor(max_workers=4) as pool:
        frames = list(pool.map(batch,jobs))
    for ds in ['Iris','Flavia']:
        d = pd.concat([f for f in frames if f.dataset.iloc[0]==ds],ignore_index=True)
        assert len(d) == 2*REPEATS*22*2
        d.to_csv(HERE/(ds.lower()+'_counts.csv'),index=False)
        a,b = summarise(d)
        out.extend(a)
        detail.extend(b)
    keys = 'dataset model phase long_n '.split()
    report = pd.DataFrame(out,columns=keys+'accuracy delta_pp p05 p95 short_acc long_acc worst_pp loss5 loss10 loss15 pass_rule'.split())
    report.to_csv(HERE/'summary.csv',index=False,float_format='%.6f')
    pd.DataFrame(detail,columns=keys+['species','recall','delta_pp']).to_csv(HERE/'species.csv',index=False,float_format='%.6f')
    print(report.groupby(['phase','long_n'],sort=False).pass_rule.sum().unstack().to_string())


if __name__ == '__main__':
    main()
