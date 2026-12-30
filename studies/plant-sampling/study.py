"""Exploratory plant sampling study. Run with Python 3.12. See README.md."""
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from sklearn.datasets import load_iris
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
OUT.mkdir(exist_ok=True)
URL = ("https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/"
       "1dcc2bf5f955cc1224a3e1307256e1fe86b68dae/csv/modeldata/leaf_id_flavia.csv")
CHECKSUM = "7f365342574be5aa60e734e10d98b8a7bb249da5e9b0e65f134542c50ad7b715"
SEED, REPS = 20261228, 200
SPECS = ["physiological_length", "physiological_width", "area", "perimeter",
         "aspect_ratio", "rectangularity", "circularity", "eccentricity"]
RULES = ["random","short","long","mostly_short","mostly_long","spread"]


def inputs():
    iris = load_iris()
    yield "Iris", iris.data, iris.target_names[iris.target], 2
    path = ROOT / "flavia.csv"
    if not path.exists():
        with urlopen(URL, timeout=60) as response:
            raw = response.read()
        if sha256(raw).hexdigest() != CHECKSUM:
            raise ValueError("Flavia file has changed")
        path.write_bytes(raw)
    assert sha256(path.read_bytes()).hexdigest() == CHECKSUM
    d = pd.read_csv(path)
    yield "Flavia", d[SPECS].to_numpy(), d.species.to_numpy(), 0


def draw(groups, length, rng):
    tests, choices = [], {k: [] for k in RULES}
    for ids in groups:
        pool = rng.permutation(ids)
        tests.append(pool[:10])
        sample = pool[10:48]
        # The initial permutation randomises ties before stable sorting.
        ranked = sample[np.argsort(length[sample], kind="stable")]
        lo, hi = ranked[:19], ranked[19:]
        a, b = rng.permutation(lo), rng.permutation(hi)
        choices["random"].append(sample[:19])
        choices["short"].append(lo)
        choices["long"].append(hi)
        choices["mostly_short"].append(np.r_[a[:14], b[:5]])
        choices["mostly_long"].append(np.r_[a[:5], b[:14]])
        choices["spread"].append(ranked[2*np.arange(19)+rng.integers(2, size=19)])
    return np.concatenate(tests), {k: rng.permutation(np.concatenate(v)) for k,v in choices.items()}


def predict(train, test, classes, n):
    norm = StandardScaler().fit(train)
    x, z = norm.transform(train), norm.transform(test)
    model = LinearDiscriminantAnalysis(solver="lsqr", shrinkage=0.1)
    yield "LDA", model.fit(x, classes).predict(z)
    idx = cKDTree(x).query(z, k=5)[1]
    votes = classes[idx]
    counts = np.zeros((len(z), n), dtype=int)
    np.add.at(counts, (np.arange(len(z))[:, None], votes), 1)
    # Break vote ties in favour of the nearest tied class.
    ii = np.take_along_axis(counts, votes, axis=1).argmax(axis=1)
    yield "5NN", votes[np.arange(len(z)), ii]


def experiment(name, features, labels, sizecol):
    keep = ~pd.DataFrame(features).duplicated().to_numpy()
    assert (~keep).sum() == 1
    for row in np.flatnonzero(~keep):
        assert len(set(labels[(features == features[row]).all(1)])) == 1
    data = features[keep]
    names, y = np.unique(labels[keep], return_inverse=True)
    assert np.isfinite(data).all() and np.bincount(y).min() >= 48
    groups = [np.where(y == c)[0] for c in range(len(names))]
    length = data[:, sizecol]
    modes = {name:data}
    if name == "Flavia":
        modes["Shape"] = data[:,4:]
    rng = np.random.default_rng(SEED)
    confusion, results = {}, []
    for rep in range(REPS):
        test, choices = draw(groups, length, rng)
        for rule, train in choices.items():
            assert not np.intersect1d(test,train).size
            assert len(set(train)) == 19*len(names)
            assert np.all(np.bincount(y[train]) == 19) and np.all(np.bincount(y[test]) == 10)
            for mode, x in modes.items():
                for model, pred in predict(x[train], x[test], y[train], len(names)):
                    correct = (pred == y[test]).reshape(len(names), 10)
                    key = (mode,model,rule)
                    cm = confusion.setdefault(key, np.zeros((len(names),len(names)), int))
                    np.add.at(cm, (y[test], pred), 1)
                    results.append([mode,model,rep,rule,100*correct.mean()])
    tables = []
    for (mode,model,rule), cm in confusion.items():
        assert np.all(cm.sum(axis=1) == 10*REPS)
        tables.extend([mode,model,rule,true,guess,int(cm[i,j])]
                      for i,true in enumerate(names) for j,guess in enumerate(names) if cm[i,j])
    return results, tables


def climate():
    d = pd.read_csv(ROOT/"rhododendron.csv")
    assert len(d)==21 and d.species.nunique()==21
    rows = []
    for region, g in d.groupby("region"):
        g = g.sort_values("corolla_mm")
        k = len(g)//3
        for pc in ["climate_pc1","climate_pc2"]:
            def rho(df):
                return spearmanr(df[pc], df.corolla_mm).statistic
            loo = [rho(g.drop(index=i)) for i in g.index]
            rows.append([region,pc,len(g),rho(g),min(loo),max(loo),rho(g.iloc[k:]),rho(g.iloc[:-k])])
    frame = pd.DataFrame(rows, columns="region axis species rho loo_min loo_max drop_short_third drop_long_third".split())
    frame.to_csv(OUT/"climate.csv",index=False)
    print(frame.round(3).to_string(index=False))


def main():
    runs, counts = [], []
    for args in inputs():
        data, cm = experiment(*args)
        runs.extend(data)
        counts.extend(cm)
    cm = pd.DataFrame(counts,columns="dataset model rule species prediction count".split())
    cm.to_csv(OUT/"confusion.csv",index=False)
    runs = pd.DataFrame(runs, columns="dataset model repeat rule accuracy_pct".split())
    runs.to_csv(OUT/"runs.csv",index=False)
    summary = []
    for (dataset,model), group in runs.groupby(["dataset","model"]):
        x = group.pivot(index="repeat",columns="rule", values="accuracy_pct")
        assert x.shape == (REPS,len(RULES)) and not x.isna().any().any()
        for rule in RULES:
            diff = x[rule] - x["random"]
            summary.append([dataset,model,rule,x[rule].mean(),diff.mean(),
                            *diff.quantile([.05,.95]),(diff < -1e-8).sum(),(diff.abs()<1e-8).sum()])
    report = pd.DataFrame(summary,columns="dataset model rule accuracy_pct delta_pp p05 p95 worse tied".split())
    report.to_csv(OUT/"summary.csv",index=False)
    print(report.round(2).to_string(index=False))
    acc = cm[cm.species == cm.prediction].pivot(index=["dataset","model","species"], columns="rule", values="count")
    acc = acc.reindex(pd.MultiIndex.from_frame(cm[["dataset","model","species"]].drop_duplicates())).fillna(0)
    acc = acc * (100 / (REPS*10))
    acc.to_csv(OUT/"recall.csv")
    print(acc.loc["Iris"])
    climate()


if __name__ == "__main__":
    with threadpool_limits(limits=1):
        main()
