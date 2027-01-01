"""Run from the checked-out plant-sampling project with the parent requirements."""
import csv
import gzip
import io
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from threadpoolctl import threadpool_limits

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
from study import inputs, predict

SIZES = (5, 10, 15, 19)
SEEDS = (1701, 1702)
REPEATS = 200


def systematic(m, u):
    return (38*np.arange(m)[None, :] + u[:, None]) // m


def selections(pool, length, rng):
    n = len(pool)
    candidates = pool[:, 10:]
    order = np.argsort(length[candidates], axis=1, kind='stable')
    ranked = np.take_along_axis(candidates, order, axis=1)
    lo = rng.permuted(ranked[:, :19], axis=1)
    hi = rng.permuted(ranked[:, 19:], axis=1)
    for m in SIZES:
        h = m//2
        both = np.column_stack([lo[:, :h], hi[:, :h]])
        if m % 2:
            both = np.column_stack([both, np.where(rng.integers(2, size=n), lo[:, h], hi[:, h])])
        ranks = systematic(m, rng.integers(38, size=n))
        yield m, {'random': candidates[:, :m], 'short': lo[:, :m], 'long': hi[:, :m],
                  'halves': both, 'spread': np.take_along_axis(ranked, ranks, axis=1)}


def run(job):
    mode, data, labels, col, seed = job
    keep = ~pd.DataFrame(data).duplicated().to_numpy()
    assert (~keep).sum() == 1
    for row in np.flatnonzero(~keep):
        assert len(set(labels[(data == data[row]).all(1)])) == 1
    x = data[keep]
    species, y = np.unique(labels[keep], return_inverse=True)
    n = len(species)
    assert np.isfinite(x).all() and np.bincount(y).min() >= 48
    length = x[:, col]
    if mode == 'Shape':
        x = x[:, 4:]
    groups = [np.where(y == j)[0] for j in range(n)]
    rng = np.random.default_rng(seed)
    output = []
    with threadpool_limits(limits=1):
        for rep in range(REPEATS):
            pool = np.stack([rng.permutation(ids)[:48] for ids in groups])
            test = pool[:, :10].ravel()
            priority = rng.permutation(len(x))
            assert np.array_equal(y[test], np.repeat(np.arange(n), 10))
            for m, choices in selections(pool, length, rng):
                for rule, ids in choices.items():
                    assert ids.shape == (n, m)
                    train = ids.ravel()
                    train = train[np.argsort(priority[train])]
                    assert np.unique(train).size == n*m
                    assert not np.intersect1d(test, train).size
                    assert (np.bincount(y[train]) == m).all()
                    for model, guess in predict(x[train], x[test], y[train], n):
                        hits = (guess == y[test]).reshape(n, 10).sum(axis=1)
                        output.append([mode, seed, rep, model, m, rule, *hits])
    return list(species), output


def main():
    for m in SIZES:
        ranks = systematic(m, np.arange(38))
        assert (np.diff(ranks, axis=1)>0).all()
        assert np.array_equal(np.bincount(ranks.ravel()), np.full(38,m))
    jobs = []
    for name, data, labels, col in inputs():
        for mode in ([name, 'Shape'] if name == 'Flavia' else [name]):
            for seed in SEEDS:
                jobs.append((mode, data, labels, col, seed))
    with ProcessPoolExecutor(max_workers=6) as workers:
        results = list(workers.map(run, jobs))
    for i in range(0,len(results),2):
        name = jobs[i][0]
        fields, rows = results[i]
        assert fields == results[i+1][0]
        rows.extend(results[i+1][1])
        path = ROOT / (name.lower() + '.csv.gz')
        with gzip.GzipFile(str(path),'wb',mtime=0) as z, io.TextIOWrapper(z,encoding='utf-8') as f:
            w = csv.writer(f,lineterminator='\n')
            w.writerow(['dataset','seed','repeat','model','size','rule',*fields])
            w.writerows(rows)
        print(name, len(rows), 'fits')


if __name__ == '__main__':
    main()
