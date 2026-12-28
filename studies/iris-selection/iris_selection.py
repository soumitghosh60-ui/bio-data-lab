"""Selective omission in the Iris data: a one-millimetre sensitivity analysis.

Exploratory educational reanalysis, developed with OpenAI ChatGPT.
No new specimens, field observations or claim of publication priority.
The 16/17 mm contrast was chosen AFTER viewing the cutoff sweep.
Data: https://scikit-learn.org/stable/modules/generated/sklearn.datasets.load_iris.html
Known pooled reversal: Xu, Brown & Grant (2018), Detecting Simpson's Paradox,
https://cdn.aaai.org/ocs/17641/17641-77733-1-PB.pdf

Run with Python 3.12, numpy 2.3.5 and scikit-learn 1.8.0:
    python iris_selection.py
Results go to standard output. No network or file writes are needed.
"""
from itertools import combinations
from math import comb

import numpy as np
from sklearn.datasets import load_iris


def totals(rows):
    """Column pairs are sepal width and petal length in integer mm."""
    x, y = rows.T
    return np.array([x.sum(), y.sum(), x @ y, x @ x, y @ y], dtype=np.int64)


def stats(n, sums):
    """Integer numerator for exact signs, floating point only for magnitude."""
    x, y, xy, xx, yy = np.moveaxis(sums, -1, 0)
    numerator = n * xy - x * y
    denom = np.sqrt((n * xx - x*x).astype(float) * (n * yy - y*y))
    assert np.all(denom > 0)
    return numerator, numerator / denom


def corr(rows):
    r = stats(len(rows), totals(rows))[1]
    assert np.isclose(r, np.corrcoef(rows.T)[0, 1], atol=1e-12, rtol=0)
    return r


def matched_control(setosa, others, observed):
    """All 50 choose 6 sets, batched by the third smallest selected index.

    Each six-set has exactly one such index. Choose two earlier indices and
    three later ones. Keep the other 100 records fixed. Count signs exactly.
    """
    x, y = setosa.T
    features = np.column_stack([x, y, x*y, x*x, y*y])
    fixed = totals(others)
    positive = zero = count = at_or_below = 0
    for k in range(2, len(setosa) - 3):
        left = np.array(list(combinations(range(k), 2)))
        right = np.array(list(combinations(range(k + 1, len(setosa)), 3)))
        before = fixed + features[k] + features[left].sum(axis=1)
        after = features[right].sum(axis=1)
        sums = before[:, None, :] + after[None, :, :]
        num, r = stats(len(others) + 6, sums)
        count += num.size
        positive += int((num > 0).sum())
        zero += int((num == 0).sum())
        at_or_below += int((r <= observed + 1e-12).sum())
    assert count == comb(50, 6)
    print("Matched subsets, positive, zero, negative, r <= observed:",
          count, positive, zero, count-positive-zero, at_or_below)


def main():
    iris = load_iris()
    assert list(iris.target_names) == ["setosa", "versicolor", "virginica"]
    data = iris.data[:, 1:3] * 10
    assert np.allclose(data, np.rint(data)) and np.isfinite(data).all()
    z = np.rint(data).astype(np.int64)
    labels = iris.target
    assert np.array_equal(np.bincount(labels), [50, 50, 50])
    for i, name in enumerate(iris.target_names):
        print(name, corr(z[labels == i]))
    y = z[:, 1]
    print("Minimum petal length (mm), retained, species counts, pooled r")
    for minimum in range(10, 21):
        keep = y >= minimum
        print(minimum, keep.sum(), np.bincount(labels[keep], minlength=3),
              f"{corr(z[keep]):.7f}")
    base = z[y >= 17]
    tied = z[y == 16]
    assert len(base) == 106 and len(tied) == 7 and (labels[y == 16] == 0).all()
    observed = corr(base)
    print("Readmitted, subsets, positive, minimum r, maximum r")
    for j in range(8):
        values = np.array([corr(np.vstack([base, tied[list(idx)]]))
                           for idx in combinations(range(7), j)])
        assert len(values) == comb(7, j)
        print(j, len(values), (values > 0).sum(), values.min(), values.max())
    leave = np.array([corr(np.delete(base, i, axis=0)) for i in range(len(base))])
    print("Leave-one-out, negative, min, max:", (leave < 0).sum(), leave.min(), leave.max())
    matched_control(z[labels == 0], z[labels != 0], observed)

    # Size-only control, a fresh uniform subset of 106 rows per draw.
    rng = np.random.default_rng(20261228)
    samples = np.stack([rng.choice(len(z), len(base), replace=False) for _ in range(10000)])
    x, y = z.T
    terms = np.column_stack([x, y, x*y, x*x, y*y])
    num, r = stats(len(base), terms[samples].sum(axis=1))
    print("Uniform random subsets, positive, zero, quantiles 2.5/50/97.5%:",
          len(r), (num > 0).sum(), (num == 0).sum(), np.quantile(r, [.025, .5, .975]))


if __name__ == "__main__":
    main()
