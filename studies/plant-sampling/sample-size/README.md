# Can five examples cover a species’ length range?

[বাংলায় পড়ুন](Bangla.md) · [Parent study](../README.md) · [Numerical results](summary.csv) · [Species results](species.csv)

**Exploratory follow-up · 1 January 2027**

Suppose a collection already holds 38 measured leaves of each species, but a classifier can train on only five. Which five should it see? On Flavia, sorting leaves by image length and sampling at evenly spaced ranks raised average accuracy from **56.31% to 58.54%** for five nearest neighbours (5NN). Drawing roughly equal numbers from the two halves of the sorted list reached **57.29%**. Covering the whole range helped more than balancing just two groups.

![Gains versus random selection were largest at five examples for Flavia and ten for Iris.](coverage.svg)

## When did spacing help?

Each entry shows mean balanced accuracy for **random → spread** selection on the same 400 test splits. The classifiers were fitted separately on each dataset. LDA stands for linear discriminant analysis.

| Training examples per species | Flavia · 5NN | Flavia · LDA | Iris · 5NN | Iris · LDA |
|---|---:|---:|---:|---:|
| 5 | 56.31 → 58.54% | 60.05 → 61.16% | 86.22 → 87.18% | 95.24 → 95.41% |
| 10 | 61.28 → 62.47% | 62.66 → 63.51% | 91.25 → 92.60% | 96.29 → 96.52% |
| 15 | 63.44 → 64.49% | 63.87 → 64.43% | 93.48 → 94.18% | 96.49 → 96.50% |
| 19 | 64.67 → 65.47% | 64.45 → 64.67% | 94.19 → 94.34% | 96.43 → 96.48% |

The pooled advantage at five was larger than at 19 in all four comparisons. For Iris, the largest average gains came at ten. Iris LDA at five was particularly uncertain. The change was +0.53 percentage points in the first batch and −0.20 in the second. A small positive pooled mean can hide a reversal.

### Flavia with five training examples

- **How often did it help?** Across the same 400 test splits, spread beat random in 307, tied in 7 and lost in 86 for 5NN. The middle 90% of paired changes ran from −3.44 to +7.83 percentage points. The two batches averaged +2.53 and +1.93 points.
- **Which species benefited?** Mean recall rose for 27 species and fell for 5. The dataset label `anhui_barberry` gained 6.425 points while `pubescent_bamboo` lost 3.325. Recall is the share of a species’ test examples correctly identified.
- **Does the classifier need size features?** With only four shape features the 5NN gain shrank from +2.23 to +0.75 points, and the LDA gain from +1.12 to +0.38. This comparison changes several inputs together. It cannot isolate the role of length alone.
- **Would more random examples help more?** Five spread examples still trailed ten random ones by 2.74 points for 5NN. At 15 spread versus 19 random the gap narrowed to 0.19 points, with 171 wins, 20 ties and 209 losses. Those similar averages do not establish equivalence.

For a small, already measured collection, sampling across ranks is worth testing against random selection. Check the species that matter individually. A better average can still leave a particular species harder to recognise.

## How to interpret the experiment

The training size counts examples **per species** retained from 38 measured candidates of known identity. Gathering and identifying those candidates has a cost. This experiment cannot tell a field worker how many leaves to collect in total.

Each split reserved ten test records per species before selecting candidates. Every rule, training size and classifier for that dataset saw the same test records in a split. Balanced accuracy is the mean percentage correctly classified across species. Here each species has equal test weight. No test records entered standardisation or selection.

| Rule | Choice within each species |
|---|---|
| Random | Choose uniformly from all 38 candidates without replacement. |
| Short or long | Choose uniformly from one half of the sorted list. |
| Halves | Draw equally from both halves. For odd sizes a fair coin assigns the extra place. |
| Spread | Sort by length, pick a random starting offset and step evenly through the ranks. |

At five examples, spread sampling leaves gaps of seven or eight ranks between selected examples. Each candidate has the same chance of inclusion as under random selection. The spacing changes which candidates are chosen together. At 19 examples this selects either the odd or even ranks. The [previous experiment](../length-mix/README.md) instead drew independently from each pair. Ties in length were shuffled before sorting.

The [parent loader and classifiers](../study.py) use four flower measurements from [Iris](https://scikit-learn.org/stable/modules/generated/sklearn.datasets.load_iris.html) and eight features from [Flavia](https://modeldata.tidymodels.org/reference/leaf_id_flavia.html). Each dataset had one repeated measurement vector within a species. One copy was removed before splitting. Iris selection uses petal length. Flavia selection uses length measured from leaf images, which may reflect image scale. Shape uses the same Flavia rows and selections but retains only aspect ratio, rectangularity, circularity and eccentricity for classification. LDA uses shrinkage 0.1. The five-nearest-neighbours classifier (5NN) resolves vote ties using the nearest tied class.

Two seeds (1701 and 1702) each generated 200 splits. Three feature sets × two classifiers × four sizes × five rules × 400 splits give 48,000 fits. The two batches check sensitivity to random draws. Repeated splits share records, so the split percentiles describe simulation variability. No independent field site, external peer review or claim of priority. [Contributions and project status](../README.md#contributions-and-status).

## Reproduce the tables

Use Python 3.12 in a fresh checkout of the parent study directory. The checker needs only the Python standard library and the published tables. Running the full experiment replaces local outputs.

```sh
python sample-size/check.py
python -m pip install -r requirements.txt
python sample-size/experiment.py
python sample-size/summarise.py
python sample-size/check.py
python sample-size/chart.py
```

The loader downloads the [pinned Flavia CSV](https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/1dcc2bf5f955cc1224a3e1307256e1fe86b68dae/csv/modeldata/leaf_id_flavia.csv) if needed. It verifies the same SHA-256 digest for a local copy named `flavia.csv` beside `study.py`.

- [Analysis plan](plan.md) · [Simulation](experiment.py) · [Summary code](summarise.py) · [Independent arithmetic check](check.py) · [Figure code](chart.py)
- [Flavia counts](flavia.csv.gz) · [Shape counts](shape.csv.gz) · [Iris counts](iris.csv.gz). Each species column counts correct predictions out of ten for one fit.
- [Summary](summary.csv) compares each rule to random selection at the same size. [Contrasts](contrasts.csv) compares spread with halves at the same size and random at the next size. A and B are the two seed batches. The delta is the first method minus the reference in percentage points. The p05 and p95 columns are split percentiles. Wins, ties and losses count paired splits.
- [Species results](species.csv) pool both batches. Each recall is the percentage of records of that species identified correctly. Changes use the same-size random reference.
