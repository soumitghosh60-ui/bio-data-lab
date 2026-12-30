# How many longer leaves belong in a sample of 19?

[বাংলায় পড়ুন](Bangla.md) · [Parent study](../README.md) · [Results](summary.csv) · [Species detail](species.csv)

**Exploratory follow-up · 29 December 2026**

When a model learned from only the shorter half of Flavia leaves, it identified **45.83%** of longer test leaves correctly. Replacing ten of those 19 training examples per species with longer leaves raised that figure to **65.21%**. Recognition of shorter leaves slipped from **66.59% to 64.19%**. These are pooled test results for linear discriminant analysis (LDA).

![Accuracy by test length and training mix. The two ends of the length range show opposite changes.](length-mix.svg)

### A range of workable mixes

Before running the sweep, we set two [descriptive criteria](design.md) relative to random selection. Mean balanced accuracy could fall by at most **one percentage point**, and every species had to lose **less than 10 percentage points** of mean recall. Recall measures how often a classifier correctly recognises members of that species. With ten test rows per species, overall accuracy here equals balanced accuracy.

**7 to 13 longer examples out of 19** met both criteria in all four dataset and classifier combinations in each of two runs of 200 splits. A near-even allocation of 9 shorter and 10 longer examples met the criteria comfortably. A separate rule, sampling one from every adjacent pair after sorting by length, also passed in every case.

| Dataset and classifier | Short only | 9 short + 10 long | Long only | Random | Adjacent pairs |
|---|---:|---:|---:|---:|---:|
| Flavia · LDA | 56.19% | 64.71% | 60.10% | 64.24% | 64.80% |
| Flavia · 5NN | 57.92% | 64.98% | 59.79% | 64.65% | 65.21% |
| Iris · LDA | 94.85% | 96.54% | 91.10% | 96.34% | 96.67% |
| Iris · 5NN | 88.21% | 94.44% | 90.08% | 94.03% | 94.69% |

Mean balanced accuracy over 400 splits. Differences of a few tenths of a point varied across splits. For example, the Flavia LDA change for 9 short and 10 long averaged +0.46 points, with the middle 90% of paired changes spanning −2.50 to +3.44 points. This spread describes re-sampling variability. It does not establish superiority over random sampling.

### What the average missed

At 16 longer examples, Flavia LDA lost only 0.56 points overall compared with random selection, yet recall fell 12.00 points for Japanese cheesewood and 10.68 points for peach. At 6 longer examples, Flavia LDA lost 1.45 points overall. At 14, Iris LDA lost 1.23 points. Different datasets therefore set the two edges of the common range.

Moving the species tolerance changes the answer. The table gives counts from the longer half that passed in **all four** comparisons, keeping the one-point overall tolerance fixed.

| Species loss must stay below | First 200 splits | Second 200 | Pooled 400 |
|---|---:|---:|---:|
| 5 points | 8–11 | 8–12 | 8–12 |
| 10 points | 7–13 | 7–13 | 7–13 |
| 15 points | 7–13 | 7–13 | 7–13 |

The near-even mixes passed even the stricter criterion in both runs. These limits depend on the chosen tolerances, models and sample size. The test used existing records with known species. A field survey may lack these labels or a pool of measured candidates.

### Study design

- The [Flavia measurements](https://modeldata.tidymodels.org/reference/leaf_id_flavia.html) cover 32 leaf classes. [Iris](https://scikit-learn.org/stable/modules/generated/sklearn.datasets.load_iris.html) covers three flower species. The parent program supplies eight leaf features and four flower measurements. One duplicate feature vector per dataset was removed. Leaf length comes from images. Petal length is in centimetres.
- Each split set aside 10 test records per species before sorting 38 candidates by length within each species. The split randomised ties. The two halves each contained 19 candidates. At each step one longer example replaced one shorter one. The two controls used a uniform random subset or one random example per adjacent ranked pair. All 22 policies used the same test rows within a split.
- Test records at or below the midpoint of candidate ranks 19 and 20 were counted on the shorter side. Equal lengths can straddle the training cutoff. The two test-side percentages pool correct predictions and denominators separately, so species weights on a side can differ.
- Each fit used training-only standardisation, then LDA with shrinkage 0.1 or five nearest neighbours (5NN). Two datasets × two models × 22 rules × 400 splits yielded 35,200 fits. The two seeds test simulation stability on the same records. No independent sites or plants were sampled.
- The short-only Flavia LDA result was 12 species losing at least 10 points here, versus 14 in the original 200 splits. New draws can move species across a chosen threshold. The original tables remain available. This is an exploratory reanalysis without independent peer review or field validation. See the [parent study](../README.md#contributions-and-status) for project contributions.

### Reproduce and audit

Use Python 3.12 from the parent study directory. The [parent loader](../study.py) retrieves the pinned Flavia file and checks its checksum. The analysis can also use that file as `flavia.csv` beside the parent loader. Run in a fresh copy because the scripts write results.

```sh
python -m pip install -r requirements.txt
python length-mix/verify.py
python length-mix/length_mix.py
python length-mix/verify.py
python length-mix/plot.py
```

The [checker](verify.py) reads the packaged [Flavia](flavia_counts.csv.gz) and [Iris](iris_counts.csv.gz) counts before a rerun. After a rerun it uses the newly generated uncompressed CSVs. Each row gives the correct total, count of shorter test rows, correct shorter count and correct counts by species. The checker recomputes the summaries separately from the analysis code.

In [summary.csv](summary.csv), `long_n` is the count from the longer half or a named control. A and B identify the two seeds. `delta_pp` and `worst_pp` are signed percentage-point changes from random for overall accuracy and the most adversely affected species respectively. The p05 and p95 columns are split percentiles. The loss columns count species at or beyond the stated drop. All decisions use unrounded values. [Source code](length_mix.py) · [Chart code](plot.py) · [Collection bias in real herbaria, Daru et al.](https://pubmed.ncbi.nlm.nih.gov/29083043/).
