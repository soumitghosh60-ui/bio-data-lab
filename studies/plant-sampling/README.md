# Plant sampling bias and species identification

**Exploratory report · 29 December 2026 · Bio Data Lab**  
[Original four-page report, 28 December](Plant-Sampling-Study.pdf) · [বাংলা ইন্টার‌্যাক্টিভ ফলাফল](Plant-Sampling-BN.html) · [Code](study.py) · [Results](results/summary.csv)

## Can a small training set cover the full length range?

**1 January 2027** · [Sample size experiment](sample-size/README.md) · [বাংলায় ফলাফল](sample-size/Bangla.md) · [Chart](sample-size/coverage.svg)

With five training examples per species in Flavia, the five-nearest-neighbours classifier averaged 56.31% accuracy with random selection and 58.54% with evenly spaced length ranks. Of 400 paired splits, spaced selection won 307, tied 7 and lost 86. Five of 32 species still had lower mean recall. The improvement shrank to 0.79 percentage points at 19 examples.

## How does the mix of shorter and longer examples affect identification?

[Read the 20-mix experiment](length-mix/README.md) · [বাংলায় পড়ুন](length-mix/Bangla.md) · [Results by species](length-mix/species.csv)

With only shorter examples in training, Flavia LDA recognised 45.83% of longer test leaves. With 9 shorter and 10 longer examples per species, that rate rose to 65.21%, while the shorter-leaf rate fell from 66.59% to 64.19%. The new experiment used 400 paired splits. [See how the criteria change the range of workable mixes.](length-mix/README.md#what-the-average-missed)

## Does equal representation protect every species?

**Equal counts left some species at a disadvantage.** Even with 19 training examples per species, the length distribution changed which plants the models recognised. With only longer-petalled examples for training, the LDA classifier correctly identified 74.10% of test *Iris virginica*, down from 93.60% under random selection. Overall accuracy fell by 4.88 percentage points, masking a **19.50-point loss** for this species.

| Training examples within each species | Iris LDA | Iris 5NN | Flavia LDA | Flavia 5NN |
| --- | ---: | ---: | ---: | ---: |
| Random | 96.25% | 94.20% | 64.26% | 64.76% |
| Shorter half | 94.90% | 87.70% | 56.17% | 57.85% |
| Longer half | 91.37% | 89.92% | 60.26% | 60.14% |
| Spread across the range | 96.50% | 94.08% | 64.89% | 65.15% |

Values are mean balanced accuracy over 200 paired splits. For each species, 10 rows were held out for testing, then 19 of 38 candidates were selected. The spread rule drew one from each adjacent pair after sorting by length. A moderate preference drew 14 from one half and 5 from the other. LDA is linear discriminant analysis with 0.1 shrinkage. 5NN is a five-nearest-neighbours classifier. Both used training-only standardisation. Identical measurement vectors were counted once per species.

## Follow-up · 29 December

How many species lost at least 10 percentage points of recall relative to random selection? This descriptive threshold was chosen after the main analysis. Recall is the share of true members of a species the classifier identifies correctly.

![Flavia LDA. The number of species losing at least 10 points was 14 with short only, 10 with long only, 5 with mostly short, and zero with mostly long or spread sampling.](recall-loss.svg)

Among the 32 Flavia species, the largest short-only LDA loss was 33.05 points for the dataset label `beale_s_barberry`. For 5NN, 13 species lost at least 10 points with short-only selection. Spread sampling produced no losses that large in either model. There were smaller losses. This check is available in [class_effects.csv](results/class_effects.csv) and [class_effects.py](class_effects.py).

## Interpretation

The study used 7,200 model fits across three feature sets, plus 400 shuffled-label checks. Short-only training lowered Flavia LDA accuracy in 200 of 200 paired splits. For Iris, long-only training lowered LDA accuracy in 160 of 200 splits. These are repeated partitions of the same observations. The classifier was refitted on each dataset. Field performance at new sites remains untested.

The separate [climate comparison](results/climate.csv) uses published *Rhododendron* species means. Rank correlations between the first regional climate axis and corolla length were +0.421 across 15 Asian species and +0.486 across six North American species. These regional scores have different definitions. Small samples, shared ancestry and other unmeasured factors limit interpretation. No causal effect of temperature is established.

## Contributions and status

Soumit Ghosh chose the research direction. See [page 4 of the original report](Plant-Sampling-Study.pdf#page=4) for the full account of how the analysis and report were produced. The original seven result files were regenerated and matched byte for byte on 29 December. Independent human review and field validation remain outstanding. No preregistration or claim of publication priority.

To use the Bengali explorer, download the HTML file and open it in a browser. The PDF and explorer cover the original analysis. The new class-level comparison appears above.

## Running the analysis

Use Python 3.12. From this study directory, create a clean environment and run the following commands. On Windows use the environment's Scripts directory to activate it.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python study.py
python sensitivity.py
python audit.py
python class_effects.py
python chart.py
```

The first run fetches Flavia unless flavia.csv is already present. Iris comes with scikit-learn. The CSVs under results/ contain the reference results, so use a copy of this folder if you want to keep the originals. The scripts overwrite these output files. An internet connection is required to fetch missing dependencies and the Flavia data. This run used a matching local CSV obtained via GitHub. The script checks SHA-256 on both local and downloaded inputs.

## Reading the results

- design.txt captures the exploratory choices made before running the main comparison.
- results/runs.csv records the 7,200 evaluations. Shape uses the same Flavia observations with four size features withheld from fitting. The training selection still uses image length. Repeats are paired within a dataset. Each scenario uses the same 10 test examples per species within a repeat.
- results/summary.csv reports balanced accuracy and change from random sampling in percentage points. p05 and p95 are percentiles of paired changes across 200 repeats. They are not population confidence limits. A zero count in the worse column for the random row is by definition.
- results/confusion.csv gives non-zero counts across the repeated predictions. results/recall.csv gives percent correctly identified within each species. The 2,000 predictions per species per scenario reuse specimens.
- results/climate.csv reports Spearman correlations by region and axis, the range across species deletions and trimming a third at either end of corolla length. LOO denotes leaving out one species.
- sensitivity.py adds two post hoc checks. results/climate_subsets.csv includes all sets of 10 out of 15 and 4 out of 6 species. results/shuffled.csv gives 100 training-label permutations per model on each full feature set. These extra 400 fits are separate from the 7,200 main evaluations.
- audit.py reconciles summary statistics, confusion counts and species recall. It also recomputes climate ranks in pandas. No row appeared on both sides of the same split. IDs linking records to an individual plant or sampling site were not available for grouped validation.

## Data and context

1. [Iris, corrected release](https://scikit-learn.org/stable/modules/generated/sklearn.datasets.load_iris.html). Original dimensions in cm. All four measurements entered the model.
2. [Flavia modeldata documentation](https://modeldata.tidymodels.org/reference/leaf_id_flavia.html) and [pinned Rdatasets CSV](https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/1dcc2bf5f955cc1224a3e1307256e1fe86b68dae/csv/modeldata/leaf_id_flavia.csv). Image measurements are not calibrated field sizes. Original labels retained. SHA-256 7f365342574be5aa60e734e10d98b8a7bb249da5e9b0e65f134542c50ad7b715.
3. [Basnett, Krpan and Espíndola, Annals of Botany 135, 125–139 (2025)](https://doi.org/10.1093/aob/mcae046). rhododendron.csv contains species epithet, region, corolla length mean in mm and two regional climate scores transcribed from Table 1. Scores reflect different combinations of variables across regions. This simple rank-based comparison is not a reproduction of the phylogenetically corrected models in the source paper. Correlations can change when species are excluded by length. These results do not show causation.
4. [Daru et al., sampling biases in herbaria](https://pubmed.ncbi.nlm.nih.gov/29083043/). Background for why specimen selection deserves examination.

The source populations and traits differ. Both classification systems were fitted anew on each selection. Compare changes within each dataset, without claiming that the Iris model classifies Flavia images. Sampling by known species is a controlled stress test. Collection bias in nature could follow other rules.
