# Selective omission of short petals in the Iris dataset

**An exact sensitivity analysis of seven boundary records**  
Exploratory research report · 28 December 2026 · Version 1.0 · No peer review

[Python analysis](iris_selection.py) · [Reproduction instructions](#reproduce-the-analysis) · [Sources](#sources)

## Question and result

How sensitive is the association between sepal width and petal length to a rule that excludes flowers with short petals?

Across 150 flowers, Pearson’s *r* is −0.4284. Retaining only flowers with petals at least 17 mm long leaves 106 observations and a correlation close to zero (+0.0286). Seven more flowers have exactly 16 mm petals. **Putting back any three of these seven restores a negative correlation.** Two additions are sometimes enough, but two of the 21 possible pairs still leave a positive correlation.

![Negative correlations occur in 4 of 7 single additions, 19 of 21 pairs, and all combinations of three or more.](readmission.svg)

This result concerns the sign of a weak association near a selected boundary. The cutoff is an analytical choice. It has no established biological meaning.

## Background

Xu, Brown and Grant [1] described the reversal between the pooled and species-specific correlations in Iris. In the corrected data [2], the correlations are positive within setosa (+0.178), versicolor (+0.561) and virginica (+0.401). Setosa has relatively wide sepals and short petals on average, so reducing its representation changes the pooled relationship.

Botanical collections can overrepresent some flowering stages [3]. That motivates a hypothetical selection exercise. There is no evidence here that collectors actually applied a petal-length filter. The specific question about the seven tied records extends the familiar example. A targeted literature search did not establish publication priority.

## Data and design

The script uses the corrected Fisher–Anderson Iris data distributed by scikit-learn, with 50 records per species [2, 4]. It converts the two recorded dimensions from centimetres to integer millimetres. No observations were collected for this study.

1. Retain flowers whose petal length meets each integer minimum from 10 to 20 mm inclusive. Calculate Pearson’s *r* on the retained records. The 16–17 mm comparison was selected **after** examining this sweep.
2. Keep the 106 records at or above 17 mm fixed. Add back each of the 128 subsets of the seven 16 mm records, including the empty set. Records with identical measurements count separately.
3. For a size-only comparison, draw 10,000 uniform subsets of 106 from all 150 records, without replacement within each draw. Use NumPy’s default random generator and seed 20261228.
4. For a composition-matched comparison, keep all 100 versicolor and virginica records and enumerate every choice of six of the 50 setosa records. Compute the sign using the integer numerator of Pearson’s correlation, `n × sum(xy) − sum(x) × sum(y)`. A separate enumeration using online centred covariances reproduced the sign counts.
5. Remove each retained flower once from the 17 mm subset and recalculate the correlation.

## Results

| Minimum petal length | Setosa retained | Total retained | Pearson r |
| --- | ---: | ---: | ---: |
| 10 mm (all) | 50 | 150 | −0.4284 |
| 15 mm | 26 | 126 | −0.3678 |
| 16 mm | 13 | 113 | −0.1394 |
| 17 mm | 6 | 106 | +0.0286 |
| 18 mm | 2 | 102 | +0.3069 |
| 20 mm | 0 | 100 | +0.5198 |

All seven boundary records are setosa. Their sepal widths are 30, 31, 32, 34, 34, 35 and 38 mm. The full cutoff sweep is printed by the script.

| Flowers added back | Negative / total | Minimum r | Maximum r |
| ---: | ---: | ---: | ---: |
| 0 | 0 / 1 | +0.0286 | +0.0286 |
| 1 | 4 / 7 | −0.0346 | +0.0213 |
| 2 | 19 / 21 | −0.0709 | +0.0080 |
| 3 | 35 / 35 | −0.0978 | −0.0108 |
| 4 | 35 / 35 | −0.1223 | −0.0403 |
| 5 | 21 / 21 | −0.1339 | −0.0672 |
| 6 | 7 / 7 | −0.1394 | −0.0974 |
| 7 | 1 / 1 | −0.1394 | −0.1394 |

**Size alone.** All 10,000 random subsets had negative correlations. The median was −0.4271 and the middle 95% ranged from −0.5167 to −0.3444. This describes the simulated draws. It is not a population confidence interval.

**Species composition.** Of 15,890,700 matched subsets, 14,005,118 (88.13%) produced positive correlations and 1,885,582 produced negative ones. None were zero. The 17 mm result was at approximately the 22.76th percentile of this distribution. A positive sign was common at this species mix even without a length filter.

**Single-record sensitivity.** Removing one flower at a time from the 106 gave correlations ranging from −0.0141 to +0.1082. Two deletions gave a negative result.

## Interpretation and limits

Sample composition offers a plausible explanation for the sign change in this finite dataset. A field study could record which specimens are skipped and compare plots within species before estimating a pooled association. These data cannot establish a real collector preference, a developmental mechanism or an ecological threshold. The matched subsets overlap and their counts are descriptive, not independent replications. Independent validation would require a new sample and a selection rule chosen before measuring the flowers.

## Reproduce the analysis

Use Python 3.12 in a fresh virtual environment. From this directory run

```bash
python -m pip install numpy==2.3.5 scikit-learn==1.8.0
python iris_selection.py
```

The script uses the bundled data, checks the results of the boundary calculations against NumPy, and prints the cutoff sweep, subset ranges and control counts. The exhaustive calculation is batched to limit memory use.

## Sources

1. Xu C, Brown SM, Grant C (2018). [Detecting Simpson’s Paradox](https://cdn.aaai.org/ocs/17641/17641-77733-1-PB.pdf), FLAIRS-31, Table 3.
2. scikit-learn. [Iris dataset and correction history](https://scikit-learn.org/stable/modules/generated/sklearn.datasets.load_iris.html).
3. Panchen ZA et al. (2019). [Patterns and biases in an Arctic herbarium specimen collection](https://doi.org/10.1002/aps3.1229). Applications in Plant Sciences.
4. Fisher RA (1936). [The use of multiple measurements in taxonomic problems](https://sci2s.ugr.es/keel/pdf/algorithm/articulo/fisher1936.pdf). Annals of Eugenics 7, 179–188.

## Contributions

The project owner selected the topic following discussion of an earlier Iris visualisation in Bio Data Lab. OpenAI ChatGPT developed the detailed design, wrote and ran the code, checked the calculations and drafted the text and figure. Independent human review is pending.
