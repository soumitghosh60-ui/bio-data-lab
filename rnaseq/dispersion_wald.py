#!/usr/bin/env python3
"""RNA-seq flagship, step 3: dispersion and a negative-binomial Wald test.

Step 2 (normalise.py) put the samples on a common scale. A fold change
alone still does not say whether a gene really changed: with two
replicates per group, some fold changes are just replicate noise. This
step attaches uncertainty, from scratch and with the standard library
only, following the model DESeq2/edgeR are built on:

    count ~ NegativeBinomial(mean = size_factor * q,
                             variance = mean + alpha * mean^2)

The extra term alpha (the dispersion) is the whole point. A Poisson
model (alpha = 0) pretends biological replicates vary only by counting
noise, so at counts in the thousands it calls almost everything
significant. Real replicates vary more than that, and alpha measures
how much more.

How alpha is estimated here, honestly and simply:

1. Per group, by method of moments. Within a group, normalised counts
   have mean q and variance q * mean(1/size_factor) + alpha * q^2, so
   the excess of the observed variance over the Poisson part, divided
   by q^2, estimates alpha. Groups whose mean is below 10 normalised
   counts are skipped for that gene: at such means the estimate is
   almost pure noise. That leaves up to six estimates per gene
   (2 cell types x 3 stages, 2 replicates each).
2. A trend across genes: alpha depends on mean expression, so genes
   are binned by base mean. The trend value is a winsorised mean
   (capped at the bin's 95th percentile), not the median -- with one
   degree of freedom per group the alpha estimates are strongly
   right-skewed, their median sits about two-fold below their mean,
   and a median trend would systematically understate dispersion and
   make every test anti-conservative. The report prints both so the
   skew is visible.
3. A gene-wise alpha combining its group estimates with
   precision weights 1 / (alpha_trend + 1/group_mean)^2, then shrunk
   toward the trend with equal weight (up to 6 group estimates against
   a stated prior weight of 6). The weighting matters: weighting by
   mean^2 would let a gene's highest-expression group dominate and
   hide a wildly variable low-expression group, while equal weights
   would let a low-count group dominate instead. This is a stated,
   checkable approximation to what DESeq2 formalises with a
   Cox-Reid adjusted profile likelihood and MAP shrinkage; the report
   shows Poisson, gene-wise-only, trend-only and shrunk answers side
   by side so the effect of the choice is visible, not hidden.

The Wald test for a contrast (group A vs B) is then

    log2FC = log2((mean_A + 0.5) / (mean_B + 0.5))
    Var(log mean_g) ~= mean(1/size_factor) / (n_g * mean_g) + alpha / n_g
    z = log2FC / SE,   p from the normal distribution

The 0.5 pseudocount keeps a gene that is off in one group finite.
P-values here are raw: no multiple-testing correction yet, so the
counts of "p < 0.001" genes below are a comparison of methods, not a
list of discoveries. Benjamini-Hochberg FDR and a shuffled-label
control are the next step.

Usage:

    python3 dispersion_wald.py             # download if needed, then test
    python3 dispersion_wald.py --counts FILE
    python3 dispersion_wald.py --json      # machine-readable report
"""

import argparse
import json
import math
import os
import statistics
import sys

import counts_qc
import normalise

HERE = os.path.dirname(os.path.abspath(__file__))
MIN_BASE_MEAN = 10.0
PRIOR_DF = 6.0
# Mean-expression bins for the dispersion trend (normalised counts).
TREND_BINS = [(10, 30), (30, 100), (100, 300), (300, 1000),
              (1000, 3000), (3000, 10000), (10000, math.inf)]


def group_dispersion_estimates(norm_row, factors, group_indices,
                               min_group_mean=MIN_BASE_MEAN):
    """Per-group method-of-moments alpha estimates: [(group_mean, alpha)].

    Groups with mean below min_group_mean are skipped: there the
    estimate is almost pure noise. Estimates may be negative (replicates
    closer than Poisson noise by chance); clipping is a later, stated
    choice, and how often it happens is itself reported.
    """
    estimates = []
    for idx in group_indices:
        vals = [norm_row[j] for j in idx]
        if len(vals) < 2:
            continue
        mean = sum(vals) / len(vals)
        if mean < min_group_mean:
            continue
        var = sum((v - mean) ** 2 for v in vals) / (len(vals) - 1)
        poisson_part = mean * sum(1.0 / factors[j] for j in idx) / len(idx)
        estimates.append((mean, (var - poisson_part) / mean ** 2))
    return estimates


def combine_dispersion(estimates, alpha_ref=None):
    """Combine per-group alpha estimates into one gene-wise alpha.

    With alpha_ref given, groups are precision-weighted by
    1 / (alpha_ref + 1/group_mean)^2 -- roughly the inverse variance
    of each group's estimate. Without it, plain equal weights (used
    only for the first pass that estimates the trend itself).
    """
    if not estimates:
        return 0.0
    if alpha_ref is None:
        return sum(a for _m, a in estimates) / len(estimates)
    weights = [1.0 / (alpha_ref + 1.0 / mean) ** 2 for mean, _a in estimates]
    return (sum(w * a for w, (_m, a) in zip(weights, estimates))
            / sum(weights))


def dispersion_trend(base_means, alphas):
    """Alpha trend by mean-expression bin: median and winsorised mean.

    The trend value used for shrinkage is the winsorised mean (capped
    at the bin's 95th percentile). The median is reported alongside:
    these estimates are strongly right-skewed, so the median sits
    well below the mean, and using it as the trend would understate
    dispersion for a typical gene.
    """
    trend = []
    for lo, hi in TREND_BINS:
        in_bin = sorted(a for m, a in zip(base_means, alphas) if lo <= m < hi)
        if in_bin:
            cap = in_bin[min(len(in_bin) - 1, int(0.95 * len(in_bin)))]
            winsorised_mean = sum(min(a, cap) for a in in_bin) / len(in_bin)
            median = statistics.median(in_bin)
        else:
            winsorised_mean = median = None
        trend.append({
            "bin_lo": lo,
            "bin_hi": None if math.isinf(hi) else hi,
            "genes": len(in_bin),
            "median_alpha": median,
            "trend_alpha": winsorised_mean,
        })
    return trend


def trend_alpha(base_mean, trend):
    for entry in trend:
        hi = entry["bin_hi"] if entry["bin_hi"] is not None else math.inf
        if entry["bin_lo"] <= base_mean < hi and entry["trend_alpha"] is not None:
            return max(entry["trend_alpha"], 1e-4)
    usable = [e["trend_alpha"] for e in trend if e["trend_alpha"] is not None]
    if not usable:
        raise ValueError("no dispersion trend could be estimated")
    return max(usable[-1], 1e-4)


def shrink_dispersion(alpha_gene, alpha_trend, df, prior_df=PRIOR_DF):
    """Average the clipped gene-wise alpha with its trend value.

    Equal weights here (df = prior_df = 6 on this design): a stated,
    checkable choice, not a fitted posterior. The sensitivity table
    in the report shows what gene-wise-only and trend-only would say.
    """
    return (df * max(alpha_gene, 0.0) + prior_df * alpha_trend) / (df + prior_df)


def normal_log10_p(z):
    """Two-sided normal p-value as log10(p), safe for huge |z|.

    math.erfc underflows to 0.0 around |z| > 27, and real RNA-seq
    contrasts produce z far beyond that, so large |z| uses the
    asymptotic Mills-ratio expansion instead of returning p = 0.
    """
    z = abs(z)
    if z == 0:
        return 0.0
    if z < 8:
        return math.log10(math.erfc(z / math.sqrt(2.0)))
    # log P(Z > z) ~ -z^2/2 - log(z) - log(sqrt(2*pi))
    #                 + log(1 - 1/z^2 + 3/z^4 - 15/z^6)
    series = 1.0 - 1.0 / z ** 2 + 3.0 / z ** 4 - 15.0 / z ** 6
    log_tail = (-z ** 2 / 2.0 - math.log(z) - 0.5 * math.log(2.0 * math.pi)
                + math.log(series))
    return (log_tail + math.log(2.0)) / math.log(10.0)  # two-sided


def wald_test(mean_a, mean_b, factors_a, factors_b, alpha, pseudocount=0.5):
    """Wald test of group A vs B for one gene. Returns (log2fc, se, z, log10p)."""
    a = mean_a + pseudocount
    b = mean_b + pseudocount
    log2fc = math.log2(a / b)
    var_log = (
        (sum(1.0 / s for s in factors_a) / len(factors_a)) / (len(factors_a) * a)
        + alpha / len(factors_a)
        + (sum(1.0 / s for s in factors_b) / len(factors_b)) / (len(factors_b) * b)
        + alpha / len(factors_b)
    )
    se = math.sqrt(var_log) / math.log(2.0)
    z = log2fc / se if se > 0 else 0.0
    return log2fc, se, z, normal_log10_p(z)


def run(counts_path, metadata_path):
    metadata = counts_qc.load_metadata(metadata_path)
    gene_ids, _lengths, columns, counts = counts_qc.parse_counts(counts_path)
    expected = [r["original_column"] for r in metadata]
    if columns != expected:
        raise ValueError("count columns do not match sample_metadata.csv order")

    factors, _used = normalise.median_of_ratios_factors(counts)
    norm = normalise.normalised(counts, factors)

    groups = {}
    for i, m in enumerate(metadata):
        groups.setdefault((m["cell_type"], m["stage"]), []).append(i)
    group_indices = list(groups.values())

    genes = []
    for gid, norm_row in zip(gene_ids, norm):
        base_mean = sum(norm_row) / len(norm_row)
        if base_mean < MIN_BASE_MEAN:
            continue
        estimates = group_dispersion_estimates(norm_row, factors, group_indices)
        genes.append({"gene": gid, "base_mean": base_mean,
                      "estimates": estimates, "df": len(estimates),
                      "norm": norm_row})

    # First pass (equal weights) estimates the trend; the trend then
    # supplies the reference alpha for precision weighting and the
    # shrinkage target.
    trend = dispersion_trend(
        [g["base_mean"] for g in genes],
        [combine_dispersion(g["estimates"]) for g in genes])
    for g in genes:
        g["alpha_trend"] = trend_alpha(g["base_mean"], trend)
        g["alpha_gene"] = combine_dispersion(g["estimates"], g["alpha_trend"])
        g["alpha_shrunk"] = shrink_dispersion(g["alpha_gene"],
                                              g["alpha_trend"], g["df"])

    def contrast(idx_a, idx_b):
        methods = {"poisson": 0.0, "gene_wise": None,
                   "trend_only": None, "shrunk": None}
        results = {name: [] for name in methods}
        for g in genes:
            mean_a = sum(g["norm"][j] for j in idx_a) / len(idx_a)
            mean_b = sum(g["norm"][j] for j in idx_b) / len(idx_b)
            alphas = {"poisson": 0.0,
                      "gene_wise": max(g["alpha_gene"], 0.0),
                      "trend_only": g["alpha_trend"],
                      "shrunk": g["alpha_shrunk"]}
            for name, alpha in alphas.items():
                log2fc, se, z, log10p = wald_test(
                    mean_a, mean_b,
                    [factors[j] for j in idx_a], [factors[j] for j in idx_b],
                    alpha)
                results[name].append({
                    "gene": g["gene"], "base_mean": g["base_mean"],
                    "log2fc": log2fc, "se": se, "z": z, "log10p": log10p,
                })
        summary = {}
        for name, rows in results.items():
            summary[name] = {
                "p_lt_0.001": sum(1 for r in rows if r["log10p"] < -3),
                "abs_log2fc_gt1_and_p_lt_0.001": sum(
                    1 for r in rows if abs(r["log2fc"]) > 1 and r["log10p"] < -3),
            }
        top = sorted(results["shrunk"], key=lambda r: r["log10p"])[:5]
        return summary, [{
            "gene": r["gene"],
            "base_mean": round(r["base_mean"], 1),
            "log2fc": round(r["log2fc"], 2),
            "minus_log10p": round(-r["log10p"], 1),
        } for r in top]

    contrasts = {}
    for name, (cell, stage_a, stage_b) in {
        "luminal_lactating_vs_virgin": ("luminal", "lactating_2d", "virgin"),
        "basal_lactating_vs_virgin": ("basal", "lactating_2d", "virgin"),
    }.items():
        summary, top = contrast(groups[(cell, stage_a)], groups[(cell, stage_b)])
        contrasts[name] = {"methods": summary, "top_genes_shrunk": top}

    alphas = [g["alpha_gene"] for g in genes]
    return {
        "source": "GEO GSE60450 (Fu et al., Nat Cell Biol 2015)",
        "genes_total": len(gene_ids),
        "genes_tested_base_mean_ge_10": len(genes),
        "max_groups_per_gene": max((g["df"] for g in genes), default=0),
        "prior_df": PRIOR_DF,
        "gene_wise_alpha": {
            "median": round(statistics.median(alphas), 4),
            "pct_at_or_below_zero": round(
                100.0 * sum(1 for a in alphas if a <= 0) / len(alphas), 2),
        },
        "dispersion_trend": [
            {**e,
             "median_alpha": (round(e["median_alpha"], 4)
                              if e["median_alpha"] is not None else None),
             "trend_alpha": (round(e["trend_alpha"], 4)
                             if e["trend_alpha"] is not None else None)}
            for e in trend
        ],
        "contrasts": contrasts,
        "note": "Raw p-values only; no FDR correction yet (next step).",
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--counts", help="local counts .txt.gz (default: download "
                                     "from GEO into this folder)")
    ap.add_argument("--metadata", default=os.path.join(HERE, "sample_metadata.csv"))
    ap.add_argument("--json", action="store_true", help="print JSON report")
    ap.add_argument("--skip-md5", action="store_true",
                    help="do not stop on MD5 mismatch (e.g. GEO re-deposited)")
    args = ap.parse_args(argv)

    counts_path = args.counts or counts_qc.fetch(os.path.join(HERE, counts_qc.FILENAME))
    digest = counts_qc.md5_of(counts_path)
    if digest != counts_qc.EXPECTED_MD5 and not args.skip_md5:
        print(f"MD5 mismatch: got {digest}, expected {counts_qc.EXPECTED_MD5}. "
              "Stopping; see counts_qc.py.", file=sys.stderr)
        return 1

    report = run(counts_path, args.metadata)
    if args.json:
        print(json.dumps(report, indent=2))
        return 0

    print(report["source"])
    print(f"{report['genes_tested_base_mean_ge_10']:,} of "
          f"{report['genes_total']:,} genes tested (base mean >= 10 "
          "normalised counts)")
    ga = report["gene_wise_alpha"]
    print(f"gene-wise dispersion: median alpha {ga['median']:.4f}, "
          f"{ga['pct_at_or_below_zero']:.1f}% of estimates at or below "
          f"zero (up to {report['max_groups_per_gene']} group estimates "
          "per gene -- that noise is why genes borrow strength)\n")
    print("dispersion trend by mean expression "
          "(median vs winsorised-mean trend):")
    for e in report["dispersion_trend"]:
        hi = f"{e['bin_hi']:,}" if e["bin_hi"] is not None else "inf"
        print(f"  base mean {e['bin_lo']:>6,} - {hi:>6}: "
              f"{e['genes']:>6,} genes, median alpha {e['median_alpha']:.4f}, "
              f"trend alpha {e['trend_alpha']:.4f}")
    for name, data in report["contrasts"].items():
        print(f"\n{name.replace('_', ' ')} (raw p, no FDR yet)")
        print(f"  {'method':<12} {'p<0.001':>9} {'|log2FC|>1 & p<0.001':>22}")
        for method, stats in data["methods"].items():
            print(f"  {method:<12} {stats['p_lt_0.001']:>9,} "
                  f"{stats['abs_log2fc_gt1_and_p_lt_0.001']:>22,}")
        def fmt_p(value):
            # Beyond this the exact tail is model extrapolation, not
            # evidence; ranking genes by it would be meaningless.
            return ">300" if value > 300 else f"{value:.0f}"
        top = ", ".join(
            f"{t['gene']} (log2FC {t['log2fc']:+.2f}, "
            f"-log10p {fmt_p(t['minus_log10p'])})"
            for t in data["top_genes_shrunk"])
        print(f"  top genes by p (shrunk alpha, Entrez IDs): {top}")
    print("\nReading: Poisson (alpha = 0) calls far more genes than any "
          "negative-\nbinomial variant, because it pretends replicates "
          "vary only by counting\nnoise. Gene-wise, trend-only and shrunk "
          "alphas land close together, so\nthe conclusion does not hinge "
          "on the shrinkage choice. These are raw\np-values across "
          "thousands of genes -- FDR control and a shuffled-label\n"
          "control come next, before any gene is called a discovery.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
