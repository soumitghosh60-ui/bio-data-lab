#!/usr/bin/env python3
"""RNA-seq flagship, step 2: normalisation, and why library size is not enough.

Step 1 (counts_qc.py) showed the trap in GEO GSE60450: library sizes are
even (20.0-24.7M reads) but composition is not -- in lactating luminal
samples the top 10 genes take 53-54% of the library, versus about 6% in
virgin samples. Sequencing reads are a fixed-size pie: when milk-protein
genes switch on and take half the pie, every other gene's slice shrinks
even if its true expression never changed. Scaling by library size alone
therefore manufactures apparent down-regulation across the whole genome.

This script implements, from scratch and with the standard library only:

- library-size factors (the naive baseline): each sample's total count,
  centred so the geometric mean factor is 1;
- median-of-ratios size factors (Anders & Huber 2010, the DESeq2 method):
  for each gene positive in every sample, take its geometric mean across
  samples; a sample's factor is the median ratio of its counts to those
  geometric means. The median gene -- not the total -- sets the scale, so
  a minority of huge genes cannot drag it.

Then it checks the two methods against each other on the real data. The
diagnostic: for a stage contrast within a cell type, the median gene's
log2 fold change should sit near 0 if normalisation worked (the working
assumption of the method is that most genes do not change; if that
assumption fails, no scaling method can rescue the comparison, and the
README says so). Basal cells, whose composition barely moves between
stages, act as the built-in control: there, both methods should agree.

Usage:

    python3 normalise.py                 # download if needed, then compare
    python3 normalise.py --counts FILE   # use a local .txt.gz copy
    python3 normalise.py --json          # machine-readable report
"""

import argparse
import json
import math
import os
import statistics
import sys

import counts_qc

HERE = os.path.dirname(os.path.abspath(__file__))


def library_size_factors(counts):
    """Naive baseline: total-count scaling, geometric-mean centred to 1."""
    n_samples = len(counts[0])
    libraries = [sum(row[j] for row in counts) for j in range(n_samples)]
    if any(lib == 0 for lib in libraries):
        raise ValueError("a sample has zero total counts")
    centre = math.exp(sum(math.log(lib) for lib in libraries) / n_samples)
    return [lib / centre for lib in libraries]


def median_of_ratios_factors(counts):
    """DESeq2-style size factors. Returns (factors, n_genes_used).

    Only genes positive in every sample can form a ratio (a single zero
    makes the geometric mean zero). That exclusion is stated, counted and
    reported rather than patched over: with 12 samples it still leaves
    well over ten thousand genes to take a median over.
    """
    n_samples = len(counts[0])
    ratios = [[] for _ in range(n_samples)]
    used = 0
    for row in counts:
        if any(n == 0 for n in row):
            continue
        used += 1
        geo_mean = math.exp(sum(math.log(n) for n in row) / n_samples)
        for j, n in enumerate(row):
            ratios[j].append(n / geo_mean)
    if used == 0:
        raise ValueError("no gene is positive in every sample")
    return [statistics.median(r) for r in ratios], used


def normalised(counts, factors):
    return [[n / factors[j] for j, n in enumerate(row)] for row in counts]


def contrast_log2fc(norm_counts, counts, idx_a, idx_b, min_mean_raw=10.0):
    """Per-gene log2 fold change (group A vs B) of mean normalised counts.

    Genes enter only if their mean raw count reaches min_mean_raw in at
    least one group -- below that, a fold change is mostly counting
    noise. A 0.5 pseudocount on the normalised mean keeps a gene that is
    off in one group finite instead of infinite.
    """
    out = []
    for norm_row, raw_row in zip(norm_counts, counts):
        raw_a = sum(raw_row[j] for j in idx_a) / len(idx_a)
        raw_b = sum(raw_row[j] for j in idx_b) / len(idx_b)
        if max(raw_a, raw_b) < min_mean_raw:
            continue
        mean_a = sum(norm_row[j] for j in idx_a) / len(idx_a)
        mean_b = sum(norm_row[j] for j in idx_b) / len(idx_b)
        out.append(math.log2((mean_a + 0.5) / (mean_b + 0.5)))
    return out


def summarise_contrast(log2fcs):
    return {
        "genes": len(log2fcs),
        "median_log2fc": round(statistics.median(log2fcs), 3),
        "pct_abs_log2fc_gt1": round(
            100.0 * sum(1 for x in log2fcs if abs(x) > 1) / len(log2fcs), 2),
        "pct_log2fc_lt_minus1": round(
            100.0 * sum(1 for x in log2fcs if x < -1) / len(log2fcs), 2),
    }


def run(counts_path, metadata_path):
    metadata = counts_qc.load_metadata(metadata_path)
    gene_ids, _lengths, columns, counts = counts_qc.parse_counts(counts_path)
    expected = [r["original_column"] for r in metadata]
    if columns != expected:
        raise ValueError("count columns do not match sample_metadata.csv order")

    lib_factors = library_size_factors(counts)
    mor_factors, genes_used = median_of_ratios_factors(counts)
    methods = {
        "none": [1.0] * len(columns),
        "library_size": lib_factors,
        "median_of_ratios": mor_factors,
    }

    samples = []
    for meta, lib_f, mor_f in zip(metadata, lib_factors, mor_factors):
        samples.append({
            "sample": meta["sample"],
            "group": f"{meta['cell_type']}/{meta['stage']}",
            "library_factor": round(lib_f, 4),
            "median_of_ratios_factor": round(mor_f, 4),
            "mor_over_library": round(mor_f / lib_f, 4),
        })

    def group_idx(cell_type, stage):
        return [i for i, m in enumerate(metadata)
                if m["cell_type"] == cell_type and m["stage"] == stage]

    contrasts = {}
    for name, (cell, stage_a, stage_b) in {
        "luminal_lactating_vs_virgin": ("luminal", "lactating_2d", "virgin"),
        "basal_lactating_vs_virgin": ("basal", "lactating_2d", "virgin"),
    }.items():
        idx_a, idx_b = group_idx(cell, stage_a), group_idx(cell, stage_b)
        contrasts[name] = {
            method: summarise_contrast(contrast_log2fc(
                normalised(counts, factors), counts, idx_a, idx_b))
            for method, factors in methods.items()
        }

    return {
        "source": "GEO GSE60450 (Fu et al., Nat Cell Biol 2015)",
        "genes": len(gene_ids),
        "genes_used_for_median_of_ratios": genes_used,
        "per_sample": samples,
        "contrasts": contrasts,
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

    print(f"{report['source']}")
    print(f"{report['genes']:,} genes; {report['genes_used_for_median_of_ratios']:,} "
          "positive in every sample and used for median-of-ratios\n")
    print(f"{'sample':<9} {'group':<22} {'library':>8} {'med-ratio':>10} {'ratio':>7}")
    for s in report["per_sample"]:
        print(f"{s['sample']:<9} {s['group']:<22} {s['library_factor']:>8.3f} "
              f"{s['median_of_ratios_factor']:>10.3f} {s['mor_over_library']:>7.3f}")
    for name, methods in report["contrasts"].items():
        print(f"\n{name.replace('_', ' ')} "
              f"({methods['none']['genes']:,} genes, mean raw count >= 10 "
              "in a group)")
        print(f"  {'method':<18} {'median log2FC':>14} {'|log2FC|>1':>11} "
              f"{'log2FC<-1':>10}")
        for method, stats in methods.items():
            print(f"  {method:<18} {stats['median_log2fc']:>14.3f} "
                  f"{stats['pct_abs_log2fc_gt1']:>10.2f}% "
                  f"{stats['pct_log2fc_lt_minus1']:>9.2f}%")
    print("\nReading: if normalisation worked, the median gene's log2FC "
          "sits near 0.\nLibrary-size scaling leaves the lactating luminal "
          "contrast shifted down;\nmedian-of-ratios centres it. In basal "
          "cells, where composition barely\nmoves, the two methods agree "
          "-- the control that says the shift is\ncomposition, not biology "
          "or a bug.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
