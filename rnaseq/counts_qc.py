#!/usr/bin/env python3
"""RNA-seq flagship, step 1: fetch and QC a real public count matrix.

Data: GEO series GSE60450 (Fu et al., Nat Cell Biol 2015) -- luminal and
basal cells from the mouse mammary gland at virgin, pregnant (18.5 d) and
lactating (2 d) stages, 2 biological replicates per group, 12 samples.
The gene-wise counts file is deposited in the public GEO archive; this
script downloads it from NCBI (or reuses a local copy), verifies its MD5
against the copy this project was built with, and checks the matrix
before any differential-expression work:

- strict parsing: unique Entrez gene IDs, non-negative integer counts
- sample columns matched against sample_metadata.csv (no silent reorder)
- per-sample library size, detected genes, and composition (the share of
  the library taken by the top 10 genes -- the number that later decides
  why library-size normalisation is not enough)

Standard library only. Usage:

    python3 counts_qc.py                 # download if needed, then QC
    python3 counts_qc.py --counts FILE   # QC a local .txt.gz copy
    python3 counts_qc.py --json          # machine-readable report
"""

import argparse
import csv
import gzip
import hashlib
import json
import os
import sys
import urllib.request

GEO_URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE60nnn/GSE60450/suppl/"
           "GSE60450_Lactation-GenewiseCounts.txt.gz")
FILENAME = "GSE60450_Lactation-GenewiseCounts.txt.gz"
# MD5 of the file as downloaded from GEO for this project (2026-12-29).
# GEO does not publish a checksum for this supplementary file, so this is
# a recorded observation, not an archive guarantee: a mismatch means the
# file changed or the download is corrupt, and either way we stop.
EXPECTED_MD5 = "5c33ed8e02fbb6e79ff11cf24cdef4fb"

HERE = os.path.dirname(os.path.abspath(__file__))


def md5_of(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(dest):
    """Download the GEO counts file to dest unless it is already there."""
    if os.path.exists(dest):
        return dest
    req = urllib.request.Request(GEO_URL, headers={"User-Agent": "bio-data-lab"})
    tmp = dest + ".part"
    with urllib.request.urlopen(req, timeout=120) as resp, open(tmp, "wb") as out:
        while True:
            chunk = resp.read(1 << 20)
            if not chunk:
                break
            out.write(chunk)
    os.replace(tmp, dest)
    return dest


def load_metadata(path):
    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    for r in rows:
        for key in ("sample", "geo_accession", "cell_type", "stage", "lane",
                    "original_column"):
            if not r.get(key):
                raise ValueError(f"metadata row missing {key}: {r}")
    return rows


def parse_counts(path):
    """Return (gene_ids, lengths, sample_columns, counts[gene][sample])."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        if header[:2] != ["EntrezGeneID", "Length"] or len(header) < 3:
            raise ValueError(f"unexpected header: {header[:4]}")
        columns = header[2:]
        gene_ids, lengths, counts = [], [], []
        seen = set()
        for lineno, line in enumerate(fh, start=2):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(header):
                raise ValueError(f"line {lineno}: {len(fields)} fields, "
                                 f"expected {len(header)}")
            gene = fields[0]
            if gene in seen:
                raise ValueError(f"line {lineno}: duplicate gene ID {gene}")
            seen.add(gene)
            gene_ids.append(gene)
            lengths.append(int(fields[1]))
            row = []
            for value in fields[2:]:
                n = int(value)  # raises on floats/text: counts are integers
                if n < 0:
                    raise ValueError(f"line {lineno}: negative count {n}")
                row.append(n)
            counts.append(row)
    if not gene_ids:
        raise ValueError("no gene rows")
    return gene_ids, lengths, columns, counts


def sample_qc(counts, n_samples):
    """Per-sample library size, detection and top-10 composition share."""
    report = []
    for j in range(n_samples):
        column = [row[j] for row in counts]
        library = sum(column)
        detected = sum(1 for n in column if n > 0)
        detected10 = sum(1 for n in column if n >= 10)
        top10 = sum(sorted(column, reverse=True)[:10])
        report.append({
            "library_size": library,
            "genes_detected_gt0": detected,
            "genes_detected_ge10": detected10,
            "top10_share_pct": round(100.0 * top10 / library, 2) if library else 0.0,
        })
    return report


def run(counts_path, metadata_path):
    metadata = load_metadata(metadata_path)
    gene_ids, lengths, columns, counts = parse_counts(counts_path)

    expected = [r["original_column"] for r in metadata]
    if columns != expected:
        raise ValueError("count columns do not match sample_metadata.csv "
                         f"order:\n  file: {columns}\n  meta: {expected}")

    qc = sample_qc(counts, len(columns))
    samples = []
    for meta, stats in zip(metadata, qc):
        samples.append({**{k: meta[k] for k in
                           ("sample", "geo_accession", "cell_type", "stage", "lane")},
                        **stats})

    all_zero = sum(1 for row in counts if not any(row))
    return {
        "source": "GEO GSE60450 (Fu et al., Nat Cell Biol 2015)",
        "file": os.path.basename(counts_path),
        "md5": md5_of(counts_path),
        "genes": len(gene_ids),
        "samples": len(columns),
        "genes_all_zero": all_zero,
        "gene_length_bp": {"min": min(lengths), "max": max(lengths)},
        "per_sample": samples,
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

    counts_path = args.counts or fetch(os.path.join(HERE, FILENAME))
    digest = md5_of(counts_path)
    if digest != EXPECTED_MD5 and not args.skip_md5:
        print(f"MD5 mismatch: got {digest}, expected {EXPECTED_MD5}. "
              "The file changed or the download is corrupt; stopping. "
              "Re-run with --skip-md5 only if you have checked why.",
              file=sys.stderr)
        return 1

    report = run(counts_path, args.metadata)
    if args.json:
        print(json.dumps(report, indent=2))
        return 0

    print(f"{report['source']}")
    print(f"file {report['file']}  md5 {report['md5']}")
    print(f"{report['genes']:,} genes x {report['samples']} samples; "
          f"{report['genes_all_zero']:,} genes are zero in every sample")
    print(f"\n{'sample':<9} {'group':<22} {'library':>10} {'>0':>7} "
          f"{'>=10':>7} {'top10 %':>8}")
    for s in report["per_sample"]:
        group = f"{s['cell_type']}/{s['stage']}"
        print(f"{s['sample']:<9} {group:<22} {s['library_size']:>10,} "
              f"{s['genes_detected_gt0']:>7,} {s['genes_detected_ge10']:>7,} "
              f"{s['top10_share_pct']:>8.2f}")
    print("\nNote: lane is confounded with cell type in this design "
          "(luminal = L001, basal = L002), so luminal-vs-basal "
          "comparisons cannot separate biology from lane. Stage "
          "comparisons within a cell type are not affected.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
