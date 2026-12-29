"""Tests for bioqc. Run with:  python -m unittest test_bioqc -v
(also pytest-compatible:  pytest test_bioqc.py)
"""

import math
import tempfile
import unittest
from pathlib import Path

from bioqc import (
    FastqError,
    FastqRecord,
    adapter_content,
    base_content_by_position,
    duplication_levels,
    find_adapter,
    gc_distribution,
    gc_normality,
    kmer_enrichment,
    length_distribution,
    mean_q_distribution,
    parse_fastq,
    parse_tile_coordinates,
    per_tile_quality,
    summarise,
)

EXAMPLE = Path(__file__).with_name("example.fastq")
ADAPTER_EXAMPLE = Path(__file__).with_name("adapter_example.fastq")
DUPLICATION_EXAMPLE = Path(__file__).with_name("duplication_example.fastq")
DISTRIBUTION_EXAMPLE = Path(__file__).with_name("distribution_example.fastq")
BASE_CONTENT_EXAMPLE = Path(__file__).with_name("base_content_example.fastq")
KMER_EXAMPLE = Path(__file__).with_name("kmer_example.fastq")
TILE_EXAMPLE = Path(__file__).with_name("tile_example.fastq")


class TestPhred(unittest.TestCase):
    def test_phred_plus_33_decoding(self):
        record = FastqRecord("r", "ACGT", "!5?I")
        self.assertEqual(record.phred, [0, 20, 30, 40])
        self.assertEqual(record.mean_q, 22.5)

    def test_gc_ignores_n_bases(self):
        record = FastqRecord("r", "GCATNN", "IIIIII")
        self.assertEqual(record.gc_fraction, 0.5)


class TestExampleFile(unittest.TestCase):
    def setUp(self):
        self.records = parse_fastq(EXAMPLE)
        self.summary = summarise(self.records)

    def test_six_reads_of_20_bp(self):
        self.assertEqual(self.summary["reads"], 6)
        self.assertEqual(self.summary["total_bases"], 120)
        self.assertEqual(self.summary["read_length_mean"], 20.0)

    def test_only_the_low_quality_read_is_flagged(self):
        self.assertEqual(self.summary["low_quality_read_names"], ["read3_low_quality"])

    def test_borderline_q20_read_is_not_below_q20(self):
        # read6 is exactly Q20 everywhere: "below 20" must not flag it.
        self.assertNotIn("read6_borderline_with_Ns", self.summary["low_quality_read_names"])

    def test_quality_decays_toward_the_tail(self):
        by_pos = self.summary["mean_q_by_position"]
        self.assertGreater(by_pos[0], by_pos[-1])

    def test_gc_and_n_percent(self):
        # 4 ACGT-repeat reads (50% GC) + 1 all-GC read + 1 read with 3 Ns.
        self.assertAlmostEqual(self.summary["gc_percent"], 58.12, places=2)
        self.assertAlmostEqual(self.summary["n_percent"], 2.5, places=2)


class TestAdapterContent(unittest.TestCase):
    def test_full_adapter_found_with_position(self):
        hit = find_adapter("ACGTACGTAGATCGGAAGAG", "AGATCGGAAGAG")
        self.assertEqual(
            hit, {"kind": "full", "position": 9, "matched_bases": 12}
        )

    def test_partial_tail_at_read_end(self):
        # Insert shorter than the read: only the first 8 adapter
        # bases were sequenced, sitting exactly at the 3' end.
        hit = find_adapter("TTTTCCCCAGATCGGA", "AGATCGGAAGAG")
        self.assertEqual(
            hit, {"kind": "partial_tail", "position": 9, "matched_bases": 8}
        )

    def test_seven_base_tail_is_below_the_default_threshold(self):
        self.assertIsNone(find_adapter("AAAACCCCAGATCGG", "AGATCGGAAGAG"))
        # ...but it is found if the caller lowers the threshold to 7.
        hit = find_adapter("AAAACCCCAGATCGG", "AGATCGGAAGAG", min_match=7)
        self.assertEqual(hit["matched_bases"], 7)

    def test_partial_match_must_be_at_the_end(self):
        # Adapter prefix in the middle of a read is not adapter
        # read-through; only a tail match counts as partial.
        self.assertIsNone(find_adapter("AGATCGGAACGTACGT", "AGATCGGAAGAG"))

    def test_adapter_example_file_percentages(self):
        # Synthetic file: 1 full + 1 partial universal, 1 full
        # Nextera, 1 too-short 7 bp tail, 2 clean reads.
        content = adapter_content(parse_fastq(ADAPTER_EXAMPLE))
        universal = content["illumina_universal"]
        self.assertEqual(universal["reads_with_adapter"], 2)
        self.assertEqual(universal["percent_of_reads"], 33.33)
        self.assertEqual(universal["full_matches"], 1)
        self.assertEqual(universal["partial_tail_matches"], 1)
        self.assertEqual(content["nextera_transposase"]["percent_of_reads"], 16.67)
        self.assertEqual(
            content["illumina_small_rna_3prime"]["percent_of_reads"], 0.0
        )

    def test_clean_example_file_has_no_adapter(self):
        content = adapter_content(parse_fastq(EXAMPLE))
        for stats in content.values():
            self.assertEqual(stats["reads_with_adapter"], 0)

    def test_invalid_adapter_rejected(self):
        with self.assertRaises(ValueError):
            find_adapter("ACGTACGT", "AGATCX")

    def test_truseq_adapter_dimer_read_from_real_data(self):
        # Day 22, ENA run ERR969284: the most-duplicated read in the
        # file (30 copies) was an adapter-dimer read starting one
        # base into the universal adapter. The universal seed misses
        # it; the TruSeq seed catches it at position 1.
        read = (
            "GATCGGAAGAGCACACGTCTGAACTCCAGTCACTGCTGCTGATCTCGTATGCCGT"
            "CTTCTGCTTGAAAAAAAAAAGGGGG"
        )
        self.assertIsNone(find_adapter(read, "AGATCGGAAGAG"))
        hit = find_adapter(read, "GATCGGAAGAGC")
        self.assertEqual(hit["kind"], "full")
        self.assertEqual(hit["position"], 1)


class TestDuplicationLevels(unittest.TestCase):
    def setUp(self):
        # Synthetic file: A x4, B x3, C x2, a one-base-off copy of A,
        # and two unique reads -- 12 reads, 6 unique sequences.
        self.records = parse_fastq(DUPLICATION_EXAMPLE)
        self.levels = duplication_levels(self.records)

    def test_hand_checked_counts(self):
        self.assertEqual(self.levels["unique_sequences"], 6)
        self.assertEqual(self.levels["extra_copies"], 6)
        self.assertEqual(self.levels["percent_duplicate_reads"], 50.0)
        self.assertEqual(self.levels["max_copies"], 4)

    def test_two_percentages_are_different_numbers(self):
        # Extra copies beyond the first: 6/12. Every read belonging to
        # a repeated sequence, first copies included: 9/12.
        self.assertEqual(
            self.levels["percent_reads_in_duplicated_sequences"], 75.0
        )

    def test_one_base_difference_is_not_a_duplicate(self):
        # The near-copy of A differs in its last base, so exact
        # matching counts it as unique -- duplication is understated
        # whenever a sequencing error lands in a copied read.
        top = self.levels["top_duplicated_sequences"]
        self.assertEqual([entry["copies"] for entry in top], [4, 3, 2])

    def test_prefix_comparison_catches_the_near_copy(self):
        # Comparing only the first 19 bases, the near-copy joins A:
        # 5 unique sequences, 7 extra copies, max 5 copies.
        levels = duplication_levels(self.records, prefix_length=19)
        self.assertEqual(levels["unique_sequences"], 5)
        self.assertEqual(levels["percent_duplicate_reads"], 58.33)
        self.assertEqual(levels["max_copies"], 5)

    def test_distribution_buckets_sum_to_all_reads(self):
        distribution = self.levels["distribution"]
        self.assertEqual(sum(b["reads"] for b in distribution), 12)
        by_level = {b["duplication_level"]: b for b in distribution}
        self.assertEqual(by_level["1"]["reads"], 3)
        self.assertEqual(by_level["4"]["percent_of_reads"], 33.33)
        self.assertEqual(by_level["10000+"]["reads"], 0)

    def test_case_and_quality_do_not_matter(self):
        records = [
            FastqRecord("r1", "ACGTACGT", "IIIIIIII"),
            FastqRecord("r2", "acgtacgt", "55555555"),
            FastqRecord("r3", "TTTTGGGG", "IIIIIIII"),
        ]
        levels = duplication_levels(records)
        self.assertEqual(levels["unique_sequences"], 2)
        self.assertEqual(levels["percent_duplicate_reads"], 33.33)

    def test_negative_prefix_rejected(self):
        with self.assertRaises(ValueError):
            duplication_levels(self.records, prefix_length=-1)

    def test_summary_includes_duplication(self):
        summary = summarise(self.records)
        self.assertEqual(summary["duplication"]["unique_sequences"], 6)


class TestDistributions(unittest.TestCase):
    def setUp(self):
        # Synthetic file: 5 AT-rich reads at 20% GC, 5 GC-rich at 80%,
        # 2 short reads at 50% -- mean GC is exactly 50%, which no
        # group of reads is actually near.
        self.records = parse_fastq(DISTRIBUTION_EXAMPLE)

    def test_bimodal_gc_hides_behind_a_50_percent_mean(self):
        dist = gc_distribution(self.records)
        self.assertEqual(dist["mean"], 50.0)
        self.assertEqual(dist["median"], 50.0)
        self.assertEqual(dist["stdev"], 27.39)
        bins = {b["bin"]: b["reads"] for b in dist["histogram"]}
        self.assertEqual(bins["20-30"], 5)
        self.assertEqual(bins["50-60"], 2)
        self.assertEqual(bins["80-90"], 5)
        self.assertEqual(sum(bins.values()), 12)

    def test_length_counts_median_and_mode(self):
        dist = length_distribution(self.records)
        self.assertEqual(
            [(c["length"], c["reads"]) for c in dist["counts"]],
            [(10, 2), (20, 10)],
        )
        self.assertEqual(dist["median"], 20.0)
        self.assertEqual(dist["mode_length"], 20)
        self.assertEqual(dist["mode_reads"], 10)
        self.assertEqual(dist["mean"], 18.33)

    def test_gc_bin_edges(self):
        # 100% GC must land in the last (closed) bin, not vanish;
        # exactly 50% starts the 50-60 bin.
        records = [
            FastqRecord("all_gc", "GCGC", "IIII"),
            FastqRecord("half", "ACGT", "IIII"),
            FastqRecord("none", "ATAT", "IIII"),
        ]
        bins = {b["bin"]: b["reads"] for b in gc_distribution(records)["histogram"]}
        self.assertEqual(bins["90-100"], 1)
        self.assertEqual(bins["50-60"], 1)
        self.assertEqual(bins["0-10"], 1)

    def test_all_n_read_is_excluded_not_plotted_at_zero(self):
        records = [
            FastqRecord("real", "ACGT", "IIII"),
            FastqRecord("all_n", "NNNN", "IIII"),
        ]
        dist = gc_distribution(records)
        self.assertEqual(dist["reads_without_called_bases"], 1)
        self.assertEqual(dist["count"], 1)
        self.assertEqual(dist["mean"], 50.0)

    def test_mean_q_distribution_bins(self):
        records = [
            FastqRecord("bad", "ACGT", "++++"),  # mean Q10
            FastqRecord("ok", "ACGT", "5555"),  # mean Q20
            FastqRecord("great", "ACGT", "IIII"),  # mean Q40
        ]
        dist = mean_q_distribution(records)
        bins = {b["bin"]: b["reads"] for b in dist["histogram"]}
        self.assertEqual(bins["10-15"], 1)
        self.assertEqual(bins["20-25"], 1)
        self.assertEqual(bins["40+"], 1)
        self.assertEqual(dist["median"], 20.0)

    def test_quartiles_by_linear_interpolation(self):
        # Lengths 10, 20, 30, 40: Q1 = 17.5, median 25, Q3 = 32.5.
        records = [
            FastqRecord(f"r{n}", "A" * n, "I" * n) for n in (10, 20, 30, 40)
        ]
        dist = length_distribution(records)
        self.assertEqual((dist["q1"], dist["median"], dist["q3"]), (17.5, 25.0, 32.5))

    def test_summary_includes_distributions(self):
        summary = summarise(self.records)
        self.assertEqual(summary["gc_distribution"]["mean"], 50.0)
        self.assertEqual(summary["length_distribution"]["mode_length"], 20)
        self.assertEqual(summary["mean_q_distribution"]["median"], 30.0)


def _bell_records(length, centre_gc_count, sd_counts, scale=200):
    """Synthetic reads whose GC counts follow a bell curve exactly:
    for each GC count, a number of reads proportional to the normal
    density there. Sequence content is just G...GA...A -- only the
    GC count matters for this check."""
    records = []
    for gc_count in range(length + 1):
        count = round(
            scale * math.exp(-0.5 * ((gc_count - centre_gc_count) / sd_counts) ** 2)
        )
        sequence = "G" * gc_count + "A" * (length - gc_count)
        records += [
            FastqRecord(f"gc{gc_count}_{i}", sequence, "I" * length)
            for i in range(count)
        ]
    return records


class TestGcNormality(unittest.TestCase):
    def test_bimodal_synthetic_file_fails(self):
        # The Day 23 bimodal file (20% / 50% / 80% GC groups) is as
        # far from a single normal curve as it gets.
        result = gc_normality(parse_fastq(DISTRIBUTION_EXAMPLE))
        self.assertEqual(result["verdict"], "fail")
        self.assertGreater(result["deviation_percent"], 30)

    def test_bell_shaped_gc_counts_pass(self):
        # 100 bp reads, GC counts bell-shaped around 50.
        result = gc_normality(_bell_records(100, 50, 5))
        self.assertEqual(result["verdict"], "pass")
        self.assertLess(result["deviation_percent"], 15)

    def test_fixed_80bp_reads_are_not_a_quantisation_artefact(self):
        # 80 bp reads can only have GC percentages in steps of 1.25,
        # so naive rounding to integer percent creates a sawtooth
        # histogram and a fake failure. The quantisation-weighted
        # binning must see the underlying bell shape and pass it --
        # this is the bug that made real ERR969284 data look like a
        # 50% deviation instead of FastQC's warn-level 23%.
        result = gc_normality(_bell_records(80, 40, 4.47))
        self.assertEqual(result["verdict"], "pass")
        self.assertLess(result["deviation_percent"], 15)

    def test_summary_includes_gc_normality(self):
        summary = summarise(parse_fastq(DISTRIBUTION_EXAMPLE))
        self.assertEqual(summary["gc_normality"]["verdict"], "fail")
        self.assertEqual(len(summary["gc_normality"]["bins"]), 101)


class TestBaseContentByPosition(unittest.TestCase):
    def test_fixed_first_base_fails_only_at_position_1(self):
        # Synthetic primer-bias file: every read starts with A,
        # positions 2-8 are exactly balanced (one of each base).
        result = base_content_by_position(parse_fastq(BASE_CONTENT_EXAMPLE))
        self.assertEqual(result["verdict"], "fail")
        self.assertEqual(result["fail_positions"], [1])
        self.assertEqual(result["warn_positions"], [])
        first = result["positions"][0]
        self.assertEqual(first["percent"]["A"], 100.0)
        self.assertEqual(first["percent"]["T"], 0.0)
        self.assertEqual(first["a_t_difference_percent"], 100.0)
        for position in result["positions"][1:]:
            self.assertEqual(position["verdict"], "pass")
            self.assertEqual(position["percent"]["A"], 25.0)

    def test_warn_and_fail_thresholds_are_strictly_above(self):
        # 20 reads, one position: A-T difference of exactly 10
        # points passes, 20 warns, above 20 fails (FastQC wording
        # is "more than", so the boundary itself is not flagged).
        def records(a_count, t_count):
            seqs = ["A"] * a_count + ["T"] * t_count
            seqs += ["C", "G"] * ((20 - a_count - t_count) // 2)
            return [FastqRecord(f"r{i}", s, "I") for i, s in enumerate(seqs)]

        self.assertEqual(base_content_by_position(records(6, 4))["verdict"], "pass")
        self.assertEqual(base_content_by_position(records(7, 3))["verdict"], "warn")
        self.assertEqual(base_content_by_position(records(8, 2))["verdict"], "fail")

    def test_n_bases_count_in_the_denominator(self):
        records = [
            FastqRecord("r1", "AN", "II"),
            FastqRecord("r2", "TN", "II"),
            FastqRecord("r3", "CN", "II"),
            FastqRecord("r4", "GN", "II"),
        ]
        result = base_content_by_position(records)
        self.assertEqual(result["positions"][1]["percent"]["N"], 100.0)
        self.assertEqual(result["verdict"], "pass")

    def test_shorter_reads_drop_out_of_later_positions(self):
        records = [
            FastqRecord("long", "ACGT", "IIII"),
            FastqRecord("short", "AC", "II"),
            FastqRecord("lower", "acgt", "IIII"),
        ]
        result = base_content_by_position(records)
        self.assertEqual(
            [p["reads_covering"] for p in result["positions"]], [3, 3, 2, 2]
        )
        # Lowercase bases count as their uppercase selves.
        self.assertEqual(result["positions"][0]["percent"]["A"], 100.0)

    def test_summary_includes_base_content(self):
        summary = summarise(parse_fastq(BASE_CONTENT_EXAMPLE))
        content = summary["base_content_by_position"]
        self.assertEqual(content["worst_position"]["position"], 1)
        self.assertEqual(len(content["positions"]), 8)


class TestKmerEnrichment(unittest.TestCase):
    def test_planted_adapter_fragments_top_the_synthetic_file(self):
        # kmer_example.fastq is synthetic: 12 of 40 reads start with
        # the TruSeq seed GATCGGAAGAGC, the rest are random. Every
        # 7-mer window of that seed must appear exactly 12 times,
        # starting at the same position in every read.
        result = kmer_enrichment(parse_fastq(KMER_EXAMPLE))
        self.assertEqual(result["total_windows"], 40 * 24)
        top = result["top_enriched"][:6]
        self.assertEqual(
            {row["kmer"] for row in top},
            {"GATCGGA", "ATCGGAA", "TCGGAAG", "CGGAAGA", "GGAAGAG", "GAAGAGC"},
        )
        for row in top:
            self.assertEqual(row["observed"], 12)
            self.assertEqual(row["reads_containing"], 12)
            self.assertEqual(row["percent_of_reads"], 30.0)
            self.assertGreater(row["enrichment_markov"], 50)
        starts = {row["kmer"]: row["mean_start_position"] for row in top}
        self.assertEqual(starts["GATCGGA"], 1.0)
        self.assertEqual(starts["GAAGAGC"], 6.0)

    def test_markov_null_deflates_homopolymers(self):
        # Reads built from AA-rich sequence: AAAAAAA is common
        # because AA dinucleotides are common, so the Markov null
        # must expect more of it than the independence null does.
        records = [
            FastqRecord(f"r{i}", "AAAAAAAAAACGTACGTACG", "I" * 20)
            for i in range(20)
        ]
        result = kmer_enrichment(records, min_observed=10)
        row = next(r for r in result["top_enriched"] if r["kmer"] == "AAAAAAA")
        self.assertGreater(
            row["expected_markov"], row["expected_independence"]
        )
        self.assertLess(
            row["enrichment_markov"], row["enrichment_independence"]
        )

    def test_min_observed_filters_rare_words(self):
        records = [FastqRecord("r", "ACGTACGTACGT", "I" * 12)]
        self.assertEqual(kmer_enrichment(records)["top_enriched"], [])
        lowered = kmer_enrichment(records, min_observed=1)
        self.assertTrue(lowered["top_enriched"])

    def test_windows_with_n_are_skipped(self):
        records = [FastqRecord("r", "ACGTNACGT", "I" * 9)]
        result = kmer_enrichment(records, k=4, min_observed=1)
        # Windows: ACGT, CGTN, GTNA, TNAC, NACG, ACGT -- only the
        # two clean ACGT windows count.
        self.assertEqual(result["total_windows"], 2)
        self.assertEqual(result["distinct_kmers_observed"], 1)

    def test_invalid_parameters_rejected(self):
        records = [FastqRecord("r", "ACGTACGT", "I" * 8)]
        with self.assertRaises(ValueError):
            kmer_enrichment(records, k=0)
        with self.assertRaises(ValueError):
            kmer_enrichment(records, min_observed=0)

    def test_summary_includes_kmer_enrichment(self):
        summary = summarise(parse_fastq(KMER_EXAMPLE))
        kmers = summary["kmer_enrichment"]
        self.assertEqual(kmers["k"], 7)
        self.assertEqual(kmers["possible_kmers"], 16384)
        self.assertEqual(kmers["top_enriched"][0]["observed"], 12)


class TestPerTileQuality(unittest.TestCase):
    def test_parse_modern_and_archive_prefixed_names(self):
        self.assertEqual(
            parse_tile_coordinates("NS500640:15:H5Y5HBGXX:1:11101:18351:2043"),
            (1, 11101),
        )
        # ENA style: accession, space, coordinates, mate suffix.
        self.assertEqual(
            parse_tile_coordinates(
                "ERR969284.1 NS500640:15:H5Y5HBGXX:3:23607:1000:2000/1"
            ),
            (3, 23607),
        )
        # Older five-field names: instrument, lane, tile, x, y.
        self.assertEqual(
            parse_tile_coordinates("HWI-ST123:2:1105:1000:2000"), (2, 1105)
        )

    def test_names_without_coordinates_return_none(self):
        self.assertIsNone(parse_tile_coordinates("read3_low_quality"))
        self.assertIsNone(parse_tile_coordinates("SIM:1:FC:1:1101:1000"))
        self.assertIsNone(
            parse_tile_coordinates("SIM:1:FC:lane:tile:x:y")
        )

    def test_synthetic_bad_tile_fails_at_late_positions_only(self):
        # tile_example.fastq is synthetic: tiles 1101/1102 are Q40
        # throughout; tile 1103 drops to Q10 for positions 5-8, so
        # the overall mean there is Q30 and its deviation is -20.
        result = per_tile_quality(parse_fastq(TILE_EXAMPLE))
        self.assertEqual(result["verdict"], "fail")
        self.assertEqual(result["tiles"], 3)
        self.assertEqual(result["reads_per_tile"]["median"], 4)
        self.assertEqual(result["tiles_with_fail"], 1)
        self.assertEqual(result["fail_cells"], 4)
        worst = result["worst_cell"]
        self.assertEqual((worst["lane"], worst["tile"]), (1, 1103))
        self.assertEqual(worst["deviation"], -20.0)
        self.assertIn(worst["position"], (5, 6, 7, 8))

    def test_thresholds_are_strict(self):
        def two_tiles(q_low, q_high):
            return [
                FastqRecord("SIM:1:FC:1:1101:1000:1000", "ACGT", chr(q_low + 33) * 4),
                FastqRecord("SIM:1:FC:1:1102:1000:1000", "ACGT", chr(q_high + 33) * 4),
            ]

        # Deviation exactly -2 passes; exactly -5 warns, not fails.
        self.assertEqual(per_tile_quality(two_tiles(28, 32))["verdict"], "pass")
        self.assertEqual(per_tile_quality(two_tiles(25, 35))["verdict"], "warn")
        self.assertEqual(per_tile_quality(two_tiles(24, 36))["verdict"], "fail")

    def test_not_applicable_without_two_tiles(self):
        no_coords = [FastqRecord("r1", "ACGT", "IIII"), FastqRecord("r2", "ACGT", "IIII")]
        result = per_tile_quality(no_coords)
        self.assertEqual(result["verdict"], "not_applicable")
        self.assertEqual(result["reads_without_tile_coordinates"], 2)
        one_tile = [
            FastqRecord("SIM:1:FC:1:1101:1000:1000", "ACGT", "IIII"),
            FastqRecord("SIM:1:FC:1:1101:1100:1000", "ACGT", "IIII"),
        ]
        self.assertEqual(per_tile_quality(one_tile)["verdict"], "not_applicable")

    def test_summary_includes_per_tile_quality(self):
        summary = summarise(parse_fastq(TILE_EXAMPLE))
        self.assertEqual(summary["per_tile_quality"]["verdict"], "fail")
        self.assertEqual(summary["per_tile_quality"]["tiles"], 3)


class TestMalformedInput(unittest.TestCase):
    def _write(self, text: str) -> Path:
        tmp = tempfile.NamedTemporaryFile(
            "w", suffix=".fastq", delete=False
        )
        tmp.write(text)
        tmp.close()
        return Path(tmp.name)

    def test_truncated_file_rejected(self):
        path = self._write("@r1\nACGT\n+\n")
        with self.assertRaises(FastqError):
            parse_fastq(path)

    def test_length_mismatch_rejected(self):
        path = self._write("@r1\nACGTAC\n+\nIII\n")
        with self.assertRaises(FastqError):
            parse_fastq(path)

    def test_bad_header_rejected(self):
        path = self._write("r1\nACGT\n+\nIIII\n")
        with self.assertRaises(FastqError):
            parse_fastq(path)

    def test_empty_summary_rejected(self):
        with self.assertRaises(FastqError):
            summarise([])


if __name__ == "__main__":
    unittest.main()
