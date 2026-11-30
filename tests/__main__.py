import argparse
import csv
import json
import os
import unittest
import uuid
from collections import Counter
from importlib.metadata import version

from pgmap import cli
from pgmap.alignment import grna_cached_aligner, pairwise_aligner
from pgmap.counter import counter
from pgmap.io import barcode_reader, fastx_reader, library_reader
from pgmap.model.paired_read import PairedRead
from pgmap.model.trim_coordinate import TrimCoordinate
from pgmap.model.trim_strategy import TrimStrategy
from pgmap.trimming import read_trimmer
from pgmap.util import reverse_complement

THREE_READ_R1_PATH = "example-data/three-read-strategy/HeLa/PP_pgRNA_HeLa_S1_R1_001_Sampled10k.fastq.gz"
THREE_READ_I1_PATH = "example-data/three-read-strategy/HeLa/PP_pgRNA_HeLa_S1_I1_001_Sampled10k.fastq.gz"
THREE_READ_I2_PATH = "example-data/three-read-strategy/HeLa/PP_pgRNA_HeLa_S1_I2_001_Sampled10k.fastq.gz"
THREE_READ_BARCODES_PATH = "example-data/three-read-strategy/HeLa/screen_barcodes.txt"
THREE_READ_BARCODES_REVCOMP_PATH = "example-data/three-read-strategy/HeLa/screen_barcodes_revcomp.txt"

TWO_READ_R1_PATH = "example-data/two-read-strategy/240123_VH01189_224_AAFGFNYM5/Undetermined_S0_R1_001_Sampled10k.fastq.gz"
TWO_READ_I1_PATH = "example-data/two-read-strategy/240123_VH01189_224_AAFGFNYM5/Undetermined_S0_I1_001_Sampled10k.fastq.gz"
TWO_READ_BARCODES_PATH = "example-data/two-read-strategy/240123_VH01189_224_AAFGFNYM5/barcode_ref_file.txt"

PGPEN_ANNOTATION_PATH = "example-data/pgPEN-library/paralog_pgRNA_annotations.txt"
PGPEN_ANNOTATION_REVCOMP_PATH = "example-data/pgPEN-library/paralog_pgRNA_annotations_revcomp.txt"

INVALID_FILE_PATH = "file-does-not-exist"


class TestPgmap(unittest.TestCase):

    def test_read_fastq(self):
        count = 0

        for sequence in fastx_reader.read_fastq("example-data/three-read-strategy/HeLa/PP_pgRNA_HeLa_S1_R1_001_Sampled10k.fastq"):
            count += 1

        self.assertEqual(count, 10000)

    def test_read_fastq_gz(self):
        count = 0

        for sequence in fastx_reader.read_fastq(THREE_READ_I1_PATH):
            count += 1

        self.assertEqual(count, 10000)

    def test_read_barcodes(self):
        barcodes = barcode_reader.read_barcodes(
            "example-data/three-read-strategy/HeLa/screen_barcodes.txt")

        self.assertEqual(len(barcodes), 6)
        self.assertEqual(barcodes["CTTGTA"], "sample1")
        self.assertEqual(barcodes["GGCTAC"], "sample2")
        self.assertEqual(barcodes["TAGCTT"], "sample3")
        self.assertEqual(barcodes["GATCAG"], "sample4")
        self.assertEqual(barcodes["ACTTGA"], "sample5")
        self.assertEqual(barcodes["GCCAAT"], "sample6")

    def test_read_library_fastas(self):
        gRNA1s, gRNA2s, gRNA_mappings = library_reader.read_paired_guide_library_fastas(
            "example-data/pgPEN-library/pgPEN_R1.fa", "example-data/pgPEN-library/pgPEN_R2.fa")

        self.assertEqual(len(gRNA1s), 5072)
        self.assertEqual(len(gRNA2s), 5095)

        # The sum of the length of all mappings should be equal to the number of reads in the library files
        self.assertEqual(sum(len(mapped_gRNA2s) for _, mapped_gRNA2s in gRNA_mappings.items()),
                         sum(1 for _ in fastx_reader.read_fasta("example-data/pgPEN-library/pgPEN_R1.fa")))

    def test_read_library_annotation(self):
        gRNA1s, gRNA2s, gRNA_mappings, id_mapping = library_reader.read_paired_guide_library_annotation(
            PGPEN_ANNOTATION_PATH)

        self.assertEqual(len(gRNA1s), 5072)
        self.assertEqual(len(gRNA2s), 5095)

        # The sum of the length of all mappings should be equal to the number of reads in the library files
        self.assertEqual(sum(len(mapped_gRNA2s) for _, mapped_gRNA2s in gRNA_mappings.items()),
                         sum(1 for _ in fastx_reader.read_fasta("example-data/pgPEN-library/pgPEN_R1.fa")))

        # The length of id_mapping should be equal to the line length of the file minus 1

        with open(PGPEN_ANNOTATION_PATH, 'r') as file:
            self.assertEqual(sum(1 for _ in csv.reader(
                file, delimiter='\t')) - 1, len(id_mapping))

        self.assertEqual(
            id_mapping[("ATTTCTATCCAAATCACTCA", "GAAAAAATTTGACTGCAGCA")], "AADAC_AADACL2_pg10")

    def test_three_read_trim(self):
        barcodes = barcode_reader.read_barcodes(THREE_READ_BARCODES_PATH)
        gRNA1s, gRNA2s, _ = library_reader.read_paired_guide_library_fastas(
            "example-data/pgPEN-library/pgPEN_R1.fa", "example-data/pgPEN-library/pgPEN_R2.fa")

        count = 0
        perfect_alignments = 0

        for paired_read in read_trimmer.three_read_trim(THREE_READ_R1_PATH, THREE_READ_I1_PATH, THREE_READ_I2_PATH):
            count += 1

            if paired_read.gRNA1_candidate in gRNA1s and paired_read.gRNA2_candidate in gRNA2s and paired_read.barcode_candidate in barcodes:
                perfect_alignments += 1

        self.assertEqual(count, 10000)
        self.assertGreater(perfect_alignments / count, .7)

    def test_two_read_trim(self):
        barcodes = barcode_reader.read_barcodes(THREE_READ_BARCODES_PATH)
        gRNA1s, gRNA2s, _ = library_reader.read_paired_guide_library_fastas(
            "example-data/pgPEN-library/pgPEN_R1.fa", "example-data/pgPEN-library/pgPEN_R2.fa")

        count = 0
        perfect_alignments = 0

        for paired_read in read_trimmer.two_read_trim(TWO_READ_R1_PATH, TWO_READ_I1_PATH):
            count += 1

            if paired_read.gRNA1_candidate in gRNA1s and paired_read.gRNA2_candidate in gRNA2s and paired_read.barcode_candidate in barcodes:
                perfect_alignments += 1

        self.assertEqual(count, 10000)
        self.assertGreater(perfect_alignments / count, .2)

    def test_hamming_score(self):
        self.assertEqual(pairwise_aligner.hamming_score("ABC", "AXX"), 1)
        self.assertEqual(pairwise_aligner.hamming_score("ABC", "XXX"), 0)
        self.assertEqual(pairwise_aligner.hamming_score("ABC", "ABC"), 3)

    def test_edit_distance_score(self):
        self.assertEqual(
            pairwise_aligner.edit_distance_score("ABCDEF", "XABCDE"), 4)
        self.assertEqual(
            pairwise_aligner.edit_distance_score("ABC", "XXX"), 0)
        self.assertEqual(
            pairwise_aligner.edit_distance_score("ABC", "ABC"), 3)

    def test_reverse_complement(self):
        self.assertEqual(reverse_complement.revcomp("ACTG"), "CAGT")
        self.assertEqual(reverse_complement.revcomp(""), "")
        self.assertEqual(reverse_complement.revcomp("AAAAAA"), "TTTTTT")

    def test_reverse_complement_error_with_unknown_base(self):
        with self.assertRaises(ValueError):
            reverse_complement.revcomp("AX")

    def test_grna_cached_aligner_error_tolerance_0(self):
        gRNAs = ["AAA"]

        alignment_cache = grna_cached_aligner.construct_grna_error_alignment_cache(
            gRNAs, 0)

        self.assertEqual(alignment_cache, {"AAA": ("AAA", 0)})

    def test_grna_cached_aligner_error_tolerance_1(self):
        gRNAs = ["AAA"]

        alignment_cache = grna_cached_aligner.construct_grna_error_alignment_cache(
            gRNAs, 1)

        self.assertEqual(alignment_cache, {"AAA": ("AAA", 0),
                                           "CAA": ("AAA", 1),
                                           "ACA": ("AAA", 1),
                                           "AAC": ("AAA", 1),
                                           "TAA": ("AAA", 1),
                                           "ATA": ("AAA", 1),
                                           "AAT": ("AAA", 1),
                                           "GAA": ("AAA", 1),
                                           "AGA": ("AAA", 1),
                                           "AAG": ("AAA", 1)})

    def test_grna_cached_aligner_error_tolerance_2(self):
        gRNAs = ["AAA"]

        alignment_cache = grna_cached_aligner.construct_grna_error_alignment_cache(
            gRNAs, 2)

        self.assertEqual(alignment_cache, {"AAA": ("AAA", 0),
                                           "AAC": ("AAA", 1),
                                           "AAG": ("AAA", 1),
                                           "AAT": ("AAA", 1),
                                           "ACA": ("AAA", 1),
                                           "ACC": ("AAA", 2),
                                           "ACG": ("AAA", 2),
                                           "ACT": ("AAA", 2),
                                           "AGA": ("AAA", 1),
                                           "AGC": ("AAA", 2),
                                           "AGG": ("AAA", 2),
                                           "AGT": ("AAA", 2),
                                           "ATA": ("AAA", 1),
                                           "ATC": ("AAA", 2),
                                           "ATG": ("AAA", 2),
                                           "ATT": ("AAA", 2),
                                           "CAA": ("AAA", 1),
                                           "CAC": ("AAA", 2),
                                           "CAG": ("AAA", 2),
                                           "CAT": ("AAA", 2),
                                           "CCA": ("AAA", 2),
                                           "CGA": ("AAA", 2),
                                           "CTA": ("AAA", 2),
                                           "GAA": ("AAA", 1),
                                           "GAC": ("AAA", 2),
                                           "GAG": ("AAA", 2),
                                           "GAT": ("AAA", 2),
                                           "GCA": ("AAA", 2),
                                           "GGA": ("AAA", 2),
                                           "GTA": ("AAA", 2),
                                           "TAA": ("AAA", 1),
                                           "TAC": ("AAA", 2),
                                           "TAG": ("AAA", 2),
                                           "TAT": ("AAA", 2),
                                           "TCA": ("AAA", 2),
                                           "TGA": ("AAA", 2),
                                           "TTA": ("AAA", 2)})

    def test_grna_cached_aligner_negative_error_tolerance(self):
        gRNAs = ["AAA"]

        with self.assertRaises(ValueError):
            grna_cached_aligner.construct_grna_error_alignment_cache(
                gRNAs, -1)

    def test_grna_cached_aligner_error_tolerance_greater_than_1(self):
        gRNAs = ["AAA"]

        with self.assertRaises(ValueError):
            grna_cached_aligner.construct_grna_error_alignment_cache(
                gRNAs, 3)

    def test_counter_no_error_tolerance(self):
        barcodes = barcode_reader.read_barcodes(TWO_READ_BARCODES_PATH)
        gRNA1s, gRNA2s, gRNA_mappings = library_reader.read_paired_guide_library_fastas(
            "example-data/pgPEN-library/pgPEN_R1.fa", "example-data/pgPEN-library/pgPEN_R2.fa")

        candidate_reads = read_trimmer.two_read_trim(
            TWO_READ_R1_PATH, TWO_READ_I1_PATH)

        paired_guide_counts = counter.get_counts(
            candidate_reads, gRNA_mappings, barcodes, gRNA1_error_tolerance=0, gRNA2_error_tolerance=0, barcode_error_tolerance=0)

        perfect_alignments = 0

        for paired_read in read_trimmer.two_read_trim(TWO_READ_R1_PATH, TWO_READ_I1_PATH):
            if paired_read.gRNA1_candidate in gRNA1s and paired_read.gRNA2_candidate in gRNA_mappings[paired_read.gRNA1_candidate] and paired_read.barcode_candidate in barcodes:
                perfect_alignments += 1

        # Zero error tolerance should equal perfect alignment
        self.assertEqual(sum(paired_guide_counts.values()), perfect_alignments)

    def test_counter_default_error_tolerance(self):
        barcodes = barcode_reader.read_barcodes(TWO_READ_BARCODES_PATH)
        gRNA1s, gRNA2s, gRNA_mappings = library_reader.read_paired_guide_library_fastas(
            "example-data/pgPEN-library/pgPEN_R1.fa", "example-data/pgPEN-library/pgPEN_R2.fa")

        candidate_reads = read_trimmer.two_read_trim(
            TWO_READ_R1_PATH, TWO_READ_I1_PATH)

        paired_guide_counts = counter.get_counts(
            candidate_reads, gRNA_mappings, barcodes)

        count = 0
        perfect_alignments = 0

        for paired_read in read_trimmer.two_read_trim(TWO_READ_R1_PATH, TWO_READ_I1_PATH):
            count += 1

            if paired_read.gRNA1_candidate in gRNA1s and paired_read.gRNA2_candidate in gRNA_mappings[paired_read.gRNA1_candidate] and paired_read.barcode_candidate in barcodes:
                perfect_alignments += 1

        # Default error tolerance should be greater than perfect alignment but less than all counts
        self.assertGreater(
            sum(paired_guide_counts.values()), perfect_alignments)
        self.assertLess(
            sum(paired_guide_counts.values()), count)

    def test_counter_max_error_tolerance(self):
        barcodes = barcode_reader.read_barcodes(TWO_READ_BARCODES_PATH)
        gRNA1s, gRNA2s, gRNA_mappings = library_reader.read_paired_guide_library_fastas(
            "example-data/pgPEN-library/pgPEN_R1.fa", "example-data/pgPEN-library/pgPEN_R2.fa")

        candidate_reads = read_trimmer.two_read_trim(
            TWO_READ_R1_PATH, TWO_READ_I1_PATH)

        paired_guide_counts = counter.get_counts(
            candidate_reads, gRNA_mappings, barcodes, gRNA1_error_tolerance=2, gRNA2_error_tolerance=2)

        count = 0
        perfect_alignments = 0

        for paired_read in read_trimmer.two_read_trim(TWO_READ_R1_PATH, TWO_READ_I1_PATH):
            count += 1

            if paired_read.gRNA1_candidate in gRNA1s and paired_read.gRNA2_candidate in gRNA_mappings[paired_read.gRNA1_candidate] and paired_read.barcode_candidate in barcodes:
                perfect_alignments += 1

        # Max error tolerance counts should be greater than perfect alignment but less than all counts
        self.assertGreater(
            sum(paired_guide_counts.values()), perfect_alignments)
        self.assertLess(
            sum(paired_guide_counts.values()), count)

    def test_counter_hardcoded_test_data(self):
        barcodes = {"AAAA", "CCCC", "TTTT"}
        gRNA_mappings = {"ACT": {"CAG", "GGC", "TTG"}}
        candidate_reads = [PairedRead("ACT", "GAA", "AAAA"),
                           PairedRead("AGT", "CGG", "CCCA"),
                           PairedRead("ATT", "GAC", "TTTG")]

        paired_guide_counts = counter.get_counts(
            candidate_reads, gRNA_mappings, barcodes)

        self.assertEqual(paired_guide_counts[("ACT", "CAG", "CCCC")], 1)
        self.assertEqual(paired_guide_counts[("ACT", "GGC", "TTTT")], 1)
        self.assertEqual(sum(paired_guide_counts.values()), 2)

    def test_counter_with_qc_hardcoded_test_data(self):
        barcodes = {"AAAA", "CCCC", "TTTT"}
        gRNA_mappings = {"ACT": {"CAG", "GGC", "TTG"},
                         "CCC": {"AAA"}}
        candidate_reads = [PairedRead("ACT", "CCC", "AAAA"),  # gRNA2: 2 error
                           # gRNA1, gRNA2, barcode: 1 error
                           PairedRead("AGT", "CGG", "CCCA"),
                           # gRNA1, gRNA2: 1 error. barcode: 0 error
                           PairedRead("ATT", "GAC", "TTTT"),
                           # gRNA1: 2 error, barcode: 2 error
                           PairedRead("CGG", "CAG", "TTCC"),
                           # no errors, but recombination
                           PairedRead("ACT", "AAA", "TTTT")]

        paired_guide_counts, qc_stats = counter.get_counts_and_qc_stats(
            candidate_reads, gRNA_mappings, barcodes)

        self.assertEqual(paired_guide_counts[("ACT", "CAG", "CCCC")], 1)
        self.assertEqual(paired_guide_counts[("ACT", "GGC", "TTTT")], 1)
        self.assertEqual(sum(paired_guide_counts.values()), 2)

        self.assertEqual(qc_stats.total_reads, 5)
        self.assertEqual(qc_stats.discard_rate, 3 / 5)
        self.assertEqual(qc_stats.gRNA1_mismatch_rate, 1 / 5)
        self.assertEqual(qc_stats.gRNA2_mismatch_rate, 1 / 5)
        self.assertEqual(qc_stats.barcode_mismatch_rate, 1 / 5)
        self.assertEqual(qc_stats.estimated_recombination_rate, 1 / 3)
        self.assertEqual(qc_stats.gRNA1_distance_mean, 1.0)
        self.assertEqual(qc_stats.gRNA2_distance_mean, 1.0)
        self.assertEqual(qc_stats.barcode_distance_mean, 0.5)
        self.assertEqual(qc_stats.gRNA1_distance_variance, 0)
        self.assertEqual(qc_stats.gRNA2_distance_variance, 0)
        self.assertEqual(qc_stats.barcode_distance_variance, 1 / 4)

    def test_counter_with_qc_empty_data(self):
        barcodes = {"AAAA", "CCCC", "TTTT"}
        gRNA_mappings = {"ACT": {"CAG", "GGC", "TTG"},
                         "CCC": {"AAA"}}
        candidate_reads = []

        with self.assertRaises(ValueError):
            paired_guide_counts, qc_stats = counter.get_counts_and_qc_stats(
                candidate_reads, gRNA_mappings, barcodes)

    def test_counter_with_qc_single_match_read_data(self):
        barcodes = {"AAAA", "CCCC", "TTTT"}
        gRNA_mappings = {"ACT": {"CAG", "GGC", "TTG"},
                         "CCC": {"AAA"}}
        # gRNA1, gRNA2: 1 error. barcode: 0 error
        candidate_reads = [PairedRead("ATT", "GAC", "TTTT"),
                           # no errors, but recombination
                           PairedRead("ACT", "AAA", "TTTT")]

        paired_guide_counts, qc_stats = counter.get_counts_and_qc_stats(
            candidate_reads, gRNA_mappings, barcodes)

        self.assertEqual(paired_guide_counts[("ACT", "GGC", "TTTT")], 1)
        self.assertEqual(sum(paired_guide_counts.values()), 1)

        self.assertEqual(qc_stats.total_reads, 2)
        self.assertEqual(qc_stats.discard_rate, 1 / 2)
        self.assertEqual(qc_stats.gRNA1_mismatch_rate, 0)
        self.assertEqual(qc_stats.gRNA2_mismatch_rate, 0)
        self.assertEqual(qc_stats.barcode_mismatch_rate, 0)
        self.assertEqual(qc_stats.estimated_recombination_rate, 1 / 2)
        self.assertEqual(qc_stats.gRNA1_distance_mean, 1.0)
        self.assertEqual(qc_stats.gRNA2_distance_mean, 1.0)
        self.assertEqual(qc_stats.barcode_distance_mean, 0)
        self.assertEqual(qc_stats.gRNA1_distance_variance, 0)
        self.assertEqual(qc_stats.gRNA2_distance_variance, 0)
        self.assertEqual(qc_stats.barcode_distance_variance, 0)

    # TODO separate these into own test module?
    def test_arg_parse_happy_case(self):
        args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                "--library", PGPEN_ANNOTATION_PATH,
                                "--barcodes", TWO_READ_BARCODES_PATH,
                                "--trim-strategy", "two-read"])
        self.assertEqual(args.fastq[0], TWO_READ_R1_PATH)
        self.assertEqual(args.fastq[1], TWO_READ_I1_PATH)
        self.assertEqual(args.library, PGPEN_ANNOTATION_PATH)
        self.assertEqual(args.barcodes, TWO_READ_BARCODES_PATH)
        gRNA1_trim_coord = TrimCoordinate(file_index=0, start=0, end=20)
        gRNA2_trim_coord = TrimCoordinate(file_index=1, start=1, end=21)
        barcode_trim_coord = TrimCoordinate(file_index=1, start=160, end=166)
        two_read_trim_strategy = TrimStrategy(
            gRNA1=gRNA1_trim_coord, gRNA2=gRNA2_trim_coord, barcode=barcode_trim_coord)
        self.assertEqual(args.trim_strategy, two_read_trim_strategy)
        self.assertEqual(args.gRNA1_error, 1)
        self.assertEqual(args.gRNA1_error, 1)
        self.assertEqual(args.barcode_error, 1)

    def test_arg_parse_invalid_fastq(self):
        with self.assertRaises(argparse.ArgumentError):
            args = cli._parse_args(["--fastq", INVALID_FILE_PATH, TWO_READ_I1_PATH,
                                    "--library", PGPEN_ANNOTATION_PATH,
                                    "--barcodes", TWO_READ_BARCODES_PATH,
                                    "--trim-strategy", "two-read"])

    def test_arg_parse_invalid_library(self):
        with self.assertRaises(argparse.ArgumentError):
            args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                    "--library", INVALID_FILE_PATH,
                                    "--barcodes", TWO_READ_BARCODES_PATH,
                                    "--trim-strategy", "two-read"])

    def test_arg_parse_invalid_barcodes(self):
        with self.assertRaises(argparse.ArgumentError):
            args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                    "--library", PGPEN_ANNOTATION_PATH,
                                    "--barcodes", INVALID_FILE_PATH,
                                    "--trim-strategy", "two-read"])

    def test_arg_parse_invalid_trim_strategy(self):
        with self.assertRaises(argparse.ArgumentError):
            args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                    "--library", PGPEN_ANNOTATION_PATH,
                                    "--barcodes", TWO_READ_BARCODES_PATH,
                                    "--trim-strategy", "burger"])

    def test_arg_parse_negative_gRNA1_error(self):
        with self.assertRaises(argparse.ArgumentError):
            args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                    "--library", PGPEN_ANNOTATION_PATH,
                                    "--barcodes", TWO_READ_BARCODES_PATH,
                                    "--trim-strategy", "two-read",
                                    "--gRNA1-error", "-1"])

    def test_arg_parse_negative_gRNA2_error(self):
        with self.assertRaises(argparse.ArgumentError):
            args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                    "--library", PGPEN_ANNOTATION_PATH,
                                    "--barcodes", TWO_READ_BARCODES_PATH,
                                    "--trim-strategy", "two-read",
                                    "--gRNA2-error", "-1"])

    def test_arg_parse_negative_barcode_error(self):
        with self.assertRaises(argparse.ArgumentError):
            args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                    "--library", PGPEN_ANNOTATION_PATH,
                                    "--barcodes", TWO_READ_BARCODES_PATH,
                                    "--trim-strategy", "two-read",
                                    "--barcode-error", "-1"])

    def test_arg_parse_gRNA1_error_greater_than_2(self):
        with self.assertRaises(argparse.ArgumentError):
            args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                    "--library", PGPEN_ANNOTATION_PATH,
                                    "--barcodes", TWO_READ_BARCODES_PATH,
                                    "--trim-strategy", "two-read",
                                    "--gRNA1-error", "3"])

    def test_arg_parse_gRNA2_error_greater_than_2(self):
        with self.assertRaises(argparse.ArgumentError):
            args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                    "--library", PGPEN_ANNOTATION_PATH,
                                    "--barcodes", TWO_READ_BARCODES_PATH,
                                    "--trim-strategy", "two-read",
                                    "--gRNA2-error", "3"])

    def test_arg_parse_invalid_type_gRNA1_error(self):
        with self.assertRaises(argparse.ArgumentError):
            args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                    "--library", PGPEN_ANNOTATION_PATH,
                                    "--barcodes", TWO_READ_BARCODES_PATH,
                                    "--trim-strategy", "two-read",
                                    "--gRNA1-error", "one"])

    def test_arg_parse_invalid_type_gRNA2_error(self):
        with self.assertRaises(argparse.ArgumentError):
            args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                    "--library", PGPEN_ANNOTATION_PATH,
                                    "--barcodes", TWO_READ_BARCODES_PATH,
                                    "--trim-strategy", "two-read",
                                    "--gRNA2-error", "one"])

    def test_arg_parse_invalid_type_barcode_error(self):
        with self.assertRaises(argparse.ArgumentError):
            args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                    "--library", PGPEN_ANNOTATION_PATH,
                                    "--barcodes", TWO_READ_BARCODES_PATH,
                                    "--trim-strategy", "two-read",
                                    "--barcode-error", "one"])

    def test_arg_parse_length_greater_than_three_trim_strategy_error(self):
        with self.assertRaises(argparse.ArgumentError):
            args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                    "--library", PGPEN_ANNOTATION_PATH,
                                    "--barcodes", TWO_READ_BARCODES_PATH,
                                    "--trim-strategy", "0:0:20,1:1:21,1:160:166,0:0:20,1:1:21,1:160:166"])

    def test_arg_parse_invalid_length_zero_trim_strategy_error(self):
        with self.assertRaises(argparse.ArgumentError):
            args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                    "--library", PGPEN_ANNOTATION_PATH,
                                    "--barcodes", TWO_READ_BARCODES_PATH,
                                    "--trim-strategy", ""])

    def test_arg_parse_invalid_length_four_trim_coordinate_error(self):
        with self.assertRaises(argparse.ArgumentError):
            args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                    "--library", PGPEN_ANNOTATION_PATH,
                                    "--barcodes", TWO_READ_BARCODES_PATH,
                                    "--trim-strategy", "0:0:20:2,1:1:21,1:160:166"])

    def test_arg_parse_invalid_type_in_trim_coordinate_error(self):
        with self.assertRaises(argparse.ArgumentError):
            args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                    "--library", PGPEN_ANNOTATION_PATH,
                                    "--barcodes", TWO_READ_BARCODES_PATH,
                                    "--trim-strategy", "one:0:20,1:1:21,1:160:166"])

    def setUp(self):
        self.test_output_path = f"test_file_{uuid.uuid4().hex}.tsv"
        self.test_qc_path = f"test_file_{uuid.uuid4().hex}.tsv"

    def tearDown(self):
        if os.path.exists(self.test_output_path):
            os.remove(self.test_output_path)

        if os.path.exists(self.test_qc_path):
            os.remove(self.test_qc_path)

    def test_main_happy_case(self):
        args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                "--library", PGPEN_ANNOTATION_PATH,
                                "--barcodes", TWO_READ_BARCODES_PATH,
                                "--output", self.test_output_path,
                                "--trim-strategy", "two-read"])
        cli.get_counts(args)

        self.assertTrue(os.path.exists(self.test_output_path))

        barcodes = barcode_reader.read_barcodes(TWO_READ_BARCODES_PATH)

        gRNA1s, gRNA2s, gRNA_mappings, id_mapping = library_reader.read_paired_guide_library_annotation(
            PGPEN_ANNOTATION_PATH)

        candidate_reads = read_trimmer.two_read_trim(
            TWO_READ_R1_PATH, TWO_READ_I1_PATH)

        paired_guide_counts = counter.get_counts(
            candidate_reads, gRNA_mappings, barcodes)

        file_counts = self.load_counts_from_output_file(
            self.test_output_path, barcodes)

        self.assertEqual(file_counts, paired_guide_counts)

    def test_main_custom_trim_strategy(self):
        args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                "--library", PGPEN_ANNOTATION_PATH,
                                "--barcodes", TWO_READ_BARCODES_PATH,
                                "--output", self.test_output_path,
                                "--trim-strategy", "0:0:20,1:1:21,1:160:165",  # trim barcode one off two-read
                                "--barcode-error", "1"])
        cli.get_counts(args)

        self.assertTrue(os.path.exists(self.test_output_path))

        barcodes = barcode_reader.read_barcodes(TWO_READ_BARCODES_PATH)

        gRNA1s, gRNA2s, gRNA_mappings, id_mapping = library_reader.read_paired_guide_library_annotation(
            PGPEN_ANNOTATION_PATH)

        candidate_reads = read_trimmer.two_read_trim(
            TWO_READ_R1_PATH, TWO_READ_I1_PATH)

        paired_guide_counts = counter.get_counts(
            candidate_reads, gRNA_mappings, barcodes)

        file_counts = self.load_counts_from_output_file(
            self.test_output_path, barcodes)

        lte_count = 0
        total_count = len(paired_guide_counts)

        for k in paired_guide_counts:
            # the test custom strategy trims barcodes off by one. the barcode error tolerance can compensate for this,
            # but the custom trim should have less counts due to not tolerating read errors in addition to the missing end of the frame
            if file_counts[k] <= paired_guide_counts[k]:
                lte_count += 1

        # sanity test that the misaligned read strategy still recovers most reads
        self.assertGreater(sum(file_counts.values()) /
                           sum(paired_guide_counts.values()), 0.5)

        # but most paired guides should have less reads under the custom trim
        self.assertGreater(lte_count / total_count, 0.99)

        # finally check that they are not exactly equal
        self.assertNotEqual(sum(file_counts.values()),
                            sum(paired_guide_counts.values()))

    def test_main_custom_trim_strategy_equivalence(self):
        args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                "--library", PGPEN_ANNOTATION_PATH,
                                "--barcodes", TWO_READ_BARCODES_PATH,
                                "--output", self.test_output_path,
                                # same as two read default trim strategy
                                "--trim-strategy", "0:0:20,1:1:21,1:160:166"])
        cli.get_counts(args)

        self.assertTrue(os.path.exists(self.test_output_path))

        barcodes = barcode_reader.read_barcodes(TWO_READ_BARCODES_PATH)

        gRNA1s, gRNA2s, gRNA_mappings, id_mapping = library_reader.read_paired_guide_library_annotation(
            PGPEN_ANNOTATION_PATH)

        candidate_reads = read_trimmer.two_read_trim(
            TWO_READ_R1_PATH, TWO_READ_I1_PATH)

        paired_guide_counts = counter.get_counts(
            candidate_reads, gRNA_mappings, barcodes)

        file_counts = self.load_counts_from_output_file(
            self.test_output_path, barcodes)

        for k in paired_guide_counts:
            self.assertEqual(file_counts[k], paired_guide_counts[k])

    def test_main_happy_case_with_quality_control(self):
        args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                "--library", PGPEN_ANNOTATION_PATH,
                                "--barcodes", TWO_READ_BARCODES_PATH,
                                "--output", self.test_output_path,
                                "--quality-control", self.test_qc_path,
                                "--trim-strategy", "two-read",
                                "--gRNA1-error", "1",
                                "--gRNA2-error", "1",
                                "--barcode-error", "1"])
        cli.get_counts(args)

        self.assertTrue(os.path.exists(self.test_output_path))

        barcodes = barcode_reader.read_barcodes(TWO_READ_BARCODES_PATH)

        gRNA1s, gRNA2s, gRNA_mappings, id_mapping = library_reader.read_paired_guide_library_annotation(
            PGPEN_ANNOTATION_PATH)

        candidate_reads = read_trimmer.two_read_trim(
            TWO_READ_R1_PATH, TWO_READ_I1_PATH)

        paired_guide_counts, qc_stats = counter.get_counts_and_qc_stats(
            candidate_reads, gRNA_mappings, barcodes)

        file_counts = self.load_counts_from_output_file(
            self.test_output_path, barcodes)

        qc_output = self.load_qc_output(self.test_qc_path)

        self.assertEqual(file_counts, paired_guide_counts)
        self.assertEqual(qc_output["input"]["fastq"], [
                         TWO_READ_R1_PATH, TWO_READ_I1_PATH])
        self.assertFalse(qc_output["input"]["gRNA1_revcomp"])
        self.assertFalse(qc_output["input"]["gRNA2_revcomp"])
        self.assertEqual(qc_output["input"]["library"],
                         PGPEN_ANNOTATION_PATH)
        self.assertEqual(qc_output["input"]["barcodes"],
                         TWO_READ_BARCODES_PATH)
        self.assertFalse(qc_output["input"]["barcode_revcomp"])
        self.assertEqual(qc_output["input"]["output"],
                         self.test_output_path)
        self.assertEqual(qc_output["input"]["quality_control"],
                         self.test_qc_path)
        self.assertEqual(qc_output["input"]["trim_strategy"],
                         [[0, 0, 20], [1, 1, 21], [1, 160, 166]])
        self.assertEqual(qc_output["input"]["gRNA1_error"],
                         1)
        self.assertEqual(qc_output["input"]["gRNA2_error"],
                         1)
        self.assertEqual(qc_output["input"]["barcode_error"],
                         1)
        self.assertEqual(qc_output["version"],
                         version("pgmap"))
        self.assertEqual(qc_output["total_reads"],
                         qc_stats.total_reads)
        self.assertEqual(qc_output["discard_rate"],
                         qc_stats.discard_rate)
        self.assertEqual(qc_output["gRNA1_mismatch_rate"],
                         qc_stats.gRNA1_mismatch_rate)
        self.assertEqual(qc_output["gRNA2_mismatch_rate"],
                         qc_stats.gRNA2_mismatch_rate)
        self.assertEqual(qc_output["barcode_mismatch_rate"],
                         qc_stats.barcode_mismatch_rate)
        self.assertEqual(qc_output["estimated_recombination_rate"],
                         qc_stats.estimated_recombination_rate)
        self.assertEqual(qc_output["gRNA1_distance_mean"],
                         qc_stats.gRNA1_distance_mean)
        self.assertEqual(qc_output["gRNA2_distance_mean"],
                         qc_stats.gRNA2_distance_mean)
        self.assertEqual(qc_output["barcode_distance_mean"],
                         qc_stats.barcode_distance_mean)
        self.assertEqual(qc_output["gRNA1_distance_variance"],
                         qc_stats.gRNA1_distance_variance)
        self.assertEqual(qc_output["gRNA2_distance_variance"],
                         qc_stats.gRNA2_distance_variance)
        self.assertEqual(qc_output["barcode_distance_variance"],
                         qc_stats.barcode_distance_variance)

    def test_quality_control_without_barcodes(self):
        args = cli._parse_args(["--fastq", TWO_READ_R1_PATH, TWO_READ_I1_PATH,
                                "--library", PGPEN_ANNOTATION_PATH,
                                "--output", self.test_output_path,
                                "--quality-control", self.test_qc_path,
                                "--trim-strategy", "two-read",
                                "--gRNA1-error", "0",
                                "--gRNA2-error", "0"])
        cli.get_counts(args)

        self.assertTrue(os.path.exists(self.test_output_path))

        barcodes = barcode_reader.read_barcodes(TWO_READ_BARCODES_PATH)

        gRNA1s, gRNA2s, gRNA_mappings, id_mapping = library_reader.read_paired_guide_library_annotation(
            PGPEN_ANNOTATION_PATH)

        candidate_reads = read_trimmer.two_read_trim(
            TWO_READ_R1_PATH, TWO_READ_I1_PATH)

        # inflate barcode tolerance to match no barcode counts
        _, qc_stats = counter.get_counts_and_qc_stats(
            candidate_reads, gRNA_mappings, barcodes, gRNA1_error_tolerance=0, gRNA2_error_tolerance=0, barcode_error_tolerance=10)

        qc_output = self.load_qc_output(self.test_qc_path)

        self.assertNotIn("barcodes", qc_output["input"])
        self.assertNotIn("barcode_revcomp", qc_output["input"])
        self.assertNotIn("barcode_error", qc_output["input"])
        self.assertNotIn("barcode_mismatch_rate", qc_output)
        self.assertNotIn("barcode_distance_mean", qc_output)
        self.assertNotIn("barcode_distance-variance", qc_output)

        # in case names are changed
        self.assertNotIn("barcode", str(qc_output))

        self.assertEqual(qc_output["input"]["fastq"], [
                         TWO_READ_R1_PATH, TWO_READ_I1_PATH])
        self.assertEqual(qc_output["input"]["library"],
                         PGPEN_ANNOTATION_PATH)
        self.assertEqual(qc_output["input"]["output"],
                         self.test_output_path)
        self.assertEqual(qc_output["input"]["quality_control"],
                         self.test_qc_path)
        self.assertEqual(qc_output["input"]["trim_strategy"],
                         [[0, 0, 20], [1, 1, 21]]) # even if we use the two-read strategy which has a barcode, the barcode component should be stripped off
        self.assertEqual(qc_output["input"]["gRNA1_error"],
                         0)
        self.assertEqual(qc_output["input"]["gRNA2_error"],
                         0)
        self.assertEqual(qc_output["version"],
                         version("pgmap"))
        self.assertEqual(qc_output["total_reads"],
                         qc_stats.total_reads)
        self.assertEqual(qc_output["discard_rate"],
                         qc_stats.discard_rate)
        self.assertEqual(qc_output["gRNA1_mismatch_rate"],
                         qc_stats.gRNA1_mismatch_rate)
        self.assertEqual(qc_output["gRNA2_mismatch_rate"],
                         qc_stats.gRNA2_mismatch_rate)
        self.assertEqual(qc_output["estimated_recombination_rate"],
                         qc_stats.estimated_recombination_rate)
        self.assertEqual(qc_output["gRNA1_distance_mean"],
                         qc_stats.gRNA1_distance_mean)
        self.assertEqual(qc_output["gRNA2_distance_mean"],
                         qc_stats.gRNA2_distance_mean)
        self.assertEqual(qc_output["gRNA1_distance_variance"],
                         qc_stats.gRNA1_distance_variance)
        self.assertEqual(qc_output["gRNA2_distance_variance"],
                         qc_stats.gRNA2_distance_variance)

    def test_reverse_complement_all_inputs(self):
        args = cli._parse_args(["--fastq", THREE_READ_R1_PATH, THREE_READ_I1_PATH, THREE_READ_I2_PATH,
                                "--library", PGPEN_ANNOTATION_REVCOMP_PATH,
                                "--gRNA1-revcomp",
                                "--gRNA2-revcomp",
                                "--barcodes", THREE_READ_BARCODES_REVCOMP_PATH,
                                "--barcode-revcomp",
                                "--output", self.test_output_path,
                                "--trim-strategy", "three-read"])
        cli.get_counts(args)

        self.assertTrue(os.path.exists(self.test_output_path))

        barcodes = barcode_reader.read_barcodes(THREE_READ_BARCODES_PATH)

        gRNA1s, gRNA2s, gRNA_mappings, id_mapping = library_reader.read_paired_guide_library_annotation(
            PGPEN_ANNOTATION_PATH)

        candidate_reads = read_trimmer.three_read_trim(
            THREE_READ_R1_PATH, THREE_READ_I1_PATH, THREE_READ_I2_PATH)

        paired_guide_counts = counter.get_counts(
            candidate_reads, gRNA_mappings, barcodes)

        file_counts = self.load_counts_from_output_file(
            self.test_output_path, barcodes)

        # paired_guide_counts will be have normal sequences as keys while file counts has reverse complement
        paired_guide_counts_revcomp = Counter()

        for ((gRNA1, gRNA2, barcode), count) in paired_guide_counts.items():
            if count:
                paired_guide_counts_revcomp[(reverse_complement.revcomp(gRNA1), reverse_complement.revcomp(gRNA2), barcode)] += count

        self.assertGreater(len(file_counts), 0)
        self.assertEqual(len(file_counts), len(paired_guide_counts_revcomp))

        for k in paired_guide_counts_revcomp:
            self.assertEqual(file_counts[k], paired_guide_counts_revcomp[k])

    def test_no_barcodes(self):
        args = cli._parse_args(["--fastq", THREE_READ_R1_PATH, THREE_READ_I1_PATH,
                                "--library", PGPEN_ANNOTATION_PATH,
                                "--output", self.test_output_path,
                                "--trim-strategy", "three-read"])
        cli.get_counts(args)

        self.assertTrue(os.path.exists(self.test_output_path))

        barcodes = barcode_reader.read_barcodes(THREE_READ_BARCODES_PATH)

        gRNA1s, gRNA2s, gRNA_mappings, id_mapping = library_reader.read_paired_guide_library_annotation(
            PGPEN_ANNOTATION_PATH)

        candidate_reads = read_trimmer.three_read_trim(
            THREE_READ_R1_PATH, THREE_READ_I1_PATH, THREE_READ_I2_PATH)

        paired_guide_counts = counter.get_counts(
            candidate_reads, gRNA_mappings, barcodes)

        grouped_paired_guide_counts = Counter()

        for ((gRNA1, gRNA2, barcode), count) in paired_guide_counts.items():
            if count:
                grouped_paired_guide_counts[(gRNA1, gRNA2, "X")] += count

        file_counts = self.load_counts_from_output_file(
            self.test_output_path, {"X": "count"})

        self.assertGreater(len(file_counts), 0)
        self.assertGreaterEqual(len(file_counts), len(grouped_paired_guide_counts)) # not going to be equal as some barcodes can be rejected for errors

        for k in paired_guide_counts:
            self.assertGreaterEqual(file_counts[k], grouped_paired_guide_counts[k])

    # TODO should we test if there are no barcodes but a trim strategy is passed in for it? or is that an okay behavior to just ignore the third trim

    def load_counts_from_output_file(self, output_path: str, barcodes: dict[str, str]) -> Counter[tuple[str, str, str]]:
        with open(output_path, 'r') as file:
            tsv_reader = csv.reader(file, delimiter='\t')

            sample_ids = None
            sample_id_to_barcode = {v: k for k, v in barcodes.items()}
            counts = Counter()

            for i, row in enumerate(tsv_reader):
                if i == 0:
                    sample_ids = row[3:]
                    continue

                gRNA1 = row[1]
                gRNA2 = row[2]

                for j in range(3, len(row)):
                    barcode = sample_id_to_barcode[sample_ids[j - 3]]

                    count = int(row[j])

                    if count: # don't store counts of zero in a counter
                        counts[(gRNA1, gRNA2, barcode)] += count

            return counts

    def load_qc_output(self, qc_path: str) -> dict:
        with open(qc_path, 'r') as file:
            return json.load(file)


if __name__ == "__main__":
    unittest.main()
