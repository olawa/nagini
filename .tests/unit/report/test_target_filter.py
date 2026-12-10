import tempfile
import unittest
from pathlib import Path

import nagini_report_parse as parse


def bed(text):
    handle = tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False)
    handle.write(text)
    handle.close()
    return handle.name


class TargetFilterTest(unittest.TestCase):
    def setUp(self):
        self.regions = parse.read_bed_regions(bed("# c\nNC_1\t100\t200\nNC_2\t0\t50\n"))

    def test_small_variants_use_one_based_positions(self):
        rows = [
            {"Chromosome": "NC_1", "Position": 100},  # last base before the 0-based start
            {"Chromosome": "NC_1", "Position": 101},
            {"Chromosome": "NC_1", "Position": 200},
            {"Chromosome": "NC_1", "Position": 201},
            {"Chromosome": "NC_3", "Position": 150},
        ]
        kept = parse.filter_small_variants_to_regions(rows, self.regions)
        self.assertEqual([r["Position"] for r in kept], [101, 200])

    def test_sv_kept_when_span_or_either_breakpoint_is_inside(self):
        rows = [
            {"chrom": "NC_1", "pos": "50", "end": "150", "chrom2": "", "pos2": "0"},   # span overlaps
            {"chrom": "NC_3", "pos": "10", "end": "10", "chrom2": "NC_2", "pos2": "20"},  # mate inside
            {"chrom": "NC_3", "pos": "10", "end": "10", "chrom2": "NC_4", "pos2": "20"},  # neither
            {"chrom": "NC_1", "pos": "500", "end": "900", "chrom2": "", "pos2": "0"},  # outside
        ]
        kept = parse.filter_svs_to_regions(rows, self.regions)
        self.assertEqual([r["pos"] for r in kept], ["50", "10"])

    def test_rows_are_tagged_with_the_bed_name(self):
        regions = parse.read_bed_regions(bed("NC_1\t100\t200\tGENE_A\nNC_2\t0\t50\n"))
        snvs = parse.filter_small_variants_to_regions(
            [{"Chromosome": "NC_1", "Position": 150}, {"Chromosome": "NC_2", "Position": 10}], regions)
        self.assertEqual([r.get("Target") for r in snvs], ["GENE_A", None])
        self.assertEqual(parse.add_target_column(["Chromosome"], snvs), ["Chromosome", "Target"])
        self.assertEqual(parse.add_target_column(["Chromosome"], snvs[1:]), ["Chromosome"])

    def test_missing_bed_gives_no_regions(self):
        self.assertEqual(parse.read_bed_regions(""), {})


class CoverageSheetRowsTest(unittest.TestCase):
    ROWS = [
        {"chrom": "c1", "length": "100", "mean": "9"},
        {"chrom": "c1_region", "length": "100", "mean": "9"},
        {"chrom": "c2_region", "length": "0", "mean": "0"},
        {"chrom": "total", "length": "100", "mean": "9"},
        {"chrom": "total_region", "length": "40", "mean": "85"},
    ]

    def test_wgs_sheet_has_contigs_and_total_only(self):
        import nagini_report_overview as ov
        self.assertEqual([r["chrom"] for r in ov.whole_genome_rows(self.ROWS)], ["c1", "total"])

    def test_target_sheet_has_in_design_rows_only(self):
        import nagini_report_overview as ov
        self.assertEqual([r["chrom"] for r in ov.target_region_rows(self.ROWS)], ["c1_region", "total_region"])


class RindelsExtraRowsTest(unittest.TestCase):
    VCF = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
        "chr1\t150\t.\tA\tG\t50\tPASS\t.\tGT:DP\t0/1:30\n"
    )

    def vcf(self, text):
        handle = tempfile.NamedTemporaryFile("w", suffix=".vcf", delete=False)
        handle.write(text)
        handle.close()
        return handle.name

    def test_rindels_rows_sit_next_to_the_primary_caller(self):
        import nagini_report as report

        primary = self.vcf(self.VCF)
        rindels = self.vcf(self.VCF)
        _, snvs, _, extra = report.load_small_variants(
            primary, "ClairS-TO", "", "", "", rindels_snv_vcf=rindels)
        self.assertEqual([r["Caller"] for r in snvs], ["ClairS-TO"])
        self.assertEqual([r["Caller"] for r in extra], ["Rindels"])


class CallerSupportTest(unittest.TestCase):
    def row(self, caller, chrom, pos, chrom2, pos2):
        return {"caller": caller, "chrom": chrom, "pos": str(pos), "chrom2": chrom2, "pos2": str(pos2)}

    def test_same_junction_in_either_orientation_counts_each_caller_once(self):
        rows = [
            self.row("Rindels", "chr5", 71551098, "chr6", 33062534),
            self.row("SAVANA", "chr5", 71551098, "chr6", 33062533),
            self.row("Sniffles2", "chr6", 33062534, "chr5", 71551097),
            self.row("Sniffles2-mosaic", "chr6", 33062534, "chr5", 71551097),
            self.row("Rindels", "chr1", 10, "chr2", 20),
        ]
        columns, out = parse.add_caller_support(["caller"], rows)
        self.assertIn("Caller_support", columns)
        self.assertEqual([r["Caller_support"] for r in out], [3, 3, 3, 3, 1])
        self.assertEqual(out[0]["Supporting_callers"], "Rindels, SAVANA, Sniffles2")

    def test_far_apart_junctions_are_not_the_same(self):
        rows = [
            self.row("Rindels", "chr5", 100000, "chr6", 200000),
            self.row("SAVANA", "chr5", 105000, "chr6", 200000),
        ]
        _, out = parse.add_caller_support(["caller"], rows)
        self.assertEqual([r["Caller_support"] for r in out], [1, 1])


class RepeatFlagTest(unittest.TestCase):
    def test_breakends_in_a_repeat_are_flagged(self):
        index = parse.read_repeat_index(bed("chr4\t136294648\t136299490\tL1PA2\nchr12\t10\t20\tAluY\n"))
        rows = [
            {"chrom": "chr12", "pos": "20861160", "chrom2": "chr4", "pos2": "136295356"},
            {"chrom": "chr12", "pos": "15", "chrom2": "chr1", "pos2": "500"},
            {"chrom": "chr1", "pos": "1", "chrom2": "chr2", "pos2": "2"},
        ]
        columns, out = parse.add_repeat_column(["chrom"], rows, index)
        self.assertEqual([r["Repeat"] for r in out], ["2:L1PA2", "1:AluY", ""])
        self.assertIn("Repeat", columns)

    def test_no_repeat_bed_leaves_the_table_alone(self):
        columns, out = parse.add_repeat_column(["chrom"], [{"chrom": "chr1"}], parse.read_repeat_index(""))
        self.assertEqual(columns, ["chrom"])
        self.assertNotIn("Repeat", out[0])


class PerTargetCoverageTest(unittest.TestCase):
    def test_one_row_per_target_with_a_low_flag(self):
        path = bed("chr1\t99\t200\tGENE_A\t35.5\nchr2\t0\t50\tGENE_B\t4.25\nchr3\t10\t20\t12.0\n")
        rows = parse.read_target_regions(path)
        self.assertEqual([r["Target"] for r in rows], ["GENE_A", "GENE_B", "chr3:11-20"])
        self.assertEqual([r["Status"] for r in rows], ["OK", "LOW", "LOW"])
        self.assertEqual((rows[0]["Start"], rows[0]["End"], rows[0]["Length"]), (100, 200, 101))
        self.assertEqual(parse.read_target_regions(""), [])

    def test_low_coverage_regions_use_the_targets_when_given(self):
        import nagini_report_overview as overview

        rows = parse.read_target_regions(bed("chr1\t0\t10\tA\t30\nchr1\t20\t30\tB\t3\nchr1\t40\t50\tC\t8\n"))
        self.assertEqual(overview.low_coverage_regions([], rows), [("B", 3.0), ("C", 8.0)])


class TargetBreadthTest(unittest.TestCase):
    def test_share_of_bases_at_or_above_20x_per_target(self):
        import gzip, os, tempfile

        regions = parse.read_target_regions(bed("chr1\t0\t100\tA\t30\nchr1\t200\t300\tB\t10\nchr2\t0\t50\tC\t0\n"))
        path = tempfile.mktemp(suffix=".bed.gz")
        with gzip.open(path, "wt") as out:
            out.write("chr1\t0\t60\t25\nchr1\t60\t100\t5\nchr1\t150\t250\t40\nchr1\t250\t300\t3\nchr3\t0\t10\t99\n")
        rows = parse.add_target_breadth(regions, path)
        self.assertEqual([r[parse.BREADTH_COLUMN] for r in rows], [60.0, 50.0, 0.0])
        # A good mean depth does not save a target covered at 20x over 60 % of its bases.
        self.assertEqual([r["Status"] for r in rows], ["LOW", "LOW", "LOW"])

    def test_a_target_covered_over_90_percent_stays_ok(self):
        import gzip, tempfile

        regions = parse.read_target_regions(bed("chr1\t0\t100\tA\t30\n"))
        path = tempfile.mktemp(suffix=".bed.gz")
        with gzip.open(path, "wt") as out:
            out.write("chr1\t0\t95\t25\nchr1\t95\t100\t2\n")
        rows = parse.add_target_breadth(regions, path)
        self.assertEqual((rows[0][parse.BREADTH_COLUMN], rows[0]["Status"]), (95.0, "OK"))

    def test_missing_per_base_file_leaves_rows_alone(self):
        rows = parse.read_target_regions(bed("chr1\t0\t100\tA\t30\n"))
        self.assertEqual(parse.add_target_breadth(rows, ""), rows)
