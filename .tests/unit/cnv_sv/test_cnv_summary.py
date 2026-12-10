import gzip
import importlib.util
import tempfile
import unittest
from pathlib import Path
from nagini_paths import script_path

SCRIPT = script_path("cnv_summary")
SPEC = importlib.util.spec_from_file_location("cnv_summary", SCRIPT)
CNV_SUMMARY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(CNV_SUMMARY)


class CnvSummaryTest(unittest.TestCase):
    def test_a_gzipped_cytoband_file_is_read(self):
        """UCSC ships cytoBand gzipped, and plain open() yields binary noise.

        The failure mode is silent: no exception, just no band annotation, so
        this asserts the bands actually come back.
        """

        with tempfile.TemporaryDirectory() as tmpdir:
            plain = Path(tmpdir) / "cytoBand.txt"
            rows = "chr9\t0\t2200000\tp24.3\tgneg\nchr9\t2200000\t4600000\tp24.2\tgpos25\n"
            plain.write_text(rows)
            gzipped = Path(tmpdir) / "cytoBand.txt.gz"
            with gzip.open(gzipped, "wt") as handle:
                handle.write(rows)

            for path in (plain, gzipped):
                lookup = CNV_SUMMARY.CytobandLookup(str(path))
                self.assertEqual(lookup.get_band("chr9", 1000), "p24.3", path.name)
                self.assertEqual(lookup.get_band("chr9", 3000000), "p24.2", path.name)

    def test_a_gzipped_target_bed_is_read(self):
        """A design or SV-annotation BED can be bgzipped, as on marvin."""

        with tempfile.TemporaryDirectory() as tmpdir:
            bed = Path(tmpdir) / "targets.bed.gz"
            with gzip.open(bed, "wt") as handle:
                handle.write("chr9\t100\t200\tABL1\n")
            intervals = CNV_SUMMARY.read_target_bed(str(bed))
            self.assertEqual(intervals["chr9"], [(100, 200, "ABL1")])

    def test_classify_event(self):
        self.assertEqual(CNV_SUMMARY.classify_event(1, 2, "Amp", 0.5), "GAIN")
        self.assertEqual(CNV_SUMMARY.classify_event(2, 3, "Amp", 1.2), "AMPLIFICATION")
        self.assertEqual(CNV_SUMMARY.classify_event(0, 1, "Del", -0.8), "LOSS")
        self.assertEqual(CNV_SUMMARY.classify_event(1, 1, "Diploid", 0.0), "DIPLOID")
        self.assertEqual(CNV_SUMMARY.classify_event(0, 2, "LOH", 0.0), "LOH")

    def test_parse_ascat_bed_and_process(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ascat_path = Path(tmpdir) / "sample.ascat.bed"
            ascat_path.write_text(
                "# ASCAT-style Heuristic Copy Number Segments (exploratory, internal markers)\n"
                "# Heuristic Purity: 0.950\n"
                "# Heuristic Ploidy: 2.100\n"
                "# Columns: chrom, start, end, CN_A, CN_B, BAF, logR, n_sites, state, n_het, n_hom, n_total\n"
                "chr9\t38000000\t45000000\t0\t1\t0.000\t-0.900\t15\tDel\t0\t15\t15\n"
                "chr21\t13000000\t46000000\t2\t3\t0.333\t1.250\t80\tAmp\t50\t30\t80\n"
                "chr1\t10000\t50000000\t1\t1\t0.500\t0.010\t100\tDiploid\t50\t50\t100\n"
            )

            target_bed_path = Path(tmpdir) / "targets.bed"
            target_bed_path.write_text(
                "chr9\t37976085\t44500000\tPAX5\n"
                "chr21\t12991260\t46699124\tRUNX1\n"
            )

            rows, summary = CNV_SUMMARY.process_cnv_segments(
                ascat_bed=str(ascat_path),
                target_bed=str(target_bed_path),
                cytoband_file="",
                sample="TEST_SAMPLE",
                sample_type="T",
            )

            self.assertEqual(summary["purity"], 0.950)
            self.assertEqual(summary["ploidy"], 2.100)
            self.assertEqual(summary["total_segments"], 3)
            self.assertEqual(summary["gains"], 1)
            self.assertEqual(summary["losses"], 1)
            self.assertEqual(summary["target_overlapping_cnvs"], 2)

            # chr9 deletion
            chr9_row = next(r for r in rows if r["chrom"] == "chr9")
            self.assertEqual(chr9_row["event_type"], "LOSS")
            self.assertEqual(chr9_row["copy_number"], 1)
            self.assertTrue(chr9_row["is_target_region"])
            self.assertEqual(chr9_row["target_genes"], "PAX5")

            # chr21 amplification
            chr21_row = next(r for r in rows if r["chrom"] == "chr21")
            self.assertEqual(chr21_row["event_type"], "AMPLIFICATION")
            self.assertEqual(chr21_row["copy_number"], 5)
            self.assertTrue(chr21_row["is_target_region"])
            self.assertEqual(chr21_row["target_genes"], "RUNX1")

            # chr1 diploid
            chr1_row = next(r for r in rows if r["chrom"] == "chr1")
            self.assertEqual(chr1_row["event_type"], "DIPLOID")
            self.assertEqual(chr1_row["copy_number"], 2)
            self.assertFalse(chr1_row["is_target_region"])

    def test_a_flat_genome_fitted_at_a_high_ploidy_is_not_an_amplification(self):
        """Rindels' heuristic fit has no unique answer on a flat genome and can
        settle on ploidy 6. Every chromosome at 3+3 is then the baseline, and
        only what departs from it is an event."""

        with tempfile.TemporaryDirectory() as tmpdir:
            ascat_path = Path(tmpdir) / "flat.ascat.bed"
            ascat_path.write_text(
                "# Heuristic Purity: 1.000\n"
                "# Heuristic Ploidy: 5.200\n"
                "NC_1\t0\t240000000\t3\t3\t0.400\t0.030\t11556\tBalAmp\t1\t1\t2\n"
                "NC_2\t0\t240000000\t3\t3\t0.400\t0.050\t12243\tBalAmp\t1\t1\t2\n"
                "NC_3\t0\t50000000\t4\t3\t0.430\t0.300\t3000\tAmp\t1\t1\t2\n"
                "NC_Y\t0\t11000000\t1\t1\t0.500\t-2.589\t100\tDiploid\t1\t1\t2\n"
            )
            rows, summary = CNV_SUMMARY.process_cnv_segments(
                ascat_bed=str(ascat_path), target_bed="", cytoband_file=""
            )
            self.assertEqual(summary["baseline_cn"], 6)
            by_chrom = {r["chrom"]: r for r in rows}
            self.assertEqual(by_chrom["NC_1"]["event_type"], "DIPLOID")
            self.assertEqual(by_chrom["NC_2"]["event_type"], "DIPLOID")
            self.assertEqual(by_chrom["NC_3"]["event_type"], "GAIN")  # 7 against 6
            self.assertEqual(by_chrom["NC_Y"]["event_type"], "LOSS")
            self.assertEqual(by_chrom["NC_1"]["baseline_cn"], 6)
            self.assertEqual(by_chrom["NC_1"]["rindels_ploidy"], 5.2)
            self.assertEqual(summary["gains"], 1)

    def test_baseline_stays_two_when_no_copy_number_dominates(self):
        segments = [
            {"cn_a": 1, "cn_b": 1, "start": 0, "end": 40},
            {"cn_a": 2, "cn_b": 2, "start": 0, "end": 30},
            {"cn_a": 3, "cn_b": 3, "start": 0, "end": 30},
        ]
        self.assertEqual(CNV_SUMMARY.baseline_copy_number(segments), 2)
        self.assertEqual(CNV_SUMMARY.baseline_copy_number([]), 2)

    def test_amplification_is_three_copies_above_the_baseline(self):
        self.assertEqual(CNV_SUMMARY.classify_event(2, 2, "", 0.0, 2), "GAIN")
        self.assertEqual(CNV_SUMMARY.classify_event(3, 3, "", 0.0, 3), "AMPLIFICATION")
        self.assertEqual(CNV_SUMMARY.classify_event(3, 3, "", 0.0, 6), "DIPLOID")

    def test_depth_only_segments_are_read_when_there_is_no_ascat_result(self):
        """--no-ascat leaves a header-only X.ascat.bed and Rindels' depth-only
        segments in X.cnv.segments.bed (total CN against the autosome median)."""

        with tempfile.TemporaryDirectory() as tmpdir:
            ascat = Path(tmpdir) / "s.ascat.bed"
            ascat.write_text("# ASCAT-style Heuristic Copy Number Segments\n# Columns: chrom, start, end\n")
            (Path(tmpdir) / "s.cnv.segments.bed").write_text(
                "# Depth-only CNV Segments (read-depth log2 ratio; no BAF/ASCAT)\n"
                "# Window size (bp): 100000\n"
                "# Baseline Total CN: 2\n"
                "# Columns: chrom, start, end, logR, cn, state, n_windows, z_score\n"
                "NC_1\t0\t240000000\t0.012\t2\tNeutral\t2400\t0.25\n"
                "NC_21\t0\t46000000\t0.585\t3\tGain\t460\t48.20\n"
                "NC_9\t0\t20000000\t-1.0\t1\tDel\t200\t-30.00\n"
                "NC_7\t0\t10000000\t2.5\t8\tAmp\t100\t60.00\n"
            )
            rows, summary = CNV_SUMMARY.process_cnv_segments(
                ascat_bed=str(ascat), target_bed="", cytoband_file=""
            )
            by_chrom = {r["chrom"]: r for r in rows}
            self.assertEqual(summary["segmentation"], "depth-only")
            self.assertEqual(summary["baseline_cn"], 2)
            self.assertEqual(by_chrom["NC_1"]["event_type"], "DIPLOID")
            self.assertEqual(by_chrom["NC_21"]["event_type"], "GAIN")
            self.assertEqual(by_chrom["NC_9"]["event_type"], "LOSS")
            self.assertEqual(by_chrom["NC_7"]["event_type"], "AMPLIFICATION")
            self.assertEqual(by_chrom["NC_21"]["copy_number"], 3)
            self.assertEqual(by_chrom["NC_21"]["cn_a"], "")  # no allele split without ASCAT
            self.assertEqual(summary["gains"], 2)
            self.assertEqual(summary["losses"], 1)

    def test_ascat_wins_when_it_has_segments(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            ascat = Path(tmpdir) / "s.ascat.bed"
            ascat.write_text("chr1\t0\t1000\t1\t1\t0.5\t0.0\t5\tDiploid\t1\t1\t2\n")
            (Path(tmpdir) / "s.cnv.segments.bed").write_text("chr1\t0\t1000\t1.0\t4\tAmp\t10\t9.0\n")
            _rows, summary = CNV_SUMMARY.process_cnv_segments(
                ascat_bed=str(ascat), target_bed="", cytoband_file=""
            )
            self.assertEqual(summary["segmentation"], "ASCAT")


if __name__ == "__main__":
    unittest.main()
