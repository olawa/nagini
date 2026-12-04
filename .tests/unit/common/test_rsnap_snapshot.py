import os
import tempfile
import unittest

import rsnap_snapshot as rs


class RsnapSnapshotTest(unittest.TestCase):
    def test_first_region_is_one_based_and_skips_comments(self):
        with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as handle:
            handle.write("track name=x\n# c\nNC_1\t99\t200\tgene\nNC_2\t0\t5\n")
        self.assertEqual(rs.first_region(handle.name), ("NC_1", 99, 200))

    def test_window_is_flank_plus_target_and_caps_large_targets(self):
        self.assertEqual(rs.snapshot_region("c", 99, 200, 10, 50, None), "c:90-159")
        self.assertEqual(rs.snapshot_region("c", 100000, 900000, 10000, 50000, None), "c:90001-160000")

    def test_window_stays_inside_the_contig(self):
        self.assertEqual(rs.snapshot_region("c", 5, 100, 10000, 50000, 500), "c:1-500")

    def test_missing_binary_leaves_empty_png_and_succeeds(self):
        with tempfile.TemporaryDirectory() as d:
            bed = os.path.join(d, "t.bed")
            open(bed, "w").write("NC_1\t0\t10\n")
            out = os.path.join(d, "x", "s.png")
            code = rs.main(["--binary", "/no/such/rsnap", "--bam", "a.bam", "--bed", bed,
                            "--ref", "r.fa", "--output", out])
            self.assertEqual(code, 0)
            self.assertEqual(os.path.getsize(out), 0)
