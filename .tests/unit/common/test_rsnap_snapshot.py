import os
import tempfile
import unittest

import rsnap_snapshot as rs


class RsnapSnapshotTest(unittest.TestCase):
    def test_first_region_is_one_based_and_skips_comments(self):
        with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as handle:
            handle.write("track name=x\n# c\nNC_1\t99\t200\tgene\nNC_2\t0\t5\n")
        self.assertEqual(rs.first_region(handle.name), "NC_1:100-200")

    def test_missing_binary_leaves_empty_png_and_succeeds(self):
        with tempfile.TemporaryDirectory() as d:
            bed = os.path.join(d, "t.bed")
            open(bed, "w").write("NC_1\t0\t10\n")
            out = os.path.join(d, "x", "s.png")
            code = rs.main(["--binary", "/no/such/rsnap", "--bam", "a.bam", "--bed", bed,
                            "--ref", "r.fa", "--output", out])
            self.assertEqual(code, 0)
            self.assertEqual(os.path.getsize(out), 0)
