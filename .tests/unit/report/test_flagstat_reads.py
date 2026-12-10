import tempfile
import unittest
from pathlib import Path

import nagini_report_overview as overview
import nagini_report_parse as parse

# samtools >= 1.9, with a supplementary and a secondary alignment and unmapped reads.
FLAGSTAT = """\
130 + 0 in total (QC-passed reads + QC-failed reads)
100 + 0 primary
10 + 0 secondary
20 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
108 + 0 mapped (83.08% : N/A)
78 + 0 primary mapped (78.00% : N/A)
"""

OLD_FLAGSTAT = """\
130 + 0 in total (QC-passed reads + QC-failed reads)
10 + 0 secondary
20 + 0 supplementary
"""


def write(text):
    handle = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False)
    handle.write(text)
    handle.close()
    return handle.name


class FlagstatReadsTest(unittest.TestCase):
    def test_primary_line_counts_each_read_once_mapped_or_not(self):
        self.assertEqual(parse.parse_flagstat_reads(write(FLAGSTAT)), 100)

    def test_old_samtools_without_a_primary_line(self):
        self.assertEqual(parse.parse_flagstat_reads(write(OLD_FLAGSTAT)), 100)

    def test_missing_or_unreadable_file_is_none(self):
        self.assertIsNone(parse.parse_flagstat_reads(""))
        self.assertIsNone(parse.parse_flagstat_reads(str(Path(tempfile.gettempdir()) / "nope.txt")))
        self.assertIsNone(parse.parse_flagstat_reads(write("not a flagstat file\n")))

    def test_total_reads_prefers_flagstat_over_cramino_alignments(self):
        cramino = [{"Metric": "Number of alignments", "Value": "4"}]
        self.assertEqual(overview.read_metrics(cramino, [], {}).total_reads, "4")
        self.assertEqual(overview.read_metrics(cramino, [], {}, 100).total_reads, "100")


if __name__ == "__main__":
    unittest.main()
