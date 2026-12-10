import unittest

import nagini_report_overview as overview


def rows_for(cnvs):
    findings = overview.classify_findings([], cnvs, [])
    return overview.variant_summary_rows(findings, [], cnvs, [], False, [])


def labels(rows):
    return [cell[0] for row in rows for cell in row[:1]]


class CnvBaselineNoticeTest(unittest.TestCase):
    def test_a_baseline_other_than_two_is_flagged_in_the_overview(self):
        cnvs = [{"event_type": "DIPLOID", "baseline_cn": "6", "rindels_ploidy": "5.2"}]
        notice = [row for row in rows_for(cnvs) if row[0][0] == "Copy number baseline"]
        self.assertEqual(len(notice), 1)
        self.assertIn("Rindels fitted ploidy 5.2", notice[0][1][0])
        self.assertIn("total CN 6", notice[0][1][0])
        self.assertEqual(notice[0][3][0], "CHECK")

    def test_no_notice_for_baseline_two_or_an_old_table(self):
        for cnv in ({"event_type": "DIPLOID", "baseline_cn": "2"}, {"event_type": "DIPLOID"}):
            self.assertNotIn("Copy number baseline", labels(rows_for([cnv])))


if __name__ == "__main__":
    unittest.main()
