import importlib.util
import tempfile
import unittest
from pathlib import Path
from nagini_paths import script_path


SCRIPT = script_path("sv_summary")
SPEC = importlib.util.spec_from_file_location("sv_summary", SCRIPT)
SUMMARY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(SUMMARY)


class SvSummaryTest(unittest.TestCase):
    def test_cytoband_lookup_and_iscn_notation(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            cytoband = Path(tmpdir) / "cytoBand.txt"
            cytoband.write_text(
                "chr1\t0\t100\tp36.33\tgneg\n"
                "chr2\t0\t100\tp25.3\tgneg\n"
            )
            lookup = SUMMARY.CytobandLookup(str(cytoband))
            self.assertEqual(lookup.get_band("1", 10), "p36.33")
            self.assertEqual(
                SUMMARY.cytogenetic_notation(
                    "BND", "chr1", 10, 10, "chr2", 20, lookup
                ),
                "t(1;2)(p36.33;p25.3)",
            )


class _Namespace:
    def __init__(self, **kwargs):
        self.__dict__.update(kwargs)


class SvSummaryMainTest(unittest.TestCase):
    """main() reads a module-level `snakemake`, so the test supplies one."""

    def _run(self, vcf_text, tmp, caller=None):
        vcf = tmp / "in.vcf"
        vcf.write_text(vcf_text)
        out = {name: tmp / f"out.{name}" for name in ("tsv", "translocations", "json")}
        params = _Namespace(caller=caller) if caller else _Namespace()
        SUMMARY.snakemake = _Namespace(
            input=_Namespace(vcf=str(vcf)),
            output=_Namespace(**{k: str(v) for k, v in out.items()}),
            params=params,
            wildcards=_Namespace(sample="gustaf1", type="T"),
        )
        try:
            SUMMARY.main()
        finally:
            del SUMMARY.snakemake
        rows = out["tsv"].read_text().splitlines()
        return rows[0].split("\t"), [line.split("\t") for line in rows[1:]]

    VCF = (
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr9\t100\t.\tA\tT\t30\tPASS\tDP=40\n"
        "chr9\t200\t.\tAC\tA\t30\tPASS\tDP=40\n"
        "chr9\t300\t.\tN\t<DEL>\t30\tPASS\tSVTYPE=DEL;END=900;SVLEN=-600\n"
        "chr9\t400\t.\tN\tN[chr21:500[\t30\tPASS\tDP=12\n"
    )

    def test_non_structural_records_are_skipped(self):
        """rindels --sv-lite writes SNVs and indels into the same VCF.

        Without the filter every one of those became an "OTHER" row, which
        turns a 200 MB VCF into a report table nobody can open.
        """

        with tempfile.TemporaryDirectory() as tmpdir:
            columns, rows = self._run(self.VCF, Path(tmpdir))

        self.assertEqual([row[columns.index("svtype")] for row in rows], ["DEL", "BND"])

    def test_a_breakend_carries_the_partner_position(self):
        """Naming chr20 without saying where on it is not a breakpoint.

        `end` equals `pos` for a breakend, so it could not stand in for the
        partner coordinate; the value was already being computed for the
        cytoband lookup and the ISCN notation.
        """

        with tempfile.TemporaryDirectory() as tmpdir:
            columns, rows = self._run(self.VCF, Path(tmpdir))

        by_type = {row[columns.index("svtype")]: row for row in rows}
        bnd = by_type["BND"]
        self.assertEqual(bnd[columns.index("chrom")], "chr9")
        self.assertEqual(bnd[columns.index("pos")], "400")
        self.assertEqual(bnd[columns.index("chrom2")], "chr21")
        self.assertEqual(bnd[columns.index("pos2")], "500")

    def test_an_intrachromosomal_sv_has_no_partner_position(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            columns, rows = self._run(self.VCF, Path(tmpdir))
        by_type = {row[columns.index("svtype")]: row for row in rows}
        # A DEL's second coordinate is `end` on the same chromosome.
        self.assertEqual(by_type["DEL"][columns.index("pos2")], "0")
        self.assertEqual(by_type["DEL"][columns.index("end")], "900")

    def test_a_symbolic_translocation_falls_back_to_info_end(self):
        """A TRA written with CHR2/END has no bracket notation to parse."""

        vcf = (
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr9\t1000\t.\tN\t<TRA>\t60\tPASS\tSVTYPE=TRA;CHR2=chr20;END=2000\n"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            columns, rows = self._run(vcf, Path(tmpdir))
        self.assertEqual(rows[0][columns.index("chrom2")], "chr20")
        self.assertEqual(rows[0][columns.index("pos2")], "2000")

    def test_the_caller_column_tags_each_row(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            columns, rows = self._run(self.VCF, Path(tmpdir), caller="Rindels")
        caller_at = columns.index("caller")
        self.assertEqual({row[caller_at] for row in rows}, {"Rindels"})

    def test_the_caller_defaults_to_sniffles2(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            columns, rows = self._run(self.VCF, Path(tmpdir))
        self.assertEqual({row[columns.index("caller")] for row in rows}, {"Sniffles2"})

    def test_a_rindels_breakend_pair_is_one_row_with_read_support(self):
        """Rindels writes each junction as two mate records; the table lists it once.

        Read support comes from the SV_* genotype fields, which the table
        used to drop, leaving only QUAL to judge a call by.
        """

        vcf = (
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPGX001\n"
            "chr13\t85927980\tSVBND_Xa\tA\tA[chr17:45759961[\t39.3\tPASS\t"
            "SVTYPE=BND;MATEID=SVBND_Xb;DP=3;AF=1.000;SV_ALT=4;SV_REF=26;"
            "SV_USABLE_DP=30;SV_VAF=0.1333\tGT:AD:DP\t0/1:0,3:3\n"
            "chr17\t45759961\tSVBND_Xb\tC\t]chr13:85927980]C\t39.3\tPASS\t"
            "SVTYPE=BND;MATEID=SVBND_Xa;DP=3;AF=1.000;SV_ALT=4;SV_REF=26;"
            "SV_USABLE_DP=30;SV_VAF=0.1333\tGT:AD:DP\t0/1:0,3:3\n"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            columns, rows = self._run(vcf, Path(tmpdir), caller="Rindels")
        self.assertEqual(len(rows), 1)
        row = rows[0]
        self.assertEqual(row[columns.index("chrom")], "chr13")
        self.assertEqual(row[columns.index("alt_reads")], "4")
        self.assertEqual(row[columns.index("depth")], "30")
        self.assertEqual(row[columns.index("vaf")], "0.133")

    def test_sniffles2_support_comes_from_support_and_dv_dr(self):
        vcf = (
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
            "chr9\t1000\tSniffles2.BND.1\tN\tN[chr22:2000[\t60\tPASS\t"
            "SVTYPE=BND;SUPPORT=7;AF=0.25\tGT:GQ:DR:DV\t0/1:60:21:7\n"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            columns, rows = self._run(vcf, Path(tmpdir))
        row = rows[0]
        self.assertEqual(row[columns.index("alt_reads")], "7")
        self.assertEqual(row[columns.index("depth")], "28")
        self.assertEqual(row[columns.index("vaf")], "0.250")

    def test_support_without_any_field_is_a_dot(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            columns, rows = self._run(self.VCF, Path(tmpdir))
        by_type = {row[columns.index("svtype")]: row for row in rows}
        self.assertEqual(by_type["DEL"][columns.index("alt_reads")], ".")
        self.assertEqual(by_type["DEL"][columns.index("vaf")], ".")

    def test_a_breakend_on_the_same_chromosome_is_not_a_translocation(self):
        vcf = (
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            "chr9\t1000\ta\tN\tN[chr9:1040[\t30\tPASS\tSVTYPE=BND\n"
            "chr9\t5000\tb\tN\tN[chr22:2000[\t30\tPASS\tSVTYPE=BND\n"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            columns, rows = self._run(vcf, Path(tmpdir))
        flags = [row[columns.index("translocation")] for row in rows]
        self.assertEqual(flags, ["False", "True"])

    def test_a_long_indel_becomes_an_insertion_or_deletion_but_a_short_one_does_not(self):
        insertion = "T" + "ACGT" * 1500  # 6 kb, the L1-sized case
        vcf = (
            "##fileformat=VCFv4.2\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            f"chr12\t20861140\t.\tT\t{insertion}\t30\tPASS\tDP=60;AF=0.4\n"
            "chr12\t20861200\t.\tT\tTG\t30\tPASS\tDP=60;AF=0.5\n"
            "chr12\t20861300\t.\t" + "A" * 80 + "\tA\t30\tPASS\tDP=60;AF=0.5\n"
            "chr12\t20861400\t.\tC\tT\t30\tPASS\tDP=60;AF=0.5\n"
        )
        with tempfile.TemporaryDirectory() as tmpdir:
            columns, rows = self._run(vcf, Path(tmpdir))
        got = [(r[columns.index("svtype")], r[columns.index("svlen")], r[columns.index("translocation")]) for r in rows]
        self.assertEqual(got, [("INS", "6000", "False"), ("DEL", "-79", "False")])
        self.assertNotIn(insertion, "\t".join("\t".join(r) for r in rows))


if __name__ == "__main__":
    unittest.main()
