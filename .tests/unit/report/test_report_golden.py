"""Whole-workbook facit for ``generate_report``.

Each scenario builds a set of input files, runs ``generate_report`` and compares
*every sheet, row and cell* it hands to the workbook writer with a stored copy
(``.tests/unit/golden/report_*.json``).  The scenarios are picked to reach the
branches the assertion-style tests in ``test_nagini_report.py`` and
``test_bcr_abl_report_regressions.py`` do not: a WGS-style run with every
optional input, no inputs at all, BCR::ABL1 with JSON read statistics,
co-existing phase states, an unreadable JSON, missing files, many low-coverage
regions, and an unparsable depth.

They exist so the report can be reorganised without changing a single cell.
See ``golden_support`` for how to regenerate the copies when a change is
intended.
"""

import gzip
import json
from pathlib import Path

import pytest

R = pytest.importorskip("nagini_report")
import nagini_report_xlsx as X  # noqa: E402
from golden_support import check  # noqa: E402
from test_nagini_report import write_test_inputs  # noqa: E402

PNG = bytes.fromhex(
    "89504e470d0a1a0a0000000d49484452000000010000000108060000001f15c4890000000d49444154789c6360f8cfc0000003010100c9fe92ef"
    "0000000049454e44ae426082"
)
CSQ = (
    '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations. Format: '
    'Allele|Consequence|IMPACT|SYMBOL|HGVSc|HGVSp|Existing_variation|ClinVar_CLNSIG|ClinVar_CLNREVSTAT|ClinVar_CLNDN">\n'
)
SV_HEADER = "sample\ttype\tsvtype\tchrom\tpos\tend\tchrom2\ttranslocation\tgenes\n"


def plain(value):
    """Sheets as plain lists/dicts; a ReportLayout keeps its rows and its image info."""

    if isinstance(value, X.ReportLayout):
        return {"rows": plain(list(value)), "image_info": plain(value.image_info)}
    if isinstance(value, (list, tuple)):
        return [plain(item) for item in value]
    if isinstance(value, dict):
        return {key: plain(item) for key, item in value.items()}
    return value


@pytest.fixture
def workbooks(monkeypatch):
    """Collect what ``generate_report`` passes to the workbook writer instead of writing it."""

    collected = []

    def collect(output, sheets):
        collected.append({"workbook": Path(output).name, "sheets": plain(sheets)})

    monkeypatch.setattr(R, "write_xlsx", collect)
    return collected


def write_vcf(path, count, caller_dp=True, gz=False):
    lines = ["##fileformat=VCFv4.2\n", CSQ, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\texample\n"]
    for i in range(count):
        chrom = ["chr1", "chrX", "chr9", "chrM", "chrY", "chr10"][i % 6]
        significance = "Pathogenic" if i % 2 == 0 else "Benign"
        impact = "HIGH" if i % 3 == 0 else "MODERATE"
        depth = f"DP={30 + i}" if caller_dp else "."
        lines.append(
            f"{chrom}\t{100 + i * 7}\t.\tA\tT\t60\t{'PASS' if i % 4 else 'LowQ'}\t"
            f"CSQ=T|missense_variant|{impact}|G{i}|c.1A>T|p.K1M|rs{i}|{significance}|crit|Dis{i};{depth}\t"
            f"GT:AF:DP:AD\t0/1:0.{i % 9 + 1}:{20 + i}:10,{i + 1}\n"
        )
    opener = gzip.open if gz else open
    with opener(path, "wt") as handle:
        handle.writelines(lines)


def write_coverage(path, rows):
    Path(path).write_text("chrom\tlength\tbases\tmean\n" + "".join(f"{c}\t{n}\t{n}\t{m}\n" for c, n, m in rows))


def test_wgs_style_everything(tmp_path, workbooks):
    root = tmp_path
    variants, sv, translocations, wgs, cramino, cytoband, cnv = write_test_inputs(root)
    write_vcf(root / "big.vcf.gz", 40, gz=True)
    (root / "t25.tsv").write_text(SV_HEADER + "".join(
        f"example\tN\tBND\tchr1\t{40 + i}\t{40 + i}\tchr2\tTrue\t{'GENE' + str(i) if i % 3 == 0 else '.'}\n" for i in range(25)))
    (root / "sv25.tsv").write_text(SV_HEADER + "".join(
        f"example\tN\t{['DEL', 'DUP', 'INS', 'INV'][i % 4]}\tchr1\t{20 + i}\t{30 + i}\t\tFalse\t"
        f"{'G' + str(i) if i % 2 else '.'}\n"
        for i in range(10)))
    (root / "cnv25.tsv").write_text(
        "chrom\tstart\tend\tlength_kb\tcopy_number\tstate\tevent_type\tlog2_ratio\tcytoband\tis_target_region\ttarget_genes\n"
        + "".join(
            f"chr{1 + i % 5}\t{1000 + i}\t{5000 + i}\t4.0\t{1 + i % 4}\t{'LOSS' if i % 3 == 0 else 'GAIN'}\t"
            f"{['LOSS', 'GAIN', 'AMPLIFICATION', 'DIPLOID'][i % 4]}\t0.{i}\tp1\t{'True' if i % 5 == 0 else 'False'}\tG\n"
            for i in range(40)))
    target = root / "target.tsv"
    write_coverage(target, [("total", 1000, 35.2), ("total_region", 500, 31.0)]
                   + [(f"chr{i}_region", 50 if i != 22 else 0, 5.0 + i * 1.7) for i in range(1, 23)])
    wgs_path = root / "wgs.tsv"
    write_coverage(wgs_path, [("chr1", 100, 6.1), ("total", 100, 6.1)])
    distribution = root / "dist.txt"
    distribution.write_text("total\t20\t0.93\ntotal\t30\t0.88\ntotal\t10\t0.99\n")
    target_cramino = root / "tcram.txt"
    target_cramino.write_text("Number of reads\t1234\nMedian identity\t97.5\nRead length N50\t900\n")
    cramino_all = root / "cram.txt"
    cramino_all.write_text(
        "Number of alignments\t5000\nYield [Gb]: 1.5\nMedian identity\t95.1\nRead length N50\t4000\nMedian read length\t900\n")
    demux = root / "demux.tsv"
    demux.write_text("sample\tbarcode\treads\tfraction\nexample\tbarcode01\t1000\t12.5%\n")
    ideogram = root / "ideo.png"
    ideogram.write_bytes(PNG)
    runs = {
        "tumor": dict(sample_type="T", platform="ont_r10", caller="ClairS-TO"),
        "normal_nocaller": dict(sample_type="N"),
    }
    for name, options in runs.items():
        sample_type = options.pop("sample_type")
        R.generate_report(
            str(root / f"{name}.xlsx"), "example", sample_type, "hg38", "VEP", str(root / "big.vcf.gz"),
            str(root / "sv25.tsv"), str(root / "t25.tsv"), str(wgs_path), str(target), str(cramino_all),
            str(cytoband), design_bed="/data/panel.bed", target_dist=str(distribution), demux_summary=str(demux),
            barcode="barcode01", cnv_tsv=str(root / "cnv25.tsv"), rindels_sv_tsv=str(root / "sv25.tsv"),
            savana_sv_tsv=str(root / "sv25.tsv"), savana_translocations_tsv=str(root / "t25.tsv"),
            sniffles2_mosaic_sv_tsv=str(root / "sv25.tsv"), sniffles2_mosaic_translocations_tsv=str(translocations),
            rindels_translocations_tsv=str(translocations), target_cramino=str(target_cramino), dna_number="DNA-1",
            cnv_ideogram=str(ideogram), **options)
    # a run with no inputs at all
    R.generate_report(str(root / "empty.xlsx"), "e", "T", "hg38", "", "", "", "", "", "", "")
    # a target summary without per-chromosome rows
    only_regions = root / "t2.tsv"
    write_coverage(only_regions, [("regionA", 10, 3.0), ("regionB", 10, 50.0), ("total", 20, 26.5)])
    R.generate_report(str(root / "nobyrows.xlsx"), "e", "T", "hg38", "", str(root / "big.vcf.gz"), "", "", str(wgs_path),
                      str(only_regions), str(cramino_all))
    check("report_wgs_style_everything", workbooks, tmp_path)


def write_bcr_inputs(root):
    (root / "fusion.tsv").write_text(
        "# yield_gb=2\n# total_reads=100000\nfusion_isoform\tstatus\tread_count\nb3a2\tPRIMARY\t500\ne1a2\tSECONDARY\t20\n")
    (root / "muts.tsv").write_text(
        "mutation\taa_change\tconsequence\tresistance_class\tstatus\tchrom\tpos\tref\talt\tdepth\tad_alt\t"
        "vaf_percent\tfilter_reason\n"
        "T315I\tp.Thr315Ile\tMISSENSE\tCURATED_RESISTANCE\tDETECTED\tchr9\t133748283\tC\tT\t1000\t500\t50\t\n"
        "E255K\tp.Glu255Lys\tMISSENSE\tCURATED_RESISTANCE\tSUBCLONAL\tchr9\t133738363\tG\tA\t900\t40\t4.4\t\n"
        "X1Y\tp.Xaa1Tyr\tMISSENSE\tUNCLASSIFIED\tDETECTED\tchr9\t133750000\tG\tA\t900\t90\t10\t\n"
        "K357E\tp.Lys357Glu\tMISSENSE\tUNCLASSIFIED\tREVIEW\tchr9\t133748408\tA\tG\t76352\t296\t0.388\t"
        "LINKED_NEIGHBOUR_REVIEW(BASEQ(site=25.0,neighbour=24.1<0.8x38.7))\n")
    (root / "exon.tsv").write_text("exon\tlength_bp\tmean_depth\nABL1_ex4\t100\t800\nABL1_ex5\t200\t1200\nBCR_ex1\t50\t10\n")
    (root / "sites.tsv").write_text(
        "chrom\tpos\tstatus\tdepth\tfilter_reason\tpanel_sites_expected\n"
        "chr9\t133748283\tDETECTED\t1000\t\t1\nchr9\t133738363\tDETECTED\t900\t\t1\n"
        "chr9\t100\tLOW_DEPTH\t3\tLOW_DEPTH\t1\nchr9\t100\tLOW_DEPTH\t3\tLOW_DEPTH\t1\n")
    write_vcf(root / "vd.vcf", 5, caller_dp=False)
    write_vcf(root / "rin.vcf", 4)  # reachable only as the uncompressed fallback of rin.vcf.gz
    write_vcf(root / "bcf.vcf.gz", 3, gz=True)


def run_bcr(root, name, **options):
    variants, sv, translocations, wgs, cramino, cytoband, cnv = write_test_inputs(root)
    R.generate_report(str(root / f"{name}.xlsx"), "S1", "T", "hg19", "", str(variants), "", "", "", "", str(cramino), **options)


def test_bcr_full_with_json_stats(tmp_path, workbooks):
    root = tmp_path
    write_bcr_inputs(root)
    (root / "fusion.json").write_text(json.dumps({"read_stats": {
        "yield_gb": 3.14159, "total_reads": 123456, "mean_qs": 17.256, "n50_bp": 1999.5, "median_bp": 1500.123,
        "on_target_accuracy": 98.123, "on_target_n50_bp": 1100.9, "on_target_reads": 777}}))
    (root / "phase.tsv").write_text("mutation_1\tmutation_2\tphase_state\nA\tB\tTRANS (POLYCLONAL)\n")
    run_bcr(root, "full", bcr_abl_fusion=str(root / "fusion.tsv"), bcr_abl_mutations=str(root / "muts.tsv"),
            bcr_abl_phasing=str(root / "phase.tsv"), bcr_abl_exon_coverage=str(root / "exon.tsv"),
            bcr_abl_all_sites=str(root / "sites.tsv"), bcr_abl_plot_png="",
            bcr_abl_vardictrust_vcf=str(root / "vd.vcf"), bcr_abl_rindels_vcf=str(root / "rin.vcf.gz"),
            bcr_abl_bcftools_vcf=str(root / "bcf.vcf.gz"))
    check("report_bcr_full_with_json_stats", workbooks, tmp_path)


def test_bcr_coexisting_and_header_stats_and_exon_depth(tmp_path, workbooks):
    root = tmp_path
    write_bcr_inputs(root)
    (root / "phase.tsv").write_text("mutation_1\tmutation_2\tphase_state\nA\tB\tCOEXISTING (COMPOUND + POLYCLONAL)\n")
    run_bcr(root, "co", bcr_abl_fusion=str(root / "fusion.tsv"), bcr_abl_mutations=str(root / "muts.tsv"),
            bcr_abl_phasing=str(root / "phase.tsv"), bcr_abl_exon_coverage=str(root / "exon.tsv"),
            bcr_abl_min_relative_depth=0.5, bcr_abl_min_depth=500.0, bcr_abl_vardictrust_vcf=str(root / "vd.vcf"))
    check("report_bcr_coexisting_and_header_stats_and_exon_depth", workbooks, tmp_path)


def test_bcr_bad_json_and_no_files(tmp_path, workbooks):
    root = tmp_path
    write_bcr_inputs(root)
    (root / "fusion.json").write_text("{not json")
    run_bcr(root, "badjson", bcr_abl_fusion=str(root / "fusion.tsv"))
    run_bcr(root, "missing", bcr_abl_fusion=str(root / "nope.tsv"), bcr_abl_exon_coverage=str(root / "exon.tsv"))
    check("report_bcr_bad_json_and_no_files", workbooks, tmp_path)


def test_many_low_coverage_regions_and_text_depth(tmp_path, workbooks):
    root = tmp_path
    write_bcr_inputs(root)
    variants, sv, translocations, wgs, cramino, cytoband, cnv = write_test_inputs(root)
    target = root / "target.tsv"
    write_coverage(target, [("total_region", 500, 3.0)] + [(f"chr{i}_region", 50, 2.0 + i * 0.5) for i in range(1, 23)])
    R.generate_report(str(root / "lowcov.xlsx"), "e", "T", "hg38", "", str(variants), "", "", str(wgs), str(target), str(cramino))
    # a depth the depth filter cannot parse
    (root / "text_depth.vcf").write_text(
        "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\texample\n"
        "chr9\t133748283\t.\tC\tT\t60\tPASS\tDP=x\tGT:AF:DP:AD\t0/1:0.5:x:1,1\n")
    run_bcr(root, "textdepth", bcr_abl_fusion=str(root / "fusion.tsv"), bcr_abl_mutations=str(root / "muts.tsv"),
            bcr_abl_exon_coverage=str(root / "exon.tsv"), bcr_abl_min_relative_depth=0.5, bcr_abl_min_depth=500.0,
            bcr_abl_vardictrust_vcf=str(root / "text_depth.vcf"))
    check("report_many_low_coverage_regions_and_text_depth", workbooks, tmp_path)
