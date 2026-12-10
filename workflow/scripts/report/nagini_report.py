"""Create the XLSX summary for a nagini analysis.

Sheets are built as plain lists of rows and handed to xlsxwriter, the same
writer the other Clinical Genomics Uppsala pipelines use.  A cell is either a
value or a ``(value, style_id)`` pair; the style vocabulary is defined next to
the writer below.
"""

import argparse
import bisect
import collections
import csv
import gzip
import os

import re

import sys
from typing import Any, Dict

try:
    from bcr_abl_report_utils import (
        active_resistance_mutations,
        calculate_bcr_abl_depth_cutoff,
        format_vaf,
        describe_review,
        is_resistance_associated,
        panel_assessment,
        review_mutations,
        summarize_phasing,
    )
except ImportError:  # run as a Snakemake script: the BCR-ABL1 helpers live in a sibling folder
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bcr_abl"))
    from bcr_abl_report_utils import (
        active_resistance_mutations,
        calculate_bcr_abl_depth_cutoff,
        format_vaf,
        describe_review,
        is_resistance_associated,
        panel_assessment,
        review_mutations,
        summarize_phasing,
    )

try:
    import xlsxwriter
except ImportError:
    xlsxwriter = None

# These now live in sibling modules; they are imported back so that nagini_summary_report and the tests
# can keep importing them from nagini_report.
from nagini_report_parse import (
    open_text,
    parse_info,
    CytobandLookup,
    _first_annotation_value,
    _first_annotation,
    _annotation_fields,
    parse_mosdepth_dist,
    read_bed_regions,
    filter_small_variants_to_regions,
    filter_svs_to_regions,
    add_target_column,
    add_caller_support,
    add_repeat_column,
    read_repeat_index,
    read_target_regions,
    TARGET_COLUMNS,
    BREADTH_COLUMN,
    add_target_breadth,
    parse_demux_info,
    parse_small_variant_vcf,
    parse_tsv,
    _sv_position,
    preview_rows,
    _float_or_zero,
    merge_caller_rows,
    annotate_sv_rows,
    _is_pathogenic_clinvar,
    parse_cramino,
    parse_flagstat_reads,
    _identity_metric,
    _find_metric,
    parse_bcr_abl_tsv,
    merge_small_variants,
)
from nagini_report_xlsx import (
    table,
    _BASE,
    _BORDER,
    STYLE_SPECS,
    LAYOUT,
    TABLE,
    _ILLEGAL_SHEET_CHARS,
    _CONTROL_CHARS,
    _cell_value_and_style,
    safe_sheet_name,
    _column_widths,
    ReportLayout,
    write_xlsx,
)
from nagini_report_bcr_abl import (
    _style_tki_response,
    _THREE_TO_ONE,
    normalize_aa_notation,
    _match_caller_variant_to_branford,
    build_bcr_abl_sheet,
    has_bcr_abl_inputs,
    read_bcr_abl_stats,
    kinase_domain_depth,
    depth_filter,
    branford_snv_rows,
    bcr_abl_caller_label,
    bcr_abl_overview_rows,
)
from nagini_report_overview import (
    read_metrics,
    mean_coverages,
    low_coverage_regions,
    whole_genome_rows,
    target_region_rows,
    classify_findings,
    small_variant_caller_label,
    metadata_rows,
    bcr_abl_quality_rows,
    targeted_quality_rows,
    variant_summary_rows,
    pathogenic_preview_rows,
    cnv_preview_rows,
    translocation_preview_rows,
    low_coverage_rows,
)


def _resolve_vcf(path):
    """A VCF path, falling back to the uncompressed file when the .gz is missing or empty.

    Rindels and bcftools write ``.vcf.gz`` in some runs and a plain ``.vcf``
    in others (their output is only compressed when the rule gets to it).
    """
    if (not os.path.isfile(path) or os.path.getsize(path) == 0) and path.endswith(".gz"):
        uncompressed = path[:-3]
        if os.path.isfile(uncompressed) and os.path.getsize(uncompressed) > 0:
            return uncompressed
    return path


def load_small_variants(snv_vcf, caller, vardictrust_vcf, rindels_vcf, bcftools_vcf, rindels_snv_vcf=""):
    """The primary caller's variants, and those of the extra BCR-ABL1 callers kept apart.

    With no small-variant caller of its own (the rindels assay) the primary
    set is read from Rindels' VCF instead.
    """
    rindels_as_extra = bool(snv_vcf and rindels_snv_vcf and not rindels_vcf)
    if not snv_vcf and rindels_snv_vcf:
        snv_vcf, caller = _resolve_vcf(rindels_snv_vcf), "Rindels"
    snv_columns, snvs, detected_caller = parse_small_variant_vcf(snv_vcf, default_caller=caller)

    other_caller_snvs = []
    if vardictrust_vcf and os.path.isfile(vardictrust_vcf):
        _, vardict_snvs, _ = parse_small_variant_vcf(vardictrust_vcf, default_caller="VarDictRust")
        other_caller_snvs.extend(vardict_snvs)

    if rindels_as_extra:
        rindels_vcf = rindels_snv_vcf
    for vcf, name in ((rindels_vcf, "Rindels"), (bcftools_vcf, "bcftools")):
        if vcf:
            vcf = _resolve_vcf(vcf)
            if os.path.isfile(vcf):
                _, extra_snvs, _ = parse_small_variant_vcf(vcf, default_caller=name)
                other_caller_snvs.extend(extra_snvs)

    return snv_columns, snvs, detected_caller, other_caller_snvs


def _annotated_table(path, cytobands):
    columns, rows = parse_tsv(path)
    return annotate_sv_rows(columns, rows, cytobands)


def load_sv_tables(cytoband, sv_tsv, translocations_tsv, rindels_sv_tsv, rindels_translocations_tsv,
                   savana_sv_tsv, savana_translocations_tsv,
                   sniffles2_mosaic_sv_tsv, sniffles2_mosaic_translocations_tsv):
    """Structural variants and translocations from every caller, in one table each.

    Two or three callers reach breakpoints by different evidence: Sniffles2
    from split and spanning reads, Rindels --sv-lite from pair and clip
    evidence without assembly, and SAVANA from somatic classification against
    1000G germline SVs. One table with a Caller column lets a breakpoint
    call be corroborated instead of read from one caller alone.  The
    mosaic-mode Sniffles2 run reports low-allele-fraction SVs only, so its
    rows add to the ordinary Sniffles2 rows rather than repeat them.
    """
    cytobands = CytobandLookup(cytoband)
    sv_columns, svs = _annotated_table(sv_tsv, cytobands)
    translocation_columns, translocations = _annotated_table(translocations_tsv, cytobands)
    rindels_sv_columns, rindels_svs = _annotated_table(rindels_sv_tsv, cytobands)
    rindels_trans_columns, rindels_translocations = _annotated_table(rindels_translocations_tsv, cytobands)
    savana_sv_columns, savana_svs = _annotated_table(savana_sv_tsv, cytobands)
    savana_trans_columns, savana_translocations = _annotated_table(savana_translocations_tsv, cytobands)
    mosaic_sv_columns, mosaic_svs = _annotated_table(sniffles2_mosaic_sv_tsv, cytobands)
    mosaic_trans_columns, mosaic_translocations = _annotated_table(sniffles2_mosaic_translocations_tsv, cytobands)
    sv_columns, svs = merge_caller_rows(
        (sv_columns, svs, "Sniffles2"),
        (mosaic_sv_columns, mosaic_svs, "Sniffles2-mosaic"),
        (rindels_sv_columns, rindels_svs, "Rindels"),
        (savana_sv_columns, savana_svs, "SAVANA"),
    )
    translocation_columns, translocations = merge_caller_rows(
        (translocation_columns, translocations, "Sniffles2"),
        (mosaic_trans_columns, mosaic_translocations, "Sniffles2-mosaic"),
        (rindels_trans_columns, rindels_translocations, "Rindels"),
        (savana_trans_columns, savana_translocations, "SAVANA"),
    )
    return sv_columns, svs, translocation_columns, translocations


def _ideogram_sheet(cnv_ideogram, sample, reference_build):
    """The whole-genome ideogram on its own sheet, or None when there is no image.

    It goes on its own sheet rather than onto the CNVs table: the image would
    sit under a sheet whose row count varies with the sample, and a
    whole-genome picture is what a reader opens first.
    """
    if not (cnv_ideogram and os.path.isfile(cnv_ideogram) and os.path.getsize(cnv_ideogram) > 0):
        return None
    ideogram_rows = [
        [("WHOLE-GENOME IDEOGRAM", 2), ("", 2), ("", 2), ("", 2)],
        [("Sample", 7), (sample, 0), ("Reference Genome", 7), (reference_build, 0)],
        [("Source", 7), ("Rindels read-count density and BAF", 0), ("", 0), ("", 0)],
        [("", 0), ("", 0), ("", 0), ("", 0)],
    ]
    return (
        "Ideogram",
        ReportLayout(
            ideogram_rows,
            image_info={
                "path": cnv_ideogram,
                "cell": "A6",
                "x_scale": 0.45,
                "y_scale": 0.45,
            },
        ),
        LAYOUT,
    )


def generate_report(output, sample, sample_type, reference_build, annotation, snv_vcf,
                    sv_tsv, translocations_tsv, wgs_coverage, target_coverage, cramino,
                    cytoband="", caller="", design_bed="", platform="",
                    target_dist="", demux_summary="", barcode="",
                    bcr_abl_fusion="", bcr_abl_mutations="", bcr_abl_phasing="",
                    bcr_abl_exon_coverage="", bcr_abl_all_sites="", bcr_abl_plot_png="", cnv_tsv="",
                    rindels_sv_tsv="", rindels_translocations_tsv="",
                    savana_sv_tsv="", savana_translocations_tsv="",
                    sniffles2_mosaic_sv_tsv="", sniffles2_mosaic_translocations_tsv="",
                    target_cramino="",
                    flagstat="",
                    dna_number="",
                    cnv_ideogram="",
                    bcr_abl_vardictrust_vcf="",
                    bcr_abl_rindels_vcf="",
                    bcr_abl_bcftools_vcf="",
                    bcr_abl_min_relative_depth=0.10,
                    bcr_abl_min_depth=50.0,
                    rindels_snv_vcf="", target_only=False, rsnap_png="", repeat_bed="", target_regions="", target_per_base=""):
    """Read every input, build the sheets and write the workbook.

    The steps, in order: parse the inputs; decide whether this is a BCR-ABL1
    run; merge the small-variant callers; build the Overview from the parsed
    tables; add the BCR-ABL1 and Ideogram sheets and one sheet per table.
    """
    snv_columns, snvs, detected_caller, other_caller_snvs = load_small_variants(
        snv_vcf, caller, bcr_abl_vardictrust_vcf, bcr_abl_rindels_vcf, bcr_abl_bcftools_vcf,
        rindels_snv_vcf=rindels_snv_vcf,
    )

    cnv_columns, cnvs = parse_tsv(cnv_tsv)
    sv_columns, svs, translocation_columns, translocations = load_sv_tables(
        cytoband, sv_tsv, translocations_tsv, rindels_sv_tsv, rindels_translocations_tsv,
        savana_sv_tsv, savana_translocations_tsv,
        sniffles2_mosaic_sv_tsv, sniffles2_mosaic_translocations_tsv,
    )
    sv_callers = [
        name for name, path in (
            ("Sniffles2", sv_tsv), ("Sniffles2-mosaic", sniffles2_mosaic_sv_tsv),
            ("Rindels", rindels_sv_tsv), ("SAVANA", savana_sv_tsv),
        ) if path
    ]
    translocation_columns, translocations = add_caller_support(translocation_columns, translocations)
    translocation_columns, translocations = add_repeat_column(
        translocation_columns, translocations, read_repeat_index(repeat_bed))
    if target_only and design_bed:
        regions = read_bed_regions(design_bed)
        snvs = filter_small_variants_to_regions(snvs, regions)
        svs = filter_svs_to_regions(svs, regions)
        translocations = filter_svs_to_regions(translocations, regions)
        snv_columns = add_target_column(snv_columns, snvs)
        sv_columns = add_target_column(sv_columns, svs)
        translocation_columns = add_target_column(translocation_columns, translocations)
    wgs_columns, wgs_rows = parse_tsv(wgs_coverage)
    target_columns, target_rows = parse_tsv(target_coverage)
    per_target = add_target_breadth(read_target_regions(target_regions), target_per_base)
    per_target_columns = list(TARGET_COLUMNS)
    if per_target and BREADTH_COLUMN in per_target[0]:
        per_target_columns.insert(per_target_columns.index("Status"), BREADTH_COLUMN)
    cramino_columns, cramino_rows = parse_cramino(cramino)
    _target_cramino_columns, target_cramino_rows = parse_cramino(target_cramino)

    bcr_abl_fusion_rows = parse_bcr_abl_tsv(bcr_abl_fusion)
    bcr_abl_mutation_rows = parse_bcr_abl_tsv(bcr_abl_mutations)
    bcr_abl_phasing_rows = parse_bcr_abl_tsv(bcr_abl_phasing)
    bcr_abl_exon_rows = parse_bcr_abl_tsv(bcr_abl_exon_coverage)
    bcr_abl_all_sites_rows = parse_bcr_abl_tsv(bcr_abl_all_sites)
    has_bcr_abl = has_bcr_abl_inputs(
        bcr_abl_fusion_rows, bcr_abl_mutation_rows, bcr_abl_phasing_rows,
        bcr_abl_exon_rows, bcr_abl_all_sites_rows,
        (bcr_abl_fusion, bcr_abl_mutations, bcr_abl_phasing, bcr_abl_exon_coverage, bcr_abl_all_sites),
    )

    bcr_read_stats = read_bcr_abl_stats(bcr_abl_fusion) if has_bcr_abl else {}
    kd_val, kd_depth_label = kinase_domain_depth(bcr_abl_all_sites_rows, bcr_abl_exon_rows)

    min_depth_cutoff = 0.0
    if has_bcr_abl and kd_val > 0:
        min_depth_cutoff = calculate_bcr_abl_depth_cutoff(
            kd_val, bcr_abl_min_relative_depth, bcr_abl_min_depth
        )

    if has_bcr_abl and min_depth_cutoff > 0:
        passes_depth = depth_filter(min_depth_cutoff)
        other_caller_snvs = [v for v in other_caller_snvs if passes_depth(v)]
        snvs = [v for v in snvs if passes_depth(v)]

    branford_snvs = branford_snv_rows(bcr_abl_mutation_rows)

    if has_bcr_abl:
        for v in other_caller_snvs:
            v["VAF"] = format_vaf(v.get("VAF", ""), scale="fraction")
        for v in snvs:
            v["VAF"] = format_vaf(v.get("VAF", ""), scale="fraction")

    snvs = merge_small_variants(snvs, branford_snvs, other_caller_snvs)
    findings = classify_findings(snvs, cnvs, svs)

    metrics = read_metrics(
        cramino_rows, target_cramino_rows, bcr_read_stats, parse_flagstat_reads(flagstat)
    )
    wgs_cov, target_cov = mean_coverages(wgs_rows, target_rows)
    low_cov_20x = [] if has_bcr_abl else low_coverage_regions(target_rows, per_target)

    if has_bcr_abl:
        caller_display = bcr_abl_caller_label(
            bcr_abl_mutation_rows, bcr_abl_vardictrust_vcf, bcr_abl_rindels_vcf,
            bcr_abl_bcftools_vcf, detected_caller,
        )
        quality_rows = bcr_abl_quality_rows(metrics, bcr_abl_fusion_rows, kd_val, kd_depth_label)
    else:
        caller_display = small_variant_caller_label(detected_caller, platform)
        quality_rows = targeted_quality_rows(
            metrics, wgs_cov, target_cov, target_dist, bool(target_cramino_rows)
        )

    overview = metadata_rows(
        sample, sample_type, reference_build, annotation, dna_number, barcode,
        caller_display, has_bcr_abl, design_bed, demux_summary,
        sv_caller="Sniffles2" if (sv_tsv or not sv_callers) else ", ".join(sv_callers),
    )
    overview += quality_rows
    overview += variant_summary_rows(findings, snvs, cnvs, translocations, has_bcr_abl, low_cov_20x)
    if has_bcr_abl:
        overview += bcr_abl_overview_rows(
            bcr_abl_fusion_rows, bcr_abl_mutation_rows, bcr_abl_phasing_rows, bcr_abl_all_sites_rows
        )
    overview += pathogenic_preview_rows(findings.pathogenic_snvs)
    overview += cnv_preview_rows(findings.cnv_non_diploid)
    overview += translocation_preview_rows(translocations, sample)
    overview += low_coverage_rows(low_cov_20x)

    sheets = [
        ("Overview", overview, LAYOUT),
    ]
    if has_bcr_abl:
        bcr_layout = build_bcr_abl_sheet(
            sample, bcr_abl_fusion_rows, bcr_abl_mutation_rows, bcr_abl_phasing_rows,
            bcr_abl_exon_rows, plot_png=bcr_abl_plot_png, all_sites_rows=bcr_abl_all_sites_rows,
            other_caller_snvs=other_caller_snvs
        )
        sheets.append(("BCR-ABL1", bcr_layout, LAYOUT))

    ideogram = _ideogram_sheet(cnv_ideogram, sample, reference_build)
    if ideogram:
        sheets.append(ideogram)

    sheets.extend([
        ("SNVs and indels", table(snv_columns, snvs)),
        ("CNVs", table(cnv_columns, cnvs)),
        ("SVs", table(sv_columns, findings.svs_intra)),
        ("Translocations", table(translocation_columns, translocations)),
        ("WGS coverage", table(wgs_columns, whole_genome_rows(wgs_rows))),
        ("Target coverage", table(*(
            (per_target_columns, per_target) if per_target
            else (target_columns, target_region_rows(target_rows) or target_rows)
        ))),
        ("Cramino QC", table(cramino_columns, cramino_rows)),
    ])
    if rsnap_png:
        # The snapshot sits under the Cramino table, on the QC sheet.
        sheets[-1] = (
            "Cramino QC", sheets[-1][1], TABLE,
            {"path": rsnap_png, "cell": f"A{len(cramino_rows) + 4}", "x_scale": 0.6, "y_scale": 0.6},
        )
    write_xlsx(output, sheets)


def _first_or_str(val):
    if isinstance(val, (list, tuple)):
        return str(val[0]) if val else ""
    return str(val) if val else ""


def run_from_snakemake(snakemake):
    generate_report(
        output=str(snakemake.output.xlsx),
        sample=str(snakemake.wildcards.sample),
        sample_type=str(snakemake.wildcards.type),
        reference_build=str(snakemake.params.reference_build),
        annotation=str(snakemake.params.snv_annotation),
        snv_vcf=_first_or_str(getattr(snakemake.input, "snv_vcf", "")),
        rindels_snv_vcf=_first_or_str(getattr(snakemake.input, "rindels_snv_vcf", "")),
        rsnap_png=_first_or_str(getattr(snakemake.input, "rsnap_png", "")),
        target_only=bool(getattr(snakemake.params, "target_only", False)),
        repeat_bed=str(getattr(snakemake.params, "repeat_bed", "") or ""),
        target_regions=_first_or_str(getattr(snakemake.input, "target_regions", "")),
        target_per_base=_first_or_str(getattr(snakemake.input, "target_per_base", "")),
        sv_tsv=_first_or_str(getattr(snakemake.input, "sv", "")),
        translocations_tsv=_first_or_str(getattr(snakemake.input, "translocations", "")),
        target_cramino=_first_or_str(getattr(snakemake.input, "target_cramino", "")),
        flagstat=_first_or_str(getattr(snakemake.input, "flagstat", "")),
        dna_number=str(getattr(snakemake.params, "dna_number", "") or ""),
        cnv_ideogram=_first_or_str(getattr(snakemake.input, "cnv_ideogram", "")),
        rindels_sv_tsv=_first_or_str(getattr(snakemake.input, "rindels_sv", "")),
        rindels_translocations_tsv=_first_or_str(
            getattr(snakemake.input, "rindels_translocations", "")
        ),
        savana_sv_tsv=_first_or_str(getattr(snakemake.input, "savana_sv", "")),
        savana_translocations_tsv=_first_or_str(
            getattr(snakemake.input, "savana_translocations", "")
        ),
        sniffles2_mosaic_sv_tsv=_first_or_str(getattr(snakemake.input, "sniffles2_mosaic_sv", "")),
        sniffles2_mosaic_translocations_tsv=_first_or_str(
            getattr(snakemake.input, "sniffles2_mosaic_translocations", "")
        ),
        wgs_coverage=_first_or_str(getattr(snakemake.input, "wgs_coverage", "")),
        target_coverage=_first_or_str(getattr(snakemake.input, "target_coverage", "")),
        cramino=_first_or_str(getattr(snakemake.input, "cramino", "")),
        cytoband=str(getattr(snakemake.params, "cytoband", "") or ""),
        caller=str(getattr(snakemake.params, "small_variant_caller", "") or ""),
        design_bed=str(getattr(snakemake.params, "design_bed", "") or ""),
        platform=str(getattr(snakemake.params, "clairs_to_platform", "") or ""),
        target_dist=_first_or_str(getattr(snakemake.input, "target_dist", "")),
        demux_summary=_first_or_str(getattr(snakemake.input, "demux_summary", "")),
        barcode=str(getattr(snakemake.params, "barcode", "") or ""),
        bcr_abl_fusion=_first_or_str(getattr(snakemake.input, "bcr_abl_fusion", "")),
        bcr_abl_mutations=_first_or_str(getattr(snakemake.input, "bcr_abl_mutations", "")),
        bcr_abl_phasing=_first_or_str(getattr(snakemake.input, "bcr_abl_phasing", "")),
        bcr_abl_exon_coverage=_first_or_str(getattr(snakemake.input, "bcr_abl_exon_coverage", "")),
        bcr_abl_all_sites=_first_or_str(getattr(snakemake.input, "bcr_abl_all_sites", "")),
        bcr_abl_plot_png=_first_or_str(getattr(snakemake.input, "bcr_abl_plot_png", "")),
        bcr_abl_vardictrust_vcf=_first_or_str(getattr(snakemake.input, "bcr_abl_vardictrust_vcf", "")),
        bcr_abl_rindels_vcf=_first_or_str(getattr(snakemake.input, "bcr_abl_rindels_vcf", "")),
        bcr_abl_bcftools_vcf=_first_or_str(getattr(snakemake.input, "bcr_abl_bcftools_vcf", "")),
        cnv_tsv=_first_or_str(getattr(snakemake.input, "cnv", "")),
        bcr_abl_min_relative_depth=float(
            getattr(snakemake.params, "bcr_abl_min_relative_depth", 0.10) or 0.10
        ),
        bcr_abl_min_depth=float(
            getattr(snakemake.params, "bcr_abl_min_depth", 50.0) or 50.0
        ),
    )


def main():
    parser = argparse.ArgumentParser(description="Create a nagini XLSX report")
    parser.add_argument("--output", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--sample-type", required=True)
    parser.add_argument("--reference-build", required=True)
    parser.add_argument("--annotation", default="none")
    parser.add_argument("--snv-vcf", default="")
    parser.add_argument("--sv-tsv", default="")
    parser.add_argument("--translocations-tsv", default="")
    parser.add_argument("--rindels-sv-tsv", default="")
    parser.add_argument("--rindels-translocations-tsv", default="")
    parser.add_argument("--savana-sv-tsv", default="")
    parser.add_argument("--savana-translocations-tsv", default="")
    parser.add_argument("--sniffles2-mosaic-sv-tsv", default="")
    parser.add_argument("--sniffles2-mosaic-translocations-tsv", default="")
    parser.add_argument("--wgs-coverage", default="")
    parser.add_argument("--target-coverage", default="")
    parser.add_argument("--cramino", required=True)
    parser.add_argument("--flagstat", default="")
    parser.add_argument("--cytoband", default="")
    parser.add_argument("--caller", default="")
    parser.add_argument("--design-bed", default="")
    parser.add_argument("--platform", default="")
    parser.add_argument("--target-dist", default="")
    parser.add_argument("--demux-summary", default="")
    parser.add_argument("--barcode", default="")
    parser.add_argument("--bcr-abl-fusion", default="")
    parser.add_argument("--bcr-abl-mutations", default="")
    parser.add_argument("--bcr-abl-phasing", default="")
    parser.add_argument("--bcr-abl-exon-coverage", default="")
    parser.add_argument("--bcr-abl-all-sites", default="")
    parser.add_argument("--bcr-abl-plot-png", default="")
    parser.add_argument("--bcr-abl-vardictrust-vcf", default="")
    parser.add_argument("--bcr-abl-rindels-vcf", default="")
    parser.add_argument("--bcr-abl-bcftools-vcf", default="")
    parser.add_argument("--cnv-tsv", default="")
    parser.add_argument("--rindels-snv-vcf", default="")
    parser.add_argument("--target-only", action="store_true")
    parser.add_argument("--rsnap-png", default="")
    parser.add_argument("--repeat-bed", default="")
    parser.add_argument("--target-regions", default="")
    parser.add_argument("--target-per-base", default="")
    parser.add_argument("--bcr-abl-min-relative-depth", type=float, default=0.10)
    parser.add_argument("--bcr-abl-min-depth", type=float, default=50.0)
    args = parser.parse_args()
    generate_report(
        args.output, args.sample, args.sample_type, args.reference_build, args.annotation,
        args.snv_vcf, args.sv_tsv, args.translocations_tsv, args.wgs_coverage,
        args.target_coverage, args.cramino, args.cytoband, args.caller,
        args.design_bed, args.platform,
        target_dist=args.target_dist,
        flagstat=args.flagstat,
        demux_summary=args.demux_summary,
        barcode=args.barcode,
        bcr_abl_fusion=args.bcr_abl_fusion,
        bcr_abl_mutations=args.bcr_abl_mutations,
        bcr_abl_phasing=args.bcr_abl_phasing,
        bcr_abl_exon_coverage=args.bcr_abl_exon_coverage,
        bcr_abl_all_sites=args.bcr_abl_all_sites,
        bcr_abl_plot_png=args.bcr_abl_plot_png,
        bcr_abl_vardictrust_vcf=args.bcr_abl_vardictrust_vcf,
        bcr_abl_rindels_vcf=args.bcr_abl_rindels_vcf,
        bcr_abl_bcftools_vcf=args.bcr_abl_bcftools_vcf,
        cnv_tsv=args.cnv_tsv,
        rindels_snv_vcf=args.rindels_snv_vcf,
        target_only=args.target_only,
        repeat_bed=args.repeat_bed,
        target_regions=args.target_regions,
        target_per_base=args.target_per_base,
        rsnap_png=args.rsnap_png,
        rindels_sv_tsv=args.rindels_sv_tsv,
        rindels_translocations_tsv=args.rindels_translocations_tsv,
        savana_sv_tsv=args.savana_sv_tsv,
        savana_translocations_tsv=args.savana_translocations_tsv,
        sniffles2_mosaic_sv_tsv=args.sniffles2_mosaic_sv_tsv,
        sniffles2_mosaic_translocations_tsv=args.sniffles2_mosaic_translocations_tsv,
        bcr_abl_min_relative_depth=args.bcr_abl_min_relative_depth,
        bcr_abl_min_depth=args.bcr_abl_min_depth,
    )


if "snakemake" in globals():
    run_from_snakemake(snakemake)
elif __name__ == "__main__":
    main()


