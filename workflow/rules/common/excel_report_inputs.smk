__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"

# Inputs of the per-sample and summary Excel reports (excel_report.smk).


# --- summary Excel report (excel_report.smk) ---


def get_summary_report_path():
    """One file per run, named after it, so that two runs' summaries can be
    told apart and opened side by side."""

    return f"reports/{get_run_name()}_summary.xlsx"


# Keys whose file exists only for some assays. Everything that reads them has
# to align them to the sample list by position, so they are built once, per
# sample, with an empty string where the file does not exist.
_SUMMARY_OPTIONAL_KEYS = (
    "target_coverages",
    "target_craminos",
    "sv_tsvs",
    "translocation_tsvs",
    "rindels_sv_tsvs",
    "rindels_translocation_tsvs",
    "savana_sv_tsvs",
    "savana_translocation_tsvs",
    "sniffles2_mosaic_sv_tsvs",
    "sniffles2_mosaic_translocation_tsvs",
    "cnv_tsvs",
    "snv_vcfs",
    "bcr_abl_fusions",
    "bcr_abl_mutations",
    "bcr_abl_all_sites",
    "bcr_abl_phasings",
    "bcr_abl_exons",
    "bcr_abl_plots",
    "bcr_abl_vardictrust_vcfs",
    "bcr_abl_rindels_vcfs",
    "bcr_abl_bcftools_vcfs",
)


def summary_report_files():
    """One row per sample/type with every summary input, "" when absent.

    The optional files exist only for some assays. Appending them only for
    qualifying samples and then indexing the compacted list by sample position
    attributed one sample's variants to another as soon as a run mixed assays,
    so the alignment is built here and both the rule's input and its params
    are derived from it.
    """

    rows = []
    for sample in get_samples(samples):
        s = clean_report_path(sample)
        for unit_type in get_unit_types_for_sample(sample):
            t = clean_report_path(unit_type)
            snv_vcf = ""
            if sample_needs_dna_variant_calling(s):
                caller = get_small_variant_caller(s, t)
                if caller == "deepvariant":
                    caller_dir = "snv_indels/deepvariant_postprocess"
                elif caller == "deepsomatic":
                    caller_dir = "snv_indels/deepsomatic_postprocess"
                elif caller == "mutect2":
                    caller_dir = "snv_indels/mutect2_postprocess"
                else:
                    caller_dir = "snv_indels/clairs_to_postprocess"
                suffix = ".filtered.norm.vep.vcf.gz" if vep_enabled() else ".filtered.norm.vcf.gz"
                snv_vcf = clean_report_path(f"{caller_dir}/{s}_{t}{suffix}")
            bcr = sample_has_assay_module(s, "bcr_abl")
            rows.append(
                {
                    "reports": clean_report_path(f"reports/{s}_{t}.nagini_report.xlsx"),
                    "craminos": clean_report_path(f"qc/cramino/{s}_{t}.txt"),
                    "flagstats": clean_report_path(f"qc/samtools_flagstat/{s}_{t}.txt"),
                    "wgs_coverages": clean_report_path(f"qc/mosdepth/{s}_{t}.mosdepth.summary.txt"),
                    "target_craminos": (
                        clean_report_path(f"qc/cramino_target/{s}_{t}.txt")
                        if sample_has_target_metrics(s)
                        else ""
                    ),
                    "target_coverages": (
                        clean_report_path(f"qc/mosdepth_bed/{s}_{t}.mosdepth.summary.txt")
                        if sample_has_target_metrics(s)
                        else ""
                    ),
                    "snv_vcfs": snv_vcf,
                    "sv_tsvs": (
                        clean_report_path(f"reports/sv_summary/{s}_{t}.tsv")
                        if sniffles2_enabled(s)
                        else ""
                    ),
                    "translocation_tsvs": (
                        clean_report_path(f"reports/sv_summary/{s}_{t}.translocations.tsv")
                        if sniffles2_enabled(s)
                        else ""
                    ),
                    "rindels_sv_tsvs": (
                        clean_report_path(f"reports/sv_summary_rindels/{s}_{t}.tsv")
                        if sample_has_rindels_sv(s)
                        else ""
                    ),
                    "rindels_translocation_tsvs": (
                        clean_report_path(f"reports/sv_summary_rindels/{s}_{t}.translocations.tsv")
                        if sample_has_rindels_sv(s)
                        else ""
                    ),
                    "savana_sv_tsvs": (
                        clean_report_path(f"reports/sv_summary_savana/{s}_{t}.tsv")
                        if savana_enabled(s)
                        else ""
                    ),
                    "savana_translocation_tsvs": (
                        clean_report_path(f"reports/sv_summary_savana/{s}_{t}.translocations.tsv")
                        if savana_enabled(s)
                        else ""
                    ),
                    "sniffles2_mosaic_sv_tsvs": (
                        clean_report_path(f"reports/sv_summary_sniffles2_mosaic/{s}_{t}.tsv")
                        if sniffles2_mosaic_enabled(s)
                        else ""
                    ),
                    "sniffles2_mosaic_translocation_tsvs": (
                        clean_report_path(f"reports/sv_summary_sniffles2_mosaic/{s}_{t}.translocations.tsv")
                        if sniffles2_mosaic_enabled(s)
                        else ""
                    ),
                    "cnv_tsvs": (
                        clean_report_path(f"reports/cnv_summary/{s}_{t}.cnv.tsv")
                        if sample_needs_cnv_calling(s)
                        else ""
                    ),
                    "bcr_abl_fusions": clean_report_path(f"reports/bcr_abl/{s}_{t}.fusion_summary.tsv") if bcr else "",
                    "bcr_abl_mutations": clean_report_path(f"reports/bcr_abl/{s}_{t}.branford_mutations.tsv") if bcr else "",
                    "bcr_abl_all_sites": clean_report_path(f"reports/bcr_abl/{s}_{t}.branford_all_sites.tsv") if bcr else "",
                    "bcr_abl_phasings": clean_report_path(f"reports/bcr_abl/{s}_{t}.phasing.tsv") if bcr else "",
                    "bcr_abl_exons": clean_report_path(f"reports/bcr_abl/{s}_{t}.exon_coverage.tsv") if bcr else "",
                    "bcr_abl_plots": clean_report_path(f"reports/bcr_abl/{s}_{t}.fusion_plot.png") if bcr else "",
                    "bcr_abl_vardictrust_vcfs": (
                        clean_report_path(f"snv_indels/vardictrust/{s}_{t}.bcr_abl.vcf.gz")
                        if bcr and bcr_abl_vardictrust_enabled(s)
                        else ""
                    ),
                    "bcr_abl_rindels_vcfs": (
                        clean_report_path(f"snv_indels/rindels/{s}_{t}.rindels.vcf.gz")
                        if bcr and bcr_abl_rindels_enabled(s)
                        else ""
                    ),
                    "bcr_abl_bcftools_vcfs": (
                        clean_report_path(f"snv_indels/bcftools_mpileup/{s}_{t}.bcr_abl.vcf.gz")
                        if bcr and bcr_abl_bcftools_enabled(s)
                        else ""
                    ),
                }
            )
    return rows


def get_summary_report_inputs(wildcards):
    """The files the summary depends on. Snakemake inputs cannot be empty."""

    rows = summary_report_files()
    return {
        key: [clean_report_path(row[key]) for row in rows if clean_report_path(row[key])]
        for key in rows[0]
    } if rows else {}


def get_summary_report_paths(key):
    """One entry per sample for an optional input, "" where it does not exist."""

    return [clean_report_path(row[key]) for row in summary_report_files()]
