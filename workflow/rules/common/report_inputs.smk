__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"

# Paths of the files the reports read.


def clean_report_path(path):
    """Normalize and sanitize report path strings, removing accidental whitespace."""
    if not path:
        return ""
    res = str(path).strip()
    while any(pattern in res for pattern in (" /", "/ ", " _", "_ ", " .")):
        res = (
            res.replace(" /", "/")
            .replace("/ ", "/")
            .replace(" _", "_")
            .replace("_ ", "_")
            .replace(" .", ".")
        )
    return res.strip()


def get_sample_type_path(wildcards, directory, suffix):
    """Build report paths from normalized sample/type components.

    Keep path construction in one place.  In particular, never use implicit
    multiline string concatenation for these paths: indentation or a visual
    separator such as ``" _ "`` would become a literal filename character and
    Snakemake would only report the problem later as a missing input.
    """

    sample = clean_report_path(wildcards.sample)
    unit_type = clean_report_path(wildcards.type)
    d = clean_report_path(directory)
    sfx = clean_report_path(suffix)
    if not sample or not unit_type:
        raise WorkflowError(
            f"Cannot build a report path with empty sample/type: {sample}/{unit_type}."
        )
    return clean_report_path(f"{d}/{sample}_{unit_type}{sfx}")



def get_small_variant_report_vcf(wildcards):
    """Return the normalized VCF, preferring VEP annotation when enabled."""
    suffix = ".filtered.norm.vep.vcf.gz" if vep_enabled() else ".filtered.norm.vcf.gz"
    caller = get_small_variant_caller(wildcards.sample, wildcards.type)
    if caller == "deepvariant":
        caller_dir = "snv_indels/deepvariant_postprocess"
    elif caller == "deepsomatic":
        caller_dir = "snv_indels/deepsomatic_postprocess"
    elif caller == "mutect2":
        caller_dir = "snv_indels/mutect2_postprocess"
    else:
        caller_dir = "snv_indels/clairs_to_postprocess"
    return get_sample_type_path(wildcards, caller_dir, suffix)



def get_small_variant_report_vcf_index(wildcards):
    return f"{get_small_variant_report_vcf(wildcards)}.tbi"


def get_report_snv_vcf(wildcards):
    if sample_needs_dna_variant_calling(wildcards.sample):
        return get_small_variant_report_vcf(wildcards)
    return []


def get_report_rindels_snv_vcf(wildcards):
    """Rindels' own small-variant calls.

    cnv_rindels runs without --only-cnv, so its VCF carries SNVs and indels
    next to the SV-lite records. An assay with no other caller reads them as its
    primary set; a target-restricted report lists them as extra rows next to the
    other caller's, for comparison.  A whole-genome sample does not, because
    genome-wide Rindels calls would swamp the table.
    """

    sample = wildcards.sample
    if not sample_has_rindels_sv(sample):
        return []
    if sample_needs_dna_variant_calling(sample) and not sample_report_target_only(sample):
        return []
    return get_sample_type_path(wildcards, "cnv/rindels", ".vcf.gz")


def get_report_snv_tbi(wildcards):
    if sample_needs_dna_variant_calling(wildcards.sample):
        return get_small_variant_report_vcf_index(wildcards)
    return []


def get_report_sv_tsv(wildcards):
    if sniffles2_enabled(wildcards.sample):
        return get_sample_type_path(wildcards, "reports/sv_summary", ".tsv")
    return []


def sample_has_rindels_sv(sample):
    """Whether a Rindels structural call set exists for this sample.

    Rindels runs for CNV, and in --sv-lite it also reports DEL/DUP/INV/TRA, so
    the second call set exists exactly when CNV calling does and the mode is
    not the CNV-only one that disables SV.
    """

    if not sample_needs_cnv_calling(sample):
        return False
    extra = str(config.get("rindels", {}).get("extra_cnv", "")).lower()
    return "--only-cnv" not in extra and "--no-sv" not in extra


def get_report_target_cramino(wildcards):
    """Read statistics over the target BAM, for target-restricted samples."""

    if sample_has_target_metrics(wildcards.sample):
        return get_sample_type_path(wildcards, "qc/cramino_target", ".txt")
    return []


def get_report_cnv_ideogram(wildcards):
    """The ideogram PNG for a sample, when Rindels produced the bins."""

    if sample_needs_cnv_calling(wildcards.sample):
        return get_sample_type_path(wildcards, "reports/cnv_ideogram", ".ideogram.png")
    return []


def get_report_rsnap_png(wildcards):
    """The snapshot of the first target region, for samples confined to a design."""

    if sample_has_target_metrics(wildcards.sample):
        return get_sample_type_path(wildcards, "qc/rsnap", ".first_target.png")
    return []


def get_report_rindels_sv_tsv(wildcards):
    if sample_has_rindels_sv(wildcards.sample):
        return get_sample_type_path(wildcards, "reports/sv_summary_rindels", ".tsv")
    return []


def get_report_rindels_translocations_tsv(wildcards):
    if sample_has_rindels_sv(wildcards.sample):
        return get_sample_type_path(
            wildcards, "reports/sv_summary_rindels", ".translocations.tsv"
        )
    return []


def get_report_sniffles2_mosaic_sv_tsv(wildcards):
    if sniffles2_mosaic_enabled(wildcards.sample):
        return get_sample_type_path(wildcards, "reports/sv_summary_sniffles2_mosaic", ".tsv")
    return []


def get_report_sniffles2_mosaic_translocations_tsv(wildcards):
    if sniffles2_mosaic_enabled(wildcards.sample):
        return get_sample_type_path(
            wildcards, "reports/sv_summary_sniffles2_mosaic", ".translocations.tsv"
        )
    return []


def get_report_savana_sv_tsv(wildcards):
    if savana_enabled(wildcards.sample):
        return get_sample_type_path(wildcards, "reports/sv_summary_savana", ".tsv")
    return []


def get_report_savana_translocations_tsv(wildcards):
    if savana_enabled(wildcards.sample):
        return get_sample_type_path(
            wildcards, "reports/sv_summary_savana", ".translocations.tsv"
        )
    return []


def get_report_translocations_tsv(wildcards):
    if sniffles2_enabled(wildcards.sample):
        return get_sample_type_path(
            wildcards, "reports/sv_summary", ".translocations.tsv"
        )
    return []


def get_report_cnv_tsv(wildcards):
    if sample_needs_cnv_calling(wildcards.sample):
        return get_sample_type_path(
            wildcards, "reports/cnv_summary", ".cnv.tsv"
        )
    return []


def get_report_target_coverage(wildcards):
    if sample_has_target_metrics(wildcards.sample):
        return get_sample_type_path(
            wildcards, "qc/mosdepth_bed", ".mosdepth.summary.txt"
        )
    return []


def get_report_target_regions(wildcards):
    """mosdepth's per-target depths, one row per design interval."""
    if sample_has_target_metrics(wildcards.sample):
        return get_sample_type_path(wildcards, "qc/mosdepth_bed", ".regions.bed.gz")
    return []


def get_report_target_per_base(wildcards):
    """mosdepth's run-length depth per base, for each target's share of bases >=20x."""
    if sample_has_target_metrics(wildcards.sample):
        return get_sample_type_path(wildcards, "qc/mosdepth_bed", ".per-base.bed.gz")
    return []


def get_report_target_dist(wildcards):
    if sample_has_target_metrics(wildcards.sample):
        return get_sample_type_path(
            wildcards, "qc/mosdepth_bed", ".mosdepth.region.dist.txt"
        )
    return []


def get_report_demux_summary(wildcards):
    if dorado_barcodes:
        return "qc/dorado_demux/dorado_demux_mqc.tsv"
    return []


def get_sample_dna_number(sample):
    """The lab identifier for a sample, empty when samples.tsv has none.

    Reporting it alongside the pipeline's own sample id lets a run keep the
    barcode-derived names that every file is built from while the workbook
    still says which DNA the result belongs to.
    """

    if "dna_number" not in samples.columns:
        return ""
    key = str(sample).strip()
    if key not in samples.index:
        return ""
    value = samples.loc[key, "dna_number"]
    if hasattr(value, "iloc"):
        value = value.iloc[0]
    return str(value or "").strip()


def get_sample_barcode_name(wildcards):
    return get_sample_barcode_name_str(wildcards.sample, wildcards.type)


def get_sample_barcode_name_str(sample, sample_type):
    rows = _unit_rows(sample, sample_type)
    if not rows.empty:
        barcodes = [
            str(b).strip()
            for b in rows.get("barcode_name", pd.Series(dtype=str)).tolist()
            if str(b).strip()
        ]
        if barcodes:
            return barcodes[0]
        # NB and BC are the launcher's placeholders for "no barcode" and
        # "barcode in barcode_name"; neither is a barcode to report.
        bc = [
            str(b).strip()
            for b in rows.get("barcode", pd.Series(dtype=str)).tolist()
            if str(b).strip() and str(b).strip().upper() not in ("NB", "BC")
        ]
        if bc:
            return bc[0]
    return ""
