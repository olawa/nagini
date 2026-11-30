__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"

# BCR-ABL1 report inputs and caller switches.


def get_report_bcr_abl_fusion(wildcards):
    if sample_has_assay_module(wildcards.sample, "bcr_abl"):
        return get_sample_type_path(
            wildcards, "reports/bcr_abl", ".fusion_summary.tsv"
        )
    return []


def get_report_bcr_abl_mutations(wildcards):
    if sample_has_assay_module(wildcards.sample, "bcr_abl"):
        return get_sample_type_path(
            wildcards, "reports/bcr_abl", ".branford_mutations.tsv"
        )
    return []


def get_report_bcr_abl_all_sites(wildcards):
    if sample_has_assay_module(wildcards.sample, "bcr_abl"):
        return get_sample_type_path(
            wildcards, "reports/bcr_abl", ".branford_all_sites.tsv"
        )
    return []


def get_report_bcr_abl_phasing(wildcards):
    if sample_has_assay_module(wildcards.sample, "bcr_abl"):
        return get_sample_type_path(wildcards, "reports/bcr_abl", ".phasing.tsv")
    return []


def get_report_bcr_abl_exon_coverage(wildcards):
    if sample_has_assay_module(wildcards.sample, "bcr_abl"):
        return get_sample_type_path(wildcards, "reports/bcr_abl", ".exon_coverage.tsv")
    return []


def get_report_bcr_abl_plot_png(wildcards):
    if sample_has_assay_module(wildcards.sample, "bcr_abl"):
        return get_sample_type_path(wildcards, "reports/bcr_abl", ".fusion_plot.png")
    return []


def all_callers_enabled(sample=None):
    return bool(
        config.get("bcr_abl", {}).get("enable_all_callers", False)
        or config.get("enable_all_callers", False)
    )


def bcr_abl_bcftools_enabled(sample=None):
    """bcftools runs by default, as an orthogonal caller over every target exon;
    a config can still turn it off with bcr_abl.enable_bcftools_pileup: false."""
    if all_callers_enabled(sample):
        return True
    return bool(
        config.get("bcr_abl", {}).get("enable_bcftools_pileup", True)
        or config.get("enable_bcftools_pileup", False)
    )


def bcr_abl_rindels_enabled(sample=None):
    if all_callers_enabled(sample):
        return True
    return bool(
        config.get("bcr_abl", {}).get("enable_rindels", False)
        or config.get("enable_rindels", False)
    )


def bcr_abl_vardictrust_enabled(sample=None):
    return False


def get_report_bcr_abl_vardictrust_vcf(wildcards):
    return []


def get_report_bcr_abl_rindels_vcf(wildcards):
    if sample_has_assay_module(wildcards.sample, "bcr_abl") and bcr_abl_rindels_enabled(wildcards.sample):
        return get_sample_type_path(wildcards, "snv_indels/rindels", ".rindels.vcf.gz")
    return []


def get_report_bcr_abl_bcftools_vcf(wildcards):
    if sample_has_assay_module(wildcards.sample, "bcr_abl") and bcr_abl_bcftools_enabled(wildcards.sample):
        return get_sample_type_path(wildcards, "snv_indels/bcftools_mpileup", ".bcr_abl.vcf.gz")
    return []
