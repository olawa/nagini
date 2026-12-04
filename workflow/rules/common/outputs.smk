__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"

# `when:` conditions, run name and the list of files the run delivers.


def get_unit_types_for_sample(sample):
    return sorted(get_unit_types(units, sample))


# Conditions understood by `when:` in config/output_files.yaml.  Pipeline-level
# ones are evaluated once; sample-level ones are evaluated per sample.  Any
# other value falls back to a plain config flag lookup, which is how the
# existing annotate_* switches work.
_PIPELINE_CONDITIONS = {
    "annotate_small_variants_with_vep": lambda: vep_enabled(),
    "clairs_to_enabled": lambda: clairs_to_enabled(),
    "clairs_to_vep_enabled": lambda: clairs_to_enabled() and vep_enabled(),
    "deepvariant_enabled": lambda: deepvariant_enabled(),
    "deepvariant_vep_enabled": lambda: deepvariant_enabled() and vep_enabled(),
    "deepsomatic_enabled": lambda: deepsomatic_enabled(),
    "deepsomatic_vep_enabled": lambda: deepsomatic_enabled() and vep_enabled(),
    "mutect2_enabled": lambda: mutect2_enabled(),
    "mutect2_vep_enabled": lambda: mutect2_enabled() and vep_enabled(),
    "annotate_small_variants": lambda: bool(config.get("annotate_small_variants", False)),
    "annotate_svs": lambda: bool(config.get("annotate_svs", False)),
    "has_design_bed": lambda: has_design_bed(),
    "target_metrics": lambda: any(
        sample_has_target_metrics(s) for s in get_samples(samples)
    ),
    "merged_fastq": lambda: any(
        sample_has_merged_fastq(s) for s in get_samples(samples)
    ),
    "rindels_sv": lambda: any(
        sample_has_rindels_sv(s) for s in get_samples(samples)
    ),
    "flashmap_bedmethyl": lambda: any(sample_has_flashmap_bedmethyl(s) for s in get_samples(samples)),
    "flashmap_bedgraph": lambda: any(sample_has_flashmap_bedgraph(s) for s in get_samples(samples)),
    "dorado_demux": lambda: bool(dorado_barcodes),
    "dorado_demux_bam": lambda: bool(dorado_barcodes) and dorado_demux_output_format in ("bam", "both"),
    "dorado_demux_fastq": lambda: bool(dorado_barcodes) and dorado_demux_output_format in ("fastq", "both"),
    "cnv_calling": lambda: any(sample_needs_cnv_calling(s) for s in get_samples(samples)),
    "cnvkit_enabled": lambda: any(cnvkit_enabled(s) for s in get_samples(samples)),
    "sniffles2_enabled": lambda: any(sniffles2_enabled(s) for s in get_samples(samples)),
    "savana_enabled": lambda: any(savana_enabled(s) for s in get_samples(samples)),
    "sniffles2_mosaic_enabled": lambda: any(sniffles2_mosaic_enabled(s) for s in get_samples(samples)),
    "enable_all_callers": lambda: all_callers_enabled(),
    "enable_bcftools_pileup": lambda: bcr_abl_bcftools_enabled(),
    "enable_rindels": lambda: bcr_abl_rindels_enabled(),
    "enable_vardictrust": lambda: bcr_abl_vardictrust_enabled(),
}

_SAMPLE_CONDITIONS = {
    "clairs_to_enabled": lambda s: clairs_to_enabled(s) and sample_needs_dna_variant_calling(s),
    "clairs_to_vep_enabled": lambda s: clairs_to_enabled(s) and sample_needs_dna_variant_calling(s),
    "deepvariant_enabled": lambda s: deepvariant_enabled(s) and sample_needs_dna_variant_calling(s),
    "deepvariant_vep_enabled": lambda s: deepvariant_enabled(s) and sample_needs_dna_variant_calling(s),
    "deepsomatic_enabled": lambda s: deepsomatic_enabled(s) and sample_needs_dna_variant_calling(s),
    "deepsomatic_vep_enabled": lambda s: deepsomatic_enabled(s) and sample_needs_dna_variant_calling(s),
    "mutect2_enabled": lambda s: mutect2_enabled(s) and sample_needs_dna_variant_calling(s),
    "mutect2_vep_enabled": lambda s: mutect2_enabled(s) and sample_needs_dna_variant_calling(s),
    "annotate_small_variants": sample_needs_dna_variant_calling,
    "annotate_small_variants_with_vep": sample_needs_dna_variant_calling,
    "sample_needs_dna_variant_calling": sample_needs_dna_variant_calling,
    "sv_calling": sample_needs_sv_calling,
    "annotate_svs": sample_needs_sv_calling,
    "sample_needs_sv_calling": sample_needs_sv_calling,
    "sniffles2_enabled": sniffles2_enabled,
    "savana_enabled": savana_enabled,
    "sniffles2_mosaic_enabled": sniffles2_mosaic_enabled,
    "cnv_calling": sample_needs_cnv_calling,
    "sample_needs_cnv_calling": sample_needs_cnv_calling,
    "cnvkit_enabled": cnvkit_enabled,
    "sample_needs_rna_analysis": sample_needs_rna_analysis,
    "target_restricted": sample_is_target_restricted,
    "target_metrics": sample_has_target_metrics,
    "merged_fastq": sample_has_merged_fastq,
    "flashmap_bedmethyl": lambda s: sample_has_flashmap_bedmethyl(s),
    "flashmap_bedgraph": lambda s: sample_has_flashmap_bedgraph(s),
    "rindels_sv": sample_has_rindels_sv,
    "enable_all_callers": lambda s: sample_has_assay_module(s, "bcr_abl") and all_callers_enabled(s),
    "enable_bcftools_pileup": lambda s: sample_has_assay_module(s, "bcr_abl") and bcr_abl_bcftools_enabled(s),
    "enable_rindels": lambda s: sample_has_assay_module(s, "bcr_abl") and bcr_abl_rindels_enabled(s),
    "enable_vardictrust": lambda s: sample_has_assay_module(s, "bcr_abl") and bcr_abl_vardictrust_enabled(s),
}



def _pipeline_condition_met(condition):
    """Whether a `when:` condition holds for the run as a whole."""

    if not condition:
        return True
    if condition in _PIPELINE_CONDITIONS:
        return _PIPELINE_CONDITIONS[condition]()
    if condition.startswith(("assay:", "assay_module:")):
        # Resolved per sample; nothing to decide at pipeline level.
        return True
    if condition in _SAMPLE_CONDITIONS:
        return True
    return bool(config.get(condition, False))


def _sample_condition_met(condition, sample):
    """Whether a `when:` condition holds for one sample."""

    if not condition:
        return True
    if condition.startswith("assay_module:"):
        return sample_has_assay_module(sample, condition.split(":", 1)[1])
    if condition.startswith("assay:"):
        return get_assay(sample) == nagini_routing.normalize(condition.split(":", 1)[1])
    predicate = _SAMPLE_CONDITIONS.get(condition)
    return predicate(sample) if predicate else True


# A typo in `when:` used to fall through to a config lookup and silently drop
# the output.  Fail at parse time instead.
_unknown_conditions = nagini_routing.unknown_conditions(output_spec, assays)
if _unknown_conditions:
    raise WorkflowError(
        "Unknown `when:` condition(s) in {}: {}. Valid values: a config flag, "
        "one of {}, or assay:<name> / assay_module:<name>.".format(
            config["output"],
            ", ".join(_unknown_conditions),
            ", ".join(
                sorted(
                    nagini_routing.PIPELINE_CONDITION_NAMES
                    | nagini_routing.SAMPLE_CONDITION_NAMES
                )
            ),
        )
    )


def get_run_name():
    """Name of the run's own deliverables, such as the summary workbook (D26).

    The launcher sets config["run_name"] from the inbox directory. Without it,
    for instance in a run started by hand, the analysis directory names the
    run, as it already names the analysis.
    """

    name = str(config.get("run_name") or "").strip() or os.path.basename(os.getcwd())
    return re.sub(r"[^\w.-]", "_", name) or "nagini"


def _expand_deliveries():
    """Every file the run delivers, as (destination, source) pairs.

    The source is the in-place file a deliverable is copied from, or None for
    a file that is delivered where it is made. The destination is the
    spec's `output`, so results/ can be organised by purpose instead of
    mirroring the working directories.
    """

    outdir = pathlib.Path(output_spec.get("directory", "./"))
    deliveries = []
    for file_definition in output_spec["files"]:
        condition = file_definition.get("when")
        allowed_types = file_definition.get("types")

        if not _pipeline_condition_met(condition):
            continue

        run = get_run_name()
        template = str(file_definition["output"]).strip().replace("{run}", run)
        source_template = file_definition.get("input")
        if source_template:
            source_template = str(source_template).strip().replace("{run}", run)

        def pair(**fields):
            destination = outdir / clean_report_path(template.format(**fields))
            source = (
                clean_report_path(source_template.format(**fields))
                if source_template
                else None
            )
            return destination, source

        if "{sample}" in template:
            for sample in get_samples(samples):
                clean_sample = clean_report_path(sample)
                if not _sample_condition_met(condition, clean_sample):
                    continue

                for unit_type in get_unit_types_for_sample(sample):
                    if allowed_types and unit_type not in allowed_types:
                        continue
                    deliveries.append(
                        pair(sample=clean_sample, type=clean_report_path(unit_type))
                    )
        elif "{barcode}" in template:
            deliveries.extend(pair(barcode=barcode) for barcode in dorado_barcodes)
        else:
            deliveries.append(pair())
    return deliveries


def compile_output_file_list(wildcards):
    return [destination for destination, _source in _expand_deliveries()]


_DELIVERY_SOURCES = {}


def get_delivery_source(wildcards):
    """The in-place file that results/<path> is copied from."""

    if "sources" not in _DELIVERY_SOURCES:
        _DELIVERY_SOURCES["sources"] = {
            str(destination): source
            for destination, source in _expand_deliveries()
            if source
        }
    destination = f"results/{wildcards.path}"
    if destination in _DELIVERY_SOURCES["sources"]:
        return _DELIVERY_SOURCES["sources"][destination]
    raise WorkflowError(
        f"{destination} is not a delivery named in {config['output']}; "
        "nothing to copy it from."
    )
