__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"

# Sample routing: library type and assay decide what runs for a sample.


# ---------------------------------------------------------------------------
# Sample routing
# ---------------------------------------------------------------------------
#
# Two independent facts decide what runs for a sample:
#
#   library_type  what the molecules are, and therefore how they align
#   assay         what the sample was sequenced for, and therefore what runs
#
# The logic lives in workflow/scripts/common/nagini_routing.py so that it is testable
# without Snakemake.  The wrappers below bind it to this workflow's `units`
# table and resolved assay registry.

try:
    assays = nagini_routing.resolve_assays(config)
except nagini_routing.RoutingError as error:
    raise WorkflowError(str(error))

VALID_LIBRARY_TYPES = set(nagini_routing.LIBRARY_TYPES)
VALID_ASSAYS = set(assays)


def _routing_call(function, *args):
    """Turn a routing error into a Snakemake error with the same message."""

    try:
        return function(*args)
    except nagini_routing.RoutingError as error:
        raise WorkflowError(str(error))


def get_assay(sample):
    """Return the assay name for a sample."""

    return _routing_call(nagini_routing.get_assay, units, sample, assays)


def get_assay_definition(sample):
    return _routing_call(nagini_routing.get_assay_definition, units, sample, assays)


def get_library_type(sample):
    """Return the library type for a sample (units.tsv wins over the assay)."""

    return _routing_call(nagini_routing.get_library_type, units, sample, assays)


def sample_needs_dna_variant_calling(sample):
    """Whether SNV/indel calling runs for this sample."""

    return _routing_call(nagini_routing.sample_needs_snv_calling, units, sample, assays)


def sample_needs_sv_calling(sample):
    """Whether structural variant calling runs for this sample."""

    return _routing_call(nagini_routing.sample_needs_sv_calling, units, sample, assays)


def sample_needs_cnv_calling(sample):
    """Whether whole-genome CNV calling runs for this sample."""
    if not config.get("cnv_calling", True):
        return False
    return _routing_call(nagini_routing.sample_needs_cnv_calling, units, sample, assays)


def cnvkit_enabled(sample):
    """Whether CNVkit runs for this sample.

    CNVkit runs whenever CNV calling is enabled and cnv_engine is not set to
    'rindels_only'. Both Rindels and CNVkit can run in parallel.
    """
    if not sample_needs_cnv_calling(sample):
        return False
    engine = _routing_call(
        nagini_routing.get_assay_definition, units, sample, assays
    ).get("cnv_engine") or config.get("cnv_engine", "both")
    return engine != "rindels_only"


def sniffles2_enabled(sample):
    """Whether Sniffles2 SV calling runs for this sample.

    Sniffles2 runs whenever SV calling is enabled and sv_engine is not set to
    'savana_only'. Both Sniffles2 and SAVANA run in parallel as complements.
    """
    if not sample_needs_sv_calling(sample):
        return False
    return config.get("sv_engine", "both") != "savana_only"


def sniffles2_mosaic_enabled(sample):
    """Whether the second, mosaic-mode Sniffles2 run is made for this sample.

    On by default wherever Sniffles2 runs; sniffles2_mosaic: false turns it off.
    """

    return sniffles2_enabled(sample) and bool(config.get("sniffles2_mosaic", True))


def get_sniffles2_tandem_repeats_arg():
    """The same --tandem-repeats argument the ordinary Sniffles2 run gets."""

    tr_bed = str(config.get("sniffles2_call", {}).get("tandem_repeats", "") or "")
    return f"--tandem-repeats {tr_bed}" if tr_bed else ""


def savana_enabled(sample):
    """Whether SAVANA SV calling runs for this sample.

    SAVANA runs whenever SV calling is enabled and sv_engine is not set to
    'sniffles2_only'. Both Sniffles2 and SAVANA run in parallel as complements.
    """
    if not sample_needs_sv_calling(sample):
        return False
    return config.get("sv_engine", "both") != "sniffles2_only"


def get_savana_genome_version(wildcards=None):
    """Return genome version argument for SAVANA tumor-only mode."""
    configured = config.get("savana_ont_to", {}).get("genome_version", "")
    if configured:
        return configured
    build = str(config.get("reference_build", "hg38")).strip().lower()
    if "19" in build or "37" in build:
        return "1000g_hg19"
    elif "hs1" in build or "t2t" in build or "chm13" in build:
        return "1000g_t2t"
    return "1000g_hg38"


def _find_rindels_binary():
    """Locate the Rindels binary from config, PATH, ~/bin, or dev checkout."""
    override = config.get("rindels", {}).get("binary", "") or config.get("bcr_abl", {}).get("rindels_binary", "")
    if override and (os.path.isfile(override) or shutil.which(override)):
        return override
    candidates = [
        os.path.expanduser("~/bin/rindels"),
        "/home/cgu-lab/bin/rindels",
        os.path.expanduser("~/tmp/tools/rindels/target/release/rindels"),
        "/home/cgu-lab/tmp/tools/rindels/target/release/rindels",
        os.path.expanduser("~/.cargo/bin/rindels"),
    ]
    for c in candidates:
        if os.path.isfile(c) and os.access(c, os.X_OK):
            return c
    which_r = shutil.which("rindels")
    if which_r:
        return which_r
    return "rindels"


def _find_rsnap_binary():
    """Locate rsnap from config, then the Rindels binary's directory, then PATH."""
    override = config.get("rsnap", {}).get("binary", "")
    if override and (os.path.isfile(override) or shutil.which(override)):
        return override
    rindels_dir = os.path.dirname(_find_rindels_binary())
    beside_rindels = os.path.join(rindels_dir, "rsnap") if rindels_dir else ""
    if beside_rindels and os.path.isfile(beside_rindels) and os.access(beside_rindels, os.X_OK):
        return beside_rindels
    return shutil.which("rsnap") or "rsnap"


def sample_needs_rna_analysis(sample):
    """Whether the library is spliced and needs RNA-aware handling."""

    return nagini_routing.library_type_is_spliced(get_library_type(sample))


def sample_is_target_restricted(sample):
    """Whether analysis for this sample is confined to the design BED."""

    return _routing_call(nagini_routing.sample_is_target_restricted, units, sample, assays)


def sample_report_target_only(sample):
    """Whether the workbook lists only calls inside the design BED."""

    return bool(get_sample_design_bed(sample)) and _routing_call(
        nagini_routing.sample_report_target_only, units, sample, assays
    )


def sample_has_assay_module(sample, module):
    """Whether an assay-specific analysis module runs for this sample."""

    return _routing_call(nagini_routing.sample_has_module, units, sample, assays, module)


def get_resolved_design_bed():
    """Return the resolved absolute path to design_bed if it exists, else empty string."""
    bed = str(config.get("reference", {}).get("design_bed", "") or "").strip()
    if not bed:
        return ""
    if os.path.isfile(bed):
        return os.path.abspath(bed)
    if not os.path.isabs(bed):
        repo_relative = os.path.normpath(os.path.join(workflow.basedir, "..", bed))
        if os.path.isfile(repo_relative):
            return repo_relative
    return ""


def has_design_bed():
    """Return True if a valid design_bed is configured and exists."""
    return bool(get_resolved_design_bed())


def sample_has_target_metrics(sample):
    """Whether target-region outputs are meaningful for this sample.

    A design BED existing in the config is not enough: in a run that mixes an
    adaptive-sampling panel with a plain WGS control, the control was never
    enriched for those regions, so a target BAM and target coverage for it
    would be an artefact of the config rather than of the experiment.
    """

    return has_design_bed() and sample_is_target_restricted(sample)


def get_sample_design_bed(sample):
    """The design BED for one sample, empty unless its assay is confined to it.

    Annotations keyed off the design (CNV target overlap, the report header)
    must not claim a WGS sample was sequenced against a panel it shares a
    flowcell with.
    """

    return get_resolved_design_bed() if sample_has_target_metrics(sample) else ""


def get_minimap2_preset_for_unit(wildcards):
    """Return the minimap2 preset for a unit, from its library type."""

    return nagini_routing.minimap2_preset(
        get_library_type(wildcards.sample),
        config.get("minimap2_align", {}).get("preset", "map-ont"),
    )


def get_assay_setting(sample, section, key, default=None):
    """A tool setting for a sample, with its assay's override applied."""

    return _routing_call(
        nagini_routing.assay_setting, units, sample, assays, section, key, default
    )


def get_clairs_to_platform(wildcards):
    """Derive the ClairS-TO error model from the sample's basecalling model."""

    configured = str(config.get("clairs_to_call", {}).get("platform", "") or "").strip()
    if configured:
        # An explicit platform in the config is an override, not a suggestion.
        return configured
    model = nagini_routing.get_basecalling_model(units, wildcards.sample)
    platform, _warning = nagini_routing.clairs_to_platform(
        model,
        config.get("clairs_to_call", {}).get("platform_map", {}),
        config.get("clairs_to_call", {}).get("default_platform", ""),
    )
    return platform


def get_clairs_to_snv_min_af(wildcards):
    return get_assay_setting(
        wildcards.sample,
        "clairs_to_call",
        "snv_min_af",
        config.get("clairs_to_call", {}).get("snv_min_af", 0.05),
    )


def get_clairs_to_indel_min_af(wildcards):
    return get_assay_setting(
        wildcards.sample,
        "clairs_to_call",
        "indel_min_af",
        config.get("clairs_to_call", {}).get("indel_min_af", 0.1),
    )


# Fail early on an unroutable sample sheet rather than midway through the DAG,
# and surface a library_type that disagrees with its assay as a warning.
_routing_summary = _routing_call(
    nagini_routing.routing_summary, units, list(get_samples(samples)), assays
)
for _warning in _routing_call(
    nagini_routing.routing_warnings, units, list(get_samples(samples)), assays
):
    sys.stderr.write(f"WARNING: {_warning}\n")

for _warning in _routing_call(
    nagini_routing.read_filter_warnings,
    units,
    list(get_samples(samples)),
    bool(config.get("read_filter", {}).get("enabled", False))
    or bool(config.get("read_filter", {}).get("both_ends", False)),
):
    sys.stderr.write(f"WARNING: {_warning}\n")

if not str(config.get("clairs_to_call", {}).get("platform", "") or "").strip():
    _seen_models = set()
    for _sample in get_samples(samples):
        _model = nagini_routing.get_basecalling_model(units, str(_sample).strip())
        if _model in _seen_models:
            continue
        _seen_models.add(_model)
        _platform, _model_warning = nagini_routing.clairs_to_platform(
            _model,
            config.get("clairs_to_call", {}).get("platform_map", {}),
            config.get("clairs_to_call", {}).get("default_platform", ""),
        )
        if _model_warning:
            sys.stderr.write(f"WARNING: {_model_warning}\n")
