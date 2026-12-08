__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"

# Small-variant caller selection and design-BED validation.


def get_small_variant_caller(sample=None, unit_type=None):
    """Determine the small variant caller for a sample/unit or the run default."""
    if sample is None:
        configured = str(config.get("small_variant_caller", "auto")).strip().lower()
        return configured if configured in ("clairs_to", "deepvariant", "deepsomatic", "mutect2", "both", "auto") else "auto"
    return _routing_call(
        nagini_routing.get_sample_caller,
        units,
        sample,
        assays,
        config.get("small_variant_caller", "auto"),
        unit_type or "",
    )


def _sample_callers(sample, unit_type=None):
    """The small-variant callers a sample resolves to, over its unit types.

    With "auto" a tumour (T) sample resolves to ClairS-TO alone and a normal (N)
    to DeepVariant alone, so asking per sample, without a unit type, must not
    answer "yes" for both.  An explicit caller (or "both") is returned as is.
    """
    if unit_type or sample is None:
        return {get_small_variant_caller(sample, unit_type)}
    types = get_unit_types_for_sample(sample) or [""]
    return {get_small_variant_caller(sample, t) for t in types}


def deepvariant_enabled(sample=None, unit_type=None):
    callers = _sample_callers(sample, unit_type)
    return bool(callers & {"deepvariant", "both"}) or (sample is None and "auto" in callers)


def clairs_to_enabled(sample=None, unit_type=None):
    callers = _sample_callers(sample, unit_type)
    return bool(callers & {"clairs_to", "both"}) or (sample is None and "auto" in callers)


def mutect2_enabled(sample=None, unit_type=None):
    caller = get_small_variant_caller(sample, unit_type)
    return caller in ("mutect2", "both")


def deepsomatic_enabled(sample=None, unit_type=None):
    """DeepSomatic runs only when it is named: "auto" and "both" never pick it."""
    return get_small_variant_caller(sample, unit_type) == "deepsomatic"


def get_deepsomatic_regions_bed(wildcards):
    """The regions DeepSomatic is confined to.

    The Hydra rule always passes --regions, so a sample outside a design gets
    the whole-genome contig BED instead of an empty argument.
    """

    if sample_calls_within_design(wildcards.sample):
        return get_resolved_design_bed()
    return "references/genome_contigs.bed"


def get_deepsomatic_pon_arg():
    """The panel-of-normals argument for tumour-only DeepSomatic.

    DeepSomatic's built-in PoN is GRCh38, so it is switched on by default on
    hg38 only. deepsomatic_t_only.pon overrides it on any build, including
    with an empty string to turn the filtering off.
    """

    section = config.get("deepsomatic_t_only", {}) or {}
    if "pon" in section:
        return str(section.get("pon") or "")
    build = str(config.get("reference", {}).get("build", config.get("reference_build", "hg38")))
    return "--use_default_pon_filtering=true" if build == "hg38" else ""


def get_clairs_to_bed(wildcards):
    """Return the design BED for target-restricted samples if configured, otherwise whole-genome contigs BED."""
    if sample_is_target_restricted(wildcards.sample):
        resolved = get_resolved_design_bed()
        if resolved:
            return resolved
    return "references/genome_contigs.bed"


# For target-restricted panels, alert if design_bed is missing
for _sample in get_samples(samples):
    _s_str = str(_sample).strip()
    if sample_is_target_restricted(_s_str) and sample_needs_dna_variant_calling(_s_str) and not has_design_bed():
        sys.stderr.write(
            f"WARNING: Sample {_s_str} is target_restricted but no reference.design_bed is configured.\n"
        )


def validate_design_bed():
    """Reject a malformed design BED here rather than inside a caller.

    A single blank line in the T2T design was enough to make ClairS-TO exit
    with "list index out of range" after the whole alignment stage had already
    run.  The BED is passed verbatim to tools whose parsers assume three
    fields per line, so check it once, at DAG build, where it costs nothing.
    """

    bed = get_resolved_design_bed()
    if not bed:
        return
    problems = []
    with open(bed) as handle:
        for number, line in enumerate(handle, start=1):
            stripped = line.rstrip("\n")
            if stripped.startswith(("#", "track", "browser")):
                continue
            if not stripped.strip():
                problems.append(f"line {number}: blank line")
                continue
            fields = stripped.split("\t")
            if len(fields) < 3:
                problems.append(
                    f"line {number}: {len(fields)} tab-separated field(s), need at least 3"
                )
                continue
            try:
                start, end = int(fields[1]), int(fields[2])
            except ValueError:
                problems.append(f"line {number}: non-integer start/end {fields[1:3]}")
                continue
            if end <= start:
                problems.append(f"line {number}: end {end} is not after start {start}")
    if problems:
        raise WorkflowError(
            "Malformed design BED {}:\n  {}\nTools that take this file verbatim "
            "(ClairS-TO, mosdepth, samtools view -L) fail on it.".format(
                bed, "\n  ".join(problems)
            )
        )


validate_design_bed()
