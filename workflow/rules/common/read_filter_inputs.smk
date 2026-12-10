__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"

# Read filtering and alignment inputs (read_filter.smk).


# --- read filtering (read_filter.smk) ---


_NANOSTREAM_REQUIRED_OPTIONS = ("--sequencing-summary", "--both-ends", "--unaligned")
_nanostream_checked = {}


def get_nanostream_binary():
    """The nanostream executable, checked once to have the filter options the
    read_filter rules pass. An older build would fail every filter job on an
    unknown argument; this says so before the DAG runs."""

    binary = _resolve_nanostream_binary()
    if binary not in _nanostream_checked:
        try:
            help_text = subprocess.run(
                [binary, "filter", "--help"], capture_output=True, text=True, timeout=60
            ).stdout
        except (OSError, subprocess.SubprocessError) as error:
            raise WorkflowError(f"Could not run {binary} filter --help: {error}")
        missing = [option for option in _NANOSTREAM_REQUIRED_OPTIONS if option not in help_text]
        if missing:
            raise WorkflowError(
                f"{binary} is too old for nagini's read filter: its `filter` has no "
                f"{', '.join(missing)}. Rebuild nanostream from nanoMonitor "
                "(cargo build --release -p nanostream) or point read_filter.binary at a newer one."
            )
        _nanostream_checked[binary] = True
    return binary


def _resolve_nanostream_binary():
    """Resolve the nanostream executable, or fail with what to do about it.

    There is deliberately no Python fallback. A fallback that reimplements the
    filter is worse than no filter at all: it computed mean read quality as the
    arithmetic mean of Phred scores, which overestimates quality on exactly the
    ONT failure mode this filter exists to catch (a good read with a bad tail),
    so the same config silently kept different reads depending on which
    implementation happened to be resolved on that host.

    nanostream computes it as -10*log10(mean(10^(-q/10))) on the FASTQ path and
    reads the qs tag directly on the BAM path.
    """

    configured = config.get("read_filter", {}).get("binary", "")
    if configured:
        expanded = os.path.expanduser(os.path.expandvars(configured))
        if os.path.isabs(expanded):
            if os.path.exists(expanded) and os.access(expanded, os.X_OK):
                return expanded
            raise WorkflowError(
                f"read_filter.binary points at {expanded}, which is not an executable file."
            )
        resolved = shutil.which(configured)
        if resolved:
            return resolved
        raise WorkflowError(f"read_filter.binary={repr(configured)} is not on PATH.")

    # A bundled binary is preferred over PATH: the one shipped with the pipeline
    # matches its flags, while a stale system copy (e.g. /usr/local/bin) does not.
    # Resolved on the submitting host, so it has to be one the compute nodes can
    # also execute; keep it in the repo on shared storage.
    system = platform.system().lower()
    machine = platform.machine().lower()
    arch_alias = {"aarch64": "arm64", "arm64": "arm64", "x86_64": "x86_64", "amd64": "x86_64"}.get(
        machine, machine
    )
    # nanostream before the legacy nanofilter wrapper, bundled before PATH within each.
    for name in ("nanostream", "nanofilter"):
        bundled = os.path.join(workflow.basedir, "bin", f"{system}-{arch_alias}", name)
        if os.path.exists(bundled) and os.access(bundled, os.X_OK):
            return bundled
        resolved = shutil.which(name)
        if resolved:
            return resolved

    raise WorkflowError(
        "read_filter is enabled but nanostream was not found. Put it on PATH, set "
        "read_filter.binary to its path, drop the binary in "
        f"workflow/bin/{system}-{arch_alias}/nanostream, or set read_filter.enabled: "
        "false to skip filtering."
    )


def is_read_filtering_enabled(sample):
    """Check if read pre-filtering is enabled for a given sample/assay."""
    if config.get("read_filter", {}).get("enabled") is False:
        return False
    setting = get_assay_setting(sample, "read_filter", "enabled", None)
    if setting is not None:
        return bool(setting)
    return bool(config.get("read_filter", {}).get("enabled", False))


def read_filter_both_ends():
    """Whether reads must have their barcode at both ends, selected from the
    run's sequencing summary (a run MinKNOW already demultiplexed)."""
    return bool(config.get("read_filter", {}).get("both_ends", False))


def read_filter_step_enabled(sample):
    """Whether this sample's reads pass through nanostream before alignment:
    to filter them on quality and length, to keep only reads with both barcode
    ends, or both."""
    return is_read_filtering_enabled(sample) or read_filter_both_ends()


def get_read_filter_thresholds(wildcards):
    """--qv/--len for nanostream; none to speak of when the step runs only to
    select reads with both barcode ends."""
    if not is_read_filtering_enabled(wildcards.sample):
        return "--qv 0"
    min_qv = get_assay_setting(
        wildcards.sample, "read_filter", "min_qv", config.get("read_filter", {}).get("min_qv", 20)
    )
    length_range = get_assay_setting(
        wildcards.sample,
        "read_filter",
        "length_range",
        config.get("read_filter", {}).get("length_range", ""),
    )
    # No length limit unless one is set: a default window would silently drop
    # the long reads a WGS or adaptive run is there to get.
    length_range = str(length_range or "").strip()
    if not length_range:
        return f"--qv {min_qv}"
    return f"--qv {min_qv} --len {length_range}"


def get_read_selection_args(wildcards):
    """nanostream's read selection for a unit: its sequencing summary and
    barcode, and --both-ends when asked. The summary also gives each read the
    basecaller's own quality, which MinKNOW's FASTQ headers lack."""
    row = get_unit(wildcards)
    if get_unit_input_type(wildcards) == "dorado_bam":
        # Dorado demultiplexed these reads itself, both ends included if asked.
        return ""
    summary = str(row.get("sequencing_summary", "") or "").strip()
    barcode = str(row.get("barcode_name", "") or "").strip()
    if read_filter_both_ends() and not (summary and barcode):
        raise WorkflowError(
            f"read_filter.both_ends needs a sequencing_summary and barcode_name for unit "
            f"{wildcards.sample}/{wildcards.processing_unit} in units.tsv; the launcher "
            "writes them for a MinKNOW-demultiplexed run."
        )
    if not summary:
        return ""
    args = [f"--sequencing-summary {shlex.quote(summary)}"]
    if barcode:
        args.append(f"--barcode {barcode}")
    if read_filter_both_ends():
        score = config.get("read_filter", {}).get("min_barcode_score", 60)
        args.append(f"--both-ends --min-barcode-score {score}")
    return " ".join(args)


def unit_bam_is_aligned(row):
    """An unmapped_bam unit whose file is in fact aligned (MinKNOW's bam_pass).
    It is aligned again like any uBAM, but always unaligned by nanostream first."""
    return str(row.get("bam_aligned", "") or "").strip().lower() == "yes"


def unit_is_realigned(row):
    """An aligned_bam unit is filtered and aligned again when reads are to be
    filtered or selected: filtering has to happen before alignment, and the
    BAM's own alignment cannot be filtered read by read."""
    return str(row["input_type"]).strip().lower() == "aligned_bam" and read_filter_step_enabled(
        str(row["sample"]).strip()
    )


def get_fastq_for_alignment(wildcards):
    """Return filtered FASTQ if filtering is enabled, else raw unit FASTQ."""
    if read_filter_step_enabled(wildcards.sample):
        return f"reads/filtered/{wildcards.sample}_{wildcards.type}_{wildcards.processing_unit}_{wildcards.barcode}.fastq.gz".strip()
    return get_unit_input(wildcards, "fastq1")


def get_unmapped_bam_for_alignment(wildcards):
    """Return the nanostream output when reads are filtered or selected, or the
    BAM holds alignments to strip; else the raw uBAM."""
    if read_filter_step_enabled(wildcards.sample) or unit_bam_is_aligned(get_unit(wildcards)):
        return f"reads/filtered/{wildcards.sample}_{wildcards.type}_{wildcards.processing_unit}_{wildcards.barcode}.unmapped.bam".strip()
    return get_unit_input(wildcards, "bam")
