__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"

# flashmap as an alternative aligner for ONT DNA, and the coverage and
# bedMethyl it writes in the same pass over the reads.


FLASHMAP_ROUTES = ("from_fastq", "from_ubam")


def flashmap_aligner_enabled():
    """Whether units are aligned with flashmap instead of minimap2."""

    aligner = str(config.get("aligner", "minimap2")).strip().lower()
    if aligner not in ("minimap2", "flashmap"):
        raise WorkflowError(f"aligner={aligner!r} is not supported; use minimap2 or flashmap.")
    return aligner == "flashmap"


def _flashmap_setting(key, default=None):
    return config.get("flashmap", {}).get(key, default)


def _flashmap_bedmethyl_setting():
    """true | false | "auto" (on when flashmap is the aligner)."""

    value = _flashmap_setting("bedmethyl", "auto")
    if isinstance(value, str) and value.strip().lower() == "auto":
        return flashmap_aligner_enabled()
    return str(value).strip().lower() in ("true", "yes", "1")


def get_flashmap_binary():
    """The flashmap executable: config, then flashmap-next, then flashmap on PATH.

    Resolved on the submitting host and run without a container, like Rindels
    and nanostream, so it has to be on storage the compute nodes can also read.
    """

    configured = _flashmap_setting("binary", "")
    if configured:
        expanded = os.path.expanduser(os.path.expandvars(configured))
        if os.path.isabs(expanded):
            if os.path.exists(expanded) and os.access(expanded, os.X_OK):
                return expanded
            raise WorkflowError(f"flashmap.binary points at {expanded}, which is not an executable file.")
        resolved = shutil.which(configured)
        if resolved:
            return resolved
        raise WorkflowError(f"flashmap.binary={configured!r} is not on PATH.")
    for name in ("flashmap-next", "flashmap"):
        resolved = shutil.which(name)
        if resolved:
            return resolved
    raise WorkflowError(
        "flashmap is needed (aligner: flashmap, or flashmap.bedmethyl: true) but neither "
        "flashmap-next nor flashmap is on PATH. Put it on PATH or set flashmap.binary."
    )


def _fm(section, key):
    """A resource for one flashmap rule: its own section, else the run default."""

    return config.get(section, {}).get(key, config["default_resources"][key])


def flashmap_index_on_disk():
    """flashmap.index: "memory" (default) hands flashmap the FASTA and it indexes
    in memory on every call, a few seconds with many threads; "file" builds a
    .fmi once per analysis and reuses it."""

    mode = str(_flashmap_setting("index", "memory")).strip().lower()
    if mode not in {"memory", "file"}:
        raise WorkflowError(f"flashmap.index must be 'memory' or 'file', not {mode!r}.")
    return mode == "file"


def get_flashmap_index():
    if not flashmap_index_on_disk():
        return config["reference"]["fasta"]
    fasta_name = os.path.basename(config["reference"]["fasta"])
    return f"alignment/flashmap_index/{fasta_name}.fmi"


def _sample_unit_rows(sample):
    return units[units["sample"].astype(str).str.strip() == str(sample).strip()]


def sample_has_methylation(sample):
    """Whether every unit of the sample is declared to carry modified-base tags."""

    rows = _sample_unit_rows(sample)
    if rows.empty or "methylation" not in rows.columns:
        return False
    return all(str(v).strip().lower() in ("yes", "true", "1") for v in rows["methylation"])


def flashmap_single_unit_stem(sample, unit_type):
    """Path stem of the one flashmap-aligned unit of a sample/type, else "".

    The coverage and bedMethyl are written while the reads are mapped, so they
    are per unit. A sample with a single unit takes them as its own; with
    several, bedMethyl is computed from the merged BAM instead (and coverage is
    left to mosdepth), because adding pileups from separate runs is not a plain
    sum of their percentage columns.
    """

    if not flashmap_aligner_enabled():
        return ""
    rows = _unit_rows(sample, unit_type)
    if len(rows) != 1:
        return ""
    path = get_unit_alignment_path(rows.iloc[0])
    for route in FLASHMAP_ROUTES:
        if path.endswith(f".{route}.bam"):
            return "alignment/flashmap/" + os.path.basename(path)[: -len(".bam")]
    return ""


def sample_has_flashmap_bedmethyl(sample):
    return _flashmap_bedmethyl_setting() and sample_has_methylation(sample)


def sample_has_flashmap_bedgraph(sample):
    if not (flashmap_aligner_enabled() and bool(_flashmap_setting("bedgraph", True))):
        return False
    return any(
        flashmap_single_unit_stem(sample, t) for t in get_unit_types_for_sample(sample)
    )


def get_flashmap_sample_bedmethyl_input(wildcards):
    stem = flashmap_single_unit_stem(wildcards.sample, wildcards.type)
    if stem:
        return {"bedmethyl": f"{stem}.bedmethyl.gz"}
    return {
        "bam": f"alignment/merged/{wildcards.sample}_{wildcards.type}.bam",
        "bai": f"alignment/merged/{wildcards.sample}_{wildcards.type}.bam.bai",
        "index": get_flashmap_index(),
    }


def get_flashmap_methyl_options():
    return " ".join(
        [
            f"--methyl-format {_flashmap_setting('methyl_format', 'modkit')}",
            f"--methyl-motif {_flashmap_setting('methyl_motif', 'CG')}",
            f"--methyl-thresholds {_flashmap_setting('methyl_thresholds', '0.8,0.8')}",
        ]
    )


def get_flashmap_sample_bedmethyl_command(wildcards, input, output):
    """Copy the in-flight pileup of a single unit, or pile up the merged BAM."""

    if "bedmethyl" in input.keys():
        return f"cp {input.bedmethyl} {output.bedmethyl}"
    return (
        f"{get_flashmap_binary()} methyl {input.bam} -x {input.index} "
        f"-o {output.bedmethyl} {get_flashmap_methyl_options()}"
    )


def get_flashmap_map_command(reads, index, bam, stem, wildcards, threads):
    """The `flashmap map` call: sorted BAM, coverage, bedMethyl and QC in one pass."""

    parts = [
        get_flashmap_binary(),
        "map",
        f"--preset {_flashmap_setting('preset', 'ont')}",
        f"--effort {_flashmap_setting('effort', 'standard')}",
        f"-x {index}",
        f"-t {threads}",
        f"-R '{get_minimap2_read_group(wildcards)}'",
        f"-o {bam}",
        "--sort",
    ]
    if _flashmap_setting("sort_memory", ""):
        parts.append(f"--sort-memory {_flashmap_setting('sort_memory')}")
    parts += [
        f"--bedgraph {stem}.bedgraph.gz",
        f"--qc-json {stem}.qc.json",
        f"--bedmethyl {stem}.bedmethyl.gz",
        get_flashmap_methyl_options(),
    ]
    if _flashmap_setting("extra", ""):
        parts.append(str(_flashmap_setting("extra")))
    parts.append(str(reads))
    return " ".join(parts)


def check_flashmap_library_types():
    """flashmap's DNA preset cannot align spliced libraries; say so at parse time."""

    for sample in get_samples(samples):
        if sample_needs_rna_analysis(sample):
            raise WorkflowError(
                f"aligner: flashmap handles ONT DNA only, but sample {sample} is a spliced "
                "library (cdna/direct_rna). Use aligner: minimap2 for this run."
            )
