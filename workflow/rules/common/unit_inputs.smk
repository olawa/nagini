__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"

# Per-unit lookups: alignment inputs, source BAMs, FASTQ for read filtering.


def _unit_rows(sample, unit_type, processing_unit=None, barcode=None):
    """Return unit rows for a sample/type and optional ONT unit key."""

    rows = units[(units["sample"] == sample) & (units["type"] == unit_type)]
    if processing_unit is not None:
        rows = rows[rows["processing_unit"] == processing_unit]
    if barcode is not None:
        rows = rows[rows["barcode"] == barcode]
    return rows


def get_unit(wildcards):
    rows = _unit_rows(
        wildcards.sample,
        wildcards.type,
        getattr(wildcards, "processing_unit", None),
        getattr(wildcards, "barcode", None),
    )
    if len(rows) != 1:
        raise WorkflowError(
            "Expected exactly one units.tsv row for "
            f"sample={wildcards.sample}, type={wildcards.type}, "
            f"processing_unit={getattr(wildcards, 'processing_unit', None)}, "
            f"barcode={getattr(wildcards, 'barcode', None)}; found {len(rows)}."
        )
    return rows.iloc[0]


def get_unit_input(wildcards, column):
    row = get_unit(wildcards)
    value = str(row.get(column, "")).strip()
    if value in {"", ".", "NA", "nan", "None"}:
        raise WorkflowError(
            f"units.tsv column {column} is empty for "
            f"{wildcards.sample}/{wildcards.type}/{wildcards.processing_unit}/{wildcards.barcode}."
        )
    return value


def get_unit_input_type(wildcards):
    return str(get_unit(wildcards)["input_type"]).strip().lower()


# Every per-unit alignment carries a token naming where its reads came from.
# It is not decoration: one rule per input type writes into alignment/units
# and Snakemake needs their output patterns to differ, while a single run may mix
# input types across units so a ruleorder cannot decide it. Reading as
# provenance ("from_ubam") rather than as a state ("unmapped_bam") keeps the
# name from contradicting the aligned file it is on.
def get_unit_alignment_path(row):
    suffix = {
        "fastq": "from_fastq",
        "unmapped_bam": "from_ubam",
        "aligned_bam": "from_aligned",
        "dorado_bam": "from_dorado",
    }.get(str(row["input_type"]).strip().lower())
    if unit_is_realigned(row):
        # Filtered back into an unaligned BAM, then aligned like any uBAM.
        suffix = "from_ubam"
    if suffix is None:
        raise WorkflowError(
            f"Unsupported input_type={row['input_type']}; use fastq, unmapped_bam, aligned_bam or dorado_bam."
        )
    return "alignment/units/{}_{}_{}_{}.{}.bam".format(
        row["sample"],
        row["type"],
        row["processing_unit"],
        row["barcode"],
        suffix,
    )


def get_unit_alignment_bams(wildcards):
    rows = _unit_rows(wildcards.sample, wildcards.type)
    if rows.empty:
        raise WorkflowError(f"No units.tsv rows for {wildcards.sample}/{wildcards.type}.")
    return [get_unit_alignment_path(row) for _, row in rows.iterrows()]


# Input types that carry their reads in a BAM that has not been aligned yet,
# and can therefore be turned back into FASTQ without undoing an alignment.
UNALIGNED_BAM_INPUT_TYPES = ("unmapped_bam", "dorado_bam")


def sample_source_bams_are_unaligned(sample, unit_type=None):
    """Whether every unit of this sample came in as an unaligned BAM."""

    rows = _unit_rows(sample, unit_type) if unit_type else units[
        units["sample"].astype(str).str.strip() == str(sample).strip()
    ]
    if rows.empty:
        return False
    return all(
        str(row["input_type"]).strip().lower() in UNALIGNED_BAM_INPUT_TYPES
        for _, row in rows.iterrows()
    )


def sample_has_merged_fastq(sample):
    """Whether one FASTQ per sample is asked for and can be produced.

    The FASTQ is built from the source BAMs rather than from the merged
    alignment: re-extracting reads from an aligned BAM means undoing the
    reverse-complementing minimap2 did, which the MM/ML modified-base tags
    have to follow exactly.  Going back to the unaligned input sidesteps that
    entirely, and costs one pass over files the run already reads.
    """

    return bool(config.get("merged_fastq", False)) and sample_source_bams_are_unaligned(
        sample
    )


def get_sample_source_bams(wildcards):
    """Every unaligned source BAM for one sample, across all its flowcells."""

    rows = _unit_rows(wildcards.sample, wildcards.type)
    if rows.empty:
        raise WorkflowError(f"No units.tsv rows for {wildcards.sample}/{wildcards.type}.")
    bams = []
    for _, row in rows.iterrows():
        input_type = str(row["input_type"]).strip().lower()
        if input_type not in UNALIGNED_BAM_INPUT_TYPES:
            raise WorkflowError(
                f"{wildcards.sample}/{wildcards.type} has a unit with "
                f"input_type={input_type}; a merged FASTQ needs unaligned BAM input."
            )
        bam = str(row.get("bam", "") or "").strip()
        if not bam:
            raise WorkflowError(
                f"units.tsv column bam is empty for {wildcards.sample}/{wildcards.type}/"
                f"{row['processing_unit']}."
            )
        bams.append(bam)
    return bams


def get_unit_dorado_bam(wildcards):
    """Return the pipeline-owned demultiplexed BAM for a Dorado unit."""

    row = get_unit(wildcards)
    barcode = str(row.get("barcode_name", "")).strip()
    if not barcode:
        raise WorkflowError("Dorado units require barcode_name in units.tsv.")
    if read_filter_step_enabled(wildcards.sample):
        return f"reads/filtered/{wildcards.sample}_{wildcards.type}_{wildcards.processing_unit}_{wildcards.barcode}.unmapped.bam".strip()
    return str(row.get("bam", f"basecalling/dorado_demux/{barcode}.bam"))


def get_unit_dorado_fastq(wildcards):
    """Return the exported FASTQ for a pipeline-produced Dorado unit."""

    row = get_unit(wildcards)
    barcode = str(row.get("barcode_name", "")).strip()
    if not barcode:
        raise WorkflowError("Dorado units require barcode_name in units.tsv.")
    if read_filter_step_enabled(wildcards.sample):
        return f"reads/filtered/{wildcards.sample}_{wildcards.type}_{wildcards.processing_unit}_{wildcards.barcode}.fastq.gz".strip()
    return f"basecalling/dorado_fastq/{barcode}.fastq.gz"


def get_fastq_for_read_filter(wildcards):
    """Return raw FASTQ for read filtering: Dorado FASTQ or input unit FASTQ."""
    input_type = get_unit_input_type(wildcards)
    if input_type == "dorado_bam":
        row = get_unit(wildcards)
        barcode = str(row.get("barcode_name", "")).strip()
        if not barcode:
            raise WorkflowError("Dorado units require barcode_name in units.tsv.")
        return f"basecalling/dorado_fastq/{barcode}.fastq.gz"
    return get_unit_input(wildcards, "fastq1")
