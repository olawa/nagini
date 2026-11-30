__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"

# Reference, annotation, chromosome and DeepVariant region helpers.


def get_reference_index():
    configured_index = config["reference"].get("mmi", "")
    if configured_index and os.path.isfile(configured_index):
        # Reuse a site-managed index instead of rebuilding a multi-gigabyte
        # minimap2 index in every analysis directory.
        return configured_index
    fasta_name = os.path.basename(config["reference"]["fasta"])
    preset = config.get("minimap2_align", {}).get("preset", "map-ont")
    return "alignment/minimap2_index/{}.{}.mmi".format(fasta_name, preset)


def get_index_preset():
    """The preset the available minimap2 index was built with."""

    return str(
        config.get("minimap2_align", {}).get(
            "index_preset", config.get("minimap2_align", {}).get("preset", "map-ont")
        )
    ).strip()


def get_reference_target_for_unit(wildcards):
    """The minimap2 target for a unit: the index when it matches, else the FASTA.

    A prebuilt index carries its own -k/-w, and minimap2 silently keeps them:
    aligning with -x splice against a map-ont index runs the splice model on
    map-ont seeding.  Rather than align on parameters nobody chose, spliced
    units are pointed at the FASTA and minimap2 indexes as it goes.
    """

    preset = get_minimap2_preset_for_unit(wildcards)
    if preset == get_index_preset():
        return get_reference_index()
    return config["reference"]["fasta"]


def _optional_reference_path(key):
    """Return an optional selected-reference asset only when it is readable."""

    value = str(config.get("reference", {}).get(key, "") or "").strip()
    return value if value and os.path.isfile(value) else ""


def get_gene_annotation(wildcards=None):
    return _optional_reference_path("gene_annotation")


def get_rindels_annotation_args():
    """--gtf and coding-only annotation for Rindels, when a GTF is installed.

    Deliberately not --exonic: that limits the whole analysis to exons, which
    would gut the genome-wide read-count binning the CNV segmentation is built
    on. Annotating instead keeps the call set genome-wide and lets the report
    pick out the coding and splice variants.
    """

    gtf = get_gene_annotation()
    if not gtf:
        return ""
    return f"--gtf {gtf} --annotate --annot-coding-only"


def get_clinvar_vcf(wildcards=None):
    return _optional_reference_path("clinvar")


def get_cytoband_file(wildcards=None):
    return _optional_reference_path("cytoband")


def get_gaps_bed(wildcards=None):
    """Assembly gaps for the ideogram, when the build registers a track.

    chm13 is gapless, so leaving this unset is the correct answer for T2T:
    Rindels then draws none rather than GRCh38's unresolved arms.
    """

    return _optional_reference_path("gaps_bed")


def get_tandem_repeats(wildcards=None):
    return _optional_reference_path("tandem_repeats")


# Hydra's cnv_sv module reads this setting when its rule is imported. Keep the
# raw reference path in the config and let the module add the CLI flag itself.
_tandem_repeats = get_tandem_repeats()
if _tandem_repeats:
    config.setdefault("sniffles2_call", {})["tandem_repeats"] = _tandem_repeats


def get_minimap2_read_group(wildcards):
    configured = config.get("minimap2_align", {}).get("read_group", "")
    if configured:
        return configured.format(
            sample=wildcards.sample,
            type=wildcards.type,
            processing_unit=wildcards.processing_unit,
            barcode=wildcards.barcode,
        )
    return (
        r"@RG\tID:{sample}_{type}_{processing_unit}_{barcode}"
        r"\tSM:{sample}_{type}\tPL:ONT"
    ).format(
        sample=wildcards.sample,
        type=wildcards.type,
        processing_unit=wildcards.processing_unit,
        barcode=wildcards.barcode,
    )


def get_reference_chromosomes():
    chromosomes = config["reference"].get("chromosomes", [])
    if chromosomes:
        return list(chromosomes)
    fai = config["reference"].get("fai", f"{config['reference']['fasta']}.fai")
    if not os.path.exists(fai):
        raise WorkflowError(
            "No reference.chromosomes configured and the reference .fai is not available: "
            f"{fai}"
        )
    with open(fai) as fai_file:
        return [line.split("\t", 1)[0] for line in fai_file if line.strip()]


reference_chromosomes = get_reference_chromosomes()


_design_chromosomes_cache = []


def get_design_chromosomes():
    """Reference chromosomes that the design BED actually covers.

    A target-restricted sample has nothing to call on a chromosome the design
    never touches, so those shards should not be created at all rather than
    run and produce an empty VCF.  Resolved on first use, since the design BED
    helpers are defined further down this file.
    """

    if _design_chromosomes_cache:
        return _design_chromosomes_cache[0]
    bed = get_resolved_design_bed()
    if not bed:
        _design_chromosomes_cache.append(list(reference_chromosomes))
        return _design_chromosomes_cache[0]
    present = set()
    with open(bed) as handle:
        for line in handle:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            present.add(line.split("\t", 1)[0].strip())
    covered = [name for name in reference_chromosomes if name in present]
    _design_chromosomes_cache.append(covered or list(reference_chromosomes))
    return _design_chromosomes_cache[0]


def sample_calls_within_design(sample):
    """Whether small-variant calling for this sample is confined to the design."""

    return has_design_bed() and sample_is_target_restricted(sample)


def get_snv_shard_chromosomes(sample):
    """The chromosomes a per-chromosome caller should be sharded over."""

    if sample_calls_within_design(sample):
        return get_design_chromosomes()
    return reference_chromosomes


def get_deepvariant_regions_bed(wildcards):
    """The design slice DeepVariant should be confined to, or nothing."""

    if not sample_calls_within_design(wildcards.sample):
        return []
    return f"snv_indels/bed_split/design_bedfile_{wildcards.chr}.bed"


def get_deepvariant_regions(wildcards):
    """--regions for DeepVariant: the design slice, else the whole chromosome.

    The Hydra rule always passes the bare chromosome, so a target-restricted
    sample was called genome-wide while ClairS-TO ran only inside the design.
    DeepVariant's --regions takes a BED, and snv_indels' bed_split already
    produces one slice per chromosome for Mutect2, so reuse that.
    """

    bed = get_deepvariant_regions_bed(wildcards)
    return f" --regions {bed} " if bed else f" --regions {wildcards.chr} "


def get_deepvariant_shards(wildcards, template):
    """The per-chromosome DeepVariant files to concatenate for one sample."""

    return [
        template.format(sample=wildcards.sample, type=wildcards.type, chr=name)
        for name in get_snv_shard_chromosomes(wildcards.sample)
    ]
