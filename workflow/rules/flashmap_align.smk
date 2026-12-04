__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"

# flashmap as the aligner for ONT DNA (`aligner: flashmap`), see the Snakefile.
#
# `flashmap map` writes the sorted BAM, a coverage bedGraph, a bedMethyl pileup
# and a QC report while it maps, so there is no second pass over the reads.


rule flashmap_align_fastq:
    """Align a FASTQ unit with flashmap, with coverage and bedMethyl in the same pass.

    MM/ML and qs travel in the FASTQ comment (samtools fastq -T MM,ML,qs, as
    the minimap2 route does) and flashmap copies them to the alignment.
    """
    input:
        reads=lambda wildcards: get_fastq_for_alignment(wildcards),
        index=get_flashmap_index(),
    output:
        bam=temp("alignment/units/{sample}_{type}_{processing_unit}_{barcode}.from_fastq.bam"),
        bai=temp("alignment/units/{sample}_{type}_{processing_unit}_{barcode}.from_fastq.bam.bai"),
        bedgraph="alignment/flashmap/{sample}_{type}_{processing_unit}_{barcode}.from_fastq.bedgraph.gz",
        bedmethyl="alignment/flashmap/{sample}_{type}_{processing_unit}_{barcode}.from_fastq.bedmethyl.gz",
        qc="alignment/flashmap/{sample}_{type}_{processing_unit}_{barcode}.from_fastq.qc.json",
    params:
        command=lambda wildcards, input, output, threads: get_flashmap_map_command(
            input.reads,
            input.index,
            output.bam,
            "alignment/flashmap/{}_{}_{}_{}.from_fastq".format(
                wildcards.sample, wildcards.type, wildcards.processing_unit, wildcards.barcode
            ),
            wildcards,
            threads,
        ),
    log:
        "logs/flashmap_align_fastq/{sample}_{type}_{processing_unit}_{barcode}.log",
    benchmark:
        repeat(
            "benchmarks/flashmap_align_fastq/{sample}_{type}_{processing_unit}_{barcode}.tsv",
            config.get("flashmap_align", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("flashmap_align", {}).get("threads", config["default_resources"]["threads"])
    resources:
        threads=config.get("flashmap_align", {}).get("threads", config["default_resources"]["threads"]),
        mem_mb=_fm("flashmap_align", "mem_mb"),
        mem_per_cpu=_fm("flashmap_align", "mem_per_cpu"),
        partition=_fm("flashmap_align", "partition"),
        time=_fm("flashmap_align", "time"),
    # No container: the host binary from get_flashmap_binary() is run.
    container:
        None
    message:
        "{rule}: align {input.reads} with flashmap"
    shell:
        "mkdir -p alignment/flashmap && {params.command} > {log} 2>&1"


rule flashmap_align_ubam:
    """Align an unmapped-BAM unit with flashmap (it reads the uBAM directly and
    keeps its MM/ML/qs tags), with coverage and bedMethyl in the same pass."""
    input:
        reads=lambda wildcards: get_unmapped_bam_for_alignment(wildcards),
        index=get_flashmap_index(),
    output:
        bam=temp("alignment/units/{sample}_{type}_{processing_unit}_{barcode}.from_ubam.bam"),
        bai=temp("alignment/units/{sample}_{type}_{processing_unit}_{barcode}.from_ubam.bam.bai"),
        bedgraph="alignment/flashmap/{sample}_{type}_{processing_unit}_{barcode}.from_ubam.bedgraph.gz",
        bedmethyl="alignment/flashmap/{sample}_{type}_{processing_unit}_{barcode}.from_ubam.bedmethyl.gz",
        qc="alignment/flashmap/{sample}_{type}_{processing_unit}_{barcode}.from_ubam.qc.json",
    params:
        command=lambda wildcards, input, output, threads: get_flashmap_map_command(
            input.reads,
            input.index,
            output.bam,
            "alignment/flashmap/{}_{}_{}_{}.from_ubam".format(
                wildcards.sample, wildcards.type, wildcards.processing_unit, wildcards.barcode
            ),
            wildcards,
            threads,
        ),
    log:
        "logs/flashmap_align_ubam/{sample}_{type}_{processing_unit}_{barcode}.log",
    benchmark:
        repeat(
            "benchmarks/flashmap_align_ubam/{sample}_{type}_{processing_unit}_{barcode}.tsv",
            config.get("flashmap_align", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("flashmap_align", {}).get("threads", config["default_resources"]["threads"])
    resources:
        threads=config.get("flashmap_align", {}).get("threads", config["default_resources"]["threads"]),
        mem_mb=_fm("flashmap_align", "mem_mb"),
        mem_per_cpu=_fm("flashmap_align", "mem_per_cpu"),
        partition=_fm("flashmap_align", "partition"),
        time=_fm("flashmap_align", "time"),
    # No container: the host binary from get_flashmap_binary() is run.
    container:
        None
    message:
        "{rule}: align {input.reads} with flashmap"
    shell:
        "mkdir -p alignment/flashmap && {params.command} > {log} 2>&1"
