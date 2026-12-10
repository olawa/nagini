__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"

# flashmap: the reference index and the per-sample coverage and bedMethyl.
# The alignment rules are in flashmap_align.smk, included only when
# `aligner: flashmap`; see the Snakefile.
#
# `flashmap map` writes the sorted BAM, a coverage bedGraph, a bedMethyl pileup
# and a QC report while it maps, so there is no second pass over the reads. The
# rules run the host binary resolved by get_flashmap_binary(), without a
# container, like Rindels and nanostream.


# Only with flashmap.index: file; otherwise flashmap indexes the FASTA in memory.
if flashmap_index_on_disk():

    rule flashmap_index:
        """Build the flashmap .fmi index of the reference once per analysis."""
        input:
            fasta=config["reference"]["fasta"],
        output:
            fmi=get_flashmap_index(),
        params:
            binary=lambda wildcards: get_flashmap_binary(),
            extra=config.get("flashmap", {}).get("index_extra", ""),
        log:
            "logs/flashmap_index/flashmap_index.log",
        benchmark:
            repeat(
                "benchmarks/flashmap_index/flashmap_index.tsv",
                config.get("flashmap_index", {}).get("benchmark_repeats", 1),
            )
        threads: config.get("flashmap_index", {}).get("threads", config["default_resources"]["threads"])
        resources:
            threads=config.get("flashmap_index", {}).get("threads", config["default_resources"]["threads"]),
            mem_mb=_fm("flashmap_index", "mem_mb"),
            mem_per_cpu=_fm("flashmap_index", "mem_per_cpu"),
            partition=_fm("flashmap_index", "partition"),
            time=_fm("flashmap_index", "time"),
        # No container: the host binary from get_flashmap_binary() is run.
        container:
            None
        message:
            "{rule}: index {input.fasta} for flashmap"
        shell:
            "{params.binary} index {input.fasta} -o {output.fmi} -t {threads} {params.extra} > {log} 2>&1"


rule flashmap_sample_bedmethyl:
    """bedMethyl for a sample/type: the pileup written while its one unit was
    mapped, or a pileup of the merged BAM when there are several units."""
    input:
        unpack(get_flashmap_sample_bedmethyl_input),
    output:
        bedmethyl="methylation/{sample}_{type}.bedmethyl.gz",
    params:
        command=lambda wildcards, input, output: get_flashmap_sample_bedmethyl_command(
            wildcards, input, output
        ),
    log:
        "logs/flashmap_sample_bedmethyl/{sample}_{type}.log",
    benchmark:
        repeat(
            "benchmarks/flashmap_sample_bedmethyl/{sample}_{type}.tsv",
            config.get("flashmap_methyl", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("flashmap_methyl", {}).get("threads", 4)
    resources:
        threads=config.get("flashmap_methyl", {}).get("threads", 4),
        mem_mb=_fm("flashmap_methyl", "mem_mb"),
        mem_per_cpu=_fm("flashmap_methyl", "mem_per_cpu"),
        partition=_fm("flashmap_methyl", "partition"),
        time=_fm("flashmap_methyl", "time"),
    # No container: the host binary from get_flashmap_binary() is run.
    container:
        None
    message:
        "{rule}: bedMethyl for {wildcards.sample}_{wildcards.type}"
    shell:
        "mkdir -p methylation && {params.command} > {log} 2>&1"


rule flashmap_sample_bedgraph:
    """Coverage bedGraph of a sample/type with a single flashmap-aligned unit."""
    input:
        bedgraph=lambda wildcards: flashmap_single_unit_stem(wildcards.sample, wildcards.type)
        + ".bedgraph.gz",
    output:
        bedgraph="coverage/flashmap/{sample}_{type}.bedgraph.gz",
    log:
        "logs/flashmap_sample_bedgraph/{sample}_{type}.log",
    benchmark:
        repeat(
            "benchmarks/flashmap_sample_bedgraph/{sample}_{type}.tsv",
            config.get("flashmap_methyl", {}).get("benchmark_repeats", 1),
        )
    threads: 1
    resources:
        threads=1,
        mem_mb=_fm("flashmap_methyl", "mem_mb"),
        mem_per_cpu=_fm("flashmap_methyl", "mem_per_cpu"),
        partition=_fm("flashmap_methyl", "partition"),
        time=_fm("flashmap_methyl", "time"),
    # No container: the host binary from get_flashmap_binary() is run.
    container:
        None
    message:
        "{rule}: coverage bedGraph for {wildcards.sample}_{wildcards.type}"
    shell:
        "mkdir -p coverage/flashmap && cp {input.bedgraph} {output.bedgraph} 2> {log}"
