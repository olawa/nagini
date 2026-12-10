__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"


rule samtools_flagstat:
    """Count the reads of the merged BAM, for the report's "Total sequenced reads".

    cramino counts alignments (supplementary included) or mapped reads, never the
    reads that went into the aligner. flagstat's "primary" line is exactly that:
    every read once, mapped or not, with secondary and supplementary left out.
    """
    input:
        bam="alignment/merged/{sample}_{type}.bam",
    output:
        txt="qc/samtools_flagstat/{sample}_{type}.txt",
    log:
        "logs/samtools_flagstat/{sample}_{type}.log",
    benchmark:
        repeat(
            "benchmarks/samtools_flagstat/{sample}_{type}.tsv",
            config.get("samtools_flagstat", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("samtools_flagstat", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("samtools_flagstat", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("samtools_flagstat", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("samtools_flagstat", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("samtools_flagstat", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("samtools_flagstat", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("samtools_flagstat", {}).get("container", config["default_container"])
    message:
        "{rule}: count the reads of {input.bam}"
    shell:
        "samtools flagstat -@ {threads} {input.bam} > {output.txt} 2> {log}"
