__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"


rule sv_summary:
    """Summarise Sniffles2 SVs and extract translocations/BNDs."""
    input:
        vcf=lambda wildcards: (
            "cnv_sv/sniffles2_call/{sample}_{type}.snpeff_annotated.ss_annotated.vcf"
            if config.get("annotate_svs", False)
            else "cnv_sv/sniffles2_call/{sample}_{type}.vcf.gz"
        ),
        tbi=lambda wildcards: (
            []
            if config.get("annotate_svs", False)
            else "cnv_sv/sniffles2_call/{sample}_{type}.vcf.gz.tbi"
        ),
        annotation_bed=lambda wildcards: (
            config.get("reference", {}).get("sv_annotation_bed", "")
            or get_sample_design_bed(wildcards.sample)
            or []
        ),
        cytoband=lambda wildcards: get_cytoband_file(wildcards) or [],
    output:
        tsv="reports/sv_summary/{sample}_{type}.tsv",
        translocations="reports/sv_summary/{sample}_{type}.translocations.tsv",
        json="reports/sv_summary/{sample}_{type}.json",
    params:
        extra=config.get("sv_summary", {}).get("extra", ""),
        caller="Sniffles2",
    log:
        "logs/sv_summary/{sample}_{type}.log",
    benchmark:
        repeat(
            "benchmarks/sv_summary/{sample}_{type}.tsv",
            config.get("sv_summary", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("sv_summary", {}).get("threads", config["default_resources"]["threads"])
    resources:
        mem_mb=config.get("sv_summary", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("sv_summary", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("sv_summary", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("sv_summary", {}).get("threads", config["default_resources"]["threads"]),
        time=config.get("sv_summary", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("sv_summary", {}).get("container", config["default_container"])
    message:
        "{rule}: summarise structural variants in {input.vcf}"
    script:
        "../scripts/cnv_sv/sv_summary.py"


rule sv_summary_rindels:
    """The same summary over the Rindels call set, for a second opinion.

    Rindels --sv-lite derives DEL/DUP/INV/TRA from pair and clip evidence
    without assembly, which is a different evidence path from Sniffles2's.
    Running both and tagging the caller lets a dic(9;20) breakpoint be
    corroborated rather than taken on one caller's word.
    """
    input:
        vcf="cnv/rindels/{sample}_{type}.vcf.gz",
        tbi="cnv/rindels/{sample}_{type}.vcf.gz.tbi",
        annotation_bed=lambda wildcards: (
            config.get("reference", {}).get("sv_annotation_bed", "")
            or get_sample_design_bed(wildcards.sample)
            or []
        ),
        cytoband=lambda wildcards: get_cytoband_file(wildcards) or [],
    output:
        tsv="reports/sv_summary_rindels/{sample}_{type}.tsv",
        translocations="reports/sv_summary_rindels/{sample}_{type}.translocations.tsv",
        json="reports/sv_summary_rindels/{sample}_{type}.json",
    params:
        extra=config.get("sv_summary", {}).get("extra", ""),
        caller="Rindels",
    log:
        "logs/sv_summary_rindels/{sample}_{type}.log",
    benchmark:
        repeat(
            "benchmarks/sv_summary_rindels/{sample}_{type}.tsv",
            config.get("sv_summary", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("sv_summary", {}).get("threads", 1)
    resources:
        mem_mb=config.get("sv_summary", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("sv_summary", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("sv_summary", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("sv_summary", {}).get("threads", 1),
        time=config.get("sv_summary", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("sv_summary", {}).get("container", config["default_container"])
    message:
        "{rule}: summarise Rindels structural variants for {wildcards.sample}_{wildcards.type}"
    script:
        "../scripts/cnv_sv/sv_summary.py"


rule sv_summary_savana:
    """Summarise SAVANA somatic SVs and extract translocations/BNDs."""
    input:
        vcf="cnv_sv/savana_ont_to/{sample}_{type}/{sample}_{type}.classified.somatic.vcf.gz",
        tbi="cnv_sv/savana_ont_to/{sample}_{type}/{sample}_{type}.classified.somatic.vcf.gz.tbi",
        annotation_bed=lambda wildcards: (
            config.get("reference", {}).get("sv_annotation_bed", "")
            or get_sample_design_bed(wildcards.sample)
            or []
        ),
        cytoband=lambda wildcards: get_cytoband_file(wildcards) or [],
    output:
        tsv="reports/sv_summary_savana/{sample}_{type}.tsv",
        translocations="reports/sv_summary_savana/{sample}_{type}.translocations.tsv",
        json="reports/sv_summary_savana/{sample}_{type}.json",
    params:
        extra=config.get("sv_summary", {}).get("extra", ""),
        caller="SAVANA",
    log:
        "logs/sv_summary_savana/{sample}_{type}.log",
    benchmark:
        repeat(
            "benchmarks/sv_summary_savana/{sample}_{type}.tsv",
            config.get("sv_summary", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("sv_summary", {}).get("threads", 1)
    resources:
        mem_mb=config.get("sv_summary", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("sv_summary", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("sv_summary", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("sv_summary", {}).get("threads", 1),
        time=config.get("sv_summary", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("sv_summary", {}).get("container", config["default_container"])
    message:
        "{rule}: summarise SAVANA somatic structural variants for {wildcards.sample}_{wildcards.type}"
    script:
        "../scripts/cnv_sv/sv_summary.py"


rule sv_summary_sniffles2_mosaic:
    """Summarise the mosaic-mode Sniffles2 run: low-allele-fraction SVs only."""
    input:
        vcf="cnv_sv/sniffles2_mosaic/{sample}_{type}.vcf.gz",
        tbi="cnv_sv/sniffles2_mosaic/{sample}_{type}.vcf.gz.tbi",
        annotation_bed=lambda wildcards: (
            config.get("reference", {}).get("sv_annotation_bed", "")
            or get_sample_design_bed(wildcards.sample)
            or []
        ),
        cytoband=lambda wildcards: get_cytoband_file(wildcards) or [],
    output:
        tsv="reports/sv_summary_sniffles2_mosaic/{sample}_{type}.tsv",
        translocations="reports/sv_summary_sniffles2_mosaic/{sample}_{type}.translocations.tsv",
        json="reports/sv_summary_sniffles2_mosaic/{sample}_{type}.json",
    params:
        extra=config.get("sv_summary", {}).get("extra", ""),
        caller="Sniffles2-mosaic",
    log:
        "logs/sv_summary_sniffles2_mosaic/{sample}_{type}.log",
    benchmark:
        repeat(
            "benchmarks/sv_summary_sniffles2_mosaic/{sample}_{type}.tsv",
            config.get("sv_summary", {}).get("benchmark_repeats", 1),
        )
    threads: config.get("sv_summary", {}).get("threads", 1)
    resources:
        mem_mb=config.get("sv_summary", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("sv_summary", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("sv_summary", {}).get("partition", config["default_resources"]["partition"]),
        threads=config.get("sv_summary", {}).get("threads", 1),
        time=config.get("sv_summary", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("sv_summary", {}).get("container", config["default_container"])
    message:
        "{rule}: summarise mosaic Sniffles2 structural variants for {wildcards.sample}_{wildcards.type}"
    script:
        "../scripts/cnv_sv/sv_summary.py"

