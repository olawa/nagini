__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"


rule multiqc_target_coverage:
    """Stage the target-region mosdepth files under their own sample name for MultiQC.

    MultiQC names a sample after its file, so qc/mosdepth/ and qc/mosdepth_bed/
    both gave "<sample>_<type>", and one of the two coverage curves replaced
    the other: some samples showed the target, others the genome. The copies
    are named <sample>_<type>_target, so the report shows both curves for
    every sample.
    """
    input:
        summary="qc/mosdepth_bed/{sample}_{type}.mosdepth.summary.txt",
        glob="qc/mosdepth_bed/{sample}_{type}.mosdepth.global.dist.txt",
        region="qc/mosdepth_bed/{sample}_{type}.mosdepth.region.dist.txt",
    output:
        summary=temp("qc/multiqc_inputs/{sample}_{type}_target.mosdepth.summary.txt"),
        glob=temp("qc/multiqc_inputs/{sample}_{type}_target.mosdepth.global.dist.txt"),
        region=temp("qc/multiqc_inputs/{sample}_{type}_target.mosdepth.region.dist.txt"),
    log:
        "logs/multiqc_target_coverage/{sample}_{type}.log",
    benchmark:
        repeat(
            "benchmarks/multiqc_target_coverage/{sample}_{type}.tsv",
            config.get("multiqc_target_coverage", {}).get("benchmark_repeats", 1),
        )
    threads: 1
    resources:
        mem_mb=config.get("multiqc_target_coverage", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("multiqc_target_coverage", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("multiqc_target_coverage", {}).get("partition", config["default_resources"]["partition"]),
        threads=1,
        time=config.get("multiqc_target_coverage", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("multiqc_target_coverage", {}).get("container", config["default_container"])
    message:
        "{rule}: stage target coverage for MultiQC for {wildcards.sample}_{wildcards.type}"
    shell:
        """
        (cp {input.summary} {output.summary} \
         && cp {input.glob} {output.glob} \
         && cp {input.region} {output.region}) &> {log}
        """
