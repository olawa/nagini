__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"


rule rsnap_target_snapshot:
    """Read snapshot (rsnap) over the first region of the design BED, for the QC sheet.

    rsnap is a host binary like Rindels. A missing binary or a failed render
    leaves an empty PNG and a log line, since the picture is decoration for
    the workbook and nothing downstream depends on it.
    """
    input:
        bam="alignment/merged/{sample}_{type}.bam",
        bai="alignment/merged/{sample}_{type}.bam.bai",
        ref=config["reference"]["fasta"],
        bed=lambda wildcards: get_sample_design_bed(wildcards.sample) or [],
    output:
        png="qc/rsnap/{sample}_{type}.first_target.png",
    params:
        binary=lambda wildcards: _find_rsnap_binary(),
        flank=config.get("rsnap", {}).get("flank", 10000),
        max_target=config.get("rsnap", {}).get("max_target", 50000),
        width=config.get("rsnap", {}).get("width", 1400),
        height=config.get("rsnap", {}).get("height", 900),
        extra=config.get("rsnap", {}).get("extra", ""),
    log:
        "logs/rsnap_target_snapshot/{sample}_{type}.log",
    benchmark:
        repeat(
            "benchmarks/rsnap_target_snapshot/{sample}_{type}.tsv",
            config.get("rsnap", {}).get("benchmark_repeats", 1),
        )
    threads: 1
    resources:
        mem_mb=config.get("rsnap", {}).get("mem_mb", config["default_resources"]["mem_mb"]),
        mem_per_cpu=config.get("rsnap", {}).get("mem_per_cpu", config["default_resources"]["mem_per_cpu"]),
        partition=config.get("rsnap", {}).get("partition", config["default_resources"]["partition"]),
        threads=1,
        time=config.get("rsnap", {}).get("time", config["default_resources"]["time"]),
    container:
        config.get("rsnap", {}).get("container", None)
    message:
        "{rule}: snapshot the first target region for {wildcards.sample}_{wildcards.type}"
    shell:
        """
        python3 {workflow.basedir}/scripts/common/rsnap_snapshot.py \
            --binary={params.binary:q} \
            --bam {input.bam} \
            --bed {input.bed} \
            --ref {input.ref} \
            --flank {params.flank} \
            --max-target {params.max_target} \
            --width {params.width} \
            --height {params.height} \
            --extra={params.extra:q} \
            --output {output.png} > {log} 2>&1
        """
