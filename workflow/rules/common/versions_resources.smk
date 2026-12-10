__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"

# Version files, onstart, resource loading and workstation scaling.


date_string = datetime.now().strftime("%Y%m%d--%H-%M-%S")
pipeline_version = get_pipeline_version(workflow, pipeline_name="nagini")
version_files = touch_pipeline_version_file_name(
    pipeline_version,
    date_string=date_string,
    directory="results/versions/software",
)
update_config = config
if use_container(workflow):
    version_files.append(
        touch_software_version_file(
            config,
            date_string=date_string,
            directory="results/versions/software",
        )
    )
add_version_files_to_multiqc(config, version_files)


onstart:
    export_pipeline_version_as_file(
        pipeline_version,
        date_string=date_string,
        directory="results/versions/software",
    )
    # Assigned below only with containers; without them (the --use-conda
    # fallback) the export would otherwise raise UnboundLocalError.
    update_config = config
    if use_container(workflow):
        update_config, software_info = add_software_version_to_config(config, workflow, False)
        export_software_version_as_file(
            software_info,
            date_string=date_string,
            directory="results/versions/software",
        )
    export_config_as_file(update_config, date_string=date_string, directory="results/versions")


config = load_resources(config, config["resources"])
validate(config, schema="../../schemas/resources.schema.yaml")


def _allocated_cores(cfg):
    """The core budget of this run, or None when it cannot be told."""

    cores = None
    if cfg.get("cores"):
        try:
            cores = int(cfg["cores"])
        except (ValueError, TypeError):
            pass
    if not cores and hasattr(workflow, "cores") and workflow.cores:
        try:
            cores = int(workflow.cores)
        except (ValueError, TypeError):
            pass
    if not cores and hasattr(workflow, "resource_settings") and getattr(workflow.resource_settings, "cores", None):
        try:
            cores = int(workflow.resource_settings.cores)
        except (ValueError, TypeError):
            pass
    return cores


def _scale_workstation_resources(cfg):
    """Dynamically scale compute-heavy sequential rules to the allocated core budget.

    For single-host sites, where the jobs share the cores given to Snakemake.
    A site config switches it off with scale_threads_to_cores: false where a
    scheduler allocates each job its own resources (marvin, miarka).
    """
    if not cfg.get("scale_threads_to_cores", True):
        return cfg

    cores = _allocated_cores(cfg)

    if not cores or cores <= 1:
        return cfg

    # Compute-heavy sequential rules that should utilize the full allocated core budget:
    full_core_rules = (
        "minimap2_fastq_align",
        "minimap2_unmapped_bam_align",
        "dorado_alignment",
        "clairs_to_call",
        "sniffles2_call",
        # Both rindels rules read this section, and both are a single
        # compute-heavy job per sample.
        "rindels",
        "cnv_rindels",
        "vep",
    )
    for rule_name in full_core_rules:
        if rule_name in cfg and not isinstance(cfg[rule_name], dict):
            continue
        cfg.setdefault(rule_name, {})["threads"] = cores

    # Moderate parallel / intermediate rules scaled proportionally:
    moderate_core_rules = {
        "samtools_merge_bam": max(4, min(16, cores // 2)),
        "extract_target_bam": max(4, min(16, cores // 2)),
        "mosdepth": max(4, min(16, cores // 2)),
        "mosdepth_bed": max(4, min(16, cores // 2)),
    }
    for rule_name, target_threads in moderate_core_rules.items():
        if rule_name in cfg and isinstance(cfg[rule_name], dict):
            cfg[rule_name]["threads"] = target_threads

    if "dorado" in cfg and isinstance(cfg["dorado"], dict):
        cfg["dorado"]["demux_threads"] = max(4, min(24, cores // 2))

    return cfg


def _threads_setting(cfg, section, name):
    """A thread count that is a number or "all" (every allocated core).

    "all" follows scale_threads_to_cores like the rules above: where a scheduler
    hands out cores per job it returns None and the rule keeps its own threads.
    """

    setting = str(cfg.get(section, {}).get("threads", "all")).strip().lower()
    if setting in {"", "all", "0"}:
        if not cfg.get("scale_threads_to_cores", True):
            return None
        return _allocated_cores(cfg)
    try:
        threads = int(setting)
    except ValueError:
        raise WorkflowError(f"{name} must be a number or 'all', not {setting!r}.")
    if threads < 1:
        raise WorkflowError(f"{name} must be at least 1, not {threads}.")
    return threads


def _apply_flashmap_threads(cfg):
    """flashmap.threads drives the three flashmap rules, so that
    `--flashmap-threads` on the launcher is enough."""

    threads = _threads_setting(cfg, "flashmap", "flashmap.threads")
    if threads:
        for rule_name in ("flashmap_align", "flashmap_index", "flashmap_methyl"):
            cfg.setdefault(rule_name, {})["threads"] = threads
    return cfg


def _apply_read_filter_threads(cfg):
    """read_filter.threads: a number or "all". nanostream decodes and writes BAM
    and is the slow step when reads carry no qs tag."""

    threads = _threads_setting(cfg, "read_filter", "read_filter.threads")
    # Without a core budget, "all" falls back to the former default of 4.
    cfg.setdefault("read_filter", {})["threads"] = threads or 4
    return cfg


config = _scale_workstation_resources(config)
config = _apply_flashmap_threads(config)
config = _apply_read_filter_threads(config)
