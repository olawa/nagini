__author__ = "Ola Wallerman"
__copyright__ = "Copyright 2026, Ola Wallerman"
__email__ = "ola.wallerman@scilifelab.uu.se"
__license__ = "GPL-3"

# Imports, Snakemake/Python guards, config templating and validation, reference selection, VEP check.


import json
import os
import pathlib
import platform
import re
import shlex
import shutil
import subprocess
import sys
from datetime import datetime

import pandas as pd
import yaml
from snakemake.exceptions import WorkflowError
from snakemake.utils import min_version, validate

from hydra_genetics import min_version as hydra_min_version
from hydra_genetics.utils.misc import export_config_as_file
from hydra_genetics.utils.misc import get_module_snakefile
from hydra_genetics.utils.resources import load_resources
from hydra_genetics.utils.samples import get_samples
from hydra_genetics.utils.units import get_unit_types
from hydra_genetics.utils.software_versions import add_software_version_to_config
from hydra_genetics.utils.software_versions import add_version_files_to_multiqc
from hydra_genetics.utils.software_versions import export_pipeline_version_as_file
from hydra_genetics.utils.software_versions import export_software_version_as_file
from hydra_genetics.utils.software_versions import get_pipeline_version
from hydra_genetics.utils.software_versions import touch_pipeline_version_file_name
from hydra_genetics.utils.software_versions import touch_software_version_file
from hydra_genetics.utils.software_versions import use_container

# Routing lives in a plain module so that it can be unit tested without
# Snakemake.  workflow.basedir is workflow/, so scripts/ sits next to rules/;
# the shared modules are in scripts/common/.
SCRIPTS = os.path.join(workflow.basedir, "scripts", "common")
sys.path.insert(0, SCRIPTS)
import nagini_routing


hydra_min_version("3.3.0")
min_version("7.8.0")

# Snakemake 7, until hydra-genetics moves on. Snakemake 7 also predates PEP 701:
# on Python 3.12+ its parser re-emits every f-string in a .smk file with spaces
# between the tokens, so f"dir/{x}.ext" becomes " dir/ x .ext " and the run
# fails much later as a missing input nobody can place. Stop here instead.
# The messages use % formatting so they read correctly on that interpreter.
import snakemake as _snakemake

if int(_snakemake.__version__.split(".")[0]) != 7:
    raise WorkflowError(
        "nagini runs on Snakemake 7 until hydra-genetics moves; this is Snakemake %s."
        % _snakemake.__version__
    )
if sys.version_info >= (3, 12):
    raise WorkflowError(
        "Snakemake 7 cannot parse nagini's rule files on Python %s: it mangles every "
        "f-string in a .smk file. Run it on Python 3.11 (envs/nagini.yaml pins it)."
        % sys.version.split()[0]
    )


if not workflow.overwrite_configfiles:
    sys.exit("Pass a config file with --configfile or --configfiles.")


# {{VAR}} expansion, used instead of hydra_genetics.utils.misc.replace_dict_variables.
# That one makes a single pass, so a variable whose value holds another {{VAR}}
# (a path built on another variable) stays half-expanded; it skips dicts inside
# lists; it fails on a variable whose value is not a string; and a missing
# variable is a bare KeyError.
# This one resolves nested variables, walks the whole config, and names every
# variable left unresolved.
_config_template = re.compile(r"\{\{\s*([A-Za-z_][A-Za-z0-9_]*)\s*\}\}")


def _expand_config_templates(value, context):
    if isinstance(value, dict):
        return {key: _expand_config_templates(item, context) for key, item in value.items()}
    if isinstance(value, list):
        return [_expand_config_templates(item, context) for item in value]
    if not isinstance(value, str):
        return value
    expanded = value
    for _ in range(12):
        updated = _config_template.sub(
            lambda match: context.get(match.group(1), match.group(0)), expanded
        )
        if updated == expanded:
            break
        expanded = updated
    return expanded


_config_context = {
    str(key): str(value)
    for key, value in config.items()
    if isinstance(value, (str, int, float, bool))
}
for _ in range(12):
    _changed = False
    for _key, _value in list(_config_context.items()):
        _expanded = _expand_config_templates(_value, _config_context)
        if _expanded != _value:
            _config_context[_key] = _expanded
            _changed = True
    if not _changed:
        break
config = _expand_config_templates(config, _config_context)
_unresolved_config_variables = sorted(
    {
        name
        for match in _config_template.finditer(str(config))
        for name in [match.group(1)]
    }
)
if _unresolved_config_variables:
    raise WorkflowError(
        "Unresolved config variable(s): " + ", ".join(_unresolved_config_variables)
    )

try:
    validate(config, schema="../../schemas/config.schema.yaml")
except WorkflowError as error:
    if not error.args[0].lower().startswith("error validating config file"):
        raise
    error_msg = "\n".join(error.args[0].splitlines()[:2])
    parent_schema_path = error.args[0].splitlines()[3].split()[-1]
    if parent_schema_path == "schema:":
        sys.exit(error_msg)
    schema_hierarchy = parent_schema_path.split()[-1]
    schema_section = ".".join(re.findall(r"\['([^']+)'\]", schema_hierarchy)[1::2])
    sys.exit(f"{error_msg} in {schema_section}")


reference_build = config.get("reference_build", "hg38")
references = config.get("references", {})
if reference_build not in references:
    raise WorkflowError(
        f"reference_build={reference_build} is not defined in config['references']. "
        f"Available builds: {', '.join(sorted(references))}"
    )
config["reference"] = references[reference_build]
config["reference"]["build"] = reference_build

# A reference entry with no FASTA means the build is declared but not installed
# at this site (the registry says so with an empty path). Catch it here, where
# the message can name the build, rather than letting Snakemake report an empty
# input file for whichever rule happens to be scheduled first.
if not str(config["reference"].get("fasta", "") or "").strip():
    _installed = sorted(
        name
        for name, entry in references.items()
        if isinstance(entry, dict) and str(entry.get("fasta", "") or "").strip()
    )
    raise WorkflowError(
        f"reference_build={reference_build} has no fasta configured, which means it "
        f"is not installed at site {config.get('site', '?')}. Builds available here: "
        f"{', '.join(_installed) or 'none'}. Add the paths to "
        "config/reference_files/reference_files_<site>.yaml, or pick another build."
    )

def vep_enabled():
    """Whether the report should depend on the VEP-annotated VCF."""

    return bool(
        config.get("annotate_small_variants_with_vep", False)
        and not config.get("vep", {}).get("skip", False)
    )


if vep_enabled() and not config.get("vep", {}).get("vep_cache"):
    raise WorkflowError(
        "annotate_small_variants_with_vep is true, but vep.vep_cache is empty. "
        "Configure a reference-compatible offline VEP cache or disable VEP annotation."
    )
