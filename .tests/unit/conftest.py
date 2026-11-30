"""Make every script folder importable, the way the scripts import each other.

Scripts import their siblings by plain module name (``from bcr_abl_read_quality
import ...``), which works when Snakemake or a prompt runs them from their own
folder.  Under pytest the folders have to be put on ``sys.path`` here.
"""

import sys

from nagini_paths import SCRIPTS_ROOT

for folder in sorted(SCRIPTS_ROOT.iterdir()):
    if folder.is_dir() and not folder.name.startswith(("_", ".")):
        sys.path.insert(0, str(folder))
