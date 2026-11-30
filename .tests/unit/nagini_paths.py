"""Where things are, for the unit tests.

The scripts live in ``workflow/scripts/<area>/`` and the tests in
``.tests/unit/<area>/``, so a test cannot find its script next to itself.
"""

from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS_ROOT = ROOT / "workflow" / "scripts"


def script_path(name: str) -> Path:
    """The file of script ``name`` (without extension) under workflow/scripts/<area>/."""

    matches = sorted(SCRIPTS_ROOT.glob(f"*/{name}.py"))
    if len(matches) != 1:
        raise FileNotFoundError(f"expected exactly one {name}.py under {SCRIPTS_ROOT}/*/, found {matches}")
    return matches[0]
