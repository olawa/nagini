"""Facit-filer ("golden files") for tests that must catch *any* change in an output.

An ordinary test asserts the few values its author thought of.  A golden test
stores the whole output of a scenario once and fails when any part of it
changes, which is what a refactoring needs: the structure may move, the output
may not.

The stored copies live in ``.tests/unit/golden/<name>.json``.  When a change to
an output is intended, regenerate them and read the diff before committing::

    UPDATE_GOLDEN=1 pytest .tests/unit/report/test_report_golden.py
    git diff .tests/unit/golden

The files are written one row per line so that ``git diff`` shows which cell or
which line of a table changed.
"""

import difflib
import json
import os
import re
from pathlib import Path

GOLDEN_DIR = Path(__file__).resolve().parent / "golden"
MAX_DIFF_LINES = 60
_DATE = re.compile(r"\d{4}-\d{2}-\d{2} \d{2}:\d{2} UTC")


class Lines(list):
    """A list stored with one item per line (the text of a file), not on one line."""


def normalize(value, tmp_dir):
    """Make ``value`` comparable between runs: no temp-directory paths, no timestamps, plain JSON types."""

    prefixes = sorted({str(tmp_dir), str(Path(tmp_dir).resolve())}, key=len, reverse=True)
    return _normalize(value, prefixes)


def _normalize(value, prefixes):
    if isinstance(value, Lines):
        return Lines(_normalize(item, prefixes) for item in value)
    if isinstance(value, (list, tuple)):
        return [_normalize(item, prefixes) for item in value]
    if isinstance(value, dict):
        return {str(key): _normalize(item, prefixes) for key, item in value.items()}
    if isinstance(value, str):
        for prefix in prefixes:
            value = value.replace(prefix, "<TMP>")
        return _DATE.sub("<DATE>", value)
    if isinstance(value, (int, float, bool)) or value is None:
        return value
    return _normalize(repr(value), prefixes)


def _is_row(value):
    """A list of scalars, or of (value, style) pairs: a spreadsheet row, kept on one line."""

    return all(
        not isinstance(item, dict) and (not isinstance(item, list) or all(not isinstance(x, (list, dict)) for x in item))
        for item in value
    )


def dump(value, indent=0):
    """JSON with one row per line: a row (see ``_is_row``) stays on one line, everything above it is spread out."""

    pad = " " * indent
    if isinstance(value, dict):
        if not value:
            return "{}"
        items = [f'{pad} {json.dumps(key, ensure_ascii=False)}: {dump(item, indent + 1)}' for key, item in sorted(value.items())]
        return "{\n" + ",\n".join(items) + "\n" + pad + "}"
    if isinstance(value, Lines) or (isinstance(value, list) and not _is_row(value)):
        if not value:
            return "[]"
        items = [f"{pad} {dump(item, indent + 1)}" for item in value]
        return "[\n" + ",\n".join(items) + "\n" + pad + "]"
    return json.dumps(value, ensure_ascii=False)


def check(name, value, tmp_dir):
    """Compare ``value`` with the stored golden file ``name``; with UPDATE_GOLDEN=1 store it instead."""

    text = dump(normalize(value, tmp_dir)) + "\n"
    path = GOLDEN_DIR / f"{name}.json"
    if os.environ.get("UPDATE_GOLDEN"):
        GOLDEN_DIR.mkdir(exist_ok=True)
        path.write_text(text, encoding="utf-8")
        return
    assert path.exists(), f"no golden file {path.name}; create it with UPDATE_GOLDEN=1 and review it"
    expected = path.read_text(encoding="utf-8")
    if text != expected:
        diff = list(difflib.unified_diff(expected.splitlines(True), text.splitlines(True), "golden", "actual", n=1))
        shown = "".join(diff[:MAX_DIFF_LINES])
        more = f"\n... {len(diff) - MAX_DIFF_LINES} more diff lines" if len(diff) > MAX_DIFF_LINES else ""
        raise AssertionError(
            f"output differs from {path.name}; if the change is intended, regenerate with UPDATE_GOLDEN=1\n{shown}{more}"
        )
