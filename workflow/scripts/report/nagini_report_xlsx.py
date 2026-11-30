"""Write the XLSX workbook: style vocabulary, cell layout and the zero-dependency table writer."""

import os
import re
from datetime import datetime, timezone
import sys

try:
    import xlsxwriter
except ImportError:
    xlsxwriter = None

from nagini_report_parse import (
    _is_pathogenic_clinvar,
)


def table(columns, records):
    return [columns] + [[record.get(column, "") for column in columns] for record in records]


# ---------------------------------------------------------------------------
# Workbook writing
# ---------------------------------------------------------------------------
#
# Style ids are referenced directly by the sheet builders below, so they are a
# small stable vocabulary rather than an implementation detail:
#
#   0 plain      1 table header   2 title banner   3 section header
#   4 alert      5 good           6 warning        7 field label
#   8 highlight  9 secondary alert               10 bold plain

_BASE = {"font_name": "Calibri", "font_size": 11}


_BORDER = {"border": 1, "border_color": "#D9D9D9"}


STYLE_SPECS = {
    0: {**_BASE, **_BORDER},
    1: {**_BASE, **_BORDER, "bold": True, "font_color": "#FFFFFF", "bg_color": "#1F4E78"},
    2: {**_BASE, "bold": True, "font_color": "#FFFFFF", "bg_color": "#14324F", "font_size": 13},
    3: {**_BASE, **_BORDER, "bold": True, "font_color": "#1F4E78", "bg_color": "#D9E1F2"},
    4: {**_BASE, **_BORDER, "bold": True, "font_color": "#9C0006", "bg_color": "#FFC7CE"},
    5: {**_BASE, **_BORDER, "bold": True, "font_color": "#006100", "bg_color": "#C6EFCE"},
    6: {**_BASE, **_BORDER, "bold": True, "font_color": "#9C6500", "bg_color": "#FFEB9C"},
    7: {**_BASE, **_BORDER, "bold": True, "font_color": "#1F4E78", "bg_color": "#F2F2F2"},
    8: {**_BASE, **_BORDER, "bold": True, "font_color": "#371485", "bg_color": "#EDEDF9"},
    9: {**_BASE, **_BORDER, "bold": True, "font_color": "#9C0006", "bg_color": "#FCE4D6"},
    10: {**_BASE, **_BORDER, "bold": True, "font_color": "#1F4E78"},
}


# Sheets that lay out a report rather than tabulate rows get no autofilter and
# no frozen header; a filter dropdown on a title banner is just noise.
LAYOUT = "layout"


TABLE = "table"


_ILLEGAL_SHEET_CHARS = re.compile(r"[\[\]:*?/\\]")


_CONTROL_CHARS = re.compile(r"[\x00-\x08\x0B\x0C\x0E-\x1F]")


def _cell_value_and_style(cell, row_index, column_index, default_header_style=1):
    if isinstance(cell, tuple) and len(cell) == 2:
        return cell[0], cell[1]
    if row_index == 1:
        return cell, default_header_style
    val_str = str(cell).strip()
    if val_str in ("PASS", "OK"):
        return cell, 5
    if _is_pathogenic_clinvar(val_str):
        return cell, 4
    if val_str.upper() in ("FAIL", "HIGH", "ACTION REQUIRED"):
        return cell, 4
    if val_str.upper() in ("BORDERLINE", "REVIEW", "WARNING"):
        return cell, 6
    return cell, 0


def safe_sheet_name(name, used=None):
    """Excel rejects some characters and anything past 31 chars."""

    cleaned = _ILLEGAL_SHEET_CHARS.sub("-", str(name)).strip() or "Sheet"
    cleaned = cleaned[:31]
    if used is None:
        return cleaned
    candidate, suffix = cleaned, 2
    while candidate in used:
        tail = f"_{suffix}"
        candidate = cleaned[: 31 - len(tail)] + tail
        suffix += 1
    used.add(candidate)
    return candidate


def _column_widths(rows):
    widths = []
    max_cols = max((len(row) for row in rows), default=0)
    for column_index in range(max_cols):
        lengths = []
        for row in rows:
            if column_index < len(row):
                value = row[column_index]
                if isinstance(value, tuple) and len(value) == 2:
                    value = value[0]
                lengths.append(len(str("" if value is None else value)))
        widths.append(min(max(max(lengths, default=8) + 2, 10), 45))
    return widths


class ReportLayout(list):
    """List subclass carrying optional embedded image metadata."""

    def __init__(self, items=None, image_info=None):
        super().__init__(items or [])
        self.image_info = image_info


def write_xlsx(path, sheets):
    """Write sheets to an XLSX workbook.

    ``sheets`` is a list of ``(name, rows)`` or ``(name, rows, kind)`` or
    ``(name, rows, kind, image_info)``. A row is a list of plain values or
    ``(value, style_id)`` pairs.
    """
    if xlsxwriter is None:
        raise RuntimeError("xlsxwriter is required to write XLSX workbooks")

    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    workbook = xlsxwriter.Workbook(
        path, {"constant_memory": False, "default_date_format": "yyyy-mm-dd"}
    )
    workbook.set_size(1600, 1200)
    try:

        workbook.set_properties(
            {
                "title": "nagini analysis report",
                "author": "nagini",
                "company": "Clinical Genomics Uppsala",
                "created": datetime.now(timezone.utc).replace(tzinfo=None),
            }
        )
        formats = {style: workbook.add_format(spec) for style, spec in STYLE_SPECS.items()}
        used_names = set()

        for sheet in sheets:
            name, rows = sheet[0], sheet[1]
            kind = sheet[2] if len(sheet) > 2 else TABLE
            image_info = getattr(rows, "image_info", None) or (sheet[3] if len(sheet) > 3 else None)
            worksheet = workbook.add_worksheet(safe_sheet_name(name, used_names))

            for column_index, width in enumerate(_column_widths(rows)):
                worksheet.set_column(column_index, column_index, width)

            for row_index, row in enumerate(rows, 1):
                for column_index, cell in enumerate(row, 1):
                    value, style = _cell_value_and_style(cell, row_index, column_index)
                    cell_format = formats.get(style, formats[0])
                    if isinstance(value, bool) or value is None:
                        worksheet.write_string(row_index - 1, column_index - 1,
                                               "" if value is None else str(value), cell_format)
                    elif isinstance(value, (int, float)):
                        worksheet.write_number(row_index - 1, column_index - 1, value, cell_format)
                    else:
                        worksheet.write_string(
                            row_index - 1,
                            column_index - 1,
                            _CONTROL_CHARS.sub("", str(value)),
                            cell_format,
                        )

            if image_info and isinstance(image_info, dict) and os.path.isfile(image_info.get("path", "")) and os.path.getsize(image_info.get("path", "")) > 0:
                cell = image_info.get("cell", f"A{len(rows) + 3}")
                x_scale = float(image_info.get("x_scale", 0.68))
                y_scale = float(image_info.get("y_scale", 0.68))
                try:
                    worksheet.insert_image(cell, image_info["path"], {"x_scale": x_scale, "y_scale": y_scale})

                except Exception as exc:
                    sys.stderr.write(f"Warning: could not insert image {image_info['path']}: {exc}\n")

            if kind == TABLE and len(rows) > 1:
                worksheet.freeze_panes(1, 0)
                worksheet.autofilter(0, 0, len(rows) - 1, max(len(rows[0]) - 1, 0))
    finally:
        workbook.close()
