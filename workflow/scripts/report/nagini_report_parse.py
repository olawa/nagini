"""Read the files a nagini report is made from: VCFs, TSVs, cramino, mosdepth and demux summaries."""

import bisect
import collections
import csv
import gzip
import os
import re


def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "r")


def parse_info(value):
    result = {}
    for item in value.split(";"):
        if "=" in item:
            key, item_value = item.split("=", 1)
            result[key] = item_value
        elif item:
            result[item] = True
    return result


class CytobandLookup:
    """Lookup UCSC cytobands from plain or gzip-compressed BED-like files."""

    def __init__(self, path=""):
        self.bands = collections.defaultdict(list)
        if path and os.path.isfile(path):
            self._load(path)

    def _load(self, path):
        with open_text(path) as handle:
            for line in handle:
                if not line.strip() or line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 4:
                    continue
                try:
                    start, end = int(fields[1]), int(fields[2])
                except ValueError:
                    continue
                self.bands[fields[0]].append((end, fields[3], start))
        for chrom in self.bands:
            self.bands[chrom].sort()

    def get_band(self, chrom, position):
        if not self.bands or not chrom or not position:
            return ""
        keys = (chrom, chrom.removeprefix("chr"), f"chr{chrom.removeprefix('chr')}")
        entries = next((self.bands[key] for key in keys if key in self.bands), None)
        if not entries:
            return ""
        position = int(position)
        index = bisect.bisect_left(entries, (position, "", 0))
        if index >= len(entries):
            return ""
        end, band, start = entries[index]
        return band if start <= position <= end else ""


def _first_annotation_value(annotation, *names):
    for name in names:
        value = annotation.get(name, "")
        if value not in ("", "."):
            return value
    return ""


def _first_annotation(raw_value, field_count):
    """Extract one VEP annotation without splitting commas inside a field."""

    if not raw_value:
        return ""
    separators = 0
    for index, character in enumerate(str(raw_value)):
        if character == "|":
            separators += 1
        elif character == "," and separators >= field_count - 1:
            return str(raw_value)[:index]
    return str(raw_value)


def _annotation_fields(header_line, annotation_id):
    if f"ID={annotation_id}" not in header_line:
        return []
    match = re.search(r"(?:Format:|Functional annotations:)[ ']*([^\"'>]+)", header_line)
    return [field.strip() for field in match.group(1).rstrip(" '").split("|")] if match else []


def parse_mosdepth_dist(path):
    """Parse mosdepth global.dist.txt into a depth -> proportion mapping."""
    if not path or not os.path.exists(path):
        return {}
    dist = {}
    with open_text(path) as handle:
        for line in handle:
            parts = line.strip().split("\t")
            if len(parts) >= 3 and parts[0].lower() == "total":
                try:
                    cutoff = int(parts[1])
                    prop = float(parts[2])
                    dist[cutoff] = prop
                except ValueError:
                    continue
    return dist


def parse_demux_info(path, sample="", barcode=""):
    """Extract sample/barcode demux read count and % of run from demux TSV."""
    if not path or not os.path.exists(path):
        return {"barcode": barcode, "reads": "", "fraction": "", "status": ""}
    norm_sample = str(sample or "").strip().lower()
    norm_barcode = str(barcode or "").strip().lower()
    match_row = None
    with open_text(path) as handle:
        reader = csv.DictReader(
            (line for line in handle if not line.startswith("#")),
            delimiter="\t",
        )
        for row in reader:
            r_samp = str(row.get("Sample", row.get("sample", "")) or "").strip().lower()
            r_bar = str(row.get("Barcode", row.get("barcode", "")) or "").strip().lower()
            if (norm_sample and r_samp == norm_sample) or (norm_barcode and r_bar == norm_barcode):
                match_row = row
                break
    if match_row:
        reads = match_row.get("Reads", match_row.get("reads", ""))
        frac = match_row.get("Percent of run", match_row.get("percent_of_run", ""))
        bar = match_row.get("Barcode", match_row.get("barcode", barcode))
        return {
            "barcode": bar or barcode,
            "reads": reads,
            "fraction": f"{frac}%" if frac and "%" not in str(frac) else str(frac),
            "status": match_row.get("Status", match_row.get("status", "OK")),
        }
    return {"barcode": barcode, "reads": "", "fraction": "", "status": ""}


def parse_small_variant_vcf(path, default_caller=""):
    columns = [
        "Caller", "Chromosome", "Position", "Reference", "Alternate", "Filter", "Quality",
        "VAF", "Depth", "Allele depth", "Gene", "Consequence", "Impact",
        "HGVSc", "HGVSp", "Existing variation", "gnomAD_AF", "ClinVar_Significance",
        "ClinVar_Disease", "ClinVar_Review",
    ]
    records = []
    csq_fields = []
    ann_fields = []
    detected_caller = default_caller

    path_str = str(path).lower()
    if "vardict" in path_str:
        detected_caller = "VarDictRust"
    elif "rindels" in path_str:
        detected_caller = "Rindels"
    elif "bcftools" in path_str:
        detected_caller = "bcftools"
    elif "deepsomatic" in path_str:
        detected_caller = "DeepSomatic"
    elif "deepvariant" in path_str:
        detected_caller = "DeepVariant"
    elif "clairs" in path_str:
        detected_caller = "ClairS-TO"
    elif "mutect" in path_str:
        detected_caller = "Mutect2"

    if not path or not os.path.exists(path):
        return columns, records, (detected_caller or "ClairS-TO")

    actual_path = str(path)
    if actual_path.endswith(".gz") and os.path.getsize(actual_path) == 0:
        uncompressed = actual_path[:-3]
        if os.path.isfile(uncompressed) and os.path.getsize(uncompressed) > 0:
            actual_path = uncompressed

    if os.path.getsize(actual_path) == 0:
        return columns, records, (detected_caller or "ClairS-TO")

    with open_text(actual_path) as handle:
        for line in handle:
            if line.startswith("##"):
                line_lower = line.lower()
                if "vardict" in line_lower:
                    detected_caller = "VarDictRust"
                elif "rindels" in line_lower:
                    detected_caller = "Rindels"
                elif "bcftools" in line_lower:
                    detected_caller = "bcftools"
                elif "deepsomatic" in line_lower:
                    detected_caller = "DeepSomatic"
                elif "deepvariant" in line_lower:
                    # DeepSomatic writes a DeepVariant version line too.
                    if detected_caller != "DeepSomatic":
                        detected_caller = "DeepVariant"
                elif "clairs-to" in line_lower or "clairs_to" in line_lower or "source=clairs-to" in line_lower:
                    detected_caller = "ClairS-TO"
                elif "gatkcommandline=mutect2" in line_lower or "mutect2" in line_lower:
                    detected_caller = "Mutect2"
                if line.startswith("##INFO=<ID=CSQ"):
                    csq_fields = _annotation_fields(line, "CSQ")
                elif line.startswith("##INFO=<ID=ANN"):
                    ann_fields = _annotation_fields(line, "ANN")
                continue
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            chrom, pos, _record_id, ref, alt, qual, filter_value, info_text = fields[:8]
            info = parse_info(info_text)

            # Skip structural variants, breakends, and symbolic non-SNV/indel alleles
            if (
                info.get("SVTYPE")
                or any(b in alt for b in ("[", "]", "<", ">"))
            ):
                continue

            sample_values = {}
            if len(fields) > 9:
                sample_values = dict(zip(fields[8].split(":"), fields[9].split(":")))

            annotation = {}
            if csq_fields and info.get("CSQ"):
                annotation = dict(
                    zip(csq_fields, _first_annotation(info["CSQ"], len(csq_fields)).split("|"))
                )
            elif ann_fields and info.get("ANN"):
                annotation = dict(
                    zip(ann_fields, _first_annotation(info["ANN"], len(ann_fields)).split("|"))
                )

            clinvar_significance = _first_annotation_value(
                annotation, "ClinVar_CLNSIG", "CLIN_SIG", "CLNSIG"
            ) or str(info.get("CLNSIG", ""))
            clinvar_disease = _first_annotation_value(
                annotation, "ClinVar_CLNDN", "CLNDN"
            ) or str(info.get("CLNDN", ""))
            clinvar_review = _first_annotation_value(
                annotation, "ClinVar_CLNREVSTAT", "CLNREVSTAT"
            ) or str(info.get("CLNREVSTAT", ""))

            gnomad_af = _first_annotation_value(
                annotation, "gnomAD_AF", "gnomADg_AF", "gnomADe_AF", "MAX_AF", "AF"
            ) or str(info.get("gnomAD_AF", info.get("AF", "")))
            try:
                gnomad_float = float(str(gnomad_af).split(",")[0])
                gnomad_display = f"{gnomad_float:.5f}"
            except (ValueError, TypeError, AttributeError):
                gnomad_display = gnomad_af

            raw_vaf = sample_values.get("AF", sample_values.get("VAF", ""))
            if not raw_vaf and info.get("AF"):
                raw_vaf = info.get("AF")
            if not raw_vaf and sample_values.get("AD") and "," in str(sample_values.get("AD")):
                try:
                    ad_parts = [float(x) for x in str(sample_values["AD"]).split(",")]
                    if len(ad_parts) >= 2 and sum(ad_parts) > 0:
                        raw_vaf = ad_parts[1] / sum(ad_parts)
                except (ValueError, TypeError):
                    pass
            elif not raw_vaf and sample_values.get("VD") and sample_values.get("DP"):
                try:
                    vd_f = float(sample_values["VD"])
                    dp_f = float(sample_values["DP"])
                    if dp_f > 0:
                        raw_vaf = vd_f / dp_f
                except (ValueError, TypeError):
                    pass

            try:
                vaf_float = float(str(raw_vaf).split(",")[0])
                vaf_display = f"{vaf_float:.3f}"
            except (ValueError, TypeError, AttributeError):
                vaf_display = raw_vaf

            ad_val = sample_values.get("AD", "")
            if not ad_val and "VD" in sample_values:
                ad_val = sample_values.get("VD", "")

            gene_name = annotation.get("SYMBOL", annotation.get("Gene_Name", ""))
            if not gene_name:
                c_clean = str(chrom).removeprefix("chr").lower()
                if c_clean in ("9", "abl1"):
                    gene_name = "ABL1"
                elif c_clean in ("22", "bcr"):
                    gene_name = "BCR"

            records.append({
                "Caller": detected_caller or "ClairS-TO",
                "Chromosome": chrom,
                "Position": int(pos),
                "Reference": ref,
                "Alternate": alt,
                "Filter": filter_value,
                "Quality": qual,
                "VAF": vaf_display,
                "Depth": sample_values.get("DP", info.get("DP", "")),
                "Allele depth": ad_val,
                "Gene": gene_name,
                "Consequence": annotation.get("Consequence", annotation.get("Annotation", "")),
                "Impact": annotation.get("IMPACT", annotation.get("Annotation_Impact", "")),
                "HGVSc": annotation.get("HGVSc", annotation.get("HGVS.c", "")),
                "HGVSp": annotation.get("HGVSp", annotation.get("HGVS.p", "")),
                "Existing variation": annotation.get("Existing_variation", ""),
                "gnomAD_AF": gnomad_display,
                "ClinVar_Significance": clinvar_significance,
                "ClinVar_Disease": clinvar_disease,
                "ClinVar_Review": clinvar_review,
            })
    return columns, records, (detected_caller or "ClairS-TO")


def parse_tsv(path):
    if not path or not os.path.exists(path):
        return [], []
    with open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
        return list(reader.fieldnames or []), rows


def _sv_position(value, default=0):
    try:
        return int(str(value).split(",", 1)[0])
    except (TypeError, ValueError):
        return default


def preview_rows(rows, limit, priority=None, rank=None):
    """Choose which rows a preview table shows, and say what it left out.

    The Overview previews the full sheets, so it has to cap. Taking the first
    N in genomic order dropped exactly the rows that matter: an iAMP21 segment
    on chr21 sits past row 20 and vanished while fifteen balanced whole-
    chromosome gains were shown. Rows that `priority` marks are always kept,
    the rest are filled by `rank` descending, and the result is returned in
    the caller's original order with the number omitted.
    """

    if len(rows) <= limit:
        return list(rows), 0

    order = {id(row): index for index, row in enumerate(rows)}
    must = [row for row in rows if priority and priority(row)]
    rest = [row for row in rows if not (priority and priority(row))]
    if rank is not None:
        rest.sort(key=rank, reverse=True)

    selected = must[:limit] + rest[: max(limit - len(must), 0)]
    selected.sort(key=lambda row: order[id(row)])
    return selected, len(rows) - len(selected)


def _float_or_zero(value):
    try:
        return abs(float(str(value).strip()))
    except (TypeError, ValueError):
        return 0.0


def merge_caller_rows(*sources):
    """Combine per-caller tables into one, with a leading Caller column.

    Column sets can differ between callers -- an older summary may lack a
    column a newer one writes -- so the union is taken and missing values are
    left blank rather than shifting a row's fields.
    """

    columns = ["caller"]
    for source_columns, _rows, _name in sources:
        for column in source_columns:
            if column != "caller" and column not in columns:
                columns.append(column)

    merged = []
    for _source_columns, rows, name in sources:
        for row in rows:
            new_row = dict(row)
            new_row["caller"] = str(row.get("caller", "") or name)
            merged.append({column: new_row.get(column, "") for column in columns})
    return columns, merged


def annotate_sv_rows(columns, rows, cytobands):
    """Add cytoband columns to SV summaries when a UCSC file is configured."""

    if not cytobands.bands or not rows:
        return columns, rows
    columns = list(columns)
    for name in ("Start_Band", "End_Band", "Cytogenetic_Notation"):
        if name not in columns:
            columns.append(name)
    for row in rows:
        chrom = row.get("chrom", row.get("Chr", ""))
        chrom2 = row.get("chrom2", "")
        pos = _sv_position(row.get("pos", row.get("Start", 0)))
        end = _sv_position(row.get("end", row.get("End", pos)), pos)
        band1 = row.get("Start_Band") or row.get("cytoband") or cytobands.get_band(chrom, pos)
        band2 = row.get("End_Band") or row.get("cytoband2") or cytobands.get_band(chrom2 or chrom, end)
        row["Start_Band"] = band1
        row["End_Band"] = band2
        svtype = row.get("svtype", row.get("SV_Type", "SV"))
        if row.get("Cytogenetic_Notation") or row.get("cytogenetic_notation"):
            row["Cytogenetic_Notation"] = row.get("Cytogenetic_Notation") or row.get("cytogenetic_notation")
            continue
        if chrom2 and chrom2 != chrom:
            c1 = str(chrom).removeprefix("chr")
            c2 = str(chrom2).removeprefix("chr")
            row["Cytogenetic_Notation"] = (
                f"t({c1};{c2})({band1};{band2})" if band1 and band2 else f"t({c1};{c2})"
            )
        elif str(svtype).upper() == "DEL" and band1 and band2:
            row["Cytogenetic_Notation"] = (
                f"del({str(chrom).removeprefix('chr')})({band1}{band2})"
            )
        else:
            row["Cytogenetic_Notation"] = ""
    return columns, rows


def _is_pathogenic_clinvar(value):
    normalized = re.sub(r"[\s-]+", "_", str(value or "").lower())
    if "benign" in normalized or "not_pathogenic" in normalized:
        return False
    return bool(re.search(r"(?:^|[|&,;/_])(?:likely_)?pathogenic(?:$|[|&,;/_])", normalized))


def parse_cramino(path):
    rows = []
    if not path or not os.path.exists(path):
        return ["Metric", "Value"], rows
    with open_text(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if "\t" in line:
                key, value = line.split("\t", 1)
            elif ":" in line:
                key, value = line.split(":", 1)
            else:
                continue
            rows.append({"Metric": key.strip(), "Value": value.strip()})
    return ["Metric", "Value"], rows


def parse_flagstat_reads(path):
    """The number of reads in a `samtools flagstat` file, or None.

    The "primary" line counts every read once, mapped or not, without secondary
    and supplementary alignments. Samtools before 1.9 has no such line, so it is
    rebuilt from the total less those two.
    """

    if not path or not os.path.exists(path):
        return None
    counts = {}
    with open_text(path) as handle:
        for line in handle:
            match = re.match(r"(\d+) \+ (\d+) (in total|primary|secondary|supplementary)(?: \(|\s*$)", line)
            if match:
                counts[match.group(3)] = int(match.group(1)) + int(match.group(2))
    if "primary" in counts:
        return counts["primary"]
    if "in total" in counts:
        return counts["in total"] - counts.get("secondary", 0) - counts.get("supplementary", 0)
    return None


def _identity_metric(data_dict, keys):
    """The first identity metric present, and which key it came from.

    The label has to say whether it is a median or a mean, so the caller needs
    to know which key matched rather than only the value.
    """

    for key in keys:
        value = _find_metric(data_dict, key)
        if value:
            return value, key
    return "", ""


def _find_metric(data_dict, *keywords):
    """Lookup a metric from Cramino or QC summary dict with priority matching."""
    # 1. Exact match (case-insensitive)
    for kw in keywords:
        kw_lower = kw.strip().lower()
        for k, v in data_dict.items():
            if k.strip().lower() == kw_lower:
                return str(v).strip()

    # 2. Match normalized names (without units/brackets)
    for kw in keywords:
        kw_norm = re.sub(r"\[.*?\]|\(.*?\)", "", kw).strip().lower()
        if not kw_norm:
            continue
        for k, v in data_dict.items():
            k_norm = re.sub(r"\[.*?\]|\(.*?\)", "", k).strip().lower()
            if k_norm == kw_norm:
                return str(v).strip()

    # 3. Substring match, skipping percentage/fraction fields when searching for counts
    for kw in keywords:
        kw_lower = kw.strip().lower()
        for k, v in data_dict.items():
            k_lower = k.strip().lower()
            if kw_lower in ("reads", "total reads", "number of reads"):
                if "aligned" in k_lower or "%" in k_lower or "fraction" in k_lower:
                    continue
            if kw_lower in k_lower:
                return str(v).strip()
    return ""


def parse_bcr_abl_tsv(path):
    rows = []
    if not path or not os.path.exists(path):
        return rows
    with open_text(path) as handle:
        header = None
        for line in handle:
            text = line.rstrip("\r\n")
            if not text or text.startswith("#"):
                continue
            fields = text.split("\t")
            if header is None:
                header = fields
                continue
            rows.append(dict(zip(header, fields)))
    return rows


def merge_small_variants(snvs, *other_lists):
    """The primary caller's variants and the other callers', sorted by chromosome, position and caller."""
    all_snvs = list(snvs)
    for other in other_lists:
        all_snvs += other
    if not all_snvs:
        return snvs

    def _sort_snv(item):
        chrom_str = str(item.get("Chromosome", "")).lower().removeprefix("chr")
        try:
            c_idx = int(chrom_str)
        except ValueError:
            c_idx = 100 if chrom_str == "x" else (101 if chrom_str == "y" else (102 if chrom_str in ("m", "mt") else 103))
        try:
            pos_idx = int(item.get("Position", 0))
        except (ValueError, TypeError):
            pos_idx = 0
        return (c_idx, chrom_str, pos_idx, str(item.get("Caller", "")))
    all_snvs.sort(key=_sort_snv)
    return all_snvs



def read_bed_regions(path):
    """A design BED as {chrom: [(start, end), ...]}, unmerged, comments skipped."""
    regions = {}
    if not path or not os.path.exists(path):
        return regions
    with open_text(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            name = parts[3].strip() if len(parts) > 3 and parts[3].strip() not in ("", ".") else ""
            try:
                regions.setdefault(parts[0], []).append((int(parts[1]), int(parts[2]), name))
            except ValueError:
                continue
    return regions


def _hits(regions, chrom, start, end):
    """Whether [start, end] (1-based, inclusive) overlaps any BED interval on chrom."""
    return _target_name(regions, chrom, start, end) is not None


def _target_name(regions, chrom, start, end):
    """The BED name ("" if unnamed) of the first interval hit, None when nothing is hit."""
    for bed_start, bed_end, name in regions.get(str(chrom), ()):
        if start <= bed_end and end > bed_start:
            return name
    return None


def _with_target(row, name):
    return {**row, "Target": name} if name else row


def add_target_column(columns, rows):
    """Append a Target column when any row carries a target id."""
    if "Target" not in columns and any(r.get("Target") for r in rows):
        return list(columns) + ["Target"]
    return columns


def _as_int(value, default=0):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return default


def filter_small_variants_to_regions(rows, regions):
    """Small variants whose position lies inside the design, tagged with the target id."""
    kept = []
    for r in rows:
        pos = _as_int(r.get("Position"))
        name = _target_name(regions, r.get("Chromosome", ""), pos, pos)
        if name is not None:
            kept.append(_with_target(r, name))
    return kept


def filter_svs_to_regions(rows, regions):
    """SVs and breakends with a breakpoint (or the span) inside the design, tagged with the target id."""
    kept = []
    for r in rows:
        chrom, pos = r.get("chrom", ""), _as_int(r.get("pos"))
        end = max(_as_int(r.get("end")), pos)
        chrom2, pos2 = r.get("chrom2", ""), _as_int(r.get("pos2"))
        name = _target_name(regions, chrom, pos, end)
        if name is None and chrom2 and chrom2 not in (".", ""):
            name = _target_name(regions, chrom2, pos2, pos2)
        if name is not None:
            kept.append(_with_target(r, name))
    return kept



def _caller_family(name):
    """Sniffles2 and its mosaic run are one caller for the purpose of support."""
    return "Sniffles2" if str(name).startswith("Sniffles2") else str(name)


def _junction_ends(row):
    return (
        (str(row.get("chrom", "")), _as_int(row.get("pos"))),
        (str(row.get("chrom2", "")), _as_int(row.get("pos2"))),
    )


def _same_end(a, b, tolerance):
    return a[0] == b[0] and (not a[1] or not b[1] or abs(a[1] - b[1]) <= tolerance)


def _same_junction(row_a, row_b, tolerance):
    a1, a2 = _junction_ends(row_a)
    b1, b2 = _junction_ends(row_b)
    return (_same_end(a1, b1, tolerance) and _same_end(a2, b2, tolerance)) or (
        _same_end(a1, b2, tolerance) and _same_end(a2, b1, tolerance)
    )


def add_caller_support(columns, rows, tolerance=1000):
    """Count the callers that report the same junction, within `tolerance` bp.

    Both ends must match, in either orientation (a breakend pair is written
    A->B by one caller and B->A by another).  Adds Caller_support (how many
    callers) and Supporting_callers (which), to every row.
    """
    if not rows:
        return columns, rows
    out = []
    for row in rows:
        callers = {_caller_family(row.get("caller", ""))}
        for other in rows:
            if other is not row and _same_junction(row, other, tolerance):
                callers.add(_caller_family(other.get("caller", "")))
        callers.discard("")
        out.append({**row, "Caller_support": len(callers), "Supporting_callers": ", ".join(sorted(callers))})
    columns = list(columns)
    for name in ("Caller_support", "Supporting_callers"):
        if name not in columns:
            columns.append(name)
    return columns, out


def read_repeat_index(path):
    """A repeat BED as {chrom: (starts, intervals)}, sorted for bisection."""
    index = {}
    for chrom, intervals in read_bed_regions(path).items():
        intervals.sort()
        index[chrom] = ([i[0] for i in intervals], intervals)
    return index


def _repeat_at(index, chrom, pos, longest=20000):
    """The repeat name covering pos (1-based) on chrom, or "" when none does."""
    entry = index.get(str(chrom))
    if not entry or not pos:
        return ""
    starts, intervals = entry
    i = bisect.bisect_right(starts, pos) - 1
    while i >= 0 and starts[i] >= pos - longest:
        start, end, name = intervals[i]
        if start < pos <= end:
            return name or "repeat"
        i -= 1
    return ""


def add_repeat_column(columns, rows, index):
    """Flag rows whose breakpoint, or whose partner's, lies in a repeat.

    A breakend into a LINE/Alu is often a mobile-element insertion that the
    aligner placed on a copy elsewhere in the genome, not a real translocation.
    Adds Repeat as "<end 1 name>|<end 2 name>" for the ends that hit.
    """
    if not index or not rows:
        return columns, rows
    out = []
    for row in rows:
        (chrom, pos), (chrom2, pos2) = _junction_ends(row)
        hits = [
            f"{label}:{name}"
            for label, name in (
                ("1", _repeat_at(index, chrom, pos)),
                ("2", _repeat_at(index, chrom2, pos2)),
            ) if name
        ]
        out.append({**row, "Repeat": ", ".join(hits)})
    columns = list(columns)
    if "Repeat" not in columns:
        columns.append("Repeat")
    return columns, out


TARGET_COLUMNS = ["Target", "Chromosome", "Start", "End", "Length", "Mean depth", "Status"]


def read_target_regions(path, low_depth=20.0):
    """One row per design target from mosdepth's <prefix>.regions.bed.gz.

    mosdepth --by writes the BED's own columns and then the mean depth, so the
    last field is the depth and a 4th field, when the BED had one, is the
    target's name; an unnamed target is called chrom:start-end.  Status is LOW
    below `low_depth`, so a target that worked worse than the rest stands out.
    """
    if not path or not os.path.exists(str(path)):
        return []
    rows = []
    with open_text(path) as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4 or line.startswith("#"):
                continue
            try:
                start, end, depth = int(parts[1]), int(parts[2]), float(parts[-1])
            except ValueError:
                continue
            name = parts[3].strip() if len(parts) > 4 and parts[3].strip() not in ("", ".") else ""
            rows.append({
                "Target": name or f"{parts[0]}:{start + 1}-{end}",
                "Chromosome": parts[0],
                "Start": start + 1,
                "End": end,
                "Length": end - start,
                "Mean depth": round(depth, 2),
                "Status": "LOW" if depth < low_depth else "OK",
            })
    return rows


BREADTH_COLUMN = "Bases >=20x (%)"
MIN_BREADTH_PERCENT = 90.0


def add_target_breadth(rows, per_base_path, threshold=20):
    """Add the share of each target's bases covered at least `threshold`x.

    Reads mosdepth's run-length <prefix>.per-base.bed.gz once, intersecting
    every run at or above the threshold with the targets on its chromosome
    (the file may cover the whole genome or only the design).  A target with
    less than MIN_BREADTH_PERCENT of its bases at the threshold is marked LOW,
    whatever its mean depth.  Rows are returned unchanged when the file is
    missing.
    """
    if not rows or not per_base_path or not os.path.exists(str(per_base_path)):
        return rows
    by_chrom = {}
    for index, row in enumerate(rows):
        by_chrom.setdefault(row["Chromosome"], []).append((row["Start"] - 1, row["End"], index))
    prepared = {}
    for chrom, items in by_chrom.items():
        items.sort()
        prepared[chrom] = ([i[0] for i in items], items, max(i[1] - i[0] for i in items))
    covered = [0] * len(rows)
    with open_text(per_base_path) as handle:
        for line in handle:
            parts = line.split("\t")
            entry = prepared.get(parts[0])
            if entry is None or len(parts) < 4:
                continue
            try:
                start, end, depth = int(parts[1]), int(parts[2]), float(parts[3])
            except ValueError:
                continue
            if depth < threshold:
                continue
            starts, items, longest = entry
            j = bisect.bisect_left(starts, end) - 1
            while j >= 0 and starts[j] >= start - longest:
                t_start, t_end, index = items[j]
                overlap = min(end, t_end) - max(start, t_start)
                if overlap > 0:
                    covered[index] += overlap
                j -= 1
    out = []
    for i, row in enumerate(rows):
        breadth = round(100.0 * covered[i] / row["Length"], 1) if row["Length"] else 0.0
        status = "LOW" if breadth < MIN_BREADTH_PERCENT else row["Status"]
        out.append({**row, BREADTH_COLUMN: breadth, "Status": status})
    return out
