"""Create compact TSV/JSON summaries of the structural variants in a VCF.

This is intentionally a small, dependency-light report step.  It recognises
symbolic SVs and breakend notation, and optionally adds overlapping BED column
4 values (usually gene names).  Full clinical SV interpretation remains the
responsibility of a reference- and panel-specific annotator.
"""

import collections
import bisect
import gzip
import json
import os
import re


def open_text(path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def parse_info(value):
    result = {}
    for item in value.split(";"):
        if not item:
            continue
        if "=" in item:
            key, val = item.split("=", 1)
            result[key] = val
        else:
            result[item] = True
    return result


def parse_sample(fields):
    """The first sample's FORMAT values as a dict (the tumour in a pair)."""
    if len(fields) < 10:
        return {}
    keys = fields[8].split(":")
    values = fields[9].split(":")
    return dict(zip(keys, values))


def _first_int(*values):
    for value in values:
        if value in (None, "", "."):
            continue
        try:
            return int(float(str(value).split(",")[0]))
        except ValueError:
            continue
    return None


def _alt_sum(ad):
    """Alt-allele reads from an AD field (REF first, then each ALT)."""
    if ad in (None, "", "."):
        return None
    try:
        counts = [int(x) for x in str(ad).split(",") if x not in ("", ".")]
    except ValueError:
        return None
    return sum(counts[1:]) if len(counts) > 1 else None


def read_support(info, sample):
    """Alt reads, depth and allele fraction for an SV record, as table strings.

    Each caller names these differently: Rindels writes SV_ALT/SV_USABLE_DP/
    SV_VAF next to AD/DP/AF, Sniffles2 SUPPORT/AF with DV/DR per sample.
    The first one present wins; a value no field gives is written as ".".
    """
    alt = _first_int(
        info.get("SV_ALT"),
        info.get("SUPPORT"),
        sample.get("DV"),
        _alt_sum(sample.get("AD")),
    )
    dv, dr = _first_int(sample.get("DV")), _first_int(sample.get("DR"))
    depth = _first_int(
        info.get("SV_USABLE_DP"),
        dv + dr if dv is not None and dr is not None else None,
        sample.get("DP"),
        info.get("DP"),
    )
    vaf = None
    for key in ("SV_VAF", "AF", "VAF"):
        value = info.get(key)
        if value in (None, "", ".", True):
            continue
        try:
            vaf = float(str(value).split(",")[0])
            break
        except ValueError:
            continue
    if vaf is None and alt is not None and depth:
        vaf = alt / depth
    return (
        "." if alt is None else str(alt),
        "." if depth is None else str(depth),
        "." if vaf is None else f"{vaf:.3f}",
    )


def remote_chrom_from_alt(alt):
    match = re.search(r"[\[\]]([^:\[\]]+):\d+", alt or "")
    return match.group(1) if match else ""


def remote_position_from_alt(alt):
    match = re.search(r"[\[\]][^:\[\]]+:(\d+)", alt or "")
    return int(match.group(1)) if match else 0


class CytobandLookup:
    """Lookup UCSC cytobands from a plain or gzip-compressed BED-like file."""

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


def cytogenetic_notation(svtype, chrom, position, end, chrom2, partner_position, lookup):
    """Create a compact ISCN-style notation when cytobands are available."""

    if not lookup.bands:
        return ""
    chrom1 = str(chrom).removeprefix("chr")
    band1 = lookup.get_band(chrom, position)
    if chrom2 and chrom2 != chrom:
        band2 = lookup.get_band(chrom2, partner_position or end)
        prefix = f"t({chrom1};{str(chrom2).removeprefix('chr')})"
        return f"{prefix}({band1};{band2})" if band1 and band2 else prefix
    band2 = lookup.get_band(chrom, end)
    if not band1 or not band2:
        return ""
    if str(svtype).upper() == "DEL":
        return f"del({chrom1})({band1}{band2})"
    return f"{svtype}({chrom1})({band1};{band2})"


def read_bed(path):
    if not path:
        return {}
    intervals = collections.defaultdict(list)
    with open_text(path) as bed_file:
        for line in bed_file:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            try:
                start, end = int(fields[1]), int(fields[2])
            except ValueError:
                continue
            label = fields[3] if len(fields) > 3 else "."
            intervals[fields[0]].append((start, end, label))
    return intervals


def overlapping_labels(intervals, chrom, start, end):
    labels = set()
    for bed_start, bed_end, label in intervals.get(chrom, []):
        if bed_start < end and start < bed_end:
            labels.add(label)
    return sorted(labels)


def long_indel_length(ref, alt, minimum):
    """Signed length of the longest indel allele, or 0 when none reaches `minimum`.

    Positive for an insertion, negative for a deletion.  Symbolic and breakend
    alleles are not indels, and ALT is never written out, so a multi-kb
    inserted sequence stays out of the table.
    """
    best = 0
    for allele in str(alt).split(","):
        if not allele or allele[0] in "<[]." or "[" in allele or "]" in allele or "<" in allele:
            continue
        delta = len(allele) - len(ref)
        if abs(delta) > abs(best):
            best = delta
    return best if abs(best) >= minimum else 0


def main():
    snakemake_input = snakemake.input
    vcf_path = str(snakemake_input.vcf)
    annotation_bed_value = getattr(snakemake_input, "annotation_bed", "")
    annotation_bed = str(annotation_bed_value) if annotation_bed_value else ""
    bed_intervals = read_bed(annotation_bed)
    cytoband_value = getattr(snakemake_input, "cytoband", "")
    cytoband_path = str(cytoband_value) if cytoband_value else ""
    cytobands = CytobandLookup(cytoband_path)
    # Which caller produced this VCF, so two callers' rows can share a table.
    caller = str(getattr(snakemake.params, "caller", "") or "Sniffles2")
    min_indel_sv_len = int(getattr(snakemake.params, "min_indel_sv_len", 50) or 50)

    records = []
    counts = collections.Counter()
    emitted_ids = set()
    with open_text(vcf_path) as vcf_file:
        for line in vcf_file:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 8:
                continue
            chrom, pos, record_id, ref, alt, qual, filt, info_text = fields[:8]
            info = parse_info(info_text)
            # A breakend pair is one event written as two mate records
            # (A->B and B->A). Keep the first and skip its mate, so the
            # table lists each junction once.
            mate_id = info.get("MATEID")
            if mate_id and mate_id is not True and mate_id in emitted_ids:
                continue
            if record_id and record_id != ".":
                emitted_ids.add(record_id)
            svtype = str(info.get("SVTYPE", ""))
            indel_len = 0
            if not svtype:
                # A record Rindels left as an ordinary indel can still be a
                # structural event: a 6 kb insertion at chr12:20861140 was
                # dropped here and only Sniffles2/SAVANA (as a breakend to the
                # wrong chromosome) reported it. From min_indel_sv_len bases
                # on it is an INS or DEL, with its length.
                indel_len = long_indel_length(ref, alt, min_indel_sv_len)
                if indel_len:
                    svtype = "INS" if indel_len > 0 else "DEL"
            if not svtype:
                # Sniffles2 emits only structural records, but a caller run in
                # a combined mode (rindels --sv-lite) writes SNVs and indels
                # into the same VCF. Without this, every one of those millions
                # of records became an "OTHER" row in the report.
                if "[" not in alt and "]" not in alt:
                    continue
                svtype = "BND"
            try:
                position = int(pos)
            except ValueError:
                position = 0
            try:
                end = int(info.get("END", position))
            except (TypeError, ValueError):
                end = position
            try:
                svlen = int(str(info.get("SVLEN", "0")).split(",")[0])
            except ValueError:
                svlen = 0
            if indel_len:
                svlen = indel_len
                end = position + (len(ref) - 1 if indel_len < 0 else 0)
            chrom2 = str(info.get("CHR2", "")) or remote_chrom_from_alt(alt)
            partner_position = remote_position_from_alt(alt)
            genes = overlapping_labels(bed_intervals, chrom, max(position - 1, 0), max(end, position))
            alt_reads, depth, vaf = read_support(info, parse_sample(fields))
            # A translocation joins two chromosomes. A breakend whose mate is on
            # the same chromosome (SAVANA writes dozens of these, tens of bp
            # apart) is an intra-chromosomal event and stays in the SV table;
            # a breakend with no known partner is still treated as one.
            if chrom2:
                is_translocation = chrom2 != chrom
            else:
                is_translocation = svtype in {"BND", "TRA"}
            band = cytobands.get_band(chrom, position)
            band2 = cytobands.get_band(
                chrom2 or chrom, partner_position or end
            )
            record = {
                "sample": str(snakemake.wildcards.sample),
                "type": str(snakemake.wildcards.type),
                "caller": caller,
                "svtype": svtype,
                "chrom": chrom,
                "pos": position,
                "end": end,
                "chrom2": chrom2,
                # The partner coordinate was computed for the cytoband lookup
                # and the ISCN notation but never written out, so a
                # translocation row named the partner chromosome without
                # saying where on it. `end` equals `pos` for a breakend, so it
                # could not stand in.
                "pos2": partner_position or (end if chrom2 and chrom2 != chrom else 0),
                "svlen": svlen,
                "qual": qual,
                "alt_reads": alt_reads,
                "depth": depth,
                "vaf": vaf,
                "filter": filt,
                "genes": ";".join(genes) if genes else ".",
                "translocation": bool(is_translocation),
                "Start_Band": band,
                "End_Band": band2,
                "Cytogenetic_Notation": cytogenetic_notation(
                    svtype,
                    chrom,
                    position,
                    end,
                    chrom2,
                    partner_position,
                    cytobands,
                ),
            }
            records.append(record)
            counts[svtype] += 1

    columns = [
        "sample",
        "type",
        "caller",
        "svtype",
        "chrom",
        "pos",
        "end",
        "chrom2",
        "pos2",
        "svlen",
        "qual",
        "alt_reads",
        "depth",
        "vaf",
        "filter",
        "genes",
        "translocation",
        "Start_Band",
        "End_Band",
        "Cytogenetic_Notation",
    ]
    os.makedirs(os.path.dirname(str(snakemake.output.tsv)), exist_ok=True)
    with open(snakemake.output.tsv, "w") as tsv_file:
        tsv_file.write("\t".join(columns) + "\n")
        for record in records:
            tsv_file.write("\t".join(str(record[column]) for column in columns) + "\n")

    translocations = [record for record in records if record["translocation"]]
    with open(snakemake.output.translocations, "w") as trans_file:
        trans_file.write("\t".join(columns) + "\n")
        for record in translocations:
            trans_file.write("\t".join(str(record[column]) for column in columns) + "\n")

    summary = {
        "sample": str(snakemake.wildcards.sample),
        "type": str(snakemake.wildcards.type),
        "caller": caller,
        "input_vcf": vcf_path,
        "total_records": len(records),
        "svtype_counts": dict(sorted(counts.items())),
        "translocation_records": len(translocations),
        "annotation_bed": annotation_bed or None,
        "cytoband": cytoband_path or None,
    }
    with open(snakemake.output.json, "w") as json_file:
        json.dump(summary, json_file, indent=2, sort_keys=True)


if "snakemake" in globals():
    main()
