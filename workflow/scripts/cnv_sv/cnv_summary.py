#!/usr/bin/env python3
"""Summarise Rindels CNV / ASCAT copy number segments and annotate with cytobands and target BED."""

import argparse
import bisect
import collections
import gzip
import json
import os


def _open_text(path):
    """Open a reference table, transparently handling gzip.

    UCSC ships cytoBand and friends gzipped, and reading one with plain open()
    yields binary noise rather than an error, so the annotation would silently
    come out empty.
    """

    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


class CytobandLookup:
    """Fast lookup of cytobands by genomic coordinates using binary search."""

    def __init__(self, cytoband_file):
        self.bands_by_chr = collections.defaultdict(list)
        if cytoband_file and os.path.isfile(cytoband_file):
            with _open_text(cytoband_file) as handle:
                for line in handle:
                    if line.startswith("#") or not line.strip():
                        continue
                    parts = line.strip().split("\t")
                    if len(parts) >= 4:
                        chrom = parts[0]
                        try:
                            start = int(parts[1])
                            end = int(parts[2])
                            band = parts[3]
                            self.bands_by_chr[chrom].append((start, end, band))
                        except ValueError:
                            continue
            for chrom in self.bands_by_chr:
                self.bands_by_chr[chrom].sort(key=lambda x: x[0])

    def get_band(self, chrom, pos):
        if not self.bands_by_chr or chrom not in self.bands_by_chr:
            return ""
        bands = self.bands_by_chr[chrom]
        idx = bisect.bisect_right(bands, (pos, float("inf"), "")) - 1
        if 0 <= idx < len(bands):
            start, end, name = bands[idx]
            if start <= pos <= end:
                return name
        return ""


def read_target_bed(bed_path):
    """Read a target BED file into a mapping of chrom -> list of (start, end, label)."""
    intervals = collections.defaultdict(list)
    if not bed_path or not os.path.isfile(bed_path):
        return intervals
    with _open_text(bed_path) as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            chrom = parts[0]
            try:
                start = int(parts[1])
                end = int(parts[2])
            except ValueError:
                continue
            label = parts[3] if len(parts) > 3 else f"{chrom}:{start}-{end}"
            intervals[chrom].append((start, end, label))
    for chrom in intervals:
        intervals[chrom].sort(key=lambda x: x[0])
    return intervals


def find_overlapping_targets(target_intervals, chrom, start, end):
    """Return list of target labels overlapping the given interval."""
    if not target_intervals or chrom not in target_intervals:
        return []
    overlapping = []
    for t_start, t_end, label in target_intervals[chrom]:
        if max(start, t_start) < min(end, t_end):
            if label and label not in overlapping:
                overlapping.append(label)
    return overlapping


def parse_ascat_bed(ascat_bed_path):
    """
    Parse Rindels .ascat.bed format:
    Header:
      # ASCAT-style Heuristic Copy Number Segments (exploratory, internal markers)
      # Heuristic Purity: 1.000
      # Heuristic Ploidy: 1.250
      # Columns: chrom, start, end, CN_A, CN_B, BAF, logR, n_sites, state, n_het, n_hom, n_total
    Data lines:
      chr1 10394 248946189 1 2 0.217 -1.229 7 Amp 39 9 48
    """
    metadata = {
        "purity": None,
        "ploidy": None,
    }
    segments = []
    if not ascat_bed_path or not os.path.isfile(ascat_bed_path):
        return metadata, segments

    with open(ascat_bed_path, "r") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                if "Heuristic Purity:" in line:
                    try:
                        metadata["purity"] = float(line.split("Heuristic Purity:")[1].split()[0])
                    except (ValueError, IndexError):
                        pass
                elif "Heuristic Ploidy:" in line:
                    try:
                        metadata["ploidy"] = float(line.split("Heuristic Ploidy:")[1].split()[0])
                    except (ValueError, IndexError):
                        pass
                continue

            parts = line.split("\t")
            if len(parts) < 3:
                continue
            chrom = parts[0]
            try:
                start = int(parts[1])
                end = int(parts[2])
            except ValueError:
                continue

            cn_a = None
            cn_b = None
            baf = None
            log_r = None
            state = "Diploid"

            if len(parts) >= 5:
                try:
                    cn_a = int(parts[3])
                    cn_b = int(parts[4])
                except ValueError:
                    pass
            if len(parts) >= 6:
                try:
                    baf = float(parts[5])
                except ValueError:
                    pass
            if len(parts) >= 7:
                try:
                    log_r = float(parts[6])
                except ValueError:
                    pass
            if len(parts) >= 9:
                state = parts[8]

            segments.append({
                "chrom": chrom,
                "start": start,
                "end": end,
                "cn_a": cn_a,
                "cn_b": cn_b,
                "baf": baf,
                "log_r": log_r,
                "state": state,
            })

    return metadata, segments


# Rindels' own states for depth-only segments (src/cnv/depth_cnv.rs).
DEPTH_EVENT = {
    "homdel": "LOSS",
    "del": "LOSS",
    "neutral": "DIPLOID",
    "gain": "GAIN",
    "amp": "AMPLIFICATION",
}


def depth_segments_path(ascat_bed_path):
    """The depth-only sidecar Rindels writes next to the ASCAT file.

    `-o X.vcf` gives X.ascat.bed from ASCAT and X.cnv.segments.bed from the
    depth-only segmentation, which Rindels runs instead of ASCAT with
    --no-ascat and when too few heterozygous sites are found.
    """

    base = str(ascat_bed_path)
    if base.endswith(".ascat.bed"):
        base = base[: -len(".ascat.bed")]
    return base + ".cnv.segments.bed"


def parse_depth_segments_bed(path):
    """Parse Rindels' depth-only segments.

    # Baseline Total CN: 2
    # Columns: chrom, start, end, logR, cn, state, n_windows, z_score
    chr21   0   46000000   0.585   3   Gain   460   48.20
    There is no allele split: cn is the total copy number against the autosome
    median, which Rindels takes as the baseline.
    """

    metadata = {"purity": None, "ploidy": None, "baseline": None, "window": None}
    segments = []
    if not path or not os.path.isfile(path):
        return metadata, segments
    with open(path, "r") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith("#"):
                for key, label in (("baseline", "Baseline Total CN:"), ("window", "Window size (bp):")):
                    if label in line:
                        try:
                            metadata[key] = int(float(line.split(label)[1].split()[0]))
                        except (ValueError, IndexError):
                            pass
                continue
            parts = line.split("\t")
            if len(parts) < 6:
                continue
            try:
                chrom, start, end = parts[0], int(parts[1]), int(parts[2])
                log_r = float(parts[3])
                cn = int(parts[4])
            except ValueError:
                continue
            segments.append({
                "chrom": chrom,
                "start": start,
                "end": end,
                "cn_a": None,
                "cn_b": None,
                "total_cn": cn,
                "baf": None,
                "log_r": log_r,
                "state": parts[5],
            })
    return metadata, segments


def classify_event(cn_a, cn_b, state, log_r, baseline=2):
    """Classify CNV event into GAIN, AMPLIFICATION, LOSS, LOH or DIPLOID.

    Relative to the sample's own baseline total copy number, which is 2 unless
    most of the genome sits elsewhere (see ``baseline_copy_number``). Rindels
    fits purity and ploidy with an ASCAT-style heuristic that has no unique
    answer on a flat genome, so judging against a fixed 2 turned a normal
    sample fitted at ploidy 6 into an all-chromosome amplification.
    """
    state_lower = str(state).lower()
    if cn_a is not None and cn_b is not None:
        total_cn = cn_a + cn_b
        if total_cn > baseline:
            return "AMPLIFICATION" if total_cn >= baseline + 3 else "GAIN"
        if total_cn < baseline:
            return "LOSS"
        if cn_a == 0 or cn_b == 0 or "loh" in state_lower:
            return "LOH"
        return "DIPLOID"

    if "amp" in state_lower or "gain" in state_lower:
        return "GAIN"
    if "del" in state_lower or "loss" in state_lower:
        return "LOSS"
    if "loh" in state_lower:
        return "LOH"
    if log_r is not None:
        if log_r > 0.35:
            return "GAIN"
        if log_r < -0.35:
            return "LOSS"
    return "DIPLOID"


# A baseline other than 2 is only taken when one total copy number covers at
# least this share of the genome, so a rearranged tumour keeps the diploid one.
BASELINE_MIN_SHARE = 0.5


def baseline_copy_number(segments):
    """The total copy number most of the genome is at, else 2.

    Length-weighted over all segments: the sex chromosomes are a few percent of
    the genome and cannot move the mode. Ties go to the value nearest 2.
    """

    length_by_cn = collections.defaultdict(int)
    for seg in segments:
        if seg["cn_a"] is None or seg["cn_b"] is None:
            continue
        length_by_cn[seg["cn_a"] + seg["cn_b"]] += max(0, seg["end"] - seg["start"])
    total = sum(length_by_cn.values())
    if not total:
        return 2
    best = max(length_by_cn, key=lambda cn: (length_by_cn[cn], -abs(cn - 2)))
    return best if length_by_cn[best] / total >= BASELINE_MIN_SHARE else 2


def process_cnv_segments(ascat_bed, target_bed, cytoband_file, sample="sample", sample_type="T"):
    """Annotate segments and return structured rows and summary metadata."""
    metadata, raw_segments = parse_ascat_bed(ascat_bed)
    method = "ASCAT"
    if not raw_segments:
        depth_metadata, depth_segments = parse_depth_segments_bed(depth_segments_path(ascat_bed))
        if depth_segments:
            metadata, raw_segments, method = depth_metadata, depth_segments, "depth-only"
    targets = read_target_bed(target_bed)
    cytobands = CytobandLookup(cytoband_file)

    if method == "depth-only":
        # Rindels already measured against the autosome median.
        baseline = metadata.get("baseline") or 2
    else:
        baseline = baseline_copy_number(raw_segments)
    rows = []
    gains = 0
    losses = 0
    target_cnvs = 0

    for seg in raw_segments:
        chrom = seg["chrom"]
        start = seg["start"]
        end = seg["end"]
        length_kb = max(0.0, (end - start) / 1000.0)
        cn_a = seg["cn_a"]
        cn_b = seg["cn_b"]
        if method == "depth-only":
            total_cn = seg["total_cn"]
            event_type = DEPTH_EVENT.get(str(seg["state"]).strip().lower()) or classify_event(
                None, None, seg["state"], seg["log_r"], baseline
            )
        else:
            total_cn = (cn_a + cn_b) if (cn_a is not None and cn_b is not None) else None
            event_type = classify_event(cn_a, cn_b, seg["state"], seg["log_r"], baseline)

        band_start = cytobands.get_band(chrom, start)
        band_end = cytobands.get_band(chrom, end)
        if band_start and band_end:
            cyto_str = band_start if band_start == band_end else f"{band_start}-{band_end}"
        else:
            cyto_str = band_start or band_end or ""

        overlapping = find_overlapping_targets(targets, chrom, start, end)
        is_target = bool(overlapping)

        if event_type in ("GAIN", "AMPLIFICATION"):
            gains += 1
        elif event_type == "LOSS":
            losses += 1
        if is_target and event_type != "DIPLOID":
            target_cnvs += 1

        rows.append({
            "sample": sample,
            "type": sample_type,
            "chrom": chrom,
            "start": start,
            "end": end,
            "length_kb": round(length_kb, 1),
            "cn_a": cn_a if cn_a is not None else "",
            "cn_b": cn_b if cn_b is not None else "",
            "copy_number": total_cn if total_cn is not None else "",
            "baseline_cn": baseline,
            "segmentation": method,
            "rindels_ploidy": metadata.get("ploidy") if metadata.get("ploidy") is not None else "",
            "log2_ratio": round(seg["log_r"], 3) if seg["log_r"] is not None else "",
            "event_type": event_type,
            "state": seg["state"],
            "cytoband": cyto_str,
            "is_target_region": is_target,
            "target_genes": ";".join(overlapping) if overlapping else ".",
        })

    summary = {
        "sample": sample,
        "type": sample_type,
        "purity": metadata.get("purity"),
        "ploidy": metadata.get("ploidy"),
        "baseline_cn": baseline,
        "segmentation": method,
        "total_segments": len(rows),
        "gains": gains,
        "losses": losses,
        "target_overlapping_cnvs": target_cnvs,
    }
    return rows, summary


def write_outputs(rows, summary, tsv_path, json_path):
    columns = [
        "sample",
        "type",
        "chrom",
        "start",
        "end",
        "length_kb",
        "cn_a",
        "cn_b",
        "copy_number",
        "baseline_cn",
        "segmentation",
        "rindels_ploidy",
        "log2_ratio",
        "event_type",
        "state",
        "cytoband",
        "is_target_region",
        "target_genes",
    ]
    os.makedirs(os.path.dirname(os.path.abspath(tsv_path)), exist_ok=True)
    with open(tsv_path, "w") as out:
        out.write("\t".join(columns) + "\n")
        for r in rows:
            out.write("\t".join(str(r.get(c, "")) for c in columns) + "\n")

    if json_path:
        os.makedirs(os.path.dirname(os.path.abspath(json_path)), exist_ok=True)
        with open(json_path, "w") as out:
            data = dict(summary)
            data["segments"] = rows
            json.dump(data, out, indent=2)


def main():
    parser = argparse.ArgumentParser(description="Summarise Rindels CNV / ASCAT copy number segments.")
    parser.add_argument("--ascat-bed", required=True, help="Input .ascat.bed from Rindels")
    parser.add_argument("--target-bed", default="", help="Design BED file for target overlap annotation")
    parser.add_argument("--cytoband", default="", help="UCSC cytoband TSV")
    parser.add_argument("--sample", default="sample", help="Sample name")
    parser.add_argument("--type", default="T", help="Sample type (T/N)")
    parser.add_argument("--output-tsv", required=True, help="Output summary TSV")
    parser.add_argument("--output-json", default="", help="Output summary JSON")
    args = parser.parse_args()

    rows, summary = process_cnv_segments(
        args.ascat_bed,
        args.target_bed,
        args.cytoband,
        sample=args.sample,
        sample_type=args.type,
    )
    write_outputs(rows, summary, args.output_tsv, args.output_json)


if "snakemake" in globals():
    target_bed_input = getattr(snakemake.input, "target_bed", "")
    target_bed_val = str(target_bed_input) if target_bed_input else ""
    cyto_input = getattr(snakemake.input, "cytoband", "")
    cyto_val = str(cyto_input) if cyto_input else ""

    rows, summary = process_cnv_segments(
        ascat_bed=str(snakemake.input.ascat),
        target_bed=target_bed_val,
        cytoband_file=cyto_val,
        sample=str(snakemake.wildcards.sample),
        sample_type=str(snakemake.wildcards.type),
    )
    json_path = str(snakemake.output.json) if hasattr(snakemake.output, "json") else ""
    write_outputs(rows, summary, str(snakemake.output.tsv), json_path)
elif __name__ == "__main__":
    main()
