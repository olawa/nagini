"""The Overview sheet of the nagini report, built block by block.

Every function here turns parsed tables into rows for the sheet: a list of cells,
each a value or a ``(value, style_id)`` pair (the style vocabulary is defined in
``nagini_report_xlsx``).  Style ids used below: 0 plain, 1 column header,
2 title, 3 section header, 4 red, 5 green, 6 amber, 7 label, 8 translocation.

The BCR-ABL1 block of the Overview lives in ``nagini_report_bcr_abl``.
"""

import os
from datetime import datetime, timezone
from typing import NamedTuple

from nagini_report_parse import (
    _find_metric,
    _float_or_zero,
    _identity_metric,
    _is_pathogenic_clinvar,
    parse_demux_info,
    parse_mosdepth_dist,
    preview_rows,
)


def _grade(value, pass_at, borderline_at):
    """Status and style for a metric where more is better."""
    if value >= pass_at:
        return "PASS", 5
    return ("BORDERLINE", 6) if value >= borderline_at else ("LOW", 4)


class ReadMetrics(NamedTuple):
    yield_gb: str
    total_reads: str
    mean_q: str
    accuracy_label: str
    accuracy_hint: str
    n50_bp: str
    median_len: str
    target_accuracy: str
    target_accuracy_key: str
    target_accuracy_n50: str
    target_accuracy_reads: str


def read_metrics(cramino_rows, target_cramino_rows, bcr_read_stats, sequenced_reads=None):
    """Read-level statistics, from cramino and, for the BCR-ABL1 assay, from its own read statistics."""
    cramino_dict = {row["Metric"]: row["Value"] for row in cramino_rows}
    # The same statistics over the target BAM only. Genome-wide read metrics
    # on an adaptive run describe mostly rejected reads, which is not the
    # population any call is made from.
    target_cramino_dict = {row["Metric"]: row["Value"] for row in target_cramino_rows}

    yield_gb = _find_metric(cramino_dict, "Yield [Gb]", "Yield", "Bases")
    total_reads = _find_metric(
        cramino_dict,
        "Number of reads",
        # cramino labels this "Number of alignments".
        "Number of alignments",
        "Total reads",
        "Read count",
    )
    # The reads that went into the aligner, from samtools flagstat. cramino's own
    # figure counts alignments or only mapped reads, so it is a fallback.
    if sequenced_reads is not None:
        total_reads = str(sequenced_reads)
    # cramino reports alignment identity rather than a basecall Q in some
    # versions, so both are looked up and the label follows what was found.
    _quality_keys = (
        "Mean read quality",
        "Mean quality",
        "Average read quality",
        "Mean base quality",
        "Median read quality",
        "Quality",
        "Q-score",
    )
    # Median before mean: a read-length and identity distribution this skewed
    # -- most reads are the few hundred bases adaptive sampling rejected --
    # has a mean that describes neither population.
    _identity_keys = ("Median identity", "Mean identity", "Identity")
    mean_q = _find_metric(cramino_dict, *_quality_keys)
    read_accuracy_label = "Mean Base Quality (Q)"
    read_accuracy_hint = "Average basecall Q-score"
    if not mean_q:
        identity, identity_key = _identity_metric(cramino_dict, _identity_keys)
        if identity:
            mean_q = identity
            read_accuracy_label = f"{identity_key} [%]".replace("identity", "Read Identity")
            read_accuracy_hint = "Alignment identity, all reads"

    target_accuracy, target_accuracy_key = _identity_metric(
        target_cramino_dict, _identity_keys
    )
    if not target_accuracy:
        target_accuracy = _find_metric(target_cramino_dict, *_quality_keys)
        target_accuracy_key = "Read accuracy"
    target_accuracy_n50 = _find_metric(
        target_cramino_dict, "Read length N50", "N50", "N50 read length"
    )
    target_accuracy_reads = _find_metric(
        target_cramino_dict,
        "Number of reads",
        "Number of alignments",
        "Total reads",
        "Read count",
    )
    n50_bp = _find_metric(cramino_dict, "Read length N50", "N50", "N50 read length")
    median_len = _find_metric(cramino_dict, "Median read length", "Median length", "Median")

    if bcr_read_stats:
        if "yield_gb" in bcr_read_stats and bcr_read_stats["yield_gb"] is not None:
            yield_gb = f"{float(bcr_read_stats['yield_gb']):.2f}"
        if "total_reads" in bcr_read_stats and bcr_read_stats["total_reads"] is not None:
            total_reads = str(bcr_read_stats["total_reads"])
        # mean_qs, not the old mean_q: that held an accuracy in percent, which
        # was shown as a Q and checked against Q thresholds.
        if bcr_read_stats.get("mean_qs") not in (None, ""):
            mean_q = f"{float(bcr_read_stats['mean_qs']):.2f}"
            read_accuracy_label = "Mean Read Quality (Q)"
            read_accuracy_hint = "Mean of the basecaller's per-read Q (qs tag)"
        if "n50_bp" in bcr_read_stats and bcr_read_stats["n50_bp"] is not None:
            n50_bp = str(int(float(bcr_read_stats["n50_bp"])))
        if "median_bp" in bcr_read_stats and bcr_read_stats["median_bp"] is not None:
            median_len = f"{float(bcr_read_stats['median_bp']):.2f}"
        if "on_target_accuracy" in bcr_read_stats and bcr_read_stats["on_target_accuracy"] is not None:
            target_accuracy = f"{float(bcr_read_stats['on_target_accuracy']):.2f}"
            target_accuracy_key = "On-target read accuracy [%]"
        if "on_target_n50_bp" in bcr_read_stats and bcr_read_stats["on_target_n50_bp"] is not None:
            target_accuracy_n50 = str(int(float(bcr_read_stats["on_target_n50_bp"])))
        if "on_target_reads" in bcr_read_stats and bcr_read_stats["on_target_reads"] is not None:
            target_accuracy_reads = str(bcr_read_stats["on_target_reads"])

    return ReadMetrics(
        yield_gb, total_reads, mean_q, read_accuracy_label, read_accuracy_hint,
        n50_bp, median_len, target_accuracy, target_accuracy_key,
        target_accuracy_n50, target_accuracy_reads,
    )


def _is_region_row(row):
    return str(row.get("chrom", "")).strip().lower().endswith("_region")


def whole_genome_rows(rows):
    """Rows for whole contigs and the total. mosdepth --by also writes a
    "<chrom>_region" row per contig for the part inside the windows or BED;
    on the genome run those span everything and repeat the contig depth."""
    return [row for row in rows if not _is_region_row(row)]


def target_region_rows(rows):
    """Only the in-design rows: "<chrom>_region" with bases covered, and total_region.

    A contig the design never touches still gets a _region row of length 0;
    those, and the whole-contig rows, describe the background, not the targets.
    """
    kept = []
    for row in rows:
        if not _is_region_row(row):
            continue
        try:
            length = float(str(row.get("length", 0)).split()[0])
        except (ValueError, TypeError):
            length = 0.0
        if length > 0:
            kept.append(row)
    return kept


def mean_coverages(wgs_rows, target_rows):
    """Mean depth of the whole genome and of the target, as the strings mosdepth wrote."""
    wgs_cov = next(
        (str(row.get("mean", "")) for row in wgs_rows if str(row.get("chrom", "")).lower() == "total"),
        (str(wgs_rows[0].get("mean", "")) if wgs_rows else "")
    )
    # mosdepth --by writes both a whole-reference "total" row and an in-region
    # "total_region" row, and "total" sorts first.  Substring-matching "total"
    # therefore picked the genome-wide mean as the target mean, which made the
    # target depth read like the background and fold enrichment like 1.0x.
    target_cov = next(
        (
            str(row.get("mean", ""))
            for row in target_rows
            if str(row.get("chrom", "")).strip().lower() == "total_region"
        ),
        next(
            (
                str(row.get("mean", ""))
                for row in target_rows
                if str(row.get("chrom", "")).strip().lower() == "total"
            ),
            (str(target_rows[0].get("mean", "")) if target_rows else ""),
        ),
    )
    return wgs_cov, target_cov


def low_coverage_regions(target_rows, target_regions=()):
    """Target regions with mean depth under 20x, lowest first, as (name, depth).

    With one row per target (mosdepth's regions file) those are the targets;
    otherwise they come from the per-chromosome summary rows.
    """
    if target_regions:
        return sorted(
            ((r["Target"], r["Mean depth"]) for r in target_regions if r["Mean depth"] < 20.0),
            key=lambda x: x[1],
        )
    low_cov_20x = []
    # mosdepth --by writes a whole-reference row per chromosome as well as
    # a "<chrom>_region" row for the part inside the BED, and a chromosome
    # the design never touches still gets a _region row of length 0.
    # Treating every row as a target region listed chromosomes that are
    # not in the design at 0.00x as severely low-coverage targets, and
    # mixed whole-chromosome means in among the real ones.
    region_rows = [
        row
        for row in target_rows
        if str(row.get("chrom", "")).strip().lower().endswith("_region")
        and str(row.get("chrom", "")).strip().lower() != "total_region"
    ]
    if region_rows:
        candidates = []
        for row in region_rows:
            try:
                covered = float(str(row.get("length", 0)).split()[0])
            except (ValueError, TypeError):
                covered = 0.0
            if covered <= 0:
                continue  # chromosome absent from the design
            name = str(row.get("chrom", "")).strip()
            candidates.append((name[: -len("_region")], row))
    else:
        # A summary written without --by, or one that names each interval
        # instead: fall back to every row that is not the run total.
        candidates = [
            (str(row.get("chrom", "")).strip(), row)
            for row in target_rows
            if str(row.get("chrom", "")).strip()
            and str(row.get("chrom", "")).strip().lower() != "total"
        ]

    for name, row in candidates:
        try:
            m_cov = float(str(row.get("mean", 0)).split()[0])
        except (ValueError, TypeError):
            continue
        if m_cov < 20.0:
            low_cov_20x.append((name, m_cov))
    low_cov_20x.sort(key=lambda x: x[1])
    return low_cov_20x


class Findings(NamedTuple):
    """The subsets of the calls that the Overview counts and previews."""

    pass_count: int
    pathogenic_snvs: list
    high_impact_snvs: list
    svs_intra: list
    target_svs: list
    cnv_non_diploid: list
    target_cnvs: list


def classify_findings(snvs, cnvs, svs):
    pass_count = sum(record["Filter"] in {"PASS", "."} for record in snvs)
    pathogenic_snvs = [
        r for r in snvs if _is_pathogenic_clinvar(r.get("ClinVar_Significance", ""))
    ]
    high_impact_snvs = [
        r for r in snvs if str(r.get("Impact", "")).upper() == "HIGH"
    ]

    # Partition SVs into intra-chromosomal (DEL, DUP, INS, INV) vs inter-chromosomal / breakends
    # The translocation flag is authoritative when a summary carries it: an
    # intra-chromosomal breakend (BND with a mate on the same chromosome) is an
    # SV here. Older summaries without the flag fall back to the SV type.
    def _is_translocation(r):
        flag = str(r.get("translocation", "")).lower()
        if flag in ("true", "1"):
            return True
        if flag in ("false", "0"):
            return False
        return str(r.get("svtype", "")).upper() in ("BND", "TRA")

    svs_intra = [r for r in svs if not _is_translocation(r)]
    target_svs = [
        r for r in svs_intra if r.get("genes") and r.get("genes") != "."
    ]

    cnv_non_diploid = [
        c for c in cnvs if str(c.get("event_type", "")).upper() not in ("DIPLOID", "")
    ]
    target_cnvs = [
        c for c in cnv_non_diploid
        if str(c.get("is_target_region", "")).lower() in ("true", "1")
    ]
    return Findings(pass_count, pathogenic_snvs, high_impact_snvs, svs_intra, target_svs, cnv_non_diploid, target_cnvs)


def small_variant_caller_label(detected_caller, platform):
    caller_display = detected_caller
    if platform and "clairs" in (caller_display or "").lower():
        caller_display = f"ClairS-TO ({platform})"
    elif not caller_display:
        caller_display = "ClairS-TO"
    return caller_display


def metadata_rows(sample, sample_type, reference_build, annotation, dna_number, barcode,
                  caller_display, has_bcr_abl, design_bed, demux_summary, sv_caller="Sniffles2"):
    """Title and the sample and pipeline metadata block."""
    target_display = (
        "BCR-ABL1 Target Exons"
        if has_bcr_abl
        else (os.path.basename(design_bed) if design_bed else "Whole Genome (WGS)")
    )

    demux_meta = parse_demux_info(demux_summary, sample, barcode)
    barcode_display = demux_meta["barcode"] or barcode or "N/A"
    demux_yield_display = (
        f"{demux_meta['reads']} reads ({demux_meta['fraction']})"
        if demux_meta["reads"]
        else ("Assigned" if barcode else "N/A")
    )

    # Fluffy-Style Overview Layout with rich sections and status color coding
    return [
        [("NAGINI NANOPORE ANALYSIS REPORT", 2), ("", 2), ("", 2), ("", 2)],
        [("", 0), ("", 0), ("", 0), ("", 0)],
        [("SAMPLE & PIPELINE METADATA", 3), ("", 3), ("", 3), ("", 3)],
        # The lab identifier leads where there is one: the pipeline's sample id
        # is derived from the barcode and is not what a result is reported
        # under, so a workbook that shows only it cannot be filed.
        [("DNA Number", 7), (dna_number or "N/A", 0), ("Sample ID (pipeline)", 7), (sample, 0)],
        [("Sample Type", 7), (f"Tumor ({sample_type})" if sample_type == "T" else f"Normal ({sample_type})", 0), ("Reference Genome", 7), (reference_build, 0)],
        [("Sequencing Platform", 7), ("Oxford Nanopore (ONT)", 0), ("Barcode / Demux ID", 7), (barcode_display, 0)],
        [("Demux Pool Fraction", 7), (demux_yield_display, 0), ("Pipeline Status", 7), ("COMPLETED", 5)],
        [("Small Variant Caller", 7), (caller_display, 0), ("Structural Variant Caller", 7), (sv_caller, 0)],
        [("Variant Annotation", 7), (annotation, 0), ("Target Region / Panel", 7), (target_display, 0)],
        [("Report Generated", 7), (datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"), 0), ("", 0), ("", 0)],
        [("", 0), ("", 0), ("", 0), ("", 0)],
    ]


def _read_quality_status(mean_q):
    try:
        q_val = float(mean_q.split()[0])
        return _grade(q_val, 12.0, 10.0)
    except (ValueError, TypeError, IndexError):
        return "INFO", 0


def _common_quality_rows(m):
    """The first rows of the quality block, the same for both assays."""
    q_status, q_style = _read_quality_status(m.mean_q)
    return [
        [("QUALITY CONTROL & SEQUENCING METRICS", 3), ("", 3), ("VALUE", 3), ("STATUS", 3)],
        [("Total Yield [Gb]", 7), ("Total sequenced yield", 0), (m.yield_gb or "N/A", 0), ("PASS" if m.yield_gb else "INFO", 5 if m.yield_gb else 0)],
        [("Total Reads", 7), ("Total sequenced reads", 0), (m.total_reads or "N/A", 0), ("PASS" if m.total_reads else "INFO", 5 if m.total_reads else 0)],
        [(m.accuracy_label, 7), (m.accuracy_hint, 0), (m.mean_q or "N/A", 0), (q_status, q_style)],
        [("Read Length N50 [bp]", 7), ("N50 read length", 0), (m.n50_bp or "N/A", 0), ("PASS" if m.n50_bp else "INFO", 5 if m.n50_bp else 0)],
        [("Median Read Length [bp]", 7), ("Median read length", 0), (m.median_len or "N/A", 0), ("PASS" if m.median_len else "INFO", 5 if m.median_len else 0)],
    ]


def bcr_abl_quality_rows(m, fusion_rows, kd_val, kd_depth_label):
    """Quality block of the BCR-ABL1 assay: read statistics, fusion reads and kinase domain depth."""
    total_fusion_reads = sum(int(r.get("read_count", 0)) for r in fusion_rows)
    raw_reads_num = 0
    try:
        raw_reads_num = int(float(str(m.total_reads).replace(",", "")))
    except (ValueError, TypeError):
        raw_reads_num = 0

    if raw_reads_num > 0 and total_fusion_reads > 0:
        target_enrich_pct = (total_fusion_reads / raw_reads_num) * 100.0
        target_enrich_str = f"{target_enrich_pct:.2f}%"
        enrich_status, enrich_style = ("PASS", 5) if target_enrich_pct >= 0.5 else ("INFO", 0)
    else:
        target_enrich_str = "N/A"
        enrich_status, enrich_style = ("INFO", 0)

    if kd_val > 0:
        kd_depth_str = f"{kd_val:.1f}x"
        kd_status, kd_style = _grade(kd_val, 100.0, 20.0)
    else:
        kd_depth_str = "N/A"
        kd_status, kd_style = ("INFO", 0)

    return _common_quality_rows(m) + [
        [("BCR-ABL1 Fusion Reads", 7), ("Total fusion-spanning reads (deduplicated)", 0), (total_fusion_reads, 0), ("PASS" if total_fusion_reads > 0 else "INFO", 5 if total_fusion_reads > 0 else 0)],
        [("BCR-ABL1 Target Enrichment", 7), ("Fusion reads / total sequenced reads", 0), (target_enrich_str, 0), (enrich_status, enrich_style)],
        [("Kinase Domain Mean Depth", 7), (kd_depth_label, 0), (kd_depth_str, 0), (kd_status, kd_style)],
    ]


def targeted_quality_rows(m, wgs_cov, target_cov, target_dist, has_target_cramino):
    """Quality block of a design-BED or whole-genome run: coverage, enrichment and breadth."""
    try:
        t_val = float(target_cov.split()[0])
        t_status, t_style = _grade(t_val, 30.0, 15.0)
    except (ValueError, TypeError, IndexError):
        t_val = None
        t_status, t_style = ("INFO", 0)

    target_dist_map = parse_mosdepth_dist(target_dist)
    pct_20x = target_dist_map.get(20)
    pct_30x = target_dist_map.get(30)
    pct_20x_str = f"{pct_20x * 100:.1f}%" if pct_20x is not None else "N/A"
    pct_30x_str = f"{pct_30x * 100:.1f}%" if pct_30x is not None else "N/A"
    if pct_20x is not None:
        p20_val = pct_20x * 100.0
        p20_status, p20_style = _grade(p20_val, 90.0, 80.0)
    else:
        p20_status, p20_style = ("INFO", 0)

    try:
        w_val = float(wgs_cov.split()[0])
    except (ValueError, TypeError, IndexError):
        w_val = None

    if t_val is not None and w_val is not None and w_val > 0:
        fold_enr = t_val / w_val
        fold_enr_str = f"{fold_enr:.1f}x"
        fold_enr_status, fold_enr_style = _grade(fold_enr, 5.0, 2.0)
    else:
        fold_enr_str = "N/A"
        fold_enr_status, fold_enr_style = ("INFO", 0)

    rows = _common_quality_rows(m) + [
        [("Mean Target Coverage", 7), ("Mean depth in target BED", 0), (target_cov or "N/A", 0), (t_status, t_style)],
        [("Target Fold Enrichment", 7), ("Target / WGS coverage ratio", 0), (fold_enr_str, 0), (fold_enr_status, fold_enr_style)],
        [("Target Breadth (>=20x)", 7), ("% target bases >= 20x depth", 0), (pct_20x_str, 0), (p20_status, p20_style)],
        [("Target Breadth (>=30x)", 7), ("% target bases >= 30x depth", 0), (pct_30x_str, 0), ("PASS" if (pct_30x and pct_30x >= 0.85) else ("INFO" if pct_30x is not None else "N/A"), 5 if (pct_30x and pct_30x >= 0.85) else 0)],
        [("Mean WGS Coverage", 7), ("Mean whole-genome depth", 0), (wgs_cov or "N/A", 0), ("INFO", 0)],
    ]
    if has_target_cramino:
        rows.extend([
            [("", 0), ("", 0), ("", 0), ("", 0)],
            [("ON-TARGET READ STATISTICS", 3), ("Reads overlapping the design +/-25 kb", 3), ("VALUE", 3), ("STATUS", 3)],
            [(f"On-Target {m.target_accuracy_key}" if m.target_accuracy_key else "On-Target Read Accuracy", 7), ("Identity of reads in the design", 0), (m.target_accuracy or "N/A", 0), ("INFO", 0)],
            [("On-Target Reads", 7), ("Reads overlapping the design", 0), (m.target_accuracy_reads or "N/A", 0), ("INFO", 0)],
            [("On-Target Read Length N50 [bp]", 7), ("N50 of reads in the design", 0), (m.target_accuracy_n50 or "N/A", 0), ("INFO", 0)],
        ])
    return rows


def _cnv_baseline(cnvs):
    """The total copy number the CNV calls are made against, or None when the
    table predates the column."""

    try:
        return int(float(str(cnvs[0].get("baseline_cn", "")).strip()))
    except (ValueError, IndexError, TypeError):
        return None


def variant_summary_rows(findings, snvs, cnvs, translocations, has_bcr_abl, low_cov_20x):
    """Counts of small variants, copy number changes, SVs and translocations, each with a flag."""
    rows = [
        [("", 0), ("", 0), ("", 0), ("", 0)],
        [("VARIANT CALLING SUMMARY", 3), ("", 3), ("COUNT", 3), ("FLAG / ACTION", 3)],
        [("Total Small Variants", 7), ("SNVs and short indels", 0), (len(snvs), 0), ("PASS", 5)],
        [("PASS Small Variants", 7), ("High-confidence calls", 0), (findings.pass_count, 0), ("PASS", 5)],
        [("ClinVar Pathogenic Variants", 7), ("Pathogenic / Likely Pathogenic", 0), (len(findings.pathogenic_snvs), 0), ("ACTION REQUIRED" if findings.pathogenic_snvs else "NONE", 4 if findings.pathogenic_snvs else 5)],
        [("High Impact Variants", 7), ("Stop gained / frameshift / splice", 0), (len(findings.high_impact_snvs), 0), ("REVIEW" if findings.high_impact_snvs else "NONE", 6 if findings.high_impact_snvs else 5)],
    ]
    if cnvs:
        rows.append([("Total Copy Number Alterations", 7), ("Genome-wide CNV segments (Rindels)", 0), (len(findings.cnv_non_diploid), 0), ("CNV DETECTED" if findings.cnv_non_diploid else "NONE", 6 if findings.cnv_non_diploid else 5)])
        baseline = _cnv_baseline(cnvs)
        if baseline is not None and baseline != 2:
            ploidy = str(cnvs[0].get("rindels_ploidy", "") or "").strip()
            fitted = f"Rindels fitted ploidy {ploidy}: " if ploidy else ""
            rows.append([("Copy number baseline", 7), (f"{fitted}CNV calls are relative to total CN {baseline}, not 2", 0), (baseline, 0), ("CHECK", 6)])
        if findings.target_cnvs:
            rows.append([("Target-Overlapping CNVs", 7), ("CNVs overlapping design BED", 0), (len(findings.target_cnvs), 0), ("REVIEW" if findings.target_cnvs else "NONE", 6 if findings.target_cnvs else 5)])
    rows.append([("Structural Variants (Intra-chrom)", 7), ("DEL / DUP / INS / INV, all callers", 0), (len(findings.svs_intra), 0), ("INFO", 0)])
    rows.append([("Target-Overlapping SVs", 7), ("SVs overlapping panel genes", 0), (len(findings.target_svs), 0), ("REVIEW" if findings.target_svs else "NONE", 6 if findings.target_svs else 5)])
    rows.append([("Translocations / Breakends", 7), ("Inter-chromosomal rearrangements", 0), (len(translocations), 0), ("TRANSLOCATION DETECTED" if translocations else "NONE", 8 if translocations else 5)])
    if not has_bcr_abl:
        low_20x_count = len(low_cov_20x)
        low_cov_status, low_cov_style = (
            ("PASS", 5) if low_20x_count == 0 else (("REVIEW", 6) if low_20x_count <= 5 else ("ACTION REQUIRED", 4))
        )
        rows.append([("Low-Coverage Regions (<20x)", 7), ("Target regions below 20x depth", 0), (low_20x_count, 0), (low_cov_status, low_cov_style)])
    return rows


def pathogenic_preview_rows(pathogenic_snvs):
    """The ClinVar pathogenic variants, on the Overview so they are not missed."""
    if not pathogenic_snvs:
        return []
    rows = [
        [("", 0), ("", 0), ("", 0), ("", 0)],
        [("PATHOGENIC & LIKELY PATHOGENIC VARIANTS (CLINVAR)", 4), ("", 4), ("", 4), ("", 4), ("", 4), ("", 4), ("", 4)],
        [("Gene", 1), ("Chr", 1), ("Position", 1), ("Change", 1), ("VAF", 1), ("Consequence", 1), ("ClinVar Significance", 1)],
    ]
    snv_preview, snv_omitted = preview_rows(pathogenic_snvs, 15)
    for v in snv_preview:
        rows.append([
            (v.get("Gene", ""), 0),
            (v.get("Chromosome", ""), 0),
            (v.get("Position", 0), 0),
            (f"{v.get('Reference', '')}>{v.get('Alternate', '')}", 0),
            (v.get("VAF", ""), 0),
            (v.get("Consequence", ""), 0),
            (v.get("ClinVar_Significance", ""), 4),
        ])
    if snv_omitted:
        rows.append([
            (f"... {snv_omitted} further variant(s) on the SNVs and indels sheet", 0),
            ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0),
        ])
    return rows


def cnv_preview_rows(cnv_non_diploid):
    if not cnv_non_diploid:
        return []
    rows = [
        [("", 0), ("", 0), ("", 0), ("", 0)],
        [("COPY NUMBER ALTERATIONS (RINDELS)", 6), ("", 6), ("", 6), ("", 6), ("", 6), ("", 6), ("", 6)],
        [("Chr", 1), ("Start", 1), ("End", 1), ("Length [kb]", 1), ("Copy Number", 1), ("Type", 1), ("Cytoband", 1)],
    ]
    cnv_preview, cnv_omitted = preview_rows(
        cnv_non_diploid,
        25,
        # A segment overlapping the design, or an outright amplification or
        # loss, is the finding. It must not be crowded out by balanced
        # whole-chromosome gains that happen to sort earlier.
        priority=lambda c: str(c.get("is_target_region", "")).lower() in ("true", "1")
        or str(c.get("event_type", "")).upper() in ("AMPLIFICATION", "LOSS"),
        rank=lambda c: _float_or_zero(c.get("log2_ratio", 0)),
    )
    for c in cnv_preview:
        cn_style = 4 if str(c.get("event_type", "")).upper() == "LOSS" else 6
        rows.append([
            (c.get("chrom", ""), 0),
            (c.get("start", 0), 0),
            (c.get("end", 0), 0),
            (c.get("length_kb", 0), 0),
            (c.get("copy_number", "") or c.get("state", ""), cn_style),
            (c.get("event_type", ""), cn_style),
            (c.get("cytoband", "") or c.get("target_genes", ""), 0),
        ])
    if cnv_omitted:
        rows.append([
            (f"... {cnv_omitted} further segment(s) on the CNVs sheet", 0),
            ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0),
        ])
    return rows


def translocation_preview_rows(translocations, sample):
    if not translocations:
        return []
    rows = [
        [("", 0), ("", 0), ("", 0), ("", 0)],
        [("TRANSLOCATIONS & REARRANGEMENTS", 8), ("", 8), ("", 8), ("", 8), ("", 8), ("", 8), ("", 8)],
        [("Sample", 1), ("Type", 1), ("Chr1", 1), ("Pos1", 1), ("Chr2", 1), ("Pos2", 1), ("Notation", 1), ("Genes", 1)],
    ]
    trans_preview, trans_omitted = preview_rows(
        translocations,
        15,
        # A breakend that lands in a design gene is the reportable one.
        priority=lambda t: bool(t.get("genes")) and t.get("genes") != ".",
    )
    for t in trans_preview:
        rows.append([
            (t.get("sample", sample), 0),
            (t.get("svtype", "BND"), 0),
            (t.get("chrom", ""), 0),
            (t.get("pos", 0), 0),
            (t.get("chrom2", ""), 0),
            (t.get("pos2", ""), 0),
            (t.get("Cytogenetic_Notation", "") or t.get("svtype", ""), 8),
            (t.get("genes", ""), 0),
        ])
    if trans_omitted:
        rows.append([
            (f"... {trans_omitted} further breakend(s) on the Translocations sheet", 0),
            ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0),
        ])
    return rows


def low_coverage_rows(low_cov_20x):
    if not low_cov_20x:
        return []
    rows = [
        [("", 0), ("", 0), ("", 0), ("", 0)],
        [("LOW-COVERAGE TARGET REGIONS (<20x)", 6), ("", 6), ("", 6), ("", 6)],
        [("Region / Target", 1), ("Mean Depth", 1), ("Status", 1), ("Description", 1)],
    ]
    low_cov_preview = low_cov_20x[:15]
    for reg, d in low_cov_preview:
        st = "SEVERELY LOW (<10x)" if d < 10.0 else "SUBOPTIMAL (<20x)"
        st_style = 4 if d < 10.0 else 6
        rows.append([
            (reg, 0),
            (f"{d:.1f}x", st_style),
            (st, st_style),
            ("Target depth below 20x threshold", 0),
        ])
    if len(low_cov_20x) > len(low_cov_preview):
        rows.append([
            (
                f"... {len(low_cov_20x) - len(low_cov_preview)} further region(s) "
                "below 20x",
                0,
            ),
            ("", 0), ("", 0), ("", 0),
        ])
    return rows
