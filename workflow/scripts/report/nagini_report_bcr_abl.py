"""The BCR-ABL1 sheet of the nagini report."""

import json
import os
import re
import sys
from typing import Any, Dict

try:
    from bcr_abl_report_utils import (
        active_resistance_mutations,
        calculate_bcr_abl_depth_cutoff,
        format_vaf,
        describe_review,
        is_resistance_associated,
        panel_assessment,
        review_mutations,
        summarize_phasing,
    )
except ImportError:  # run as a Snakemake script: the BCR-ABL1 helpers live in a sibling folder
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "bcr_abl"))
    from bcr_abl_report_utils import (
        active_resistance_mutations,
        calculate_bcr_abl_depth_cutoff,
        format_vaf,
        describe_review,
        is_resistance_associated,
        panel_assessment,
        review_mutations,
        summarize_phasing,
    )

from nagini_report_xlsx import (
    ReportLayout,
)


def _style_tki_response(val):
    norm = str(val or "").strip().lower()
    if norm == "resistant":
        return 4
    if norm in ("intermediate", "reduced"):
        return 6
    if norm == "sensitive":
        return 5
    return 0


_THREE_TO_ONE = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Glu": "E", "Gln": "Q", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    "Ter": "*",
}


def normalize_aa_notation(s: str) -> str:
    """Normalize amino acid change notation (e.g. p.Thr315Ile -> T315I, p.Glu255Lys -> E255K)."""
    if not s:
        return ""
    clean = str(s).strip()
    m = re.match(r"^(?:p\.)?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$", clean)
    if m:
        ref, pos, alt = m.groups()
        return f"{_THREE_TO_ONE.get(ref, ref)}{pos}{_THREE_TO_ONE.get(alt, alt)}"
    m2 = re.match(r"^(?:p\.)?([A-Z])(\d+)([A-Z])$", clean)
    if m2:
        return f"{m2.group(1)}{m2.group(2)}{m2.group(3)}"
    return clean


def _match_caller_variant_to_branford(caller_variant: Dict[str, Any], branford_row: Dict[str, Any]) -> bool:
    """Check if an orthogonal caller SNV matches a Branford mutation call.

    Handles:
    1. Exact coordinate and alternate allele match.
    2. Codon haplotype / MNV span: e.g. Branford calls T315I at 133748282 (ACT>ATT),
       while orthogonal callers (VarDict, bcftools, Rindels) call the SNV at 133748283 (C>T).
    3. Consequence / amino acid notation match (e.g. p.Thr315Ile vs T315I).
    """
    try:
        m_pos = int(branford_row.get("pos", 0) or 0)
    except (ValueError, TypeError):
        m_pos = 0
    m_ref = str(branford_row.get("ref", "")).upper().strip()
    m_alt = str(branford_row.get("alt", "")).upper().strip()
    m_mut = str(branford_row.get("mutation", "")).strip()
    m_aa = str(branford_row.get("aa_change", "")).strip()

    try:
        c_pos = int(caller_variant.get("Position", 0) or 0)
    except (ValueError, TypeError):
        c_pos = 0
    c_ref = str(caller_variant.get("Reference", "")).upper().strip()
    c_alt = str(caller_variant.get("Alternate", "")).upper().strip()
    c_hgvsp = str(caller_variant.get("HGVSp", "")).strip()

    # 1. Exact coordinate match
    if c_pos == m_pos and m_pos > 0:
        if not c_alt or not m_alt or c_alt == m_alt or m_alt in c_alt or c_alt in m_alt:
            return True

    # 2. Codon haplotype / MNV span match
    if len(m_ref) > 1 and len(m_ref) == len(m_alt) and m_pos > 0:
        if m_pos <= c_pos < m_pos + len(m_ref):
            offset = c_pos - m_pos
            expected_ref = m_ref[offset]
            expected_alt = m_alt[offset]
            if expected_ref != expected_alt:
                if not c_alt or c_alt == expected_alt:
                    return True

    # 3. Amino acid consequence match
    if c_hgvsp and (m_mut or m_aa):
        c_norm = normalize_aa_notation(c_hgvsp)
        if c_norm and (c_norm == normalize_aa_notation(m_mut) or c_norm == normalize_aa_notation(m_aa)):
            return True

    return False


def build_bcr_abl_sheet(sample, fusion_rows, mutation_rows, phasing_rows, exon_rows=None, plot_png=None, all_sites_rows=None, other_caller_snvs=None):
    layout = [

        [("BCR-ABL1 FUSION & RESISTANCE MUTATION REPORT", 2), ("", 2), ("", 2), ("", 2), ("", 2), ("", 2), ("", 2), ("", 2), ("", 2)],
        [("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0)],
        [("1. BCR-ABL1 FUSION ISOFORM BREAKDOWN", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3)],
        [
            ("Fusion Isoform", 1), ("Alt Name", 1), ("Protein Form", 1), ("Cluster", 1),
            ("BCR Exon", 1), ("ABL1 Exon", 1), ("Read Count", 1), ("Percent (%)", 1), ("Status", 1), ("Description", 1)
        ],
    ]
    if not fusion_rows:
        layout.append([("No BCR-ABL1 fusion events detected", 0)] + [("", 0)] * 9)
    else:
        for r in fusion_rows:
            st = str(r.get("status", "")).upper()
            st_style = 5 if st == "PRIMARY" else (6 if st == "SECONDARY" else 0)
            layout.append([
                (r.get("fusion_isoform", ""), 8 if st == "PRIMARY" else 0),
                (r.get("alt_name", ""), 0),
                (r.get("protein_form", ""), 0),
                (r.get("cluster", ""), 0),
                (r.get("bcr_exon", ""), 0),
                (r.get("abl_exon", ""), 0),
                (int(r.get("read_count", 0)), 0),
                (float(r.get("fraction_percent", 0.0)), 0),
                (st, st_style),
                (r.get("description", ""), 0),
            ])

    layout.append([("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0)])
    layout.append([("2. ABL1 KINASE DOMAIN RESISTANCE MUTATIONS (BRANFORD PANEL)", 3)] + [("", 3)] * 18)
    layout.append([
        ("Mutation", 1), ("AA Change", 1), ("Position", 1), ("Ref", 1), ("Alt", 1),
        ("Depth", 1), ("Alt Reads", 1), ("VAF (%)", 1), ("Status", 1),
        ("Supporting Callers", 1),
        ("SNR (x)", 1), ("Strand Ratio", 1), ("Mean BaseQ", 1),
        ("Imatinib", 1), ("Dasatinib", 1), ("Nilotinib", 1), ("Bosutinib", 1), ("Ponatinib", 1), ("Asciminib", 1)
    ])
    matched_caller_variant_ids = set()

    if not mutation_rows:
        layout.append([("No candidate variants called", 0)] + [("", 0)] * 18)
    else:
        for r in mutation_rows:
            mut_status = str(r.get("status", "")).upper()
            mut_style = 4 if mut_status == "DETECTED" else (6 if mut_status in ("SUBCLONAL", "REVIEW") else 0)

            snr_val = r.get("snr", "")
            try:
                snr_display = f"{float(snr_val):.1f}x" if snr_val != "" and snr_val is not None else "N/A"
            except (ValueError, TypeError):
                snr_display = str(snr_val)

            strand_ratio_val = r.get("alt_minor_strand_ratio", "")
            try:
                strand_display = f"{float(strand_ratio_val):.2f}" if strand_ratio_val != "" and strand_ratio_val is not None else "N/A"
            except (ValueError, TypeError):
                strand_display = str(strand_ratio_val)

            baseq_val = r.get("mean_baseq_alt", "")
            try:
                baseq_display = f"{float(baseq_val):.1f}" if baseq_val != "" and baseq_val is not None else "N/A"
            except (ValueError, TypeError):
                baseq_display = str(baseq_val)

            support_display = ""
            if other_caller_snvs:
                supporting = []
                for cs in other_caller_snvs:
                    if _match_caller_variant_to_branford(cs, r):
                        matched_caller_variant_ids.add(id(cs))
                        c_caller = cs.get("Caller", "Caller")
                        v_display = format_vaf(cs.get("VAF", ""), scale="fraction")
                        supporting.append(f"{c_caller} ({v_display})")
                if supporting:
                    support_display = ", ".join(supporting)
                elif mut_status in ("DETECTED", "SUBCLONAL"):
                    support_display = "Branford only"
                elif mut_status == "REVIEW":
                    support_display = "Branford only (review)"
            elif mut_status in ("DETECTED", "SUBCLONAL"):
                support_display = "Branford"
            elif mut_status == "REVIEW":
                support_display = "Branford (review)"

            layout.append([
                (r.get("mutation", ""), 8 if mut_status == "DETECTED" else (6 if mut_status in ("SUBCLONAL", "REVIEW") else 0)),
                (r.get("aa_change", ""), 0),
                (int(r.get("pos", 0)), 0),
                (r.get("ref", ""), 0),
                (r.get("alt", ""), 0),
                (int(r.get("depth", 0)), 0),
                (int(r.get("ad_alt", 0)), 0),
                (float(r.get("vaf_percent", 0.0)), mut_style),
                (mut_status, mut_style),
                (support_display, 0),
                (snr_display, 0),
                (strand_display, 0),
                (baseq_display, 0),
                (r.get("imatinib", "Unknown"), _style_tki_response(r.get("imatinib", ""))),
                (r.get("dasatinib", "Unknown"), _style_tki_response(r.get("dasatinib", ""))),
                (r.get("nilotinib", "Unknown"), _style_tki_response(r.get("nilotinib", ""))),
                (r.get("bosutinib", "Unknown"), _style_tki_response(r.get("bosutinib", ""))),
                (r.get("ponatinib", "Unknown"), _style_tki_response(r.get("ponatinib", ""))),
                (r.get("asciminib", "Unknown"), _style_tki_response(r.get("asciminib", ""))),
            ])

    non_resistance_rows = [r for r in mutation_rows if not is_resistance_associated(r)]
    if non_resistance_rows:
        layout.append([("Audit: variants not classified as resistance-associated", 3)] + [("", 3)] * 5)
        layout.append([("Variant", 1), ("Consequence", 1), ("Resistance class", 1), ("Status", 1), ("VAF (%)", 1), ("Filter", 1)])
        for r in non_resistance_rows:
            layout.append([(r.get("mutation", ""), 0), (r.get("consequence", ""), 0),
                           (r.get("resistance_class", "UNCLASSIFIED"), 0), (r.get("status", ""), 0),
                           (float(r.get("vaf_percent", 0) or 0), 0), (r.get("filter_reason", ""), 0)])

    if other_caller_snvs:
        branford_positions = set()
        for r in (all_sites_rows or mutation_rows):
            try:
                p = int(r.get("pos", 0) or 0)
            except (ValueError, TypeError):
                p = 0
            if p:
                ref_len = len(str(r.get("ref", "")).strip()) or 1
                for offset in range(ref_len):
                    branford_positions.add(p + offset)
        additional_exon_variants = [
            v for v in other_caller_snvs
            if id(v) not in matched_caller_variant_ids
            and int(v.get("Position", 0) or 0) not in branford_positions
            and str(v.get("Filter", "")).upper() in ("PASS", ".", "PASS_ONLY")
        ]

        if additional_exon_variants:
            layout.append([("", 0)] * 10)
            layout.append([("ADDITIONAL ABL1 EXON VARIANTS (OTHER CALLERS)", 3)] + [("", 3)] * 8)
            layout.append([
                ("Caller", 1), ("Chromosome", 1), ("Position", 1), ("Ref", 1), ("Alt", 1),
                ("VAF", 1), ("Depth", 1), ("Allele Depth", 1), ("Filter", 1)
            ])
            for v in additional_exon_variants:
                layout.append([
                    (v.get("Caller", ""), 0),
                    (v.get("Chromosome", ""), 0),
                    (int(v.get("Position", 0)), 0),
                    (v.get("Reference", ""), 0),
                    (v.get("Alternate", ""), 0),
                    (format_vaf(v.get("VAF", ""), scale="fraction"), 0),
                    (v.get("Depth", ""), 0),
                    (v.get("Allele depth", ""), 0),
                    (v.get("Filter", ""), 0),
                ])

    layout.append([("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0)])
    layout.append([("3. COMPOUND MUTATION PHASING (SINGLE-MOLECULE LONG-READ)", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3)])
    layout.append([
        ("Mutation 1", 1), ("Mutation 2", 1), ("Phase State", 1), ("Cis % (of mut)", 1),
        ("Cis AF (%)", 1), ("Cis Reads (11)", 1), ("Trans Reads (10)", 1), ("Trans Reads (01)", 1),
        ("WT Reads (00)", 1), ("Spanning Depth", 1), ("Clinical Interpretation", 1)
    ])
    if not phasing_rows:
        layout.append([("No compound mutation pairs to phase (< 2 mutations detected)", 0)] + [("", 0)] * 10)
    else:
        for r in phasing_rows:
            ps = str(r.get("phase_state", ""))
            ps_style = 4 if "CIS" in ps.upper() else (6 if "TRANS" in ps.upper() else 0)
            cis_rds = int(r.get("cis_reads_11", 0))
            tot_span = int(r.get("total_spanning_reads", 0))
            cis_af = float(r.get("cis_vaf_percent", (cis_rds / tot_span * 100.0) if tot_span > 0 else 0.0))
            layout.append([
                (r.get("mutation_1", ""), 0),
                (r.get("mutation_2", ""), 0),
                (ps, ps_style),
                (float(r.get("cis_fraction_percent", 0.0)), ps_style),
                (cis_af, ps_style if cis_af > 0 else 0),
                (cis_rds, 0),
                (int(r.get("trans_reads_10", 0)), 0),
                (int(r.get("trans_reads_01", 0)), 0),
                (int(r.get("wt_reads_00", 0)), 0),
                (tot_span, 0),
                (r.get("clinical_interpretation", ""), 0),
            ])

    if exon_rows:
        layout.append([("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0)])
        layout.append([("4. BCR & ABL1 EXON COVERAGE STATISTICS", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3)])
        layout.append([
            ("Exon", 1), ("Chrom", 1), ("Start", 1), ("End", 1), ("Length (bp)", 1),
            ("Mean Depth", 1), ("Median Depth", 1), ("Min Depth", 1), ("Max Depth", 1),
            (">=100x (%)", 1), (">=500x (%)", 1), (">=1000x (%)", 1), ("Spanning Reads", 1)
        ])
        for r in exon_rows:
            mean_d = float(r.get("mean_depth", 0.0))
            d_style = 5 if mean_d >= 500 else (6 if mean_d >= 100 else 0)
            layout.append([
                (r.get("exon", ""), 0),
                (r.get("chrom", ""), 0),
                (int(r.get("start", 0)), 0),
                (int(r.get("end", 0)), 0),
                (int(r.get("length_bp", 0)), 0),
                (mean_d, d_style),
                (float(r.get("median_depth", 0.0)), 0),
                (int(r.get("min_depth", 0)), 0),
                (int(r.get("max_depth", 0)), 0),
                (float(r.get("pct_gte_100x", 0.0)), 0),
                (float(r.get("pct_gte_500x", 0.0)), 0),
                (float(r.get("pct_gte_1000x", 0.0)), 0),
                (int(r.get("spanning_reads", 0)), 0),
            ])

    if all_sites_rows:
        layout.append([("5. ALL-SITES VARIANT AUDIT", 3)] + [("", 3)] * 7)
        cols = ["mutation", "chrom", "pos", "ref", "alt", "depth", "ad_alt", "vaf_percent", "status", "filter_reason"]
        layout.append([(c.replace("_", " ").title(), 1) for c in cols])
        for r in all_sites_rows:
            layout.append([(r.get(c, ""), 0) for c in cols])

    if plot_png and os.path.isfile(plot_png) and os.path.getsize(plot_png) > 0:
        layout.append([("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0), ("", 0)])
        layout.append([("5. BCR-ABL1 FUSION ARCHITECTURE & JUNCTION PLOT (ARRIBA)", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3), ("", 3)])
        img_cell = f"B{len(layout) + 2}"
        return ReportLayout(layout, image_info={"path": plot_png, "cell": img_cell, "x_scale": 0.68, "y_scale": 0.68})


    return layout


def has_bcr_abl_inputs(fusion_rows, mutation_rows, phasing_rows, exon_rows, all_sites_rows, paths):
    """True when the sample was run through the BCR-ABL1 assay.

    Either some table has rows, or one of the output files exists even if empty:
    an assay that found nothing is still an assay that ran.
    """
    return bool(
        fusion_rows
        or mutation_rows
        or phasing_rows
        or exon_rows
        or all_sites_rows
        or any(os.path.exists(p) for p in paths if p)
    )


def read_bcr_abl_stats(fusion_path):
    """Read statistics the BCR-ABL1 steps recorded next to the fusion table.

    The JSON written beside the table wins; the ``# key=value`` comment lines
    at the top of the table are the fallback.
    """
    bcr_read_stats = {}
    if fusion_path:
        f_json = fusion_path.rsplit(".", 1)[0] + ".json"
        if os.path.isfile(f_json):
            try:
                with open(f_json, "r", encoding="utf-8") as f:
                    bcr_read_stats = json.load(f).get("read_stats", {})
            except Exception:
                bcr_read_stats = {}
        if not bcr_read_stats and os.path.isfile(fusion_path):
            try:
                with open(fusion_path, "r", encoding="utf-8") as f:
                    for line in f:
                        if not line.startswith("#"):
                            break
                        if "=" in line:
                            k, v = line[1:].strip().split("=", 1)
                            bcr_read_stats[k.strip()] = v.strip()
            except Exception:
                pass
    return bcr_read_stats


def kinase_domain_depth(all_sites_rows, exon_rows):
    """Mean depth over the ABL1 resistance panel, and the label that says what it was measured on."""
    kd_depth_label = "Mean depth at unique ABL1 resistance panel sites"

    kd_val = 0.0
    if all_sites_rows:
        depths = {}
        for row in all_sites_rows:
            pos = str(row.get("pos", row.get("position", "")))
            if pos:
                try:
                    depths.setdefault(
                        f"{row.get('chrom', '')}:{pos}",
                        float(row.get("depth", row.get("dp", 0)) or 0),
                    )
                except (TypeError, ValueError):
                    pass
        kd_val = sum(depths.values()) / len(depths) if depths else 0.0
    elif exon_rows:
        abl_exon_rows = [r for r in exon_rows if "ABL1" in str(r.get("exon", "")).upper()]
        kd_depth_label = "Mean depth across ABL1 exons (panel-site depth unavailable)"
        total_exon_len = sum(int(r.get("length_bp", r.get("length", 0))) for r in abl_exon_rows)
        if total_exon_len > 0:
            avg_exon_cov = sum(
                float(r.get("mean_depth", 0.0)) * int(r.get("length_bp", r.get("length", 0)))
                for r in abl_exon_rows
            ) / total_exon_len
            kd_val = avg_exon_cov
    return kd_val, kd_depth_label


def depth_filter(min_depth_cutoff):
    """A predicate keeping variant records whose depth reaches the cutoff."""
    def _passes_depth(var_record):
        try:
            dp = float(str(var_record.get("Depth", 0)).split(",")[0])
        except (ValueError, TypeError):
            dp = 0.0
        return dp >= min_depth_cutoff

    return _passes_depth


def branford_snv_rows(mutation_rows):
    """The Branford caller's calls as rows of the SNVs and indels table."""
    branford_snvs = []
    for r in mutation_rows:
        st = str(r.get("status", "")).upper()
        if st in ("DETECTED", "SUBCLONAL") or float(r.get("vaf_percent", 0.0) or 0.0) > 0:
            vaf_str = format_vaf(r.get("vaf_percent", ""), scale="percent")
            branford_snvs.append({
                "Caller": "Branford Pileup Caller",
                "Chromosome": str(r.get("chrom", "chr9")),
                "Position": int(r.get("pos", 0)),
                "Reference": str(r.get("ref", "")),
                "Alternate": str(r.get("alt", "")),
                "Filter": "PASS" if st == "DETECTED" else st,
                "Quality": ".",
                "VAF": vaf_str,
                "Depth": r.get("depth", ""),
                "Allele depth": r.get("ad_alt", ""),
                "Gene": "ABL1",
                "Consequence": r.get("aa_change", r.get("mutation", "")),
                "Impact": "",
                "HGVSc": "",
                "HGVSp": r.get("aa_change", ""),
                "Existing variation": r.get("mutation", ""),
                "gnomAD_AF": "",
                # Left empty: this row comes from the Branford caller,
                # not from ClinVar. The caller's own classification and
                # the TKI profile are on the BCR-ABL1 sheet.
                "ClinVar_Significance": "",
                "ClinVar_Disease": "",
                "ClinVar_Review": "",
            })
    return branford_snvs


def bcr_abl_caller_label(mutation_rows, vardictrust_vcf, rindels_vcf, bcftools_vcf, detected_caller):
    """The small-variant callers that ran, as shown on the Overview."""
    active_callers = []
    if mutation_rows:
        active_callers.append("Branford Pileup Caller")
    if vardictrust_vcf and os.path.isfile(vardictrust_vcf):
        active_callers.append("VarDictRust")
    if rindels_vcf and os.path.isfile(rindels_vcf):
        active_callers.append("Rindels")
    if bcftools_vcf and os.path.isfile(bcftools_vcf):
        active_callers.append("bcftools")
    if detected_caller and detected_caller not in active_callers:
        active_callers.insert(0, detected_caller)
    if active_callers:
        return " + ".join(active_callers)
    return "Branford Pileup Caller"


def bcr_abl_overview_rows(fusion_rows, mutation_rows, phasing_rows, all_sites_rows):
    """The BCR-ABL1 block of the Overview: fusion, resistance mutations and phasing."""
    prim_iso = next((r["fusion_isoform"] for r in fusion_rows if r.get("status") == "PRIMARY"), "None detected")
    active_muts = active_resistance_mutations(mutation_rows)
    det_muts = [r["mutation"] for r in active_muts if str(r.get("status", "")).upper() == "DETECTED"]
    subcl_muts = [r["mutation"] for r in active_muts if str(r.get("status", "")).upper() == "SUBCLONAL"]
    unclassified = [r for r in mutation_rows if str(r.get("status", "")).upper() in {"DETECTED", "SUBCLONAL"} and not is_resistance_associated(r)]
    assessment = panel_assessment(all_sites_rows)

    if det_muts:
        mut_summary = ", ".join(det_muts)
        if subcl_muts:
            mut_summary += f" (Subclonal: {', '.join(subcl_muts)})"
        mut_action = "ACTION REQUIRED"
        mut_action_style = 4
    elif subcl_muts:
        mut_summary = f"Subclonal: {', '.join(subcl_muts)}"
        mut_action = "SUBCLONAL"
        mut_action_style = 6
    else:
        mut_summary = "Resistance panel not assessed"
        mut_action = "NOT ASSESSED"
        mut_action_style = 0

    if not det_muts and not subcl_muts and assessment["state"] == "ASSESSED":
        mut_summary, mut_action, mut_action_style = "No resistance-associated variants detected", "PANEL ASSESSED", 5
    elif not det_muts and not subcl_muts and assessment["state"] == "INCOMPLETE":
        mut_summary = f"No resistance-associated variants detected; panel incomplete ({assessment['callable_positions']}/{assessment['positions']} sites callable)"
        mut_action, mut_action_style = "INCOMPLETE", 6
    elif not det_muts and not subcl_muts and assessment["state"] == "COMPLETENESS_UNVERIFIED":
        mut_summary, mut_action, mut_action_style = "No resistance-associated variants detected; panel completeness unverified", "REVIEW", 6
    elif assessment["state"] == "INCOMPLETE":
        mut_summary += f"; panel incomplete ({assessment['callable_positions']}/{assessment['positions']} sites callable)"
    if unclassified:
        names = ", ".join(r.get("mutation", "?") for r in unclassified)
        mut_summary += f" (Unclassified for review: {names})"
    review = review_mutations(mutation_rows)
    if review:
        mut_summary += f" (For review, rare neighbour on the same reads: {describe_review(review)})"
        if not det_muts and not subcl_muts:
            mut_action, mut_action_style = "REVIEW", 6

    phase_summary = summarize_phasing(phasing_rows)
    phase_flag = "REVIEW PHASING" if phasing_rows else "NOT ASSESSED"
    phase_flag_style = 6 if phasing_rows else 0
    if any(str(r.get("phase_state", "")).strip().upper() == "CIS (COMPOUND)" for r in phasing_rows):
        phase_flag = "COMPOUND MUTATION (CIS)"
        phase_flag_style = 4
    elif any(str(r.get("phase_state", "")).strip().upper() == "COEXISTING (COMPOUND + POLYCLONAL)" for r in phasing_rows):
        phase_flag = "COEXISTING PHASE EVIDENCE"
        phase_flag_style = 4
    elif any(str(r.get("phase_state", "")).strip().upper() == "TRANS (POLYCLONAL)" for r in phasing_rows):
        phase_flag = "TRANS PHASE EVIDENCE"
        phase_flag_style = 6

    return [
        [("", 0), ("", 0), ("", 0), ("", 0)],
        [("BCR-ABL1 TARGETED ASSAY SUMMARY", 3), ("", 3), ("", 3), ("", 3)],
        [("Primary Fusion Isoform", 7), ("Major/Minor BCR breakpoint", 0), (prim_iso, 8), ("PASS" if prim_iso != "None detected" else "INFO", 5 if prim_iso != "None detected" else 0)],
        [("Resistance Mutations", 7), ("Branford ABL1 panel", 0), (mut_summary, 4 if det_muts else (6 if subcl_muts or unclassified or review or assessment["state"] != "ASSESSED" else 5)), (mut_action, mut_action_style)],
        [("Compound Phasing Status", 7), ("Single-molecule read phasing", 0), (phase_summary, phase_flag_style), (phase_flag, phase_flag_style)],
    ]
