"""Codon resolution for the Branford caller.

Two variant positions in one codon -- two called panel positions, or a called
panel position and a sample variant or accepted linked neighbour beside it --
make the individual BED amino-acid annotations marginal statements that may not
describe the observed haplotype.  ``resolve_codons`` replaces those mutation
rows with read-supported codon haplotypes when a trustworthy reference codon is
available, and keeps the evidence as unresolved records when it is not.  The
complete nucleotide-level table (the all-sites records) stays intact.
"""

from typing import Any, Dict, Tuple

import pysam

from bcr_abl_branford_codons import (
    AA3_TO_AA1,
    BASES,
    CODON_TABLE,
    codon_groups,
    infer_codon_genomic_positions,
    unresolved_codon_records,
    variant_classification,
)
from bcr_abl_branford_masks import masks_from_offsets
from bcr_abl_branford_scan import collect_codon_haplotypes
from bcr_abl_branford_calls import allele_quality, flank_allowed
from bcr_abl_branford_panel import resolve_contig


def resolve_codons(run, all_results, detected_mutations, linked_alleles):
    """Settle every codon with two or more variant positions; returns the mutations table rows.

    ``all_results`` is updated in place (``codon_context_status`` and, for
    codons that need their context, ``resistance_class``).
    """
    codon_variants: Dict[Tuple[str, int], Dict[str, Dict[str, Any]]] = {
        key: dict(bases) for key, bases in run.sample_variants.items()
    }
    for key, bases in linked_alleles.items():
        codon_variants.setdefault(key, {}).update(bases)
    called_alleles = {
        (r["chrom"], r["pos"] - 1, r["alt"]) for r in all_results
        if r["status"] in ("DETECTED", "SUBCLONAL")
    }
    detected_positions = {(chrom, position + 1) for chrom, position, _ in called_alleles}
    for (_, codon_number), group in codon_groups(run.sites).items():
        detected_group_positions = sorted({
            s["pos"] for s in group if (s["chrom"], s["pos"]) in detected_positions
        })
        if not detected_group_positions:
            continue
        genomic = infer_codon_genomic_positions(group)
        codon_chrom = group[0]["chrom"]
        variant_positions = {p - 1 for p in detected_group_positions}
        if genomic:
            variant_positions |= {p for p in genomic[1] if codon_variants.get((codon_chrom, p))}
        if len(variant_positions) < 2:
            continue
        group_pos = {(s["chrom"], s["pos"]) for s in group if s["pos"] in detected_group_positions}
        for raw in all_results:
            if (raw["chrom"], raw["pos"]) in group_pos:
                raw["codon_context_status"] = "CODON_CONTEXT_REQUIRED"
                raw["resistance_class"] = "UNCLASSIFIED"

        detected_mutations = _resolve_group(
            run, codon_number, group, genomic, group_pos, codon_variants, called_alleles,
            all_results, detected_mutations,
        )
    return detected_mutations


def _without_site_rows(detected_mutations, group_pos):
    """The mutation rows minus the single-site rows of the positions in the codon."""
    return [r for r in detected_mutations if not (r.get("record_type") in {"SITE_AUDIT", "SITE_VARIANT"} and (r["chrom"], r["pos"]) in group_pos)]


def _reference_codon(run, group, genomic):
    """The reference codon read from the FASTA, or None; and the FASTA's name for the contig.

    Raises when the BED's reference base disagrees with the reconstructed codon.
    """
    args = run.args
    reference_codon = None
    fasta_contig = group[0]["chrom"]
    if genomic and args.reference_fasta:
        codon_chrom, codon_positions = genomic
        if fasta_contig not in run.fasta_refs:
            fasta_contig = codon_chrom[3:] if codon_chrom.startswith("chr") else f"chr{codon_chrom}"
        if fasta_contig in run.fasta_refs:
            with pysam.FastaFile(str(args.reference_fasta)) as fasta:
                reference_codon = "".join(fasta.fetch(fasta_contig, p, p + 1).upper() for p in codon_positions)
            if len(reference_codon) != 3 or any(b not in BASES for b in reference_codon):
                reference_codon = None
            for s in group:
                c_index = (s["cdna_pos"] - 1) % 3
                if reference_codon and reference_codon[c_index] != s["ref"]:
                    raise ValueError(
                        f"BED REF disagrees with reconstructed codon at {s['chrom']}:{s['pos']}"
                    )
    return reference_codon, fasta_contig


def _reference_context(run, codon_chrom, codon_positions, fasta_contig, codon_variants, called_alleles):
    """The reference bases flanking the codon and the masks of flank alleles allowed there, or None."""
    args = run.args
    kw = run.kw
    reference_context = None
    with pysam.FastaFile(str(args.reference_fasta)) as fasta:
        first, last = min(codon_positions), max(codon_positions)
        if first >= kw and last + 1 + kw <= fasta.get_reference_length(fasta_contig):
            left_mask, _ = masks_from_offsets(flank_allowed(
                codon_chrom, first, kw, run.known_positions, run.panel_alleles, called_alleles, codon_variants), kw)
            _, right_mask = masks_from_offsets(flank_allowed(
                codon_chrom, last, kw, run.known_positions, run.panel_alleles, called_alleles, codon_variants), kw)
            reference_context = (
                fasta.fetch(fasta_contig, first - kw, first).upper(),
                fasta.fetch(fasta_contig, last + 1, last + 1 + kw).upper(),
                left_mask, right_mask,
            )
    return reference_context


def _state_counts(hap_counts):
    """Read counts per observed codon, split by strand, with base-quality and flank-cleanliness totals."""
    state_counts: Dict[str, Dict[str, int]] = {}
    for (codon, reverse), values in hap_counts.items():
        state_counts.setdefault(codon, {"fwd": 0, "rev": 0, "bq_sum": 0, "kmer_total": 0, "kmer_clean": 0, "excluded": 0})
        strand = "rev" if reverse else "fwd"
        state_counts[codon][strand] += values["count"]
        state_counts[codon]["bq_sum"] += values["bq_sum"]
        state_counts[codon]["kmer_total"] += values["kmer_total"]
        state_counts[codon]["kmer_clean"] += values["kmer_clean"]
        state_counts[codon]["excluded"] += values.get("excluded", 0)
    return state_counts


def _unresolved_reason(args, group, group_pos, all_results, state_counts, codon_depth):
    """Why the codon cannot be resolved from complete reads, or None."""
    if codon_depth < args.min_depth:
        return f"LOW_CODON_DEPTH({codon_depth}<{args.min_depth})"
    for site in group:
        if not any(r["pos"] == site["pos"] and r["alt"] == site["alt"] and
                   r["status"] in ("DETECTED", "SUBCLONAL") for r in all_results
                   if (r["chrom"], r["pos"]) in group_pos):
            continue
        index = (site["cdna_pos"] - 1) % 3
        support = sum(v["fwd"] + v["rev"] for c, v in state_counts.items() if c[index] == site["alt"])
        if support < args.min_alt_reads:
            return "INSUFFICIENT_CODON_ALT_SUPPORT"
    return None


def _resolve_group(run, codon_number, group, genomic, group_pos, codon_variants, called_alleles,
                   all_results, detected_mutations):
    """One codon: reference, reads, haplotypes.  Returns the mutations table rows."""
    args = run.args
    codon_chrom = group[0]["chrom"]

    reference_codon, fasta_contig = _reference_codon(run, group, genomic)
    if not genomic or not reference_codon:
        detected_mutations.extend(unresolved_codon_records(
            all_results, group_pos, "CODON_CONTEXT_UNRESOLVED"
        ))
        return _without_site_rows(detected_mutations, group_pos)
    codon_chrom, codon_positions = genomic

    reference_context = _reference_context(
        run, codon_chrom, codon_positions, fasta_contig, codon_variants, called_alleles
    )
    codon_start = min(codon_positions) + 1
    bam_chrom = resolve_contig(codon_chrom, run.bam_contigs)
    if bam_chrom not in run.bam_contigs:
        hap_counts = {}
    else:
        hap_counts = collect_codon_haplotypes(
            run.bam, bam_chrom, codon_positions, args.min_base_quality, args.min_mapping_quality,
            read_filter=run.read_filter, reference_context=reference_context,
            fusion_region=run.fusion_region, fusion_only=args.fusion_reads_only,
        )
    state_counts = _state_counts(hap_counts)
    codon_depth = sum(v["fwd"] + v["rev"] for v in state_counts.values())
    codon_excluded = sum(v["excluded"] for v in state_counts.values())
    unresolved_reason = _unresolved_reason(args, group, group_pos, all_results, state_counts, codon_depth)
    if unresolved_reason:
        detected_mutations = [r for r in detected_mutations if not (
            r.get("record_type") == "SITE_VARIANT" and (r["chrom"], r["pos"]) in group_pos
        )]
        detected_mutations.extend(unresolved_codon_records(all_results, group_pos, unresolved_reason))
        return detected_mutations

    records, passing_haplotypes = _call_haplotypes(
        run, codon_number, codon_chrom, codon_start, codon_positions, reference_codon,
        state_counts, codon_depth, codon_excluded, called_alleles, codon_variants,
    )
    detected_mutations.extend(records)
    detected_mutations = _without_site_rows(detected_mutations, group_pos)
    for raw in all_results:
        if (raw["chrom"], raw["pos"]) in group_pos:
            raw["codon_context_status"] = "RESOLVED" if passing_haplotypes else "CODON_QC_FAILED"
    return detected_mutations


def _haplotype_status(args, codon_depth, alt_count, snr, quality_failures, af):
    if codon_depth < args.min_depth:
        return "LOW_DEPTH", f"DEPTH<{args.min_depth}"
    elif alt_count < args.min_alt_reads:
        return "WILDTYPE", "NO_ALT"
    elif snr < args.min_snr or quality_failures:
        failures = ([f"LOW_SNR({snr:.1f}x<{args.min_snr:.1f}x)"] if snr < args.min_snr else [])
        return "ARTIFACT", ";".join(failures + quality_failures)
    elif af >= args.min_af:
        return "DETECTED", "PASS"
    elif af >= args.subclonal_af:
        return "SUBCLONAL", "PASS"
    return "WILDTYPE", "LOW_AF"


def _call_haplotypes(run, codon_number, codon_chrom, codon_start, codon_positions, reference_codon,
                     state_counts, codon_depth, codon_excluded, called_alleles, codon_variants):
    """Call each reportable codon haplotype.

    Returns the records for the mutations table and how many haplotypes passed.
    """
    args = run.args
    tki_profiles = run.tki_profiles
    records = []

    # Fix 3: a haplotype is made of accepted alleles or it is noise.
    # Accepted at each codon base: the panel ALTs the site calls
    # accepted there, and sample variants and accepted linked
    # neighbours from the flank check.
    panel_called = [
        {alt for chrom, position, alt in called_alleles if chrom == codon_chrom and position == p}
        for p in codon_positions
    ]
    accepted = [
        panel_called[i] | set(codon_variants.get((codon_chrom, p), {}))
        for i, p in enumerate(codon_positions)
    ]

    def haplotype_kind(codon: str) -> str:
        differences = [i for i in range(3) if codon[i] != reference_codon[i]]
        if not all(codon[i] in accepted[i] for i in differences):
            return "noise"
        if any(codon[i] in panel_called[i] for i in differences):
            return "reportable"
        return "background"

    ref_values = state_counts.get(reference_codon, {"fwd": 0, "rev": 0, "bq_sum": 0})
    ref_count = ref_values["fwd"] + ref_values["rev"]
    codon_quality = {
        c: allele_quality(args, ref_values["fwd"], ref_values["rev"], v["fwd"], v["rev"],
                          v["bq_sum"], v["fwd"] + v["rev"], v["kmer_clean"], v["kmer_total"])
        for c, v in state_counts.items()
    }
    nonref_codon_counts = {c: v["fwd"] + v["rev"] for c, v in state_counts.items() if c != reference_codon}
    credible_codon_haplotypes = {
        c for c, count in nonref_codon_counts.items()
        if haplotype_kind(c) != "noise"
        and count >= args.min_alt_reads and count / codon_depth >= args.subclonal_af
        and not codon_quality[c][1]
    }
    passing_haplotypes = 0
    ref_aa = CODON_TABLE.get(reference_codon)
    for alternate_codon, values in state_counts.items():
        if alternate_codon == reference_codon or haplotype_kind(alternate_codon) != "reportable":
            continue
        alt_count = values["fwd"] + values["rev"]
        if not alt_count:
            continue
        alt_aa = CODON_TABLE.get(alternate_codon)
        aa_mut = f"{ref_aa}{codon_number + 1}{alt_aa}" if ref_aa and alt_aa else ""
        aa_change = f"p.{next((k for k,v in AA3_TO_AA1.items() if v == ref_aa), ref_aa)}{codon_number + 1}{next((k for k,v in AA3_TO_AA1.items() if v == alt_aa), alt_aa)}" if aa_mut else ""
        profile = tki_profiles.get(aa_mut, {})
        consequence, resistance_class = variant_classification(aa_mut, profile)
        quality, quality_failures = codon_quality[alternate_codon]
        other_codon_alt = max(
            (count for c, count in nonref_codon_counts.items()
             if c != alternate_codon and c not in credible_codon_haplotypes),
            default=0,
        )
        snr = round(alt_count / max(other_codon_alt, 1), 2)
        af = alt_count / codon_depth if codon_depth else 0.0
        hap_status, hap_reason = _haplotype_status(args, codon_depth, alt_count, snr, quality_failures, af)
        record = {
            "record_type": "CODON_HAPLOTYPE", "panel_sites_expected": run.panel_sites_expected,
            "sample": args.sample, "chrom": codon_chrom, "pos": codon_start,
            "ref": reference_codon, "alt": alternate_codon, "mutation": aa_mut,
            "aa_change": aa_change, "name": f"NM_005157.6:c.({codon_number * 3 + 1}_{codon_number * 3 + 3}{reference_codon}>{alternate_codon})",
            "depth": codon_depth, "ad_ref": state_counts.get(reference_codon, {}).get("fwd", 0) + state_counts.get(reference_codon, {}).get("rev", 0),
            "ad_alt": alt_count, "vaf_percent": round(af * 100, 3), "depth_unfiltered": codon_depth,
            "ad_alt_unfiltered": alt_count, "vaf_unfiltered_percent": round(af * 100, 3),
            "status": hap_status, "filter_reason": hap_reason, "snr": snr, "ad_other": other_codon_alt,
            "vaf_other_percent": round(other_codon_alt / codon_depth * 100, 3) if codon_depth else 0,
            "other_bases": "", "credible_panel_alt_competitors": "", **quality,
            "mean_baseq_ref": round(ref_values["bq_sum"] / ref_count, 1) if ref_count else "NA",
            "consequence": consequence, "resistance_class": resistance_class,
            "codon_context_status": "RESOLVED", "imatinib": profile.get("Imatinib", "Unknown"),
            "dasatinib": profile.get("Dasatinib", "Unknown"), "nilotinib": profile.get("Nilotinib", "Unknown"),
            "bosutinib": profile.get("Bosutinib", "Unknown"), "ponatinib": profile.get("Ponatinib", "Unknown"),
            "asciminib": profile.get("Asciminib", "Unknown"), "ad_ref_fwd": state_counts.get(reference_codon, {}).get("fwd", 0),
            "ad_ref_rev": state_counts.get(reference_codon, {}).get("rev", 0), "ad_alt_fwd": values["fwd"],
            "ad_alt_rev": values["rev"], "n_refskip": "NA", "n_deletion": "NA", "n_insertion": "NA",
            "depth_context_excluded": codon_excluded, "ad_alt_context_excluded": values["excluded"],
            "flank_alleles_forgiven": "",
            "depth_fusion": "NA", "ad_alt_fusion": "NA", "vaf_fusion_percent": "NA",
            "depth_nonfusion": "NA", "ad_alt_nonfusion": "NA", "vaf_nonfusion_percent": "NA",
        }
        if hap_status in ("DETECTED", "SUBCLONAL"):
            passing_haplotypes += 1
        if hap_status in ("DETECTED", "SUBCLONAL") or (args.include_artifacts and hap_status == "ARTIFACT"):
            records.append(record)
    return records, passing_haplotypes
