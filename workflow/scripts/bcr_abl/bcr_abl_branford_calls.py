"""Site decisions of the Branford caller: allele quality, flank screening, linked haplotypes, evaluate_site."""

import math
from typing import Any, Dict, List, Optional, Tuple, Set

from bcr_abl_branford_masks import (
    MaskEntry,
    NO_BASE,
    forgives,
    flank_offsets,
)
from bcr_abl_branford_codons import (
    BASES,
    variant_classification,
)
from bcr_abl_branford_scan import (
    SiteEvidence,
)


def allele_quality(args, ref_fwd, ref_rev, alt_fwd, alt_rev, bq_sum, bq_count, k_clean=0, k_total=0):
    """The same non-SNR quality requirements apply to sites and full haplotypes."""
    count = alt_fwd + alt_rev
    minor = round(min(alt_fwd, alt_rev) / max(count, 1), 3)
    r1 = (alt_fwd + 1) * (ref_rev + 1)
    r2 = (alt_rev + 1) * (ref_fwd + 1)
    sor = round(math.log(max(r1 / r2, r2 / r1)), 2)
    baseq = round(bq_sum / bq_count, 1) if bq_count else 0.0
    clean_percent = round(100 * k_clean / k_total, 1) if k_total else None
    failures = []
    if ref_fwd > 0 and ref_rev > 0 and count >= 20 and minor < args.min_minor_strand_ratio and sor > args.max_sor:
        failures.append(f"STRAND_BIAS(ratio={minor:.3f}<{args.min_minor_strand_ratio:.2f},SOR={sor:.2f}>{args.max_sor:.1f})")
    if baseq < args.min_mean_baseq:
        failures.append(f"LOW_BASEQ({baseq:.1f}<{args.min_mean_baseq:.1f})")
    return {
        "alt_minor_strand_ratio": minor, "sor": sor, "mean_baseq_alt": baseq,
        "kmer_clean_percent": clean_percent if clean_percent is not None else "NA",
    }, failures


def screen_flank_variants(
    args,
    sites: List[Dict[str, Any]],
    evidence: Dict[Tuple[str, int], Dict[str, SiteEvidence]],
    read_sets: Tuple[str, ...],
    reference_flanks: Dict[Tuple[str, int], Tuple[str, str]],
    panel_alleles: Dict[Tuple[str, int], set],
) -> Dict[Tuple[str, int], Dict[str, Dict[str, Any]]]:
    """Substitutions the sample carries beside panel positions (D25, fix 1).

    A base at least --flank-variant-min-af of the gapless reads, with
    --min-alt-reads support and passing the strand and base-quality checks a
    called allele must pass, is a real allele -- a germline SNV on the fusion
    allele, or a change in cis with a panel mutation -- not a context error.
    Panel ALTs are left out: whether they are forgiven depends on whether they
    are called (fix 2). A read whose flank difference at an offset is below
    --min-base-quality (or not ACGT) is neither that allele nor the reference
    there, and leaves that offset's depth and reference strand counts.
    """

    found: Dict[Tuple[str, int], Dict[str, Dict[str, Any]]] = {}
    for key in sorted({(site["chrom"], site["pos"] - 1) for site in sites}):
        groups = evidence.get(key)
        flanks = reference_flanks.get(key)
        if not groups or not flanks:
            continue
        chrom, position = key
        ref_left, ref_right = flanks
        k = len(ref_left)
        reads = {strand: sum(groups[name].flank_reads[strand] for name in read_sets) for strand in ("fwd", "rev")}
        depth = reads["fwd"] + reads["rev"]
        if depth == 0:
            continue
        alt: Dict[Tuple[int, str, str], int] = {}
        alt_bq: Dict[Tuple[int, str], int] = {}
        masked: Dict[Tuple[int, str], int] = {}
        for name in read_sets:
            for item, number in groups[name].flank_alt.items():
                alt[item] = alt.get(item, 0) + number
            for item, total in groups[name].flank_alt_bq.items():
                alt_bq[item] = alt_bq.get(item, 0) + total
            for item, number in groups[name].flank_masked.items():
                masked[item] = masked.get(item, 0) + number
        for offset in flank_offsets(k):
            ref_base = ref_left[offset + k] if offset < 0 else ref_right[offset - 1]
            if ref_base not in BASES:
                continue
            genomic = position + offset
            mismatched = {
                strand: sum(alt.get((offset, base, strand), 0) for base in BASES) + masked.get((offset, strand), 0)
                for strand in ("fwd", "rev")
            }
            callable_depth = depth - masked.get((offset, "fwd"), 0) - masked.get((offset, "rev"), 0)
            if callable_depth <= 0:
                continue
            for base in BASES:
                if base == ref_base or base in panel_alleles.get((chrom, genomic), ()):
                    continue
                alt_fwd, alt_rev = alt.get((offset, base, "fwd"), 0), alt.get((offset, base, "rev"), 0)
                number = alt_fwd + alt_rev
                fraction = number / callable_depth
                if number < args.min_alt_reads or fraction < args.flank_variant_min_af:
                    continue
                _, failures = allele_quality(
                    args, reads["fwd"] - mismatched["fwd"], reads["rev"] - mismatched["rev"],
                    alt_fwd, alt_rev, alt_bq.get((offset, base), 0), number,
                )
                if failures:
                    continue
                previous = found.get((chrom, genomic), {}).get(base)
                if previous is None or fraction > previous["af"]:
                    found.setdefault((chrom, genomic), {})[base] = {
                        "ref": ref_base, "af": fraction, "alt_reads": number, "depth": callable_depth,
                    }
    return found


def flank_allowed(
    chrom: str,
    position: int,
    window: int,
    known: Dict[str, set],
    panel_alleles: Dict[Tuple[str, int], set],
    called: Set[Tuple[str, int, str]],
    sample_variants: Dict[Tuple[str, int], Dict[str, Dict[str, Any]]],
) -> Dict[int, MaskEntry]:
    """Which flank bases are real alleles rather than context errors (D25)."""

    allowed: Dict[int, MaskEntry] = {}
    known_here = known.get(chrom, set())
    for offset in flank_offsets(window):
        genomic = position + offset
        if genomic in known_here:
            allowed[offset] = True
            continue
        bases = {alt for alt in panel_alleles.get((chrom, genomic), ()) if (chrom, genomic, alt) in called}
        bases |= set(sample_variants.get((chrom, genomic), {}))
        allowed[offset] = frozenset(bases)
    return allowed


def describe_forgiven(
    chrom: str,
    position: int,
    allowed: Dict[int, MaskEntry],
    reference_flanks: Dict[Tuple[str, int], Tuple[str, str]],
    sample_variants: Dict[Tuple[str, int], Dict[str, Dict[str, Any]]],
    linked: Optional[Dict[str, Any]] = None,
) -> str:
    """The forgiven flank alleles as 1-based 'pos:REF>ALT(source)', for the audit table."""

    flanks = reference_flanks.get((chrom, position))
    if not flanks:
        return ""
    ref_left, ref_right = flanks
    k = len(ref_left)
    described = []
    for offset in sorted(allowed):
        entry = allowed[offset]
        if not entry:
            continue
        genomic = position + offset
        ref_base = ref_left[offset + k] if offset < 0 else ref_right[offset - 1]
        if entry is True:
            described.append(f"{genomic + 1}:{ref_base}>N(known)")
            continue
        for base in sorted(entry):
            variant = sample_variants.get((chrom, genomic), {}).get(base)
            if variant:
                source = f"sample,{variant['af'] * 100:.2f}%"
            elif linked and linked["offset"] == offset and linked["base"] == base:
                source = f"linked,{linked['af'] * 100:.2f}%"
            else:
                source = "panel"
            described.append(f"{genomic + 1}:{ref_base}>{base}({source})")
    return ",".join(described)


def find_linked_neighbour(
    evidence: List[SiteEvidence],
    alt: str,
    allowed: Dict[int, MaskEntry],
    flanks: Optional[Tuple[str, str]],
) -> Optional[Dict[str, Any]]:
    """The one unforgiven flank allele that the site's ALT reads carry most often.

    Only reads whose single remaining flank difference is that allele count
    for it: they are the site ALT and the neighbour on one molecule, the
    haplotype the linked-neighbour check judges. ``share`` is their fraction of
    all the site's checkable ALT reads -- near 1 when the neighbour sits on the
    same molecules (in cis), near the neighbour's own frequency when the two
    are independent. Only reads whose window is one gapless aligned block
    count for a neighbour: elsewhere a "difference" can be an indel or
    soft-clipped bases seen through read offsets. A neighbouring panel ALT that
    the two-round check did not call is judged like any other neighbour (one
    it called is forgiven already), and a reference base that is not ACGT
    cannot be judged.
    """

    if not flanks:
        return None
    ref_left, ref_right = flanks
    k = len(ref_left)
    checkable = 0
    candidates: Dict[Tuple[int, str], Dict[str, int]] = {}
    for site in evidence:
        for (base, strand, signature, gapless), (number, bq_sum, flank_bq) in site.alleles.items():
            if base != alt or signature is None:
                continue
            checkable += number
            if not gapless:
                continue
            residual = [
                (index, offset, flank_base) for index, (offset, flank_base) in enumerate(signature)
                if not forgives(allowed.get(offset, NO_BASE), flank_base)
            ]
            if len(residual) != 1:
                continue
            index, offset, flank_base = residual[0]
            ref_base = ref_left[offset + k] if offset < 0 else ref_right[offset - 1]
            if flank_base not in BASES or ref_base not in BASES:
                continue
            item = candidates.setdefault((offset, flank_base), {"fwd": 0, "rev": 0, "bq_sum": 0, "flank_bq_sum": 0})
            item[strand] += number
            item["bq_sum"] += bq_sum
            item["flank_bq_sum"] += flank_bq[index]
    if not candidates:
        return None
    (offset, base), item = max(candidates.items(), key=lambda pair: (pair[1]["fwd"] + pair[1]["rev"], pair[0]))
    reads = item["fwd"] + item["rev"]
    return {
        "offset": offset, "base": base,
        "ref": ref_left[offset + k] if offset < 0 else ref_right[offset - 1],
        "fwd": item["fwd"], "rev": item["rev"], "reads": reads,
        "share": reads / checkable if checkable else 0.0,
        "mean_baseq_site": item["bq_sum"] / reads,
        "mean_baseq_neighbour": item["flank_bq_sum"] / reads,
    }


def linked_haplotype_failures(args, candidate: Dict[str, Any], ref_fwd: int, ref_rev: int, mean_baseq_ref: float) -> List[str]:
    """The stricter checks a site ALT plus linked neighbour must pass together.

    A Nanopore basecalling error has two signatures, and a real molecule
    neither: it is strand-specific, and it is called with low confidence.
    The ordinary checks need both a one-sided alt *and* an odds ratio past
    --max-sor before they call strand bias; here either is enough. Base
    quality must be at least --linked-min-relative-baseq of the reference's,
    at the site and at the neighbour. In the dilution series true alleles
    had 0.88-1.05 of the reference's base quality and artefacts a median of
    0.47. The K357E error pair, in all ten libraries: 0.59-0.71, and at most
    1 % of its reads on the forward strand, which carries ~75 % of the
    reference's.
    """

    failures = []
    fwd, rev = candidate["fwd"], candidate["rev"]
    reads = fwd + rev
    minor = min(fwd, rev) / reads if reads else 0.0
    r1 = (fwd + 1) * (ref_rev + 1)
    r2 = (rev + 1) * (ref_fwd + 1)
    sor = math.log(max(r1 / r2, r2 / r1))
    candidate["sor"] = round(sor, 2)
    if sor > args.max_sor or (reads >= 20 and minor < args.min_minor_strand_ratio):
        failures.append(f"STRAND(minor={minor:.2f},SOR={sor:.2f})")
    floor = args.linked_min_relative_baseq * mean_baseq_ref
    weakest = min(candidate["mean_baseq_site"], candidate["mean_baseq_neighbour"])
    if weakest < floor:
        failures.append(
            f"BASEQ(site={candidate['mean_baseq_site']:.1f},neighbour={candidate['mean_baseq_neighbour']:.1f}"
            f"<{args.linked_min_relative_baseq:g}x{mean_baseq_ref:.1f})"
        )
    return failures


def describe_linked(position: int, candidate: Optional[Dict[str, Any]]) -> str:
    """The linked-neighbour audit: allele, support, and what became of it."""

    if not candidate:
        return ""
    text = (
        f"{position + candidate['offset'] + 1}:{candidate['ref']}>{candidate['base']} "
        f"reads={candidate['reads']} share={candidate['share']:.2f} "
        f"bq_site={candidate['mean_baseq_site']:.1f} bq_neighbour={candidate['mean_baseq_neighbour']:.1f}"
    )
    if "sor" in candidate:
        text += f" sor={candidate['sor']:.2f}"
    return f"{text} {candidate['outcome']}"


def evaluate_site(
    args,
    site: Dict[str, Any],
    counts: Dict[str, Any],
    panel_alts_by_pos: Dict[Tuple[str, int], set],
    tki_profiles: Dict[str, Dict[str, str]],
    panel_sites_expected: int,
) -> Dict[str, Any]:
    """Status, filters and annotation of one panel allele from its counts."""

    pos = site["pos"]
    ref = site["ref"]
    alt = site["alt"]
    short_mut = site["short_mutation"]

    per_base = {b: counts.get(f"{b}_fwd", 0) + counts.get(f"{b}_rev", 0) for b in BASES}
    depth = sum(per_base.values())

    ad_ref = per_base.get(ref, 0)
    ad_alt = per_base.get(alt, 0)
    vaf = (ad_alt / depth) if depth > 0 else 0.0

    unfiltered = counts.get("unfiltered", {})
    depth_unfiltered = sum(unfiltered.values())
    ad_alt_unfiltered = unfiltered.get(alt, 0)
    vaf_unfiltered = (
        (ad_alt_unfiltered / depth_unfiltered) if depth_unfiltered > 0 else 0.0
    )

    ad_ref_fwd = counts.get(f"{ref}_fwd", 0)
    ad_ref_rev = counts.get(f"{ref}_rev", 0)
    ad_alt_fwd = counts.get(f"{alt}_fwd", 0)
    ad_alt_rev = counts.get(f"{alt}_rev", 0)

    quality_by_base = {
        b: allele_quality(
            args, ad_ref_fwd, ad_ref_rev,
            counts.get(f"{b}_fwd", 0), counts.get(f"{b}_rev", 0),
            counts.get("base_qual_sum", {}).get(b, 0),
            counts.get("base_qual_count", {}).get(b, 0),
            counts.get("kmer_clean_count", {}).get(b, 0),
            counts.get("kmer_total_count", {}).get(b, 0),
        ) for b in BASES
    }
    quality, quality_failures = quality_by_base[alt]
    bq_sum_ref = counts.get("base_qual_sum", {}).get(ref, 0)
    bq_cnt_ref = counts.get("base_qual_count", {}).get(ref, 0)
    mean_baseq_ref = round(bq_sum_ref / bq_cnt_ref, 1) if bq_cnt_ref else 0.0

    # A panel ALT is a credible independent allele only if it has the
    # ordinary minimum support/frequency, passes quality checks, and dominates the weakest
    # observed non-reference base by the configured SNR. Without this
    # gate, a balanced three-base error spectrum makes every panel ALT
    # exempt itself from the local noise estimate.
    candidate_panel_alts = panel_alts_by_pos.get((site["chrom"], pos), set())
    nonref_floor = min((per_base[b] for b in BASES if b != ref), default=0)
    credible_panel_alts = {
        b for b in candidate_panel_alts
        if b != ref and per_base[b] >= args.min_alt_reads
        and depth > 0 and (per_base[b] / depth) >= args.subclonal_af
        and per_base[b] >= args.min_snr * max(nonref_floor, 1)
        and not quality_by_base[b][1]
    }
    other_bases = {
        b: per_base[b] for b in BASES
        if b != ref and b != alt and b not in credible_panel_alts
    }
    ad_other = sum(other_bases.values())
    ad_other_max = max(other_bases.values()) if other_bases else 0
    vaf_other_percent = round((ad_other / depth) * 100.0, 3) if depth > 0 else 0.0
    other_bases_str = ",".join(f"{b}:{c}" for b, c in sorted(other_bases.items()))

    # Signal-to-Noise Ratio (SNR)
    if ad_other_max == 0:
        snr = float(ad_alt) if ad_alt > 0 else 0.0
    else:
        snr = round(ad_alt / max(ad_other_max, 1), 2)

    # Quality filtering and status classification
    if depth < args.min_depth:
        status = "LOW_DEPTH"
        filter_reason = f"DEPTH<{args.min_depth}"
    elif ad_alt < args.min_alt_reads:
        status = "WILDTYPE"
        filter_reason = "NO_ALT"
    else:
        fails = []
        if snr < args.min_snr:
            fails.append(f"LOW_SNR({snr:.1f}x<{args.min_snr:.1f}x)")
        fails.extend(quality_failures)

        if fails:
            status = "ARTIFACT"
            filter_reason = ";".join(fails)
        elif vaf >= args.min_af:
            status = "DETECTED"
            filter_reason = "PASS"
        elif vaf >= args.subclonal_af:
            status = "SUBCLONAL"
            filter_reason = "PASS"
        else:
            status = "WILDTYPE"
            filter_reason = "LOW_AF"

    tki_info = tki_profiles.get(short_mut, {})
    consequence, resistance_class = variant_classification(short_mut, tki_info)

    return {
        "record_type": "SITE_AUDIT",
        "panel_sites_expected": panel_sites_expected,
        "sample": args.sample,
        "chrom": site["chrom"],
        "pos": pos,
        "ref": ref,
        "alt": alt,
        "mutation": short_mut,
        "aa_change": site["aa_change"],
        "consequence": consequence,
        "resistance_class": resistance_class,
        "codon_context_status": "SINGLE_SITE_ANNOTATION",
        "name": site["name"],
        "depth": depth,
        "ad_ref": ad_ref,
        "ad_alt": ad_alt,
        "vaf_percent": round(vaf * 100.0, 3),
        "count_A": per_base.get("A", 0),
        "count_C": per_base.get("C", 0),
        "count_G": per_base.get("G", 0),
        "count_T": per_base.get("T", 0),
        "pct_A": round((per_base.get("A", 0) / depth * 100.0), 3) if depth > 0 else 0.0,
        "pct_C": round((per_base.get("C", 0) / depth * 100.0), 3) if depth > 0 else 0.0,
        "pct_G": round((per_base.get("G", 0) / depth * 100.0), 3) if depth > 0 else 0.0,
        "pct_T": round((per_base.get("T", 0) / depth * 100.0), 3) if depth > 0 else 0.0,
        "depth_unfiltered": depth_unfiltered,
        "ad_alt_unfiltered": ad_alt_unfiltered,
        "vaf_unfiltered_percent": round(vaf_unfiltered * 100.0, 3),
        "status": status,
        "filter_reason": filter_reason,
        "snr": snr,
        "ad_other": ad_other,
        "vaf_other_percent": vaf_other_percent,
        "other_bases": other_bases_str,
        "credible_panel_alt_competitors": ",".join(sorted(credible_panel_alts - {alt})),
        "alt_minor_strand_ratio": quality["alt_minor_strand_ratio"],
        "sor": quality["sor"],
        "mean_baseq_ref": mean_baseq_ref,
        "mean_baseq_alt": quality["mean_baseq_alt"],
        "kmer_clean_percent": quality["kmer_clean_percent"],
        "imatinib": tki_info.get("Imatinib", "Unknown"),
        "dasatinib": tki_info.get("Dasatinib", "Unknown"),
        "nilotinib": tki_info.get("Nilotinib", "Unknown"),
        "bosutinib": tki_info.get("Bosutinib", "Unknown"),
        "ponatinib": tki_info.get("Ponatinib", "Unknown"),
        "asciminib": tki_info.get("Asciminib", "Unknown"),
        "ad_ref_fwd": ad_ref_fwd,
        "ad_ref_rev": ad_ref_rev,
        "ad_alt_fwd": ad_alt_fwd,
        "ad_alt_rev": ad_alt_rev,
        "n_refskip": counts.get("refskip", 0),
        "n_deletion": counts.get("deletion", 0),
        "n_insertion": counts.get("insertion", 0),
        "depth_context_excluded": sum(counts.get("context_excluded", {}).values()),
        "ad_alt_context_excluded": counts.get("context_excluded", {}).get(alt, 0),
    }
