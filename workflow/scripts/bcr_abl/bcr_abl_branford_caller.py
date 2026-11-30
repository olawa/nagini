#!/usr/bin/env python3
"""Force-call BCR-ABL1 kinase domain resistance mutations (Branford panel).

High-depth base counting at the Branford ABL1 kinase-domain positions, from
one pass over the reads (a CIGAR walk per read, not a pileup), excluding
reference skips (introns in cDNA spliced alignments), computing VAFs and
annotating TKI resistance profiles.

Every interrogated position is written to the all-sites TSV with its status and
filter_reason, so the output answers "was T315I excluded?" and not only "was
T315I found?". The mutations TSV and VCF retain detected/subclonal evidence,
REVIEW sites and explicitly unresolved codons; REVIEW and unresolved VCF
records have a named filter and a missing genotype. --include-artifacts also
retains failed calls.

Artifact filters, and what each one can and cannot see
-----------------------------------------------------
At ~46 000x, Nanopore's substitution noise puts hundreds of alternate reads on
every position, so a bare VAF threshold calls noise. The filters below narrow
that, but they are not a substitute for a per-position error baseline built
from negative samples.

SNR (--min-snr)
    ad_alt divided by the largest observed non-candidate base count. Other
    panel substitutions are exempted only when they have independent support
    and exceed the weakest observed non-reference base by --min-snr, and pass
    the base-quality, strand-bias, and context checks. This
    keeps a balanced spectrum across all three alternatives conservative.
    Catches noise that spreads evenly across the remaining substitutions.
    It is blind to the opposite and more common case: a context-specific
    Nanopore error produces the same substitution every time, leaving the other
    two bases clean, which yields a *high* SNR. At 46 000x a recurrent 1.4 %
    error scores SNR 25.8x against a true 1.4 % subclone's 29.3x -- the two are
    not separable by this statistic. Only a background panel separates them.

STRAND_BIAS (--min-minor-strand-ratio, --max-sor)
    Requires both a one-sided alt distribution and a departure from the
    reference's own strand balance. Requiring both matters on amplicons: when
    the whole amplicon is strand-skewed the reference is one-sided too, and a
    real variant inherits that skew without being an artifact.

READ QUALITY (--min-read-qs)
    Drops whole reads whose mean quality (the qs value) is below the cut-off,
    before any counting. Off by default. It applies to the aligned reads, so a
    stricter value than the pre-alignment filter can be tried without aligning
    again; reads the pre-alignment filter removed cannot be brought back.

LOW_BASEQ (--min-base-quality, --min-mean-baseq)
    --min-base-quality drops individual base calls during the pileup, so it
    also changes the depth that VAF is computed against. depth_unfiltered and
    ad_alt_unfiltered are reported alongside, so a downstream comparison can
    use counts that do not depend on this setting.

FLANKING CONTEXT (--kmer-window)
    With --reference-fasta, a read whose bases within --kmer-window of the site
    differ from the reference is not counted at all -- not for the reference,
    not for any alternate. Such reads are what a context error looks like, and
    excluding them from both sides keeps the VAF unbiased: true alternate reads
    carry random flank errors as often as reference reads do. They are reported
    as depth_context_excluded / ad_alt_context_excluded, and kmer_clean_percent
    still shows how clean the alternate reads were before exclusion.

    This replaced rejecting a whole call when under 60 % of its alternate reads
    were clean (DIRTY_CONTEXT, --min-kmer-rate). K357E (c.1069A>G) shows why:
    on the reverse strand the G of AAG|AAAAA is read one base late, giving a
    G>A + A>G pair at 0.2-0.3 % in every sample. A true 0.3 % subclone there
    would have had about half its alternate reads dirty and been rejected;
    counting only clean reads keeps the subclone and drops the artefact.

    A flank base that is a real allele is not a context error, and three kinds
    are forgiven -- each only as the specific base, never "any base at that
    position" (D25):

    * another panel position's ALT, when that ALT is itself called in the
      sample. 38 of the 52 Branford positions sit within 3 bp of another one,
      so a compound mutation in cis would otherwise discard its own reads.
      Which ALTs are called is settled in two rounds: a provisional one that
      forgives every panel ALT, then the final one that forgives only those
      the provisional round called. Noise at a neighbouring panel position
      therefore still makes a read dirty.
    * a substitution the sample carries beside the site
      (--flank-variant-min-af, default 1 %, on both strands, with the
      ordinary base-quality check). A germline SNV next to a panel position
      used to make every read dirty (LOW_DEPTH), and a non-panel change in cis
      with a panel mutation hid the mutation. These are listed in the
      flank_alleles_forgiven column and the file header. Only reads whose
      flank is one gapless aligned block are used to find them, so a
      homopolymer indel cannot pose as a substitution.
    * any base at a --known-variants position.

    Below --flank-variant-min-af a neighbour can still be real: a subclone
    carrying a panel mutation and a second change within 3 bp has both at the
    subclone's VAF, so at 0.2-1 % every ALT read was excluded and the site
    read WILDTYPE (T315M as ACT>ATG, for one). Lowering the threshold is not
    the answer -- at 0.2 % in the dilution series the K357E error pair
    (c.1068G>A + c.1069A>G, same reads) was called SUBCLONAL in two
    libraries. Instead, a neighbour that at least --linked-min-share of the
    site's ALT reads carry is judged together with the ALT, as one molecule,
    by stricter checks than a single allele gets (linked_haplotype_failures):
    the pair's strands must not depart from the reference's (SOR alone, or a
    one-sided minor strand alone, is enough to fail), and both bases need
    --linked-min-relative-baseq of the reference's base quality. A
    basecalling error fails both; a real molecule passes both. Only reads
    whose window is one gapless aligned block count for the pair -- through
    an indel or a soft-clip, read offsets show "differences" that are not
    substitutions -- and a neighbouring panel ALT the two-round check did not
    call is judged like any other neighbour.
    * both pass: the neighbour is forgiven for this site, as
      "(linked,AF)" in flank_alleles_forgiven, and the codon check treats it
      as an accepted allele.
    * exactly one fails: status REVIEW (filter LINKED_NEIGHBOUR_REVIEW),
      counted as if forgiven so the reviewer sees the would-be VAF, and kept
      in the mutations TSV and the VCF (FILTER=REVIEW, no genotype). When the
      neighbour is in the site's codon the row to review is that codon
      (T315M as ACT>ATG, not T315I); the all-sites row stays the panel
      allele's, marked LINKED_NEIGHBOUR_IN_CODON.
    * both fail, or the pair fails the ordinary checks: nothing changes.
    The linked_neighbour column records each candidate and its outcome.

FUSION READS (--fusion-region, --fusion-reads-only)
    A read is a BCR::ABL1 read when it also aligns in the fusion-partner region
    (its SA tag, i.e. the BCR part). With --fusion-reads-only only those reads
    are counted; resistance mutations matter only in the fusion. Reads without
    a BCR part are 4-7 % of kinase-domain reads per library in the dilution
    series (3-11 % per position) and carry the true variants at about the same
    VAF, but E499E stood at 2.9 % in them against 0.15 % in fusion reads: they
    include ABL1 molecules that are not BCR::ABL1.
    Both read sets are reported separately (*_fusion, *_nonfusion columns)
    whatever the setting.

CODONS
    Two variant positions in one codon (two called panel positions, or a called
    panel position and a sample variant or accepted linked neighbour from the
    flank check) make the single-site annotations unreliable, and the codon is
    read as whole haplotypes.
    A haplotype is credible, and can be reported, only when every base that
    differs from the reference is an allele the site calls accepted (a called
    panel ALT, a sample variant or an accepted linked neighbour), and it is
    reported only when at least one
    of them is a called panel ALT. Errors at the codon's other bases are noise,
    as at single sites; before D25 they formed reportable haplotypes of their
    own that were also exempt from the noise estimate.

Thresholds are conventional starting points, not values derived from these
data. Calibrate them against the per-position background once it exists.
"""


import argparse
import bisect
import shlex
import math
import os
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Set

import pysam

from bcr_abl_annotations import load_features, load_tki_profiles
from bcr_abl_read_quality import ReadQualityFilter

# These now live in sibling modules; they are imported back so that the tests and the other scripts
# can keep using them as bcr_abl_branford_caller.<name>.
from bcr_abl_branford_codons import (
    BASES,
    AA3_TO_AA1,
    CODON_TABLE,
    CDNA_RE,
    short_aa_notation,
    variant_classification,
    codon_groups,
    infer_codon_genomic_positions,
    unresolved_codon_records,
    tki_columns,
    review_codon_record,
)
from bcr_abl_branford_masks import (
    MaskEntry,
    NO_BASE,
    forgives,
    context_is_clean,
    flank_offsets,
    masks_from_offsets,
    offsets_from_masks,
    merge_allowed,
)
from bcr_abl_branford_scan import (
    collect_codon_haplotypes,
    _indel_or_skip_spans_interval,
    FUSION,
    NONFUSION,
    parse_region,
    is_fusion_read,
    SiteEvidence,
    empty_counts,
    cigar_events,
    scan_positions,
    materialise_counts,
    count_positions_batch,
)
from bcr_abl_branford_calls import (
    allele_quality,
    screen_flank_variants,
    flank_allowed,
    describe_forgiven,
    find_linked_neighbour,
    linked_haplotype_failures,
    describe_linked,
    evaluate_site,
)


def parse_args(argv=None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam", required=True, type=Path, help="Input aligned BAM file")
    parser.add_argument("--bed", required=True, type=Path, help="Branford positions BED file")
    parser.add_argument("--sample", required=True, help="Sample identifier")
    parser.add_argument("--output-all", required=True, type=Path, help="Output TSV with all interrogated sites")
    parser.add_argument("--output-mutations", required=True, type=Path, help="Output TSV with detected mutations")
    parser.add_argument("--output-vcf", type=Path, default=None, help="Optional output VCF file")
    parser.add_argument("--features-json", type=Path, default=None, help="Optional BCR-ABL features JSON database")
    parser.add_argument("--reference-fasta", type=Path, default=None, help="Optional reference FASTA for k-mer validation")
    parser.add_argument("--min-af", type=float, default=0.01, help="Minimum AF threshold for mutation calling (default 0.01 / 1 percent)")
    parser.add_argument("--subclonal-af", type=float, default=0.002, help="Subclonal AF threshold (default 0.002 / 0.2 percent)")
    parser.add_argument("--min-depth", type=int, default=50, help="Minimum total coverage depth (default 50)")
    parser.add_argument("--min-alt-reads", type=int, default=5, help="Minimum alternate supporting reads (default 5)")
    parser.add_argument("--max-depth", type=int, default=1_000_000, help="No longer used: reads are scanned once rather than piled up, so there is no depth cap. Accepted so existing invocations keep working.")
    parser.add_argument("--min-base-quality", type=int, default=12, help="Minimum base quality (default 12)")
    parser.add_argument("--min-mapping-quality", type=int, default=1, help="Minimum mapping quality (default 1)")
    parser.add_argument("--min-read-qs", type=float, default=0.0, help="Minimum mean read quality (the qs value), applied to the aligned reads; 0 is off (default 0). Reads below the pre-alignment filter are already gone, so this can only be stricter.")
    parser.add_argument("--min-snr", type=float, default=3.0, help="Minimum signal-to-noise ratio; supported panel competitors are exempt only if they exceed the weakest non-reference base by this ratio (default 3.0)")
    parser.add_argument("--min-minor-strand-ratio", type=float, default=0.05, help="Minimum fraction on minor strand when ad_alt >= 20 (default 0.05)")
    parser.add_argument("--max-sor", type=float, default=3.0, help="Maximum Strand Odds Ratio; alt strand balance is only called biased when it also departs from the reference's own balance (default 3.0)")
    parser.add_argument("--min-mean-baseq", type=float, default=14.0, help="Minimum mean base quality for Alt reads (default 14.0)")
    parser.add_argument("--min-kmer-rate", type=float, default=0.60, help="No longer used: reads with a dirty flanking context are now excluded from the counts instead of a call being rejected below this clean rate. Accepted so existing invocations keep working.")
    parser.add_argument("--kmer-window", type=int, default=3, help="Flanking kmer window size in bp (default 3)")
    parser.add_argument("--known-variants", type=Path, default=None, help="Optional BED/VCF of known polymorphisms; any base at these positions is forgiven in the flanking-context check.")
    parser.add_argument("--flank-variant-min-af", type=float, default=0.01, help="A substitution beside a panel position at this fraction or more, on both strands and with ordinary base quality, is treated as a real allele in the flanking-context check rather than an error (default 0.01)")
    parser.add_argument("--linked-min-share", type=float, default=0.5, help="A flank allele below --flank-variant-min-af is judged together with the site's ALT only when at least this share of the site's ALT reads carry it (default 0.5)")
    parser.add_argument("--linked-min-relative-baseq", type=float, default=0.8, help="Mean base quality a site ALT and its linked neighbour must both reach, as a fraction of the reference's at the site (default 0.8)")
    parser.add_argument("--fusion-region", default=None, help="Fusion-partner region, e.g. chr22:23522552-23660224 (BCR, hg19). A read that also aligns here (SA tag) is a fusion read. Without it every read is counted as non-fusion.")
    parser.add_argument("--fusion-reads-only", action="store_true", help="Count only fusion reads (requires --fusion-region)")
    parser.add_argument("--include-artifacts", action="store_true", help="Include ARTIFACT calls in mutations TSV")
    parser.add_argument("--threads", type=int, default=1, help="Number of worker threads for BAM decompression")
    return parser.parse_args(argv)


def read_branford_bed(bed_path: Path) -> List[Dict[str, Any]]:
    rows = []
    with bed_path.open() as handle:
        for line_idx, line in enumerate(handle, start=1):
            text = line.strip()
            if not text or text.startswith(("#", "track", "browser")):
                continue
            fields = text.split("\t")
            if len(fields) < 7:
                fields = text.split()
            if len(fields) < 7:
                raise ValueError(f"Malformed BED row {bed_path}:{line_idx}: expected at least 7 columns")

            chrom, start, end, name, ref, alt, aa_change = fields[:7]
            try:
                start_pos = int(start)
                end_pos = int(end)
            except ValueError as exc:
                raise ValueError(f"Invalid BED coordinate at {bed_path}:{line_idx}") from exc
            if start_pos < 0 or end_pos != start_pos + 1:
                raise ValueError(f"Expected one-base BED interval at {bed_path}:{line_idx}")
            if ref.upper() not in BASES or alt.upper() not in BASES or ref.upper() == alt.upper():
                raise ValueError(f"Invalid SNV REF/ALT at {bed_path}:{line_idx}")
            pos_1based = start_pos + 1
            short_name = short_aa_notation(aa_change)

            rows.append({
                "line": line_idx,
                "chrom": chrom,
                "pos": pos_1based,
                "name": name,
                "ref": ref.upper(),
                "alt": alt.upper(),
                "aa_change": aa_change,
                "short_mutation": short_name,
                "cdna_pos": int(CDNA_RE.search(name).group(1)) if CDNA_RE.search(name) else None,
            })
    return rows


def load_exempt_positions(path: Optional[Path]) -> Dict[str, set]:
    """Read extra positions whose flanking mismatches should not count as dirty.

    Accepts a BED (chrom, start0, end) or a VCF (chrom, pos). Used for known
    polymorphisms: a germline SNP beside a panel position is a real base, not a
    context error, and without this it would reject that position in every
    sample carrying the SNP.
    """

    exempt: Dict[str, set] = {}
    if not path or not Path(path).is_file():
        return exempt
    for line in Path(path).read_text().splitlines():
        text = line.strip()
        if not text or text.startswith(("#", "track", "browser")):
            continue
        fields = text.split("\t")
        if len(fields) < 2:
            continue
        chrom = fields[0]
        try:
            if str(path).lower().endswith((".vcf", ".vcf.gz")):
                zero_based = int(fields[1]) - 1
            else:
                zero_based = int(fields[1])
        except ValueError:
            continue
        exempt.setdefault(chrom, set()).add(zero_based)
    return exempt


def main(argv=None) -> None:
    args = parse_args(argv)
    if not args.bam.is_file():
        sys.exit(f"BAM file not found: {args.bam}")
    fusion_region = parse_region(args.fusion_region)
    if args.fusion_reads_only and fusion_region is None:
        sys.exit("--fusion-reads-only needs --fusion-region")

    sites = read_branford_bed(args.bed)
    if not sites:
        sys.exit(f"No sites parsed from {args.bed}")

    # An explicit annotation resource is part of the requested analysis and
    # must not silently fall back to a different clinical profile set.
    features = load_features(args.features_json)
    tki_profiles = load_tki_profiles(args.features_json)

    kw = args.kmer_window
    known_positions: Dict[str, set] = load_exempt_positions(getattr(args, "known_variants", None))
    panel_alleles: Dict[Tuple[str, int], set] = {}
    for site in sites:
        panel_alleles.setdefault((site["chrom"], site["pos"] - 1), set()).add(site["alt"])
    every_panel_allele = {(chrom, position, alt) for (chrom, position), alts in panel_alleles.items() for alt in alts}

    # The reference bases beside each panel position, for the flanking-context
    # check. Keyed by the BED contig name and 0-based position.
    reference_flanks: Dict[Tuple[str, int], Tuple[str, str]] = {}
    fasta_refs: set = set()
    if args.reference_fasta:
        try:
            ref_fasta = pysam.FastaFile(str(args.reference_fasta))
            fasta_refs = set(ref_fasta.references)
            for site in sites:
                c = site["chrom"]
                if c not in fasta_refs:
                    alt_c = c[3:] if c.startswith("chr") else f"chr{c}"
                    if alt_c in fasta_refs:
                        c = alt_c
                if c not in fasta_refs:
                    raise ValueError(f"BED contig {site['chrom']} is absent from FASTA")
                p0 = site["pos"] - 1
                fasta_ref = ref_fasta.fetch(c, p0, p0 + 1).upper()
                if fasta_ref != site["ref"]:
                    raise ValueError(
                        f"BED REF mismatch at {site['chrom']}:{site['pos']}: "
                        f"BED={site['ref']} FASTA={fasta_ref}"
                    )
                c_len = ref_fasta.get_reference_length(c)
                if p0 >= kw and (p0 + 1 + kw) <= c_len:
                    reference_flanks[(site["chrom"], p0)] = (
                        ref_fasta.fetch(c, p0 - kw, p0).upper(),
                        ref_fasta.fetch(c, p0 + 1, p0 + 1 + kw).upper(),
                    )
            ref_fasta.close()
        except Exception as e:
            if isinstance(e, ValueError):
                raise
            raise RuntimeError(f"Could not validate reference FASTA {args.reference_fasta}: {e}") from e

    bam = pysam.AlignmentFile(str(args.bam), "rb", threads=getattr(args, "threads", 1))
    bam_contigs = set(bam.references)

    def bam_contig(chrom: str) -> str:
        if chrom not in bam_contigs:
            alt_chrom = chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"
            if alt_chrom in bam_contigs:
                return alt_chrom
        return chrom

    # Group all target sites by resolved BAM contig for single-pass scanning
    chrom_positions: Dict[str, Set[int]] = {}
    chrom_alias_map: Dict[str, str] = {}
    for site in sites:
        chrom = bam_contig(site["chrom"])
        chrom_alias_map[chrom] = site["chrom"]
        chrom_positions.setdefault(chrom, set()).add(site["pos"] - 1)

    read_filter = ReadQualityFilter(args.min_read_qs)
    read_sets = (FUSION,) if args.fusion_reads_only else (FUSION, NONFUSION)
    evidence: Dict[Tuple[str, int], Dict[str, SiteEvidence]] = {}
    try:
        for chrom, pos_set in chrom_positions.items():
            if chrom not in bam_contigs:
                continue
            orig_chrom = chrom_alias_map.get(chrom, chrom)
            contexts = {
                position: reference_flanks[(orig_chrom, position)]
                for position in pos_set if (orig_chrom, position) in reference_flanks
            }
            scanned = scan_positions(
                bam, chrom, pos_set, args.min_base_quality, args.min_mapping_quality,
                contexts=contexts, read_filter=read_filter, fusion_region=fusion_region,
            )
            for position, groups in scanned.items():
                evidence[(orig_chrom, position)] = groups

        # Fix 1: real substitutions beside panel positions, found from the reads.
        sample_variants = screen_flank_variants(
            args, sites, evidence, read_sets, reference_flanks, panel_alleles
        )

        panel_sites_expected = len({(s["chrom"], s["pos"]) for s in sites})
        panel_alts_by_pos: Dict[Tuple[str, int], set] = {}
        for panel_site in sites:
            panel_alts_by_pos.setdefault((panel_site["chrom"], panel_site["pos"]), set()).add(panel_site["alt"])

        def site_counts(site, called, groups, linked=None):
            key = (site["chrom"], site["pos"] - 1)
            allowed = flank_allowed(site["chrom"], site["pos"] - 1, kw, known_positions,
                                    panel_alleles, called, sample_variants)
            if linked:
                allowed = merge_allowed(allowed, linked["offset"], linked["base"])
            site_evidence = evidence.get(key)
            if site_evidence is None:
                return empty_counts(), allowed
            return materialise_counts([site_evidence[name] for name in groups], allowed), allowed

        # Fix 2, round one: forgive every panel ALT at a neighbouring position
        # and see which ALTs are called...
        provisional_called = set()
        for site in sites:
            counts, _ = site_counts(site, every_panel_allele, read_sets)
            record = evaluate_site(args, site, counts, panel_alts_by_pos, tki_profiles, panel_sites_expected)
            if record["status"] in ("DETECTED", "SUBCLONAL"):
                provisional_called.add((site["chrom"], site["pos"] - 1, site["alt"]))

        # ...round two: forgive only those. A neighbour's ALT that is noise in
        # this sample keeps the reads it appears in out of the count.
        all_results: List[Dict[str, Any]] = []
        detected_mutations: List[Dict[str, Any]] = []
        # Accepted linked neighbours, as alleles the codon check may use.
        linked_alleles: Dict[Tuple[str, int], Dict[str, Dict[str, Any]]] = {}
        linked_header: List[str] = []
        for site in sites:
            counts, allowed = site_counts(site, provisional_called, read_sets)
            record = evaluate_site(args, site, counts, panel_alts_by_pos, tki_profiles, panel_sites_expected)

            # A neighbour below --flank-variant-min-af that rides on this
            # site's ALT reads: forgiven when the two pass the stricter
            # haplotype checks together, REVIEW when exactly one check fails,
            # left out when both do -- a basecalling error fails both (D25).
            key = (site["chrom"], site["pos"] - 1)
            linked = None
            candidate = None
            if key in evidence:
                candidate = find_linked_neighbour(
                    [evidence[key][name] for name in read_sets], site["alt"], allowed, reference_flanks.get(key),
                )
                if candidate and (candidate["reads"] < args.min_alt_reads or candidate["share"] < args.linked_min_share):
                    candidate = None
            if candidate:
                trial_counts, trial_allowed = site_counts(site, provisional_called, read_sets, candidate)
                trial = evaluate_site(args, site, trial_counts, panel_alts_by_pos, tki_profiles, panel_sites_expected)
                candidate["af"] = candidate["reads"] / trial["depth"] if trial["depth"] else 0.0
                already_called = record["status"] in ("DETECTED", "SUBCLONAL")
                if trial["status"] not in ("DETECTED", "SUBCLONAL"):
                    candidate["outcome"] = f"rejected({trial['filter_reason']})"
                else:
                    failures = linked_haplotype_failures(
                        args, candidate, trial["ad_ref_fwd"], trial["ad_ref_rev"], trial["mean_baseq_ref"]
                    )
                    if not failures:
                        candidate["outcome"] = "accepted"
                        record, allowed, linked = trial, trial_allowed, candidate
                    elif len(failures) == 1 and not already_called:
                        candidate["outcome"] = f"review({failures[0]})"
                        record, allowed, linked = trial, trial_allowed, candidate
                        record["status"] = "REVIEW"
                        record["filter_reason"] = f"LINKED_NEIGHBOUR_REVIEW({failures[0]})"
                    else:
                        candidate["outcome"] = f"rejected({';'.join(failures)})"
                if linked:
                    genomic = key[1] + linked["offset"]
                    linked_header.append(
                        f"{site['chrom']}:{genomic + 1}:{linked['ref']}>{linked['base']}:{linked['af'] * 100:.2f}%"
                        f"({site['short_mutation']},{'accepted' if record['status'] != 'REVIEW' else 'review'})"
                    )
                    if record["status"] != "REVIEW":
                        linked_alleles.setdefault((site["chrom"], genomic), {})[linked["base"]] = {
                            "ref": linked["ref"], "af": linked["af"], "alt_reads": linked["reads"],
                        }
            record["linked_neighbour"] = describe_linked(key[1], candidate)
            record["flank_alleles_forgiven"] = describe_forgiven(
                site["chrom"], site["pos"] - 1, allowed, reference_flanks, sample_variants, linked
            )
            for name in (FUSION, NONFUSION):
                if fusion_region is None:
                    record.update({f"depth_{name}": "NA", f"ad_alt_{name}": "NA", f"vaf_{name}_percent": "NA"})
                    continue
                part, _ = site_counts(site, provisional_called, (name,), linked)
                part_depth = sum(part[f"{b}_{s}"] for b in BASES for s in ("fwd", "rev"))
                part_alt = part[f"{site['alt']}_fwd"] + part[f"{site['alt']}_rev"]
                record.update({
                    f"depth_{name}": part_depth,
                    f"ad_alt_{name}": part_alt,
                    f"vaf_{name}_percent": round(100.0 * part_alt / part_depth, 3) if part_depth else 0.0,
                })
            all_results.append(record)

            review_codon = (
                review_codon_record(record, site, linked, reference_flanks.get(key), tki_profiles)
                if record["status"] == "REVIEW" and linked else None
            )
            if review_codon:
                # The audit row stays the panel allele's; the row to review
                # names the codon the reads carry.
                record["codon_context_status"] = "LINKED_NEIGHBOUR_IN_CODON"
                detected_mutations.append(review_codon)
            elif record["status"] in ("DETECTED", "SUBCLONAL", "REVIEW"):
                # Keep SITE_AUDIT in all-sites.tsv for nucleotide-level
                # traceability, but give downstream variant consumers a
                # distinct record type. REVIEW rows go with them: they are
                # what a person has to look at.
                detected_mutations.append({**record, "record_type": "SITE_VARIANT"})
            elif args.include_artifacts and record["status"] == "ARTIFACT":
                detected_mutations.append({**record, "record_type": "SITE_VARIANT"})

        # Two variant positions in one codon -- two called panel positions, or
        # a called panel position and a sample variant or accepted linked
        # neighbour beside it -- make the individual BED amino-acid
        # annotations marginal statements that may not describe the observed
        # haplotype. Replace those mutation rows with read-supported codon
        # haplotypes when a trustworthy reference codon is available. The
        # complete nucleotide-level table above remains intact.
        codon_variants: Dict[Tuple[str, int], Dict[str, Dict[str, Any]]] = {
            key: dict(bases) for key, bases in sample_variants.items()
        }
        for key, bases in linked_alleles.items():
            codon_variants.setdefault(key, {}).update(bases)
        called_alleles = {
            (r["chrom"], r["pos"] - 1, r["alt"]) for r in all_results
            if r["status"] in ("DETECTED", "SUBCLONAL")
        }
        detected_positions = {(chrom, position + 1) for chrom, position, _ in called_alleles}
        for (_, codon_number), group in codon_groups(sites).items():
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

            reference_codon = None
            fasta_contig = codon_chrom
            if genomic and args.reference_fasta:
                codon_chrom, codon_positions = genomic
                if fasta_contig not in fasta_refs:
                    fasta_contig = codon_chrom[3:] if codon_chrom.startswith("chr") else f"chr{codon_chrom}"
                if fasta_contig in fasta_refs:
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
            if not genomic or not reference_codon:
                detected_mutations.extend(unresolved_codon_records(
                    all_results, group_pos, "CODON_CONTEXT_UNRESOLVED"
                ))
                detected_mutations = [r for r in detected_mutations if not (r.get("record_type") in {"SITE_AUDIT", "SITE_VARIANT"} and (r["chrom"], r["pos"]) in group_pos)]
                continue

            reference_context = None
            with pysam.FastaFile(str(args.reference_fasta)) as fasta:
                first, last = min(codon_positions), max(codon_positions)
                if first >= kw and last + 1 + kw <= fasta.get_reference_length(fasta_contig):
                    left_mask, _ = masks_from_offsets(flank_allowed(
                        codon_chrom, first, kw, known_positions, panel_alleles, called_alleles, codon_variants), kw)
                    _, right_mask = masks_from_offsets(flank_allowed(
                        codon_chrom, last, kw, known_positions, panel_alleles, called_alleles, codon_variants), kw)
                    reference_context = (
                        fasta.fetch(fasta_contig, first - kw, first).upper(),
                        fasta.fetch(fasta_contig, last + 1, last + 1 + kw).upper(),
                        left_mask, right_mask,
                    )
            codon_start = min(codon_positions) + 1
            bam_chrom = bam_contig(codon_chrom)
            if bam_chrom not in bam_contigs:
                hap_counts = {}
            else:
                hap_counts = collect_codon_haplotypes(
                    bam, bam_chrom, codon_positions, args.min_base_quality, args.min_mapping_quality,
                    read_filter=read_filter, reference_context=reference_context,
                    fusion_region=fusion_region, fusion_only=args.fusion_reads_only,
                )
            state_counts: Dict[str, Dict[str, int]] = {}
            for (codon, reverse), values in hap_counts.items():
                state_counts.setdefault(codon, {"fwd": 0, "rev": 0, "bq_sum": 0, "kmer_total": 0, "kmer_clean": 0, "excluded": 0})
                strand = "rev" if reverse else "fwd"
                state_counts[codon][strand] += values["count"]
                state_counts[codon]["bq_sum"] += values["bq_sum"]
                state_counts[codon]["kmer_total"] += values["kmer_total"]
                state_counts[codon]["kmer_clean"] += values["kmer_clean"]
                state_counts[codon]["excluded"] += values.get("excluded", 0)
            codon_depth = sum(v["fwd"] + v["rev"] for v in state_counts.values())
            codon_excluded = sum(v["excluded"] for v in state_counts.values())
            unresolved_reason = None
            if codon_depth < args.min_depth:
                unresolved_reason = f"LOW_CODON_DEPTH({codon_depth}<{args.min_depth})"
            else:
                for site in group:
                    if not any(r["pos"] == site["pos"] and r["alt"] == site["alt"] and
                               r["status"] in ("DETECTED", "SUBCLONAL") for r in all_results
                               if (r["chrom"], r["pos"]) in group_pos):
                        continue
                    index = (site["cdna_pos"] - 1) % 3
                    support = sum(v["fwd"] + v["rev"] for c, v in state_counts.items() if c[index] == site["alt"])
                    if support < args.min_alt_reads:
                        unresolved_reason = "INSUFFICIENT_CODON_ALT_SUPPORT"
                        break
            if unresolved_reason:
                detected_mutations = [r for r in detected_mutations if not (
                    r.get("record_type") == "SITE_VARIANT" and (r["chrom"], r["pos"]) in group_pos
                )]
                detected_mutations.extend(unresolved_codon_records(all_results, group_pos, unresolved_reason))
                continue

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
                if codon_depth < args.min_depth:
                    hap_status, hap_reason = "LOW_DEPTH", f"DEPTH<{args.min_depth}"
                elif alt_count < args.min_alt_reads:
                    hap_status, hap_reason = "WILDTYPE", "NO_ALT"
                elif snr < args.min_snr or quality_failures:
                    failures = ([f"LOW_SNR({snr:.1f}x<{args.min_snr:.1f}x)"] if snr < args.min_snr else [])
                    hap_status, hap_reason = "ARTIFACT", ";".join(failures + quality_failures)
                elif af >= args.min_af:
                    hap_status, hap_reason = "DETECTED", "PASS"
                elif af >= args.subclonal_af:
                    hap_status, hap_reason = "SUBCLONAL", "PASS"
                else:
                    hap_status, hap_reason = "WILDTYPE", "LOW_AF"
                record = {
                    "record_type": "CODON_HAPLOTYPE", "panel_sites_expected": panel_sites_expected,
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
                    detected_mutations.append(record)
            detected_mutations = [r for r in detected_mutations if not (r.get("record_type") in {"SITE_AUDIT", "SITE_VARIANT"} and (r["chrom"], r["pos"]) in group_pos)]
            for raw in all_results:
                if (raw["chrom"], raw["pos"]) in group_pos:
                    raw["codon_context_status"] = "RESOLVED" if passing_haplotypes else "CODON_QC_FAILED"

    finally:
        bam.close()

    # Sort results
    detected_mutations.sort(key=lambda r: (r["status"] != "DETECTED", -r["vaf_percent"]))

    print(read_filter.summary(), flush=True)

    read_set_text = "fusion" if args.fusion_reads_only else "all"
    fusion_text = args.fusion_region if fusion_region is not None else "none"
    fusion_depth = sum(r["depth_fusion"] for r in all_results if isinstance(r.get("depth_fusion"), int))
    nonfusion_depth = sum(r["depth_nonfusion"] for r in all_results if isinstance(r.get("depth_nonfusion"), int))
    fusion_fraction = (
        fusion_depth / (fusion_depth + nonfusion_depth) if fusion_region is not None and fusion_depth + nonfusion_depth else None
    )
    fraction_text = f"{fusion_fraction:.3f}" if fusion_fraction is not None else "NA"
    if args.fusion_reads_only and fusion_fraction is not None and fusion_fraction < 0.5:
        print(
            f"WARNING: only {fusion_fraction:.1%} of kinase-domain reads are fusion reads; "
            "check that the BAM keeps supplementary alignments and that --fusion-region matches the reference.",
            file=sys.stderr,
        )
    sample_variant_text = ";".join(
        f"{chrom}:{position + 1}:{info['ref']}>{base}:{info['af'] * 100:.2f}%"
        for (chrom, position), bases in sorted(sample_variants.items()) for base, info in sorted(bases.items())
    ) or "none"
    linked_text = ";".join(linked_header) or "none"
    flank_line = (
        f"# flank_variant_min_af={args.flank_variant_min_af} flank_sample_variants={sample_variant_text} "
        f"linked_min_share={args.linked_min_share} linked_min_relative_baseq={args.linked_min_relative_baseq} "
        f"linked_neighbours={linked_text}\n"
    )

    # Output headers
    headers = [
        "record_type", "panel_sites_expected", "sample", "chrom", "pos", "ref", "alt", "mutation", "aa_change", "name",
        "consequence", "resistance_class", "codon_context_status",
        "depth", "ad_ref", "ad_alt", "vaf_percent", "status", "filter_reason",
        "count_A", "count_C", "count_G", "count_T",
        "pct_A", "pct_C", "pct_G", "pct_T",
        "depth_unfiltered", "ad_alt_unfiltered", "vaf_unfiltered_percent",
        "snr", "ad_other", "vaf_other_percent", "other_bases", "credible_panel_alt_competitors",
        "alt_minor_strand_ratio", "sor",
        "mean_baseq_ref", "mean_baseq_alt", "kmer_clean_percent",
        "imatinib", "dasatinib", "nilotinib", "bosutinib", "ponatinib", "asciminib",
        "ad_ref_fwd", "ad_ref_rev", "ad_alt_fwd", "ad_alt_rev", "n_refskip", "n_deletion", "n_insertion",
        "depth_context_excluded", "ad_alt_context_excluded",
        "flank_alleles_forgiven", "linked_neighbour",
        "depth_fusion", "ad_alt_fusion", "vaf_fusion_percent",
        "depth_nonfusion", "ad_alt_nonfusion", "vaf_nonfusion_percent",
    ]

    # Write All Sites TSV
    args.output_all.parent.mkdir(parents=True, exist_ok=True)
    with args.output_all.open("w") as handle:
        handle.write(f"# sample={args.sample}\n")
        handle.write(f"# min_read_qs={args.min_read_qs:g} reads_dropped={len(read_filter.dropped)}\n")
        handle.write(f"# reads={read_set_text} fusion_region={fusion_text} fusion_read_fraction={fraction_text}\n")
        handle.write(flank_line)
        handle.write(f"# total_sites={len(all_results)}\n")
        handle.write(f"# detected_mutations={len([m for m in detected_mutations if m['status'] == 'DETECTED'])}\n")
        handle.write(f"# subclonal_mutations={len([m for m in detected_mutations if m['status'] == 'SUBCLONAL'])}\n")
        handle.write(f"# review_sites={len([r for r in all_results if r['status'] == 'REVIEW'])}\n")
        handle.write(f"# panel_sites_expected={panel_sites_expected}\n")
        handle.write(f"# tki_profile_version={features.get('version', 'unspecified')}\n")
        handle.write("\t".join(headers) + "\n")
        for rec in all_results:
            handle.write("\t".join(str(rec.get(h, "")) for h in headers) + "\n")

    # Write Detected Mutations TSV
    args.output_mutations.parent.mkdir(parents=True, exist_ok=True)
    with args.output_mutations.open("w") as handle:
        handle.write(f"# sample={args.sample}\n")
        handle.write(f"# min_af={args.min_af}\n")
        handle.write(f"# subclonal_af={args.subclonal_af}\n")
        handle.write(f"# min_snr={args.min_snr}\n")
        handle.write(f"# max_sor={args.max_sor}\n")
        handle.write(f"# min_depth={args.min_depth}\n")
        handle.write(f"# min_base_quality={args.min_base_quality}\n")
        handle.write(f"# min_mean_baseq={args.min_mean_baseq}\n")
        handle.write(f"# min_read_qs={args.min_read_qs:g} reads_dropped={len(read_filter.dropped)}\n")
        handle.write(f"# min_kmer_rate={args.min_kmer_rate} kmer_window={args.kmer_window}\n")
        handle.write(f"# reads={read_set_text} fusion_region={fusion_text} fusion_read_fraction={fraction_text}\n")
        handle.write(flank_line)
        handle.write(f"# tki_profile_source={features.get('version', 'unspecified')}\n")
        handle.write(f"# panel_sites_expected={panel_sites_expected}\n")
        handle.write("\t".join(headers) + "\n")
        for rec in detected_mutations:
            handle.write("\t".join(str(rec.get(h, "")) for h in headers) + "\n")

    # Write VCF if requested
    if args.output_vcf:
        args.output_vcf.parent.mkdir(parents=True, exist_ok=True)
        with args.output_vcf.open("w") as handle:
            handle.write("##fileformat=VCFv4.2\n")
            handle.write("##source=nagini_bcr_abl_branford_caller\n")
            handle.write('##INFO=<ID=AA,Number=1,Type=String,Description="Amino acid change">\n')
            handle.write('##INFO=<ID=MUT,Number=1,Type=String,Description="Short mutation notation">\n')
            handle.write('##INFO=<ID=HGVS,Number=1,Type=String,Description="HGVS transcript annotation">\n')
            handle.write('##INFO=<ID=SNR,Number=1,Type=Float,Description="Signal-to-noise ratio vs non-candidate error bases">\n')
            handle.write('##INFO=<ID=SOR,Number=1,Type=Float,Description="Strand Odds Ratio">\n')
            handle.write('##INFO=<ID=BQ_ALT,Number=1,Type=Float,Description="Mean base quality of ALT reads">\n')
            handle.write('##FILTER=<ID=PASS,Description="All quality filters passed">\n')
            handle.write('##FILTER=<ID=ARTIFACT,Description="Failed error baseline, strand bias, or base quality filters">\n')
            handle.write('##FILTER=<ID=CODON_CONTEXT_UNRESOLVED,Description="Insufficient evidence to resolve the complete codon">\n')
            handle.write('##FILTER=<ID=REVIEW,Description="Called only with a flank allele that rides on its ALT reads, and one of the stricter haplotype checks failed; for manual review">\n')
            handle.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            handle.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total depth">\n')
            handle.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths (REF, ALT)">\n')
            handle.write('##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fraction">\n')
            handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + args.sample + "\n")
            for rec in sorted(detected_mutations, key=lambda r: (r["chrom"], r["pos"], r["ref"], r["alt"])):
                af_dec = rec["vaf_percent"] / 100.0
                info_field = f"AA={rec['aa_change']};MUT={rec['mutation']};HGVS={rec['name']};SNR={rec['snr']};SOR={rec['sor']};BQ_ALT={rec['mean_baseq_alt']}"
                gt = "0/1" if rec["status"] in ("DETECTED", "SUBCLONAL") else "./."
                vcf_filter = "PASS" if rec["status"] in ("DETECTED", "SUBCLONAL") else (
                    "REVIEW" if rec["status"] == "REVIEW" else "ARTIFACT"
                )
                if rec.get("record_type") == "CODON_CONTEXT_UNRESOLVED":
                    gt, vcf_filter = "./.", "CODON_CONTEXT_UNRESOLVED"
                format_val = f"{gt}:{rec['depth']}:{rec['ad_ref']},{rec['ad_alt']}:{af_dec:.4f}"
                handle.write(f"{rec['chrom']}\t{rec['pos']}\t{rec['mutation']}\t{rec['ref']}\t{rec['alt']}\t.\t{vcf_filter}\t{info_field}\tGT:DP:AD:AF\t{format_val}\n")

    print(
        f"BCR-ABL1 Branford Caller [{args.sample}]: evaluated {len(sites)} resistance sites; "
        f"found {len(detected_mutations)} candidate mutations.",
        file=sys.stderr,
    )

def snakemake_argv(smk) -> list:
    """The command-line arguments the bcr_abl_branford_calling rule stands for."""
    p = smk.params
    argv = [
        "--bam", smk.input.bam,
        "--bed", smk.input.bed,
        "--sample", smk.wildcards.sample,
        "--output-all", smk.output.all_sites,
        "--output-mutations", smk.output.mutations,
        "--output-vcf", smk.output.vcf,
        "--features-json", smk.input.features,
    ]
    if smk.input.ref_fasta:
        argv += ["--reference-fasta", smk.input.ref_fasta]
    argv += [
        "--min-af", p.min_af,
        "--subclonal-af", p.subclonal_af,
        "--min-depth", p.min_depth,
        "--min-alt-reads", p.min_alt_reads,
        "--max-depth", p.max_depth,
        "--min-base-quality", p.min_base_quality,
        "--min-mapping-quality", p.min_mapping_quality,
        "--min-read-qs", p.min_read_qs,
        "--min-snr", p.min_snr,
        "--min-minor-strand-ratio", p.min_minor_strand_ratio,
        "--min-mean-baseq", p.min_mean_baseq,
        "--min-kmer-rate", p.min_kmer_rate,
        "--max-sor", p.max_sor,
    ]
    known_variants = list(smk.input.known_variants)
    if known_variants:
        argv += ["--known-variants", known_variants[0]]
    argv += ["--flank-variant-min-af", p.flank_variant_min_af]
    argv += ["--linked-min-share", p.linked_min_share]
    argv += ["--linked-min-relative-baseq", p.linked_min_relative_baseq]
    if p.fusion_region:
        argv += ["--fusion-region", p.fusion_region]
    if p.fusion_reads_only:
        argv += ["--fusion-reads-only"]
    argv += ["--kmer-window", p.kmer_window]
    argv += shlex.split(str(p.extra or ""))
    argv += ["--threads", smk.threads]
    return [str(arg) for arg in argv]


if __name__ == "__main__":
    if "snakemake" in globals():  # run by a Snakemake `script:` rule
        try:
            from snakemake_cli import run
        except ImportError:
            sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "common"))
            from snakemake_cli import run
        sys.exit(run(main, snakemake_argv(snakemake), snakemake.log))
    main()
