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
from bcr_abl_branford_panel import (
    CallerRun,
    panel_allele_sets,
    panel_alts_by_position,
    load_reference_flanks,
    scan_panel,
    call_sites,
)
from bcr_abl_branford_haplotypes import resolve_codons
from bcr_abl_branford_output import (
    fusion_read_summary,
    flank_header_line,
    write_all_sites_tsv,
    write_mutations_tsv,
    write_vcf,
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
    panel_alleles = panel_allele_sets(sites)
    # The reference bases beside each panel position, for the flanking-context check.
    reference_flanks, fasta_refs = load_reference_flanks(args, sites, kw)

    bam = pysam.AlignmentFile(str(args.bam), "rb", threads=getattr(args, "threads", 1))
    read_filter = ReadQualityFilter(args.min_read_qs)
    run = CallerRun(
        args=args, sites=sites, tki_profiles=tki_profiles, kw=kw, known_positions=known_positions,
        panel_alleles=panel_alleles, reference_flanks=reference_flanks, fasta_refs=fasta_refs,
        bam=bam, bam_contigs=set(bam.references), read_filter=read_filter,
        read_sets=(FUSION,) if args.fusion_reads_only else (FUSION, NONFUSION),
        fusion_region=fusion_region,
        panel_sites_expected=len({(s["chrom"], s["pos"]) for s in sites}),
        panel_alts_by_pos=panel_alts_by_position(sites),
    )
    try:
        run.evidence = scan_panel(run)

        # Fix 1: real substitutions beside panel positions, found from the reads.
        run.sample_variants = screen_flank_variants(
            args, sites, run.evidence, run.read_sets, reference_flanks, panel_alleles
        )

        # Fix 2: which ALTs are called, in two rounds, with neighbours judged.
        all_results, detected_mutations, linked_alleles, linked_header = call_sites(run)

        # Codons with two variant positions are read as whole haplotypes.
        detected_mutations = resolve_codons(run, all_results, detected_mutations, linked_alleles)
    finally:
        bam.close()

    # Sort results
    detected_mutations.sort(key=lambda r: (r["status"] != "DETECTED", -r["vaf_percent"]))

    print(read_filter.summary(), flush=True)

    read_info = fusion_read_summary(args, fusion_region, all_results)
    flank_line = flank_header_line(args, run.sample_variants, linked_header)
    write_all_sites_tsv(args, all_results, detected_mutations, read_filter, read_info, flank_line,
                        features, run.panel_sites_expected)
    write_mutations_tsv(args, detected_mutations, read_filter, read_info, flank_line,
                        features, run.panel_sites_expected)
    if args.output_vcf:
        write_vcf(args, detected_mutations)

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
