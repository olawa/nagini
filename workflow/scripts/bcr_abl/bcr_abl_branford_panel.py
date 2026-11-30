"""Single-site calling for the Branford caller: one call per panel position, in two rounds.

``CallerRun`` holds what stays fixed once the inputs are read.  ``call_sites``
turns it into one record per panel site (the all-sites table) and the rows that
go to the mutations table.  Codons that carry two variants are settled
afterwards, in ``bcr_abl_branford_haplotypes``.
"""

from dataclasses import dataclass, field
from typing import Any, Dict, List, Optional, Set, Tuple

import pysam

from bcr_abl_branford_codons import (
    BASES,
    review_codon_record,
)
from bcr_abl_branford_masks import merge_allowed
from bcr_abl_branford_scan import (
    FUSION,
    NONFUSION,
    SiteEvidence,
    empty_counts,
    materialise_counts,
    scan_positions,
)
from bcr_abl_branford_calls import (
    describe_forgiven,
    describe_linked,
    evaluate_site,
    find_linked_neighbour,
    flank_allowed,
    linked_haplotype_failures,
)


@dataclass
class CallerRun:
    """Everything the calling steps share: arguments, panel, reads and references.

    ``evidence`` and ``sample_variants`` are filled in as the scan and the
    flank screen produce them.
    """

    args: Any
    sites: List[Dict[str, Any]]
    tki_profiles: Dict[str, Dict[str, str]]
    kw: int
    known_positions: Dict[str, set]
    panel_alleles: Dict[Tuple[str, int], set]
    reference_flanks: Dict[Tuple[str, int], Tuple[str, str]]
    fasta_refs: set
    bam: Any
    bam_contigs: set
    read_filter: Any
    read_sets: tuple
    fusion_region: Optional[Tuple[str, int, int]]
    panel_sites_expected: int = 0
    panel_alts_by_pos: Dict[Tuple[str, int], set] = field(default_factory=dict)
    evidence: Dict[Tuple[str, int], Dict[str, SiteEvidence]] = field(default_factory=dict)
    sample_variants: Dict[Tuple[str, int], Dict[str, Dict[str, Any]]] = field(default_factory=dict)

    @property
    def every_panel_allele(self):
        return {(chrom, position, alt) for (chrom, position), alts in self.panel_alleles.items() for alt in alts}


def panel_allele_sets(sites):
    """The panel's ALT bases by (contig, 0-based position)."""
    panel_alleles: Dict[Tuple[str, int], set] = {}
    for site in sites:
        panel_alleles.setdefault((site["chrom"], site["pos"] - 1), set()).add(site["alt"])
    return panel_alleles


def panel_alts_by_position(sites):
    """The panel's ALT bases by (contig, 1-based position)."""
    panel_alts_by_pos: Dict[Tuple[str, int], set] = {}
    for panel_site in sites:
        panel_alts_by_pos.setdefault((panel_site["chrom"], panel_site["pos"]), set()).add(panel_site["alt"])
    return panel_alts_by_pos


def load_reference_flanks(args, sites, kw):
    """Check the BED against the reference FASTA and read the bases beside each panel position.

    Returns the flanks keyed by BED contig name and 0-based position, and the
    FASTA's contig names.  Both are empty without ``--reference-fasta``.
    """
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
    return reference_flanks, fasta_refs


def scan_panel(run):
    """One pass over the reads at every panel position; the evidence by (BED contig, 0-based position)."""
    args = run.args
    bam_contigs = run.bam_contigs

    # Group all target sites by resolved BAM contig for single-pass scanning
    chrom_positions: Dict[str, Set[int]] = {}
    chrom_alias_map: Dict[str, str] = {}
    for site in run.sites:
        chrom = resolve_contig(site["chrom"], bam_contigs)
        chrom_alias_map[chrom] = site["chrom"]
        chrom_positions.setdefault(chrom, set()).add(site["pos"] - 1)

    evidence: Dict[Tuple[str, int], Dict[str, SiteEvidence]] = {}
    for chrom, pos_set in chrom_positions.items():
        if chrom not in bam_contigs:
            continue
        orig_chrom = chrom_alias_map.get(chrom, chrom)
        contexts = {
            position: run.reference_flanks[(orig_chrom, position)]
            for position in pos_set if (orig_chrom, position) in run.reference_flanks
        }
        scanned = scan_positions(
            run.bam, chrom, pos_set, args.min_base_quality, args.min_mapping_quality,
            contexts=contexts, read_filter=run.read_filter, fusion_region=run.fusion_region,
        )
        for position, groups in scanned.items():
            evidence[(orig_chrom, position)] = groups
    return evidence


def resolve_contig(chrom: str, bam_contigs) -> str:
    """The BAM's name for a BED contig: the same, or with the ``chr`` prefix added or dropped."""
    if chrom not in bam_contigs:
        alt_chrom = chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"
        if alt_chrom in bam_contigs:
            return alt_chrom
    return chrom


def site_counts(run, site, called, groups, linked=None):
    """Base counts at a site over the given read groups, and the flank alleles allowed while counting."""
    key = (site["chrom"], site["pos"] - 1)
    allowed = flank_allowed(site["chrom"], site["pos"] - 1, run.kw, run.known_positions,
                            run.panel_alleles, called, run.sample_variants)
    if linked:
        allowed = merge_allowed(allowed, linked["offset"], linked["base"])
    site_evidence = run.evidence.get(key)
    if site_evidence is None:
        return empty_counts(), allowed
    return materialise_counts([site_evidence[name] for name in groups], allowed), allowed


def _evaluate(run, site, counts):
    return evaluate_site(run.args, site, counts, run.panel_alts_by_pos, run.tki_profiles, run.panel_sites_expected)


def provisional_calls(run):
    """Round one: forgive every panel ALT at a neighbouring position and see which ALTs are called."""
    provisional_called = set()
    every_panel_allele = run.every_panel_allele
    for site in run.sites:
        counts, _ = site_counts(run, site, every_panel_allele, run.read_sets)
        record = _evaluate(run, site, counts)
        if record["status"] in ("DETECTED", "SUBCLONAL"):
            provisional_called.add((site["chrom"], site["pos"] - 1, site["alt"]))
    return provisional_called


def _call_site(run, site, provisional_called, linked_alleles, linked_header):
    """Round two for one site: the record, with its linked neighbour (if any) judged.

    Returns the record, the accepted or under-review linked neighbour, and the
    site's key.  ``linked_alleles`` and ``linked_header`` collect the accepted
    neighbours for the codon check and the file header.
    """
    args = run.args
    read_sets = run.read_sets
    evidence = run.evidence
    reference_flanks = run.reference_flanks

    counts, allowed = site_counts(run, site, provisional_called, read_sets)
    record = _evaluate(run, site, counts)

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
        trial_counts, trial_allowed = site_counts(run, site, provisional_called, read_sets, candidate)
        trial = _evaluate(run, site, trial_counts)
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
        site["chrom"], site["pos"] - 1, allowed, reference_flanks, run.sample_variants, linked
    )
    return record, linked, key


def _add_read_set_columns(run, record, site, provisional_called, linked):
    """Depth, ALT reads and VAF for the fusion and non-fusion reads separately."""
    for name in (FUSION, NONFUSION):
        if run.fusion_region is None:
            record.update({f"depth_{name}": "NA", f"ad_alt_{name}": "NA", f"vaf_{name}_percent": "NA"})
            continue
        part, _ = site_counts(run, site, provisional_called, (name,), linked)
        part_depth = sum(part[f"{b}_{s}"] for b in BASES for s in ("fwd", "rev"))
        part_alt = part[f"{site['alt']}_fwd"] + part[f"{site['alt']}_rev"]
        record.update({
            f"depth_{name}": part_depth,
            f"ad_alt_{name}": part_alt,
            f"vaf_{name}_percent": round(100.0 * part_alt / part_depth, 3) if part_depth else 0.0,
        })


def _mutation_row(run, record, site, linked, key):
    """The row a site contributes to the mutations table, or None."""
    args = run.args
    review_codon = (
        review_codon_record(record, site, linked, run.reference_flanks.get(key), run.tki_profiles)
        if record["status"] == "REVIEW" and linked else None
    )
    if review_codon:
        # The audit row stays the panel allele's; the row to review
        # names the codon the reads carry.
        record["codon_context_status"] = "LINKED_NEIGHBOUR_IN_CODON"
        return review_codon
    elif record["status"] in ("DETECTED", "SUBCLONAL", "REVIEW"):
        # Keep SITE_AUDIT in all-sites.tsv for nucleotide-level
        # traceability, but give downstream variant consumers a
        # distinct record type. REVIEW rows go with them: they are
        # what a person has to look at.
        return {**record, "record_type": "SITE_VARIANT"}
    elif args.include_artifacts and record["status"] == "ARTIFACT":
        return {**record, "record_type": "SITE_VARIANT"}
    return None


def call_sites(run):
    """Call every panel site.

    Returns the all-sites records, the rows for the mutations table, the
    accepted linked neighbours by position (alleles the codon check may use)
    and their descriptions for the file header.
    """
    provisional_called = provisional_calls(run)

    # Round two: forgive only those. A neighbour's ALT that is noise in
    # this sample keeps the reads it appears in out of the count.
    all_results: List[Dict[str, Any]] = []
    detected_mutations: List[Dict[str, Any]] = []
    # Accepted linked neighbours, as alleles the codon check may use.
    linked_alleles: Dict[Tuple[str, int], Dict[str, Dict[str, Any]]] = {}
    linked_header: List[str] = []
    for site in run.sites:
        record, linked, key = _call_site(run, site, provisional_called, linked_alleles, linked_header)
        _add_read_set_columns(run, record, site, provisional_called, linked)
        all_results.append(record)

        row = _mutation_row(run, record, site, linked, key)
        if row is not None:
            detected_mutations.append(row)
    return all_results, detected_mutations, linked_alleles, linked_header
