"""One pass over the reads of the Branford caller: CIGAR walk, per-site evidence and counts."""

import bisect
import re
from typing import Any, Dict, List, Optional, Tuple, Set
import pysam
from bcr_abl_read_quality import ReadQualityFilter

from bcr_abl_branford_masks import (
    MaskEntry,
    NO_BASE,
    forgives,
    context_is_clean,
    offsets_from_masks,
)
from bcr_abl_branford_codons import (
    BASES,
)


def collect_codon_haplotypes(
    bam: pysam.AlignmentFile,
    chrom: str,
    positions: List[int],
    min_baseq: int,
    min_mapq: int,
    read_filter: Optional[ReadQualityFilter] = None,
    reference_context: Optional[Tuple[str, str, Tuple[MaskEntry, ...], Tuple[MaskEntry, ...]]] = None,
    fusion_region: Optional[Tuple[frozenset, int, int]] = None,
    fusion_only: bool = False,
) -> Dict[Tuple[str, bool], Dict[str, Any]]:
    """Count full codons once per read, retaining supplementary-only ABL signal."""
    target = sorted(set(positions))
    by_read = {}
    if not target:
        return {}
    for aln in bam.fetch(chrom, target[0], target[-1] + 1):
        if aln.is_unmapped or aln.is_duplicate or aln.is_qcfail or aln.is_secondary:
            continue
        if (aln.mapping_quality or 0) < min_mapq:
            continue
        if read_filter is not None and not read_filter.passes(aln):
            continue
        if fusion_only and not is_fusion_read(aln, fusion_region):
            continue
        # A codon is only interpretable when all three bases come from one
        # uninterrupted aligned segment: no insertion, deletion or reference
        # skip may fall between its bases.
        if _indel_or_skip_spans_interval(aln, target[0], target[-1]):
            continue
        qname_key = (aln.query_name, aln.is_read1, aln.is_read2)
        rank = (0 if not aln.is_supplementary else 1, -(aln.mapping_quality or 0), aln.reference_start)
        bases: Dict[int, Tuple[str, int, bool]] = {}
        query_positions = {}
        qualities = aln.query_qualities
        sequence = (aln.query_sequence or "").upper()
        for rpos, kind, qpos, _, _ in cigar_events(aln, target, 0):
            if kind != "base":
                continue
            bq = qualities[qpos] if qualities is not None else 30
            base = sequence[qpos]
            if base in BASES and bq >= min_baseq:
                bases[rpos] = (base, bq, aln.is_reverse)
                query_positions[rpos] = qpos
        # Rank only alignments that can provide a complete usable codon.
        if not set(target).issubset(bases):
            continue
        clean_context = None
        if reference_context is not None:
            left, right, left_mask, right_mask = reference_context
            q_start, q_end = min(query_positions.values()), max(query_positions.values()) + 1
            if q_start >= len(left) and q_end + len(right) <= len(sequence):
                clean_context = context_is_clean(sequence[q_start - len(left):q_start], left, left_mask) and context_is_clean(
                    sequence[q_end:q_end + len(right)], right, right_mask
                )
        old = by_read.get(qname_key)
        if old is None or rank < old[0]:
            by_read[qname_key] = (rank, bases, clean_context)
    out: Dict[Tuple[str, bool], Dict[str, Any]] = {}
    for _, bases, clean_context in by_read.values():
        # Codon positions are passed in transcript order and can be genomic +1.
        if not all(pos in bases for pos in positions):
            continue
        codon = "".join(bases[pos][0] for pos in positions)
        reverse = bases[positions[0]][2]
        item = out.setdefault((codon, reverse), {"count": 0, "bq_sum": 0, "kmer_total": 0, "kmer_clean": 0, "excluded": 0})
        # The clean rate is an audit of all reads, as for a single site...
        if clean_context is not None:
            item["kmer_total"] += 1
            item["kmer_clean"] += int(clean_context)
        # ...but a dirty flank makes the read evidence for no haplotype.
        if clean_context is False:
            item["excluded"] += 1
            continue
        item["count"] += 1
        item["bq_sum"] += sum(bases[pos][1] for pos in positions) / 3
    return out


def _indel_or_skip_spans_interval(aln: pysam.AlignedSegment, first: int, last: int) -> bool:
    """Return whether an insertion, deletion, or reference skip crosses codon bases."""
    ref_pos = aln.reference_start
    for op, length in aln.cigartuples or ():
        if op == 1:  # insertion between reference bases
            if first < ref_pos <= last:
                return True
        elif op in (2, 3):  # deletion or reference skip
            if ref_pos <= last and ref_pos + length > first:
                return True
            ref_pos += length
        elif op in (0, 7, 8):  # aligned bases
            ref_pos += length
    return False


FUSION, NONFUSION = "fusion", "nonfusion"


def parse_region(text: Optional[str]) -> Optional[Tuple[frozenset, int, int]]:
    """'chr22:23522552-23660224' -> ({'chr22', '22'}, 23522552, 23660224); 1-based, inclusive."""

    if not text:
        return None
    match = re.fullmatch(r"\s*([^:\s]+):(\d[\d,]*)-(\d[\d,]*)\s*", str(text))
    if not match:
        raise ValueError(f"Invalid region {text!r}: expected chrom:start-end")
    chrom = match.group(1)
    start, end = (int(match.group(index).replace(",", "")) for index in (2, 3))
    if end < start:
        raise ValueError(f"Invalid region {text!r}: end before start")
    alias = chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"
    return frozenset({chrom, alias}), start, end


def is_fusion_read(aln: pysam.AlignedSegment, region: Optional[Tuple[frozenset, int, int]]) -> bool:
    """Whether the read also aligns in the fusion-partner region, by its SA tag."""

    if region is None or not aln.has_tag("SA"):
        return False
    names, start, end = region
    for entry in str(aln.get_tag("SA")).split(";"):
        fields = entry.split(",")
        if len(fields) < 2 or fields[0] not in names:
            continue
        try:
            position = int(fields[1])
        except ValueError:
            continue
        if start <= position <= end:
            return True
    return False


class SiteEvidence:
    """What one read set says about one panel position, before any flank policy.

    Reads are kept by base, strand and flank signature -- the flank bases that
    differ from the reference, as (genomic offset, base) -- so any policy for
    which differences to forgive can be applied afterwards without reading the
    BAM again. A signature of None means the flank could not be checked (no
    reference, or the read ends inside the window); () means it is clean.
    The key also says whether the window is one gapless aligned block: only
    then is a flank difference a substitution rather than an indel or a
    soft-clip seen through read offsets. Each entry is [reads, base-quality
    sum at the site, base-quality sums at the signature's flank differences,
    in signature order].
    """

    __slots__ = ("alleles", "refskip", "deletion", "insertion", "low_baseq", "unfiltered",
                 "flank_reads", "flank_alt", "flank_alt_bq", "flank_masked")

    def __init__(self) -> None:
        self.alleles: Dict[Tuple[str, str, Optional[Tuple], bool], List[Any]] = {}
        self.refskip = 0
        self.deletion = 0
        self.insertion = 0
        self.low_baseq = 0
        self.unfiltered = {base: 0 for base in BASES}
        # Substitutions beside the site, counted only in reads whose window is
        # one gapless aligned block (read offset == genomic offset) and only at
        # flank bases that pass --min-base-quality: what the sample carries
        # there, as opposed to what a homopolymer indel makes it look like.
        self.flank_reads = {"fwd": 0, "rev": 0}
        self.flank_alt: Dict[Tuple[int, str, str], int] = {}
        self.flank_alt_bq: Dict[Tuple[int, str], int] = {}
        # Gapless reads whose flank difference at an offset is below
        # --min-base-quality or not ACGT: neither that allele nor the
        # reference there, so they leave that offset's depth.
        self.flank_masked: Dict[Tuple[int, str], int] = {}


def empty_counts() -> Dict[str, Any]:
    counts: Dict[str, Any] = {f"{base}_{strand}": 0 for base in BASES for strand in ("fwd", "rev")}
    counts.update({
        "refskip": 0,
        "deletion": 0,
        "insertion": 0,
        "low_baseq": 0,
        "base_qual_sum": {b: 0 for b in BASES},
        "base_qual_count": {b: 0 for b in BASES},
        "kmer_clean_count": {b: 0 for b in BASES},
        "kmer_total_count": {b: 0 for b in BASES},
        # Counted before --min-base-quality is applied. The quality filter
        # changes the denominator that VAF is computed against, so anything
        # comparing these calls against another platform needs counts that
        # do not move when the threshold is tuned.
        "unfiltered": {b: 0 for b in BASES},
        # Reads whose flanking bases disagree with the reference: not
        # counted for any allele (see FLANKING CONTEXT in the module docs).
        "context_excluded": {b: 0 for b in BASES},
    })
    return counts


def cigar_events(aln: pysam.AlignedSegment, targets: List[int], window: int) -> List[Tuple]:
    """Where each sorted 0-based target falls in one alignment.

    Returns (target, kind, query_pos, insertion_follows, gapless_window) with
    kind "base", "del" or "skip" -- what a pileup column would say about this
    read, without walking every column in between. gapless_window is whether
    the ``window`` bases either side sit in the same gapless aligned block.
    """

    events: List[Tuple] = []
    ref = aln.reference_start
    if ref is None or ref < 0:
        return events
    count = len(targets)
    index = bisect.bisect_left(targets, ref)
    if index >= count:
        return events
    ops = aln.cigartuples or ()
    cigar = aln.cigarstring or ""
    if "=" in cigar or "X" in cigar:
        merged: List[Tuple[int, int]] = []
        for op, length in ops:
            op = 0 if op in (7, 8) else op
            if merged and op == 0 and merged[-1][0] == 0:
                merged[-1] = (0, merged[-1][1] + length)
            else:
                merged.append((op, length))
        ops = merged
    query = 0
    last_op = len(ops) - 1
    for op_index, (op, length) in enumerate(ops):
        if op == 0:
            end = ref + length
            while index < count and targets[index] < end:
                target = targets[index]
                insertion = target == end - 1 and op_index < last_op and ops[op_index + 1][0] == 1
                gapless = target - window >= ref and target + window < end
                events.append((target, "base", query + target - ref, insertion, gapless))
                index += 1
            ref = end
            query += length
        elif op in (2, 3):
            end = ref + length
            while index < count and targets[index] < end:
                events.append((targets[index], "del" if op == 2 else "skip", None, False, False))
                index += 1
            ref = end
        elif op in (1, 4):
            query += length
        if index >= count:
            break
    return events


def scan_positions(
    bam: pysam.AlignmentFile,
    chrom: str,
    positions_0based: Set[int],
    min_baseq: int,
    min_mapq: int,
    contexts: Optional[Dict[int, Tuple[str, str]]] = None,
    read_filter: Optional[ReadQualityFilter] = None,
    fusion_region: Optional[Tuple[frozenset, int, int]] = None,
) -> Dict[int, Dict[str, SiteEvidence]]:
    """Read every alignment over the panel once and record what it says at each position.

    This replaces a pileup over the whole span. A cDNA read spans the ABL1
    introns as reference skips, so a pileup visits ~17 000 columns -- nearly all
    intronic -- at full depth to reach 52; one fetch with a CIGAR walk per read
    gives the same counts in about a tenth of the time (D25).

    Each read is counted once per position. When a read has several usable
    alignments over a position, the primary wins over a supplementary, then
    the higher mapping quality, then the first in BAM order -- as the pileup
    implementation did.
    """

    targets = sorted(positions_0based)
    evidence = {position: {FUSION: SiteEvidence(), NONFUSION: SiteEvidence()} for position in targets}
    if not targets:
        return evidence
    contexts = contexts or {}
    window = max((len(left) for left, _ in contexts.values()), default=0)
    first, last = targets[0], targets[-1] + 1

    def usable(aln) -> bool:
        if aln.is_unmapped or aln.is_duplicate or aln.is_qcfail or aln.is_secondary:
            return False
        if (aln.mapping_quality or 0) < min_mapq:
            return False
        return read_filter is None or read_filter.passes(aln)

    # Which reads have more than one usable alignment here; only those need
    # ranking. (This pass also settles the read-quality filter for every
    # alignment of a read before any is counted.)
    seen: Dict[Tuple, int] = {}
    for aln in bam.fetch(chrom, first, last):
        if usable(aln):
            key = (aln.query_name, aln.is_read1, aln.is_read2)
            seen[key] = seen.get(key, 0) + 1
    several = {key for key, number in seen.items() if number > 1}

    def tally(aln, sequence, qualities, fusion, event) -> None:
        target, kind, qpos, insertion, gapless = event
        site = evidence[target][FUSION if fusion else NONFUSION]
        if kind == "skip":
            site.refskip += 1
            return
        if kind == "del":
            site.deletion += 1
            return
        base = sequence[qpos]
        if base not in BASES:
            return
        site.unfiltered[base] += 1
        if insertion:
            site.insertion += 1
        strand = "rev" if aln.is_reverse else "fwd"
        signature = None
        context = contexts.get(target)
        if context is not None:
            ref_left, ref_right = context
            k = len(ref_left)
            if qpos >= k and qpos + 1 + k <= len(sequence):
                read_left = sequence[qpos - k:qpos]
                read_right = sequence[qpos + 1:qpos + 1 + k]
                if read_left == ref_left and read_right == ref_right:
                    signature = ()
                else:
                    signature = tuple(
                        (i - k, b) for i, (b, r) in enumerate(zip(read_left, ref_left)) if b != r
                    ) + tuple(
                        (i + 1, b) for i, (b, r) in enumerate(zip(read_right, ref_right)) if b != r
                    )
                if gapless:
                    site.flank_reads[strand] += 1
                    for offset, flank_base in signature:
                        flank_bq = qualities[qpos + offset] if qualities is not None else 30
                        if flank_base in BASES and flank_bq >= min_baseq:
                            key = (offset, flank_base, strand)
                            site.flank_alt[key] = site.flank_alt.get(key, 0) + 1
                            site.flank_alt_bq[(offset, flank_base)] = site.flank_alt_bq.get((offset, flank_base), 0) + flank_bq
                        else:
                            site.flank_masked[(offset, strand)] = site.flank_masked.get((offset, strand), 0) + 1
        bq = qualities[qpos] if qualities is not None else 30
        if min_baseq > 0 and bq < min_baseq:
            site.low_baseq += 1
            return
        key = (base, strand, signature, bool(gapless))
        slot = site.alleles.get(key)
        if slot is None:
            slot = site.alleles[key] = [0, 0, [0] * len(signature or ())]
        slot[0] += 1
        slot[1] += bq
        # Base quality at each flank difference, for judging a neighbour that
        # rides on the site's ALT reads (D25, linked neighbours).
        for index, (offset, _) in enumerate(signature or ()):
            slot[2][index] += qualities[qpos + offset] if qualities is not None else 30

    best: Dict[Tuple, Tuple] = {}
    for aln in bam.fetch(chrom, first, last):
        if not usable(aln):
            continue
        events = cigar_events(aln, targets, window)
        if not events:
            continue
        key = (aln.query_name, aln.is_read1, aln.is_read2)
        if key in several:
            rank = (0 if not aln.is_supplementary else 1, -(aln.mapping_quality or 0))
            for event in events:
                previous = best.get((event[0], key))
                if previous is None or rank < previous[0]:
                    best[(event[0], key)] = (rank, aln, event)
            continue
        sequence = (aln.query_sequence or "").upper()
        qualities = aln.query_qualities
        fusion = is_fusion_read(aln, fusion_region)
        for event in events:
            tally(aln, sequence, qualities, fusion, event)
    for _, aln, event in best.values():
        tally(aln, (aln.query_sequence or "").upper(), aln.query_qualities,
              is_fusion_read(aln, fusion_region), event)
    return evidence


def materialise_counts(evidence: List[SiteEvidence], allowed: Dict[int, MaskEntry]) -> Dict[str, Any]:
    """Counts for the given read sets with flank differences forgiven as ``allowed`` says."""

    counts = empty_counts()
    for site in evidence:
        counts["refskip"] += site.refskip
        counts["deletion"] += site.deletion
        counts["insertion"] += site.insertion
        counts["low_baseq"] += site.low_baseq
        for base in BASES:
            counts["unfiltered"][base] += site.unfiltered[base]
        for (base, strand, signature, _), (number, bq_sum, _) in site.alleles.items():
            if signature is not None:
                counts["kmer_total_count"][base] += number
                if not all(forgives(allowed.get(offset, NO_BASE), flank_base) for offset, flank_base in signature):
                    counts["context_excluded"][base] += number
                    continue
                counts["kmer_clean_count"][base] += number
            counts[f"{base}_{strand}"] += number
            counts["base_qual_sum"][base] += bq_sum
            counts["base_qual_count"][base] += number
    return counts


def count_positions_batch(
    bam: pysam.AlignmentFile,
    chrom: str,
    positions_0based: Set[int],
    max_depth: int,
    min_baseq: int,
    min_mapq: int,
    ref_seqs_by_pos: Optional[Dict[Tuple[str, int], Tuple[str, str, Tuple, Tuple]]] = None,
    orig_chrom: Optional[str] = None,
    read_filter: Optional[ReadQualityFilter] = None,
) -> Dict[int, Dict[str, Any]]:
    """Base counts at each position with fixed flank masks (all reads).

    ``max_depth`` is accepted for compatibility; the read scan has no cap.
    """

    contexts: Dict[int, Tuple[str, str]] = {}
    allowed: Dict[int, Dict[int, MaskEntry]] = {}
    for position in positions_0based:
        key = (orig_chrom or chrom, position)
        if ref_seqs_by_pos and key in ref_seqs_by_pos:
            left, right, left_mask, right_mask = ref_seqs_by_pos[key]
            contexts[position] = (left, right)
            allowed[position] = offsets_from_masks(left_mask, right_mask)
    evidence = scan_positions(bam, chrom, positions_0based, min_baseq, min_mapq, contexts, read_filter)
    return {
        position: materialise_counts(list(groups.values()), allowed.get(position, {}))
        for position, groups in evidence.items()
    }
