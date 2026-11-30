"""Codon, amino-acid and TKI-profile logic of the Branford caller."""

import re
from typing import Any, Dict, List, Optional, Tuple, Set


BASES = ("A", "C", "G", "T")


AA3_TO_AA1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
    "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
    "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Ter": "*",
}


CODON_TABLE = {
    "TTT":"F", "TTC":"F", "TTA":"L", "TTG":"L", "TCT":"S", "TCC":"S", "TCA":"S", "TCG":"S",
    "TAT":"Y", "TAC":"Y", "TAA":"*", "TAG":"*", "TGT":"C", "TGC":"C", "TGA":"*", "TGG":"W",
    "CTT":"L", "CTC":"L", "CTA":"L", "CTG":"L", "CCT":"P", "CCC":"P", "CCA":"P", "CCG":"P",
    "CAT":"H", "CAC":"H", "CAA":"Q", "CAG":"Q", "CGT":"R", "CGC":"R", "CGA":"R", "CGG":"R",
    "ATT":"I", "ATC":"I", "ATA":"I", "ATG":"M", "ACT":"T", "ACC":"T", "ACA":"T", "ACG":"T",
    "AAT":"N", "AAC":"N", "AAA":"K", "AAG":"K", "AGT":"S", "AGC":"S", "AGA":"R", "AGG":"R",
    "GTT":"V", "GTC":"V", "GTA":"V", "GTG":"V", "GCT":"A", "GCC":"A", "GCA":"A", "GCG":"A",
    "GAT":"D", "GAC":"D", "GAA":"E", "GAG":"E", "GGT":"G", "GGC":"G", "GGA":"G", "GGG":"G",
}


CDNA_RE = re.compile(r"c\.\((\d+)([ACGT])>([ACGT])\)")


def short_aa_notation(aa_change: str) -> str:
    """Convert 'p.Thr315Ile' to 'T315I'."""
    text = aa_change.strip()
    if text.startswith("p."):
        text = text[2:]
    for three, one in AA3_TO_AA1.items():
        text = text.replace(three, one)
    return text


def variant_classification(aa_change: str, profile: Dict[str, str]) -> Tuple[str, str]:
    """Separate sequence consequence from curated resistance significance."""
    aa = short_aa_notation(aa_change)
    match = re.fullmatch(r"([A-Z*])(\d+)([A-Z*])", aa)
    consequence = "SYNONYMOUS" if match and match.group(1) == match.group(3) else (
        "MISSENSE" if match else "OTHER"
    )
    if consequence == "SYNONYMOUS":
        return consequence, "SYNONYMOUS"
    if any(value in ("Resistant", "Intermediate") for value in profile.values()):
        return consequence, "CURATED_RESISTANCE"
    return consequence, "UNCLASSIFIED"


def codon_groups(sites: List[Dict[str, Any]]) -> Dict[Tuple[str, int], List[Dict[str, Any]]]:
    """Group panel substitutions by transcript codon (cDNA coordinates)."""
    grouped: Dict[Tuple[str, int], List[Dict[str, Any]]] = {}
    for site in sites:
        cpos = site.get("cdna_pos")
        if cpos is not None:
            grouped.setdefault((site["chrom"], (cpos - 1) // 3), []).append(site)
    return grouped


def infer_codon_genomic_positions(group: List[Dict[str, Any]]) -> Optional[Tuple[str, List[int]]]:
    """Infer a codon's genomic positions from its BED anchors (0-based).

    Assumes a plus-strand transcript, as ABL1 is. Anchors must agree on one
    cDNA-to-genome offset. One anchor is enough: no Branford position lies
    within 3 bp of an exon boundary, so every panel codon is contiguous, and if
    one were not, spliced reads would carry the skip inside it,
    collect_codon_haplotypes would drop them all, and the codon would come out
    unresolved rather than wrong.
    """
    c_to_g = {site["cdna_pos"]: site["pos"] - 1 for site in group if site.get("cdna_pos") is not None}
    if not c_to_g:
        return None
    offsets = {g - c for c, g in c_to_g.items()}
    if len(offsets) != 1:
        return None
    codon_start = (group[0]["cdna_pos"] - 1) // 3 * 3 + 1
    return group[0]["chrom"], [c_to_g.get(c, c + next(iter(offsets))) for c in range(codon_start, codon_start + 3)]


def unresolved_codon_records(all_results, group_pos, reason):
    """Retain marginal evidence when complete codon support cannot resolve it."""
    records = []
    for raw in all_results:
        if (raw["chrom"], raw["pos"]) not in group_pos:
            continue
        raw["codon_context_status"] = "CODON_CONTEXT_UNRESOLVED"
        if raw["status"] in ("DETECTED", "SUBCLONAL"):
            records.append({
                **raw, "record_type": "CODON_CONTEXT_UNRESOLVED",
                "mutation": "CODON_CONTEXT_UNRESOLVED", "aa_change": "",
                "consequence": "OTHER", "resistance_class": "UNCLASSIFIED",
                "filter_reason": reason,
            })
    return records


def tki_columns(profile: Dict[str, str]) -> Dict[str, str]:
    return {drug.lower(): profile.get(drug, "Unknown")
            for drug in ("Imatinib", "Dasatinib", "Nilotinib", "Bosutinib", "Ponatinib", "Asciminib")}


def review_codon_record(
    record: Dict[str, Any],
    site: Dict[str, Any],
    linked: Dict[str, Any],
    flanks: Optional[Tuple[str, str]],
    tki_profiles: Dict[str, Dict[str, str]],
) -> Optional[Dict[str, Any]]:
    """A REVIEW site whose linked neighbour is in the same codon, as the codon it reads.

    T315I's c.944C>T with c.945T>G on the same reads is ATG, Met: the row a
    person reviews has to say T315M. An accepted pair gets there through the
    codon check; a REVIEW pair is not called, so the codon is never resolved,
    and the site's own annotation would name the wrong amino acid. Counts stay
    the site's, with the neighbour forgiven. Returns None when the neighbour
    lies outside the codon or the codon cannot be read from the flanks.
    """

    cdna = site.get("cdna_pos")
    if cdna is None or not flanks:
        return None
    ref_left, ref_right = flanks
    k = len(ref_left)
    index = (cdna - 1) % 3
    neighbour = index + linked["offset"]
    if not 0 <= neighbour <= 2:
        return None
    bases = []
    for codon_index in range(3):
        offset = codon_index - index
        if offset == 0:
            bases.append(site["ref"])
        elif -k <= offset < 0:
            bases.append(ref_left[offset + k])
        elif 0 < offset <= k:
            bases.append(ref_right[offset - 1])
        else:
            return None
    ref_codon = "".join(bases)
    bases[index], bases[neighbour] = site["alt"], linked["base"]
    alt_codon = "".join(bases)
    ref_aa, alt_aa = CODON_TABLE.get(ref_codon), CODON_TABLE.get(alt_codon)
    if not ref_aa or not alt_aa:
        return None
    codon_number = (cdna - 1) // 3
    three = lambda one: next((name for name, letter in AA3_TO_AA1.items() if letter == one), one)  # noqa: E731
    aa_mut = f"{ref_aa}{codon_number + 1}{alt_aa}"
    profile = tki_profiles.get(aa_mut, {})
    consequence, resistance_class = variant_classification(aa_mut, profile)
    return {
        **record, **tki_columns(profile),
        "record_type": "CODON_HAPLOTYPE", "pos": site["pos"] - index, "ref": ref_codon, "alt": alt_codon,
        "mutation": aa_mut, "aa_change": f"p.{three(ref_aa)}{codon_number + 1}{three(alt_aa)}",
        "name": f"NM_005157.6:c.({codon_number * 3 + 1}_{codon_number * 3 + 3}{ref_codon}>{alt_codon})",
        "consequence": consequence, "resistance_class": resistance_class,
        "codon_context_status": "LINKED_NEIGHBOUR_IN_CODON",
    }
