"""Context masks of the Branford caller: which alternate bases a neighbouring position forgives."""

from typing import Any, Dict, List, Optional, Tuple, Set


# A flank mask entry says which bases a read may show at one flanking offset
# without its context counting as dirty: True forgives any base (a
# --known-variants position), a set forgives exactly those bases, and an empty
# set or False forgives nothing.
MaskEntry = Any


NO_BASE: frozenset = frozenset()


def forgives(entry: MaskEntry, base: str) -> bool:
    """Whether a flank mask entry forgives ``base`` at its offset."""

    if entry is True:
        return True
    if not entry:
        return False
    return base in entry


def context_is_clean(
    read_seq: str, ref_seq: str, mask: Tuple[MaskEntry, ...]
) -> bool:
    """Compare a flank to the reference, forgiving what the mask allows."""

    if len(read_seq) != len(ref_seq):
        return False
    for index, (read_base, ref_base) in enumerate(zip(read_seq, ref_seq)):
        if read_base == ref_base:
            continue
        if index < len(mask) and forgives(mask[index], read_base):
            continue
        return False
    return True


def flank_offsets(window: int) -> List[int]:
    """Genomic offsets of the flank, left then right: -window..-1, 1..window."""

    return [*range(-window, 0), *range(1, window + 1)]


def masks_from_offsets(allowed: Dict[int, MaskEntry], window: int) -> Tuple[Tuple[MaskEntry, ...], Tuple[MaskEntry, ...]]:
    left = tuple(allowed.get(offset, NO_BASE) for offset in range(-window, 0))
    right = tuple(allowed.get(offset, NO_BASE) for offset in range(1, window + 1))
    return left, right


def offsets_from_masks(left: Tuple[MaskEntry, ...], right: Tuple[MaskEntry, ...]) -> Dict[int, MaskEntry]:
    allowed = {index - len(left): entry for index, entry in enumerate(left)}
    allowed.update({index + 1: entry for index, entry in enumerate(right)})
    return allowed


def merge_allowed(allowed: Dict[int, MaskEntry], offset: int, base: str) -> Dict[int, MaskEntry]:
    """``allowed`` with one more base forgiven at ``offset``."""

    merged = dict(allowed)
    entry = merged.get(offset, NO_BASE)
    if entry is not True:
        merged[offset] = frozenset(entry or ()) | {base}
    return merged
