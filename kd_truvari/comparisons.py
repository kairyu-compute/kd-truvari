"""
Collection of methods with event helpers
that compare events, coordinates, or transform vcf entries.

Accelerated by kd_truvari._rust_core (Myers bit-vector edit distance + O(n) minimal rotation)
with automatic pure-Python fallback under KD_TRUVARI_FORCE_PYTHON=1.
"""
from kd_truvari._accel import (
    get_rust_core,
    py_best_seqsim,
    py_roll_seqsim,
    py_seqsim,
    py_unroll_seqsim,
)


def coords_within(qstart, qend, rstart, rend, end_within):
    """
    Returns if a span is within the provided [start, end). All coordinates assumed 0-based.
    One exception is made for REPL types with anchor bases.
    """
    if qstart in (rstart - 1, rstart) and qend == rend:
        return True
    if end_within:
        ending = qend <= rend
    else:
        ending = qend < rend
    return qstart >= rstart and ending


def best_seqsim(a_seq, b_seq, st_dist):
    """
    Returns best of roll, unroll, and direct sequence similarity.

    `roll_seqsim` is only called when both sequences are < 500bp in length.
    """
    core = get_rust_core()
    if core is not None:
        return core.best_seqsim(a_seq, b_seq, int(st_dist))
    return py_best_seqsim(a_seq, b_seq, int(st_dist))


def best_seqsim_at_least(a_seq, b_seq, st_dist, min_sim, no_roll=False):
    """
    Exact threshold-pruned best sequence similarity for callers discarding results < min_sim.

    Returns the exact similarity float if >= min_sim, otherwise None.
    """
    core = get_rust_core()
    if core is not None:
        return core.best_seqsim_at_least(a_seq, b_seq, int(st_dist), float(min_sim), bool(no_roll))
    sim = py_seqsim(a_seq, b_seq) if no_roll else py_best_seqsim(a_seq, b_seq, int(st_dist))
    return sim if sim >= min_sim else None


def roll_seqsim(a_seq, b_seq):
    """Compare the lexicographically smallest rotations of two sequences."""
    core = get_rust_core()
    if core is not None:
        return core.roll_seqsim(a_seq, b_seq)
    return py_roll_seqsim(a_seq, b_seq)


def overlap_percent(astart, aend, bstart, bend):
    """Calculates the percent of range A which overlaps with range B."""
    if astart >= bstart and aend <= bend:
        return 1
    ovl_start = max(astart, bstart)
    ovl_end = min(aend, bend)
    if ovl_start < ovl_end:
        ovl_pct = float(ovl_end - ovl_start) / (aend - astart)
    else:
        ovl_pct = 0
    return ovl_pct


def overlaps(s1, e1, s2, e2):
    """Check if two start/end ranges have overlap."""
    s_cand = max(s1, s2)
    e_cand = min(e1, e2)
    return s_cand < e_cand


def reciprocal_overlap(astart, aend, bstart, bend):
    """Calculates reciprocal overlap of two ranges."""
    ovl_start = max(astart, bstart)
    ovl_end = min(aend, bend)
    if ovl_start < ovl_end:
        ovl_pct = float(ovl_end - ovl_start) / max(aend - astart, bend - bstart)
    else:
        ovl_pct = 0
    return ovl_pct


def seqsim(allele1, allele2):
    """Calculate global edit-distance sequence similarity of two sequences."""
    core = get_rust_core()
    if core is not None:
        return core.seqsim(allele1, allele2)
    return py_seqsim(allele1, allele2)


def sizesim(sizeA, sizeB):
    """Calculate the size similarity percent and size diff (A - B) for two sizes."""
    if sizeA == 0 or sizeB == 0:
        if sizeA == sizeB:
            return 1, 0
        sizeA = max(sizeA, 1)
        sizeB = max(sizeB, 1)
    return min(sizeA, sizeB) / float(max(sizeA, sizeB)), sizeA - sizeB


def unroll_seqsim(seqA, seqB, p):
    """Unroll two sequences and compare."""
    core = get_rust_core()
    if core is not None:
        return core.unroll_seqsim(seqA, seqB, int(p))
    return py_unroll_seqsim(seqA, seqB, int(p))
