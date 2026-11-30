"""
Native Rust acceleration loader and pure-Python Myers bit-vector fallback for kd-truvari.

Set KD_TRUVARI_FORCE_PYTHON=1 to disable the Rust extension and run all sequence-similarity
and matching paths in pure Python.
"""
from __future__ import annotations

import os
import platform

try:
    from kd_truvari import _rust_core  # type: ignore[attr-defined]
except ImportError:
    _rust_core = None

_TRUTHY = {"1", "true", "yes", "on"}


def force_python_enabled() -> bool:
    """Return True when KD_TRUVARI_FORCE_PYTHON forces pure-Python execution."""
    val = os.environ.get("KD_TRUVARI_FORCE_PYTHON", "").strip().lower()
    return val in _TRUTHY


def use_rust() -> bool:
    """Return True when the compiled Rust core is available and not disabled."""
    return _rust_core is not None and not force_python_enabled()


def get_rust_core():
    """Return the loaded _rust_core module when active, else None."""
    return _rust_core if use_rust() else None


def backend_info() -> dict:
    """Describe the active sequence-similarity and matching backend."""
    forced_py = force_python_enabled()
    if _rust_core is not None and not forced_py:
        info = dict(_rust_core.backend_info())
        info["forced_python"] = False
        info["rust_available"] = True
        return info
    return {
        "active": "python",
        "crate": "kd-truvari-core",
        "version": "0.1.0-rc.1",
        "abi3": "py311",
        "arch": platform.machine(),
        "os": platform.system().lower(),
        "rayon": False,
        "libhts_linked": False,
        "forced_python": forced_py,
        "rust_available": _rust_core is not None,
    }


def py_edit_distance(a: str, b: str) -> int:
    """
    Exact global Levenshtein edit distance in pure Python using Myers' bit-vector algorithm.

    Uses Python arbitrary-precision integers for single-pass word-level bit operations with
    zero external dependencies, matching edlib.align(a, b)["editDistance"] exactly.
    """
    if a == b:
        return 0
    la = len(a)
    lb = len(b)
    start = 0
    lim = la if la < lb else lb
    while start < lim and a[start] == b[start]:
        start += 1
    while la > start and lb > start and a[la - 1] == b[lb - 1]:
        la -= 1
        lb -= 1
    if start == la:
        return lb - start
    if start == lb:
        return la - start
    a = a[start:la]
    b = b[start:lb]
    if len(a) > len(b):
        a, b = b, a

    m = len(a)
    mask = (1 << m) - 1
    high_bit = 1 << (m - 1)
    peq: dict[str, int] = {}
    bit = 1
    for ch in a:
        peq[ch] = peq.get(ch, 0) | bit
        bit <<= 1

    pv = mask
    mv = 0
    score = m
    for ch in b:
        eq = peq.get(ch, 0)
        xv = eq | mv
        xh = ((((eq & pv) + pv) ^ pv) | eq) & mask
        ph = mv | (~(xh | pv) & mask)
        mh = pv & xh
        if ph & high_bit:
            score += 1
        elif mh & high_bit:
            score -= 1
        ph = ((ph << 1) | 1) & mask
        mh = (mh << 1) & mask
        pv = mh | (~(xv | ph) & mask)
        mv = ph & xv
    return score


def py_smallest_rotation(s: str) -> str:
    """Return the lexicographically smallest rotation of s in O(n) time."""
    n = len(s)
    if n <= 1:
        return s
    i, j, k = 0, 1, 0
    while i < n and j < n and k < n:
        a = s[(i + k) % n]
        b = s[(j + k) % n]
        if a == b:
            k += 1
        else:
            if a > b:
                i += k + 1
            else:
                j += k + 1
            if i == j:
                j += 1
            k = 0
    idx = i if i < j else j
    return s[idx:] + s[:idx]


def py_seqsim(allele1: str, allele2: str) -> float:
    """Exact pure-Python equivalent of truvari.seqsim."""
    a = allele1.upper()
    b = allele2.upper()
    totlen = len(a) + len(b)
    d = py_edit_distance(a, b)
    return (totlen - d) / totlen


def py_roll_seqsim(a_seq: str, b_seq: str) -> float:
    """Exact pure-Python equivalent of truvari.roll_seqsim."""
    r_a = py_smallest_rotation(a_seq)
    r_b = py_smallest_rotation(b_seq)
    return py_seqsim(r_a, r_b)


def py_unroll_seqsim(seq_a: str, seq_b: str, p: int) -> float:
    """Exact pure-Python equivalent of truvari.unroll_seqsim."""
    f = p % len(seq_b)
    u_b = seq_b[-f:] + seq_b[:-f]
    return py_seqsim(seq_a, u_b)


def py_best_seqsim(a_seq: str, b_seq: str, st_dist: int) -> float:
    """Exact pure-Python equivalent of truvari.best_seqsim."""
    if len(a_seq) < 500 and len(b_seq) < 500:
        rssm = py_roll_seqsim(a_seq, b_seq)
    else:
        rssm = 0.0
    ua = a_seq.upper()
    ub = b_seq.upper()
    la = len(ua)
    lb = len(ub)
    totlen = la + lb

    best_d = py_edit_distance(ua, ub)
    if best_d == 0:
        return 1.0

    # Deduplicated unrolls of ub
    fb1 = st_dist % lb
    fb2 = (-st_dist) % lb
    if fb1 != 0:
        d = py_edit_distance(ua, ub[-fb1:] + ub[:-fb1])
        if d < best_d:
            best_d = d
    if fb2 != 0 and fb2 != fb1:
        d = py_edit_distance(ua, ub[-fb2:] + ub[:-fb2])
        if d < best_d:
            best_d = d

    # Deduplicated unrolls of ua
    fa1 = st_dist % la
    fa2 = (-st_dist) % la
    if fa1 != 0:
        d = py_edit_distance(ub, ua[-fa1:] + ua[:-fa1])
        if d < best_d:
            best_d = d
    if fa2 != 0 and fa2 != fa1:
        d = py_edit_distance(ub, ua[-fa2:] + ua[:-fa2])
        if d < best_d:
            best_d = d

    sim = (totlen - best_d) / totlen
    return rssm if rssm > sim else sim
