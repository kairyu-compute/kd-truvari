// PointerSV (kd-truvari): MIT-licensed native sequence similarity and rotation core.
// Implements exact global Levenshtein edit distance (Myers 1999 single-word and
// multi-word Ukkonen-banded bit-vector algorithm) and O(n) lexicographically minimal
// rotation (Duval/Zhou two-pointer algorithm), preserving 100% mathematical parity
// with upstream ACEnglish/truvari v5.5.0 (edlib NW distance mode).

/// Find the starting index of the lexicographically smallest rotation of `s`
/// in O(n) time and O(1) extra space.
///
/// For ASCII / valid UTF-8 strings, byte order matches Unicode codepoint order,
/// so the resulting rotation matches Python's `min((s + s)[i:i+n] for i in range(n))`.
#[inline]
pub fn smallest_rotation_idx(s: &[u8]) -> usize {
    let n = s.len();
    if n <= 1 {
        return 0;
    }
    let mut i: usize = 0;
    let mut j: usize = 1;
    let mut k: usize = 0;
    while i < n && j < n && k < n {
        let a = s[(i + k) % n];
        let b = s[(j + k) % n];
        if a == b {
            k += 1;
        } else {
            if a > b {
                i += k + 1;
            } else {
                j += k + 1;
            }
            if i == j {
                j += 1;
            }
            k = 0;
        }
    }
    i.min(j)
}

/// Return the lexicographically smallest rotation of ASCII/UTF-8 bytes into `out`.
#[inline]
pub fn write_smallest_rotation(src: &[u8], out: &mut Vec<u8>) {
    out.clear();
    if src.is_empty() {
        return;
    }
    let idx = smallest_rotation_idx(src);
    out.reserve(src.len());
    out.extend_from_slice(&src[idx..]);
    out.extend_from_slice(&src[..idx]);
}

/// Write ASCII-uppercased copy of `src` into `out`.
#[inline]
pub fn to_ascii_upper_into(src: &[u8], out: &mut Vec<u8>) {
    out.clear();
    out.reserve(src.len());
    for &b in src {
        out.push(b.to_ascii_uppercase());
    }
}

/// Rotate `src` right by `shift` (`0 <= shift < src.len()`) into `out`,
/// matching Python `seq[-shift:] + seq[:-shift]`.
#[inline]
pub fn write_rotated_right(src: &[u8], shift: usize, out: &mut Vec<u8>) {
    out.clear();
    let n = src.len();
    if n == 0 {
        return;
    }
    let s = shift % n;
    if s == 0 {
        out.extend_from_slice(src);
    } else {
        out.reserve(n);
        out.extend_from_slice(&src[n - s..]);
        out.extend_from_slice(&src[..n - s]);
    }
}

/// Strip matching prefix and suffix bytes from two slices.
#[inline]
fn strip_common_affixes<'a>(a: &'a [u8], b: &'a [u8]) -> (&'a [u8], &'a [u8]) {
    let mut start = 0usize;
    let min_len = a.len().min(b.len());
    // Fast word-at-a-time prefix scan
    while start + 8 <= min_len
        && a[start..start + 8] == b[start..start + 8]
    {
        start += 8;
    }
    while start < min_len && a[start] == b[start] {
        start += 1;
    }

    let mut a_end = a.len();
    let mut b_end = b.len();
    while a_end >= start + 8
        && b_end >= start + 8
        && a[a_end - 8..a_end] == b[b_end - 8..b_end]
    {
        a_end -= 8;
        b_end -= 8;
    }
    while a_end > start && b_end > start && a[a_end - 1] == b[b_end - 1] {
        a_end -= 1;
        b_end -= 1;
    }
    (&a[start..a_end], &b[start..b_end])
}

/// Fast single-word Myers' bit-vector global Levenshtein distance for `1 <= a.len() <= 64`.
#[inline]
fn myers_single_word(a: &[u8], b: &[u8]) -> usize {
    let m = a.len();
    debug_assert!(m >= 1 && m <= 64);

    let mut peq = [0u64; 256];
    for (i, &ch) in a.iter().enumerate() {
        peq[ch as usize] |= 1u64 << i;
    }

    let mut pv: u64 = !0u64;
    let mut mv: u64 = 0u64;
    let mut score: usize = m;
    let high_bit: u64 = 1u64 << (m - 1);

    for &ch in b {
        let eq = peq[ch as usize];
        let xv = eq | mv;
        let xh = (((eq & pv).wrapping_add(pv)) ^ pv) | eq;
        let mut ph = mv | !(xh | pv);
        let mut mh = pv & xh;

        if (ph & high_bit) != 0 {
            score += 1;
        } else if (mh & high_bit) != 0 {
            score -= 1;
        }

        ph = (ph << 1) | 1;
        mh <<= 1;
        pv = mh | !(xv | ph);
        mv = ph & xv;
    }
    score
}

/// Multi-word Myers' bit-vector step for one 64-row block.
/// Returns `hout` in `{-1, 0, +1}` (horizontal delta at the bottom row of this block).
#[inline(always)]
fn myers_block_step(
    eq: u64,
    pv: &mut u64,
    mv: &mut u64,
    hin: i8,
    high_bit: u64,
) -> i8 {
    let pv_in = *pv;
    let mv_in = *mv;

    let xv = eq | mv_in;
    let eq_adj = if hin < 0 { eq | 1 } else { eq };
    let xh = (((eq_adj & pv_in).wrapping_add(pv_in)) ^ pv_in) | eq_adj;

    let mut ph = mv_in | !(xh | pv_in);
    let mut mh = pv_in & xh;

    let hout = if (ph & high_bit) != 0 {
        1i8
    } else if (mh & high_bit) != 0 {
        -1i8
    } else {
        0i8
    };

    ph <<= 1;
    mh <<= 1;
    if hin > 0 {
        ph |= 1;
    } else if hin < 0 {
        mh |= 1;
    }

    *pv = mh | !(xv | ph);
    *mv = ph & xv;
    hout
}

/// Reusable scratch buffers for multi-word Myers' bit-vector edit distance,
/// avoiding per-call heap allocations across rotations and chunk pairs.
#[derive(Default)]
pub struct MyersWorkspace {
    peq: Vec<u64>,
    pv: Vec<u64>,
    mv: Vec<u64>,
    score: Vec<usize>,
}

/// Exact k-bounded multi-word Myers' bit-vector global Levenshtein distance (`a.len() > 64`).
/// Returns `Some(d)` if exact edit distance `d <= max_dist`, otherwise `None`.
fn myers_multi_word_bounded_ws(
    a: &[u8],
    b: &[u8],
    max_dist: usize,
    ws: &mut MyersWorkspace,
) -> Option<usize> {
    let m = a.len();
    let n = b.len();
    debug_assert!(m > 64 && m <= n);

    if n - m > max_dist {
        return None;
    }

    let num_blocks = (m + 63) / 64;
    let last_block_len = m - (num_blocks - 1) * 64;
    let last_block_hbit = 1u64 << (last_block_len - 1);

    // Map unique bytes in `a` to compact alphabet indices so Peq stays tiny in cache.
    // Most DNA inputs only use 4-5 distinct symbols (A, C, G, T, N).
    let mut char_map = [0u16; 256];
    let mut alpha_size: usize = 1; // 0 reserved for symbols absent from `a`
    for &ch in a {
        if char_map[ch as usize] == 0 {
            char_map[ch as usize] = alpha_size as u16;
            alpha_size += 1;
        }
    }

    // peq[sym * num_blocks + blk]
    let peq_len = alpha_size * num_blocks;
    ws.peq.clear();
    ws.peq.resize(peq_len, 0u64);
    for (i, &ch) in a.iter().enumerate() {
        let sym = char_map[ch as usize] as usize;
        ws.peq[sym * num_blocks + (i >> 6)] |= 1u64 << (i & 63);
    }

    ws.pv.clear();
    ws.pv.resize(num_blocks, !0u64);
    ws.mv.clear();
    ws.mv.resize(num_blocks, 0u64);
    ws.score.clear();
    ws.score.reserve(num_blocks);
    for blk in 0..num_blocks {
        let end_row = ((blk + 1) * 64).min(m);
        ws.score.push(end_row);
    }

    let mut first_blk: usize = 0;
    let mut last_blk: usize = (max_dist / 64).min(num_blocks - 1);

    for (j_idx, &ch) in b.iter().enumerate() {
        let j = j_idx + 1;
        let sym = char_map[ch as usize] as usize;
        let peq_row = &ws.peq[sym * num_blocks..(sym + 1) * num_blocks];

        let target_last = ((j + max_dist) / 64).min(num_blocks - 1);
        while last_blk < target_last {
            let prev_score = ws.score[last_blk];
            last_blk += 1;
            let blen = if last_blk == num_blocks - 1 {
                last_block_len
            } else {
                64
            };
            ws.pv[last_blk] = !0u64;
            ws.mv[last_blk] = 0u64;
            ws.score[last_blk] = prev_score + blen;
        }

        while first_blk < last_blk && j_idx > max_dist + (first_blk + 1) * 64 {
            first_blk += 1;
        }

        let mut hin: i8 = 1;

        for blk in first_blk..=last_blk {
            let hbit = if blk == num_blocks - 1 {
                last_block_hbit
            } else {
                1u64 << 63
            };
            let hout = myers_block_step(
                peq_row[blk],
                &mut ws.pv[blk],
                &mut ws.mv[blk],
                hin,
                hbit,
            );
            ws.score[blk] = (ws.score[blk] as isize + hout as isize) as usize;
            hin = hout;
        }

        if first_blk == num_blocks - 1 && last_blk == num_blocks - 1 {
            let rem_n = n - j;
            if ws.score[last_blk] > max_dist + rem_n {
                return None;
            }
        }
    }

    if last_blk == num_blocks - 1 && ws.score[num_blocks - 1] <= max_dist {
        Some(ws.score[num_blocks - 1])
    } else {
        None
    }
}

/// Exact bounded global Levenshtein edit distance on raw byte slices using reusable workspace.
#[inline]
pub fn edit_distance_bounded_bytes_ws(
    a: &[u8],
    b: &[u8],
    max_dist: usize,
    ws: &mut MyersWorkspace,
) -> Option<usize> {
    let (a, b) = strip_common_affixes(a, b);
    if a.is_empty() {
        return if b.len() <= max_dist {
            Some(b.len())
        } else {
            None
        };
    }
    if b.is_empty() {
        return if a.len() <= max_dist {
            Some(a.len())
        } else {
            None
        };
    }

    let (short, long) = if a.len() <= b.len() { (a, b) } else { (b, a) };
    let diff = long.len() - short.len();
    if diff > max_dist {
        return None;
    }
    if max_dist == 0 {
        return None;
    }
    if short.len() <= 64 {
        let d = myers_single_word(short, long);
        if d <= max_dist {
            Some(d)
        } else {
            None
        }
    } else {
        myers_multi_word_bounded_ws(short, long, max_dist, ws)
    }
}

/// Exact bounded global Levenshtein edit distance on raw byte slices.
/// Returns `Some(d)` if exact edit distance `d <= max_dist`, otherwise `None`.
#[inline]
pub fn edit_distance_bounded_bytes(a: &[u8], b: &[u8], max_dist: usize) -> Option<usize> {
    let mut ws = MyersWorkspace::default();
    edit_distance_bounded_bytes_ws(a, b, max_dist, &mut ws)
}

/// Exact unbounded global Levenshtein edit distance on raw byte slices using reusable workspace.
#[inline]
pub fn edit_distance_bytes_ws(a: &[u8], b: &[u8], ws: &mut MyersWorkspace) -> usize {
    let (a, b) = strip_common_affixes(a, b);
    if a.is_empty() {
        return b.len();
    }
    if b.is_empty() {
        return a.len();
    }
    let (short, long) = if a.len() <= b.len() { (a, b) } else { (b, a) };
    if short.len() <= 64 {
        return myers_single_word(short, long);
    }

    let diff = long.len() - short.len();
    let max_possible = long.len();
    let mut k = diff.max(32);
    loop {
        let bound = k.min(max_possible);
        if let Some(d) = myers_multi_word_bounded_ws(short, long, bound, ws) {
            return d;
        }
        if bound >= max_possible {
            return max_possible;
        }
        k = k.saturating_mul(2);
    }
}

/// Exact unbounded global Levenshtein edit distance on raw byte slices.
#[inline]
pub fn edit_distance_bytes(a: &[u8], b: &[u8]) -> usize {
    let mut ws = MyersWorkspace::default();
    edit_distance_bytes_ws(a, b, &mut ws)
}

/// Compute exact maximum allowed edit distance `k_max` such that
/// `((totlen - d) as f64) / (totlen as f64) >= min_sim` iff `d <= k_max`.
#[inline]
pub fn max_edit_distance_for_sim(totlen: usize, min_sim: f64) -> Option<usize> {
    if min_sim <= 0.0 {
        return Some(totlen);
    }
    if min_sim > 1.0 {
        return None;
    }
    let tot_f = totlen as f64;
    let est = (tot_f * (1.0 - min_sim)).floor();
    let mut k = if est <= 0.0 {
        0usize
    } else if est >= tot_f {
        totlen
    } else {
        est as usize
    };
    // Exact IEEE-754 boundary adjustment
    while k < totlen && ((totlen - (k + 1)) as f64) / tot_f >= min_sim {
        k += 1;
    }
    while k > 0 && ((totlen - k) as f64) / tot_f < min_sim {
        k -= 1;
    }
    if ((totlen - k) as f64) / tot_f >= min_sim {
        Some(k)
    } else {
        None
    }
}

/// Exact `truvari.seqsim(allele1, allele2)` on raw byte slices.
#[inline]
pub fn seqsim_raw(a: &[u8], b: &[u8]) -> Option<f64> {
    let totlen = a.len() + b.len();
    if totlen == 0 {
        return None;
    }
    let mut ua = Vec::with_capacity(a.len());
    let mut ub = Vec::with_capacity(b.len());
    to_ascii_upper_into(a, &mut ua);
    to_ascii_upper_into(b, &mut ub);
    let d = edit_distance_bytes(&ua, &ub);
    Some(((totlen - d) as f64) / (totlen as f64))
}

/// Exact `truvari.roll_seqsim(a_seq, b_seq)` on raw byte slices.
/// Note: upstream computes `smallest_rotation` before `.upper()`, then calls `seqsim`.
#[inline]
pub fn roll_seqsim_raw(a: &[u8], b: &[u8]) -> Option<f64> {
    let totlen = a.len() + b.len();
    if totlen == 0 {
        return None;
    }
    let mut ra = Vec::with_capacity(a.len());
    let mut rb = Vec::with_capacity(b.len());
    write_smallest_rotation(a, &mut ra);
    write_smallest_rotation(b, &mut rb);
    for x in &mut ra {
        x.make_ascii_uppercase();
    }
    for x in &mut rb {
        x.make_ascii_uppercase();
    }
    let d = edit_distance_bytes(&ra, &rb);
    Some(((totlen - d) as f64) / (totlen as f64))
}

/// Exact `truvari.unroll_seqsim(seqA, seqB, p)` on raw byte slices.
#[inline]
pub fn unroll_seqsim_raw(a: &[u8], b: &[u8], p: i64) -> Option<f64> {
    if b.is_empty() {
        return None;
    }
    let totlen = a.len() + b.len();
    let shift = p.rem_euclid(b.len() as i64) as usize;
    let mut ua = Vec::with_capacity(a.len());
    let mut ub = Vec::with_capacity(b.len());
    to_ascii_upper_into(a, &mut ua);
    write_rotated_right(b, shift, &mut ub);
    for x in &mut ub {
        x.make_ascii_uppercase();
    }
    let d = edit_distance_bytes(&ua, &ub);
    Some(((totlen - d) as f64) / (totlen as f64))
}

/// Core exact `best_seqsim` operating on already-uppercased `ua`/`ub` plus optional
/// precomputed uppercased minimal rotations `ra`/`rb` (when both `< 500`).
///
/// If `max_allowed_dist` is `Some(k_max)`, returns `None` if the exact minimum edit
/// distance across all candidate rotations exceeds `k_max`, or `Some(exact_best_sim)`
/// if any candidate achieves `<= k_max` (guaranteed exact best similarity!).
pub fn best_seqsim_precomputed(
    ua: &[u8],
    ub: &[u8],
    ra: Option<&[u8]>,
    rb: Option<&[u8]>,
    st_dist: i64,
    max_allowed_dist: Option<usize>,
    rot_buf: &mut Vec<u8>,
    ws: &mut MyersWorkspace,
) -> Option<f64> {
    let la = ua.len();
    let lb = ub.len();
    if la == 0 || lb == 0 {
        return None;
    }
    let totlen = la + lb;
    let mut d_best: Option<usize> = None;

    // Helper: evaluate candidate pair using tightest active bound (`d_best - 1` or `max_allowed_dist`).
    let mut check_pair = |x: &[u8], y: &[u8], d_best: &mut Option<usize>| -> bool {
        match (*d_best, max_allowed_dist) {
            (Some(0), _) => return true,
            (Some(best), _) => {
                if let Some(d) = edit_distance_bounded_bytes_ws(x, y, best - 1, ws) {
                    *d_best = Some(d);
                    return d == 0;
                }
                false
            }
            (None, Some(k_max)) => {
                if let Some(d) = edit_distance_bounded_bytes_ws(x, y, k_max, ws) {
                    *d_best = Some(d);
                    return d == 0;
                }
                false
            }
            (None, None) => {
                let d = edit_distance_bytes_ws(x, y, ws);
                *d_best = Some(d);
                d == 0
            }
        }
    };

    // Fast order: when both sequences are < 500bp and pre-rotated, try rolled pair FIRST!
    // For shifted tandem-repeat SVs, rolled comparison often yields a near-zero d_best immediately,
    // collapsing all subsequent unroll + direct comparisons into tiny narrow-band checks.
    if let (Some(r_a), Some(r_b)) = (ra, rb) {
        if check_pair(r_a, r_b, &mut d_best) {
            return Some(1.0);
        }
    }

    // Unroll b by st_dist and -st_dist (deduplicating 0 and identical shifts)
    let fb1 = st_dist.rem_euclid(lb as i64) as usize;
    let fb2 = (-st_dist).rem_euclid(lb as i64) as usize;
    if fb1 != 0 {
        write_rotated_right(ub, fb1, rot_buf);
        if check_pair(ua, rot_buf, &mut d_best) {
            return Some(1.0);
        }
    }
    if fb2 != 0 && fb2 != fb1 {
        write_rotated_right(ub, fb2, rot_buf);
        if check_pair(ua, rot_buf, &mut d_best) {
            return Some(1.0);
        }
    }

    // Direct alignment (bounded tightly by d_best - 1 once an earlier candidate matched!)
    if check_pair(ua, ub, &mut d_best) {
        return Some(1.0);
    }

    // Unroll a by st_dist and -st_dist (deduplicating 0 and identical shifts)
    let fa1 = st_dist.rem_euclid(la as i64) as usize;
    let fa2 = (-st_dist).rem_euclid(la as i64) as usize;
    if fa1 != 0 {
        write_rotated_right(ua, fa1, rot_buf);
        if check_pair(ub, rot_buf, &mut d_best) {
            return Some(1.0);
        }
    }
    if fa2 != 0 && fa2 != fa1 {
        write_rotated_right(ua, fa2, rot_buf);
        if check_pair(ub, rot_buf, &mut d_best) {
            return Some(1.0);
        }
    }

    d_best.map(|d| ((totlen - d) as f64) / (totlen as f64))
}

/// Exact `truvari.best_seqsim(a_seq, b_seq, st_dist)` on raw byte slices.
pub fn best_seqsim_raw(a: &[u8], b: &[u8], st_dist: i64) -> Option<f64> {
    if a.is_empty() || b.is_empty() {
        return None;
    }
    let mut ua = Vec::with_capacity(a.len());
    let mut ub = Vec::with_capacity(b.len());
    to_ascii_upper_into(a, &mut ua);
    to_ascii_upper_into(b, &mut ub);

    let mut ra = Vec::new();
    let mut rb = Vec::new();
    let (ra_opt, rb_opt) = if a.len() < 500 && b.len() < 500 {
        write_smallest_rotation(a, &mut ra);
        write_smallest_rotation(b, &mut rb);
        for x in &mut ra {
            x.make_ascii_uppercase();
        }
        for x in &mut rb {
            x.make_ascii_uppercase();
        }
        (Some(ra.as_slice()), Some(rb.as_slice()))
    } else {
        (None, None)
    };

    let mut rot_buf = Vec::with_capacity(a.len().max(b.len()));
    let mut ws = MyersWorkspace::default();
    best_seqsim_precomputed(&ua, &ub, ra_opt, rb_opt, st_dist, None, &mut rot_buf, &mut ws)
}

/// Exact threshold-pruned `best_seqsim` for callers that discard results below `min_sim`.
/// If `best_seqsim >= min_sim`, returns `Some(exact_best_seqsim)`; else returns `None`.
pub fn best_seqsim_at_least_raw(
    a: &[u8],
    b: &[u8],
    st_dist: i64,
    min_sim: f64,
    no_roll: bool,
) -> Option<f64> {
    if a.is_empty() || b.is_empty() {
        return None;
    }
    let totlen = a.len() + b.len();
    let k_max = max_edit_distance_for_sim(totlen, min_sim)?;

    // Length difference lower bound before even uppercasing
    let len_diff = a.len().abs_diff(b.len());
    if len_diff > k_max {
        return None;
    }

    let mut ua = Vec::with_capacity(a.len());
    let mut ub = Vec::with_capacity(b.len());
    to_ascii_upper_into(a, &mut ua);
    to_ascii_upper_into(b, &mut ub);
    let mut ws = MyersWorkspace::default();

    if no_roll {
        let d = edit_distance_bounded_bytes_ws(&ua, &ub, k_max, &mut ws)?;
        return Some(((totlen - d) as f64) / (totlen as f64));
    }

    let mut ra = Vec::new();
    let mut rb = Vec::new();
    let (ra_opt, rb_opt) = if a.len() < 500 && b.len() < 500 {
        write_smallest_rotation(a, &mut ra);
        write_smallest_rotation(b, &mut rb);
        for x in &mut ra {
            x.make_ascii_uppercase();
        }
        for x in &mut rb {
            x.make_ascii_uppercase();
        }
        (Some(ra.as_slice()), Some(rb.as_slice()))
    } else {
        (None, None)
    };

    let mut rot_buf = Vec::with_capacity(a.len().max(b.len()));
    best_seqsim_precomputed(
        &ua,
        &ub,
        ra_opt,
        rb_opt,
        st_dist,
        Some(k_max),
        &mut rot_buf,
        &mut ws,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reference_dp(a: &[u8], b: &[u8]) -> usize {
        let m = a.len();
        let n = b.len();
        let mut prev: Vec<usize> = (0..=n).collect();
        let mut curr = vec![0usize; n + 1];
        for i in 1..=m {
            curr[0] = i;
            let ai = a[i - 1];
            for j in 1..=n {
                let cost = usize::from(ai != b[j - 1]);
                curr[j] = (prev[j] + 1).min(curr[j - 1] + 1).min(prev[j - 1] + cost);
            }
            std::mem::swap(&mut prev, &mut curr);
        }
        prev[n]
    }

    fn brute_smallest_rotation(s: &[u8]) -> Vec<u8> {
        let n = s.len();
        if n == 0 {
            return Vec::new();
        }
        let mut doubled = Vec::with_capacity(2 * n);
        doubled.extend_from_slice(s);
        doubled.extend_from_slice(s);
        let mut best = &doubled[0..n];
        for i in 1..n {
            let cand = &doubled[i..i + n];
            if cand < best {
                best = cand;
            }
        }
        best.to_vec()
    }

    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            self.0
        }
        fn dna(&mut self, len: usize) -> Vec<u8> {
            const ALPHA: &[u8] = b"ACGTN";
            (0..len).map(|_| ALPHA[(self.next() >> 32) as usize % ALPHA.len()]).collect()
        }
    }

    #[test]
    fn test_smallest_rotation_exhaustive_and_random() {
        // Exhaustive over all binary strings length 1..=10
        for len in 1..=10 {
            for mask in 0..(1u32 << len) {
                let s: Vec<u8> = (0..len)
                    .map(|b| if (mask >> b) & 1 == 1 { b'A' } else { b'T' })
                    .collect();
                let mut got = Vec::new();
                write_smallest_rotation(&s, &mut got);
                assert_eq!(got, brute_smallest_rotation(&s));
            }
        }
        // Random DNA + tandem repeats up to 500bp
        let mut rng = Lcg(777);
        for len in [1, 2, 7, 32, 64, 127, 250, 499] {
            for _ in 0..25 {
                let s = rng.dna(len);
                let mut got = Vec::new();
                write_smallest_rotation(&s, &mut got);
                assert_eq!(got, brute_smallest_rotation(&s));
            }
        }
        // Periodic strings
        let rep = b"ACGTTACGTTACGTTACGTT".to_vec();
        let mut got = Vec::new();
        write_smallest_rotation(&rep, &mut got);
        assert_eq!(got, brute_smallest_rotation(&rep));
    }

    #[test]
    fn test_edit_distance_exact_single_and_multi_word() {
        let mut rng = Lcg(42);
        let lengths: [usize; 16] = [0, 1, 2, 15, 63, 64, 65, 127, 128, 129, 191, 192, 193, 255, 256, 320];
        for &la in &lengths {
            for &lb in &[la, la.saturating_sub(1), la + 1, la.saturating_sub(17), la + 23] {
                for _ in 0..4 {
                    let a = rng.dna(la);
                    let b = rng.dna(lb);
                    let expected = reference_dp(&a, &b);
                    let got = edit_distance_bytes(&a, &b);
                    assert_eq!(got, expected, "unbounded mismatch la={la} lb={lb}");

                    // Test exact bounded thresholds around `expected`
                    if expected > 0 {
                        assert_eq!(
                            edit_distance_bounded_bytes(&a, &b, expected - 1),
                            None,
                            "should be None for k = expected - 1 ({expected} - 1), la={la} lb={lb}"
                        );
                    }
                    assert_eq!(
                        edit_distance_bounded_bytes(&a, &b, expected),
                        Some(expected),
                        "should be Some(expected) for k = expected ({expected}), la={la} lb={lb}"
                    );
                    assert_eq!(
                        edit_distance_bounded_bytes(&a, &b, expected + 1),
                        Some(expected),
                        "should be Some(expected) for k = expected + 1, la={la} lb={lb}"
                    );
                    assert_eq!(
                        edit_distance_bounded_bytes(&a, &b, expected + 65),
                        Some(expected),
                        "should be Some(expected) for k = expected + 65, la={la} lb={lb}"
                    );
                }
            }
        }
    }

    #[test]
    fn test_edit_distance_similar_long_sequences() {
        let mut rng = Lcg(999);
        for len in [200, 600, 1500] {
            let a = rng.dna(len);
            let mut b = a.clone();
            // Introduce ~3% substitutions, insertions, deletions
            for i in (10..len).step_by(35) {
                b[i] = b'G';
            }
            b.insert(50, b'A');
            b.insert(51, b'C');
            b.remove(120);
            let expected = reference_dp(&a, &b);
            assert_eq!(edit_distance_bytes(&a, &b), expected);
            assert_eq!(edit_distance_bounded_bytes(&a, &b, expected - 1), None);
            assert_eq!(edit_distance_bounded_bytes(&a, &b, expected), Some(expected));
        }
        // Ensure adversarial prefix/suffix shifts across 64-row block boundaries stay exact
        let base = rng.dna(260);
        for shift in [1usize, 31, 40, 63, 64, 65, 96, 128] {
            let mut a = vec![b'G'; shift];
            a.extend_from_slice(&base[..260 - shift]);
            let mut b = base[..260 - shift].to_vec();
            b.extend(std::iter::repeat(b'C').take(shift));
            let expected = reference_dp(&a, &b);
            assert_eq!(edit_distance_bytes(&a, &b), expected);
            if expected > 0 {
                assert_eq!(edit_distance_bounded_bytes(&a, &b, expected - 1), None);
            }
            assert_eq!(edit_distance_bounded_bytes(&a, &b, expected), Some(expected));
        }
    }

    #[test]
    fn test_best_seqsim_exact_vs_reference_and_threshold() {
        let mut rng = Lcg(2026);
        for len in [20, 80, 260, 499, 600] {
            for _ in 0..10 {
                let unit = rng.dna(12);
                let mut a = Vec::with_capacity(len);
                while a.len() < len {
                    a.extend_from_slice(&unit);
                }
                a.truncate(len);
                let shift = (rng.next() as usize) % len;
                let mut b = Vec::new();
                write_rotated_right(&a, shift, &mut b);
                // Mutate a few positions
                if len > 10 {
                    b[len / 3] = b'N';
                    b[len / 2] = b'A';
                }
                let st_dist = (rng.next() as i64 % 300) - 150;

                // Reference calculation using reference_dp
                let mut ua = Vec::new();
                let mut ub = Vec::new();
                to_ascii_upper_into(&a, &mut ua);
                to_ascii_upper_into(&b, &mut ub);
                let tot = (ua.len() + ub.len()) as f64;
                let mut best_ref = (tot - reference_dp(&ua, &ub) as f64) / tot;
                for p in [st_dist, -st_dist] {
                    let mut rot = Vec::new();
                    write_rotated_right(&ub, p.rem_euclid(ub.len() as i64) as usize, &mut rot);
                    best_ref = best_ref.max((tot - reference_dp(&ua, &rot) as f64) / tot);
                    write_rotated_right(&ua, p.rem_euclid(ua.len() as i64) as usize, &mut rot);
                    best_ref = best_ref.max((tot - reference_dp(&ub, &rot) as f64) / tot);
                }
                if a.len() < 500 && b.len() < 500 {
                    let ra = brute_smallest_rotation(&a)
                        .into_iter()
                        .map(|c| c.to_ascii_uppercase())
                        .collect::<Vec<_>>();
                    let rb = brute_smallest_rotation(&b)
                        .into_iter()
                        .map(|c| c.to_ascii_uppercase())
                        .collect::<Vec<_>>();
                    best_ref = best_ref.max((tot - reference_dp(&ra, &rb) as f64) / tot);
                }

                let got = best_seqsim_raw(&a, &b, st_dist).unwrap();
                assert_eq!(got.to_bits(), best_ref.to_bits(), "bit mismatch len={len} st_dist={st_dist}");

                // Threshold checks
                assert_eq!(
                    best_seqsim_at_least_raw(&a, &b, st_dist, got, false).map(f64::to_bits),
                    Some(got.to_bits())
                );
                if got < 1.0 {
                    let higher = (got + 1e-6).min(1.0);
                    assert_eq!(best_seqsim_at_least_raw(&a, &b, st_dist, higher, false), None);
                }
            }
        }
    }
}
