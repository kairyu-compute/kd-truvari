// PointerSV (kd-truvari): MIT-licensed batch variant-matching kernel matching
// upstream ACEnglish/truvari v5.5.0 VariantRecord.var_match semantics bit-for-bit.

use std::sync::OnceLock;

use rayon::prelude::*;

use crate::seqsim::{
    best_seqsim_precomputed, edit_distance_bytes_ws, to_ascii_upper_into, write_smallest_rotation,
    MyersWorkspace,
};

static POOL_2: OnceLock<rayon::ThreadPool> = OnceLock::new();
static POOL_3: OnceLock<rayon::ThreadPool> = OnceLock::new();
static POOL_4: OnceLock<rayon::ThreadPool> = OnceLock::new();

fn cached_pool(num_threads: usize) -> Option<&'static rayon::ThreadPool> {
    let slot = match num_threads {
        2 => &POOL_2,
        3 => &POOL_3,
        _ => &POOL_4,
    };
    let n = num_threads.clamp(2, 4);
    Some(slot.get_or_init(|| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .expect("failed to build rayon thread pool")
    }))
}

// Matches kd_truvari.types.SV integer values exactly
pub const SV_DEL: u8 = 1;
pub const SV_INS: u8 = 2;
pub const SV_DUP: u8 = 3;
pub const SV_INV: u8 = 4;

#[derive(Clone, Debug)]
pub struct VariantItem {
    pub svtype: u8,
    pub start: i64,
    pub end: i64,
    pub ins_start: i64,
    pub ins_end: i64,
    pub var_size: i64,
    pub is_resolved: bool,
    pub ref_seq: String,
    pub alt_seq: String,
    pub gt_count: i64,
}

#[derive(Clone, Debug)]
pub struct MatchConfig {
    pub refdist: i64,
    pub pctseq: f64,
    pub pctsize: f64,
    pub pctovl: f64,
    pub typeignore: bool,
    pub no_roll: bool,
    pub dup_to_ins: bool,
    pub short_circuit: bool,
    pub skip_gt: bool,
    pub dynthresh: Option<(i64, i64, Option<i64>, Option<i64>)>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct MatchScoreRow {
    pub state: bool,
    pub seqsim: Option<f64>,
    pub sizesim: Option<f64>,
    pub ovlpct: Option<f64>,
    pub sizediff: Option<i64>,
    pub st_dist: Option<i64>,
    pub ed_dist: Option<i64>,
    pub gt_match: Option<i64>,
    pub score: Option<f64>,
}

struct PreparedVariant<'a> {
    item: &'a VariantItem,
    eff_svtype: u8,
    seq_upper: Vec<u8>,
    alt_upper: Vec<u8>,
    rot_upper: Option<Vec<u8>>,
}

#[inline]
fn calc_dyn_thresh(cfg: &MatchConfig, size: i64) -> f64 {
    let (min_diff, max_diff, s_min_opt, s_max_opt) = cfg.dynthresh.unwrap();
    let s_min = s_min_opt.unwrap_or(2 * min_diff);
    let s_max = s_max_opt.unwrap_or(2 * max_diff);
    let allowed_diff = if size <= s_min {
        min_diff as f64
    } else if size >= s_max {
        max_diff as f64
    } else {
        let scale = (size - s_min) as f64 / (s_max - s_min) as f64;
        (min_diff as f64) + scale * ((max_diff - min_diff) as f64)
    };
    1.0 - allowed_diff / (size as f64)
}

#[inline]
fn get_pctsize(cfg: &MatchConfig, size: i64) -> f64 {
    if cfg.dynthresh.is_some() {
        calc_dyn_thresh(cfg, size)
    } else {
        cfg.pctsize
    }
}

#[inline]
fn get_pctseq(cfg: &MatchConfig, size: i64) -> f64 {
    if cfg.dynthresh.is_some() {
        calc_dyn_thresh(cfg, size)
    } else {
        cfg.pctseq
    }
}

#[inline]
fn sizesim_fn(size_a: i64, size_b: i64) -> (f64, i64) {
    if size_a == 0 || size_b == 0 {
        if size_a == size_b {
            return (1.0, 0);
        }
        let a = size_a.max(1);
        let b = size_b.max(1);
        return ((a.min(b) as f64) / (a.max(b) as f64), a - b);
    }
    ((size_a.min(size_b) as f64) / (size_a.max(size_b) as f64), size_a - size_b)
}

#[inline]
fn reciprocal_overlap_fn(astart: i64, aend: i64, bstart: i64, bend: i64) -> f64 {
    let ovl_start = astart.max(bstart);
    let ovl_end = aend.min(bend);
    if ovl_start < ovl_end {
        let denom = (aend - astart).max(bend - bstart);
        ((ovl_end - ovl_start) as f64) / (denom as f64)
    } else {
        0.0
    }
}

#[inline]
fn overlaps_fn(s1: i64, e1: i64, s2: i64, e2: i64) -> bool {
    s1.max(s2) < e1.min(e2)
}

fn prepare_variants<'a>(items: &'a [VariantItem], cfg: &MatchConfig) -> Vec<PreparedVariant<'a>> {
    items
        .iter()
        .map(|item| {
            let eff_svtype = if cfg.dup_to_ins && item.svtype == SV_DUP {
                SV_INS
            } else {
                item.svtype
            };
            let seq_src = if item.svtype == SV_DEL {
                item.ref_seq.as_bytes()
            } else {
                item.alt_seq.as_bytes()
            };
            let mut seq_upper = Vec::new();
            let mut alt_upper = Vec::new();
            let mut rot_upper = None;

            if cfg.pctseq > 0.0 && item.is_resolved {
                to_ascii_upper_into(seq_src, &mut seq_upper);
                if item.svtype == SV_INV {
                    to_ascii_upper_into(item.alt_seq.as_bytes(), &mut alt_upper);
                }
                if !cfg.no_roll && item.svtype != SV_INV && seq_upper.len() < 500 {
                    // Upstream VariantRecord.seqsim uppercases before calling best_seqsim,
                    // so smallest_rotation runs on `seq_upper`.
                    let mut rot = Vec::with_capacity(seq_upper.len());
                    write_smallest_rotation(&seq_upper, &mut rot);
                    rot_upper = Some(rot);
                }
            }

            PreparedVariant {
                item,
                eff_svtype,
                seq_upper,
                alt_upper,
                rot_upper,
            }
        })
        .collect()
}

fn score_pair(
    b: &PreparedVariant<'_>,
    c: &PreparedVariant<'_>,
    cfg: &MatchConfig,
    rot_buf: &mut Vec<u8>,
    ws: &mut MyersWorkspace,
) -> MatchScoreRow {
    let mut row = MatchScoreRow {
        state: true,
        seqsim: None,
        sizesim: None,
        ovlpct: None,
        sizediff: None,
        st_dist: None,
        ed_dist: None,
        gt_match: None,
        score: None,
    };

    if !cfg.typeignore && b.eff_svtype != c.eff_svtype {
        row.state = false;
        if cfg.short_circuit {
            return row;
        }
    }

    let bstart = b.item.start;
    let bend = b.item.end;
    let cstart = c.item.start;
    let cend = c.item.end;

    if !overlaps_fn(bstart - cfg.refdist, bend + cfg.refdist, cstart, cend) {
        row.state = false;
        if cfg.short_circuit {
            return row;
        }
    }

    let (sz_sim, sz_diff) = sizesim_fn(b.item.var_size, c.item.var_size);
    row.sizesim = Some(sz_sim);
    row.sizediff = Some(sz_diff);
    let m_size = b.item.var_size.min(c.item.var_size);
    if sz_sim < get_pctsize(cfg, m_size) {
        row.state = false;
        if cfg.short_circuit {
            return row;
        }
    }

    if !cfg.skip_gt {
        row.gt_match = Some((b.item.gt_count - c.item.gt_count).abs());
    }

    let ovl = reciprocal_overlap_fn(
        b.item.ins_start,
        b.item.ins_end,
        c.item.ins_start,
        c.item.ins_end,
    );
    row.ovlpct = Some(ovl);
    if ovl < cfg.pctovl {
        row.state = false;
        if cfg.short_circuit {
            return row;
        }
    }

    let st_dist = bstart - cstart;
    let ed_dist = bend - cend;

    if cfg.pctseq > 0.0 && b.item.is_resolved && c.item.is_resolved {
        let ssim = if b.item.ref_seq == c.item.ref_seq && b.item.alt_seq == c.item.alt_seq {
            1.0
        } else if b.item.svtype == SV_INV && c.item.svtype == SV_INV {
            let tot = b.alt_upper.len() + c.alt_upper.len();
            let d = edit_distance_bytes_ws(&b.alt_upper, &c.alt_upper, ws);
            ((tot - d) as f64) / (tot as f64)
        } else if cfg.no_roll || st_dist == 0 || ed_dist == 0 {
            let tot = b.seq_upper.len() + c.seq_upper.len();
            let d = edit_distance_bytes_ws(&b.seq_upper, &c.seq_upper, ws);
            ((tot - d) as f64) / (tot as f64)
        } else {
            let (ra, rb) = if b.seq_upper.len() < 500 && c.seq_upper.len() < 500 {
                (b.rot_upper.as_deref(), c.rot_upper.as_deref())
            } else {
                (None, None)
            };
            best_seqsim_precomputed(
                &b.seq_upper,
                &c.seq_upper,
                ra,
                rb,
                st_dist,
                None,
                rot_buf,
                ws,
            )
            .unwrap_or(0.0)
        };
        row.seqsim = Some(ssim);
        if ssim < get_pctseq(cfg, m_size) {
            row.state = false;
            if cfg.short_circuit {
                return row;
            }
        }
    } else {
        row.seqsim = Some(0.0);
    }

    row.st_dist = Some(st_dist);
    row.ed_dist = Some(ed_dist);
    if let (Some(ss), Some(sz), Some(ov)) = (row.seqsim, row.sizesim, row.ovlpct) {
        row.score = Some((ss + sz + ov) / 3.0 * 100.0);
    }
    row
}

/// Score an entire `len(base) x len(comp)` bench chunk matrix in native Rust.
/// Uses a local rayon thread pool only when the chunk has enough pairs (`>= 16`)
/// and `max_threads > 1`, keeping small chunks zero-overhead and respecting `--memory-budget`.
pub fn score_bench_matrix(
    base: &[VariantItem],
    comp: &[VariantItem],
    cfg: &MatchConfig,
    max_threads: usize,
) -> Vec<MatchScoreRow> {
    let nb = base.len();
    let nc = comp.len();
    let total = nb * nc;
    if total == 0 {
        return Vec::new();
    }

    let prep_b = prepare_variants(base, cfg);
    let prep_c = prepare_variants(comp, cfg);

    if total >= 32 && max_threads > 1 {
        let num_threads = max_threads.min(4).min(total);
        if let Some(pool) = cached_pool(num_threads) {
            return pool.install(|| {
                (0..total)
                    .into_par_iter()
                    .map_init(
                        || (Vec::<u8>::with_capacity(512), MyersWorkspace::default()),
                        |(rot_buf, ws), idx| {
                            let bi = idx / nc;
                            let ci = idx % nc;
                            score_pair(&prep_b[bi], &prep_c[ci], cfg, rot_buf, ws)
                        },
                    )
                    .collect()
            });
        }
    }

    let mut out = Vec::with_capacity(total);
    let mut rot_buf = Vec::with_capacity(512);
    let mut ws = MyersWorkspace::default();
    for b in &prep_b {
        for c in &prep_c {
            out.push(score_pair(b, c, cfg, &mut rot_buf, &mut ws));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_score_bench_matrix_exact_and_parallel() {
        let b = vec![VariantItem {
            svtype: SV_INS,
            start: 1000,
            end: 1001,
            ins_start: 950,
            ins_end: 1051,
            var_size: 100,
            is_resolved: true,
            ref_seq: "A".to_string(),
            alt_seq: format!("A{}", "ACGT".repeat(25)),
            gt_count: 1,
        }];
        let c = vec![VariantItem {
            svtype: SV_INS,
            start: 1012,
            end: 1013,
            ins_start: 962,
            ins_end: 1063,
            var_size: 100,
            is_resolved: true,
            ref_seq: "A".to_string(),
            alt_seq: format!("A{}", "GTAC".repeat(25)),
            gt_count: 2,
        }];
        let cfg = MatchConfig {
            refdist: 500,
            pctseq: 0.7,
            pctsize: 0.7,
            pctovl: 0.0,
            typeignore: false,
            no_roll: false,
            dup_to_ins: false,
            short_circuit: false,
            skip_gt: false,
            dynthresh: None,
        };
        let res = score_bench_matrix(&b, &c, &cfg, 1);
        assert_eq!(res.len(), 1);
        assert!(res[0].state);
        assert!(res[0].seqsim.unwrap() > 0.98);
        assert_eq!(res[0].gt_match, Some(1));
        assert_eq!(res[0].st_dist, Some(-12));
        assert_eq!(res[0].ed_dist, Some(-12));

        // Ensure parallel path matches sequential path bit-for-bit on >= 16 pairs
        let b4: Vec<_> = (0..4).map(|_| b[0].clone()).collect();
        let c4: Vec<_> = (0..4).map(|_| c[0].clone()).collect();
        let seq_res = score_bench_matrix(&b4, &c4, &cfg, 1);
        let par_res = score_bench_matrix(&b4, &c4, &cfg, 2);
        assert_eq!(seq_res, par_res);
    }
}
