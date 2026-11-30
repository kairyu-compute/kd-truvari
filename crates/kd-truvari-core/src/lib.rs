// PointerSV (kd-truvari): MIT-licensed PyO3 0.30 (abi3-py311) bindings
// for kd_truvari._rust_core.

pub mod matcher;
pub mod seqsim;

#[cfg(feature = "extension-module")]
mod py_bindings {
    use pyo3::exceptions::PyZeroDivisionError;
    use pyo3::prelude::*;
    use pyo3::types::PyDict;

    use crate::matcher::{score_bench_matrix, MatchConfig, VariantItem};
    use crate::seqsim::{
        best_seqsim_at_least_raw, best_seqsim_raw, edit_distance_bounded_bytes,
        edit_distance_bytes, roll_seqsim_raw, seqsim_raw, unroll_seqsim_raw,
        write_smallest_rotation,
    };

    #[pyfunction]
    fn backend_info(py: Python<'_>) -> PyResult<Py<PyDict>> {
        let d = PyDict::new(py);
        d.set_item("active", "rust")?;
        d.set_item("crate", env!("CARGO_PKG_NAME"))?;
        d.set_item("version", env!("CARGO_PKG_VERSION"))?;
        d.set_item("abi3", "py311")?;
        d.set_item("arch", std::env::consts::ARCH)?;
        d.set_item("os", std::env::consts::OS)?;
        d.set_item("rayon", true)?;
        d.set_item("libhts_linked", false)?;
        Ok(d.unbind())
    }

    #[pyfunction]
    fn edit_distance(a: &str, b: &str) -> usize {
        edit_distance_bytes(a.as_bytes(), b.as_bytes())
    }

    #[pyfunction]
    fn edit_distance_bounded(a: &str, b: &str, max_dist: usize) -> Option<usize> {
        edit_distance_bounded_bytes(a.as_bytes(), b.as_bytes(), max_dist)
    }

    #[pyfunction]
    fn smallest_rotation(s: &str) -> String {
        let mut out = Vec::with_capacity(s.len());
        write_smallest_rotation(s.as_bytes(), &mut out);
        String::from_utf8(out).unwrap_or_else(|_| s.to_string())
    }

    #[pyfunction]
    fn seqsim(a: &str, b: &str) -> PyResult<f64> {
        seqsim_raw(a.as_bytes(), b.as_bytes())
            .ok_or_else(|| PyZeroDivisionError::new_err("division by zero"))
    }

    #[pyfunction]
    fn roll_seqsim(a: &str, b: &str) -> PyResult<f64> {
        roll_seqsim_raw(a.as_bytes(), b.as_bytes())
            .ok_or_else(|| PyZeroDivisionError::new_err("division by zero"))
    }

    #[pyfunction]
    fn unroll_seqsim(a: &str, b: &str, p: i64) -> PyResult<f64> {
        unroll_seqsim_raw(a.as_bytes(), b.as_bytes(), p)
            .ok_or_else(|| PyZeroDivisionError::new_err("integer modulo by zero"))
    }

    #[pyfunction]
    fn best_seqsim(a: &str, b: &str, st_dist: i64) -> PyResult<f64> {
        best_seqsim_raw(a.as_bytes(), b.as_bytes(), st_dist)
            .ok_or_else(|| PyZeroDivisionError::new_err("division by zero"))
    }

    #[pyfunction]
    #[pyo3(signature = (a, b, st_dist, min_sim, no_roll=false))]
    fn best_seqsim_at_least(
        a: &str,
        b: &str,
        st_dist: i64,
        min_sim: f64,
        no_roll: bool,
    ) -> PyResult<Option<f64>> {
        if a.is_empty() || b.is_empty() {
            return Err(PyZeroDivisionError::new_err("division by zero"));
        }
        Ok(best_seqsim_at_least_raw(
            a.as_bytes(),
            b.as_bytes(),
            st_dist,
            min_sim,
            no_roll,
        ))
    }

    type VariantTuple = (u8, i64, i64, i64, i64, i64, bool, String, String, i64);
    type MatchRowTuple = (
        bool,
        Option<f64>,
        Option<f64>,
        Option<f64>,
        Option<i64>,
        Option<i64>,
        Option<i64>,
        Option<i64>,
        Option<f64>,
    );

    #[pyfunction]
    #[pyo3(signature = (
        base_items,
        comp_items,
        refdist,
        pctseq,
        pctsize,
        pctovl,
        typeignore,
        no_roll,
        dup_to_ins,
        short_circuit,
        skip_gt,
        dynthresh=None,
        max_threads=1
    ))]
    #[allow(clippy::too_many_arguments)]
    fn score_bench_matrix_rs(
        py: Python<'_>,
        base_items: Vec<VariantTuple>,
        comp_items: Vec<VariantTuple>,
        refdist: i64,
        pctseq: f64,
        pctsize: f64,
        pctovl: f64,
        typeignore: bool,
        no_roll: bool,
        dup_to_ins: bool,
        short_circuit: bool,
        skip_gt: bool,
        dynthresh: Option<(i64, i64, Option<i64>, Option<i64>)>,
        max_threads: usize,
    ) -> Vec<MatchRowTuple> {
        let to_items = |src: Vec<VariantTuple>| -> Vec<VariantItem> {
            src.into_iter()
                .map(
                    |(svtype, start, end, ins_start, ins_end, var_size, is_resolved, ref_seq, alt_seq, gt_count)| {
                        VariantItem {
                            svtype,
                            start,
                            end,
                            ins_start,
                            ins_end,
                            var_size,
                            is_resolved,
                            ref_seq,
                            alt_seq,
                            gt_count,
                        }
                    },
                )
                .collect()
        };

        let base = to_items(base_items);
        let comp = to_items(comp_items);
        let cfg = MatchConfig {
            refdist,
            pctseq,
            pctsize,
            pctovl,
            typeignore,
            no_roll,
            dup_to_ins,
            short_circuit,
            skip_gt,
            dynthresh,
        };

        let rows = py.detach(|| score_bench_matrix(&base, &comp, &cfg, max_threads));
        rows.into_iter()
            .map(|r| {
                (
                    r.state,
                    r.seqsim,
                    r.sizesim,
                    r.ovlpct,
                    r.sizediff,
                    r.st_dist,
                    r.ed_dist,
                    r.gt_match,
                    r.score,
                )
            })
            .collect()
    }

    #[pymodule]
    fn _rust_core(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_function(wrap_pyfunction!(backend_info, m)?)?;
        m.add_function(wrap_pyfunction!(edit_distance, m)?)?;
        m.add_function(wrap_pyfunction!(edit_distance_bounded, m)?)?;
        m.add_function(wrap_pyfunction!(smallest_rotation, m)?)?;
        m.add_function(wrap_pyfunction!(seqsim, m)?)?;
        m.add_function(wrap_pyfunction!(roll_seqsim, m)?)?;
        m.add_function(wrap_pyfunction!(unroll_seqsim, m)?)?;
        m.add_function(wrap_pyfunction!(best_seqsim, m)?)?;
        m.add_function(wrap_pyfunction!(best_seqsim_at_least, m)?)?;
        m.add_function(wrap_pyfunction!(score_bench_matrix_rs, m)?)?;
        Ok(())
    }
}
