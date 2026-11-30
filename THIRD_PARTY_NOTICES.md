# Third-Party Notices for kd-truvari (PointerSV) 0.1.0rc1

`kd-truvari` (internal codename `PointerSV`) is distributed under the MIT License (see `LICENSE`, preserved verbatim from upstream `ACEnglish/truvari`).

## Upstream Project Attribution

- **Project**: Truvari (`ACEnglish/truvari`)
- **Repository**: https://github.com/ACEnglish/truvari
- **Pinned baseline**: Release `v5.5.0`, commit `fa97db45fd8a892953f9196408b3966427bf4b1e` (tagged immutably in this repository as `truvari-5.5.0-baseline`)
- **Author and copyright**: Copyright 2024 Adam English (`ACEnglish`)
- **License**: MIT License
- **Reference citation**: English, A. C., Menon, V. K., Gibbs, R. A., Metcalf, G. A., & Sedlazeck, F. J. (2022). Truvari: refined structural variant comparison preserves allelic diversity. Genome Biology, 23(1), 271.

## Compiled Rust Extension Dependencies (`crates/kd-truvari-core`)

The PyO3 `abi3-py311` native extension `kd_truvari._rust_core` links zero C/C++ shared libraries outside standard OS runtime libraries (zero `libhts`, zero `libedlib`, zero GPL components). `cargo metadata --format-version 1 --features extension-module` resolves 20 external Cargo crates, all under permissive MIT/Apache-2.0-family licenses:

| Crate | Version | SPDX License |
| :--- | :--- | :--- |
| `crossbeam-deque` | `0.8.8` | `MIT OR Apache-2.0` |
| `crossbeam-epoch` | `0.9.21` | `MIT OR Apache-2.0` |
| `crossbeam-utils` | `0.8.23` | `MIT OR Apache-2.0` |
| `either` | `1.19.0` | `MIT OR Apache-2.0` |
| `heck` | `0.5.0` | `MIT OR Apache-2.0` |
| `libc` | `0.2.191` | `MIT OR Apache-2.0` |
| `once_cell` | `1.21.4` | `MIT OR Apache-2.0` |
| `portable-atomic` | `1.15.0` | `Apache-2.0 OR MIT` |
| `proc-macro2` | `1.0.107` | `MIT OR Apache-2.0` |
| `pyo3` | `0.30.1` | `MIT OR Apache-2.0` |
| `pyo3-build-config` | `0.30.1` | `MIT OR Apache-2.0` |
| `pyo3-ffi` | `0.30.1` | `MIT OR Apache-2.0` |
| `pyo3-macros` | `0.30.1` | `MIT OR Apache-2.0` |
| `pyo3-macros-backend` | `0.30.1` | `MIT OR Apache-2.0` |
| `quote` | `1.0.47` | `MIT OR Apache-2.0` |
| `rayon` | `1.12.0` | `MIT OR Apache-2.0` |
| `rayon-core` | `1.13.0` | `MIT OR Apache-2.0` |
| `syn` | `3.0.10` | `MIT OR Apache-2.0` |
| `target-lexicon` | `0.13.6` | `Apache-2.0 WITH LLVM-exception` |
| `unicode-ident` | `1.0.27` | `(MIT OR Apache-2.0) AND Unicode-3.0` |

## Python Runtime Dependencies

Core `bench`, `collapse`, `consistency`, `segment`, `anno`, and `--doctor` commands depend on three permissive Python packages distributed as separate wheels (never vendored or statically linked into `kd_truvari._rust_core`):

| Package | Requirement | License |
| :--- | :--- | :--- |
| `pysam` | `>=0.22.0` | MIT |
| `numpy` | `>=1.26.0` | BSD-3-Clause |
| `intervaltree` | `>=3.1.0` | Apache-2.0 |

Optional extras (`[analysis]`, `[phab]`, `[full]`) use permissive packages (`pandas` BSD-3-Clause, `pyarrow` Apache-2.0, `joblib` BSD-3-Clause, `psutil` BSD-3-Clause, `pyabpoa` MIT, `pywfa` MIT, `edlib` MIT, `rich` MIT).
