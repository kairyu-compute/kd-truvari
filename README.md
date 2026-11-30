# kd-truvari (PointerSV) 0.1.0rc1

`kd-truvari` (codename `PointerSV`) is Kairyu-DNA's Apple Silicon ARM64 and RAM-aware derivative of upstream `ACEnglish/truvari v5.5.0` (commit `fa97db45fd8a892953f9196408b3966427bf4b1e`, MIT License).

## Key changes over upstream Truvari v5.5.0

- **Side-by-side installation without shadowing**: Installs as `kd-truvari` (`bin/kd-truvari`, Python package `kd_truvari`, PyO3 `abi3-py311` extension `kd_truvari._rust_core`) alongside stock `truvari` with zero overlapping paths.
- **Python 3.11 to 3.13 ARM64 compatibility**: Relaxes upstream's `requires-python >= 3.12` and `numpy >= 2.5.3` gates to `requires-python >= 3.11` and three wheel-backed core dependencies (`pysam`, `numpy`, `intervaltree`). Moves `phab`/`refine`/`vcf2df` heavy libraries (`pyabpoa`, `pywfa`, `pandas`, `pyarrow`, `joblib`, `psutil`) to optional extras with lazy CLI dispatch so `bench` and `collapse` install cleanly on Apple Silicon and Linux ARM64 without compiling C/C++ sdists.
- **Exact Rust PyO3 `abi3-py311` core (`crates/kd-truvari-core`)**: Implements exact global Levenshtein edit distance (Myers single-word and Ukkonen-banded multi-word bit-vector algorithm), O(n) Duval/Zhou minimal rotation, rotation deduplication, threshold-pruned `collapse` matching, and optional `rayon`-parallel `bench` chunk scoring with zero `libhts` linkage and zero `-march=native` flags.
- **Escape hatch**: Set `KD_TRUVARI_FORCE_PYTHON=1` to route all sequence-similarity and matching code through the pure-Python Myers bit-vector fallback while maintaining 0-diff scientific parity.
- **Kairyu-DNA operational features**: Adds `--doctor` (`--json` supported), advisory `--memory-budget <SIZE>` (tuning `bcftools sort -m` and native worker concurrency), and automatic detection of `kd-bcftools`, `kd-sniffles2`, and `kd-samtools`.

## Quick start

```bash
kd-truvari --doctor
kd-truvari bench -b truth.vcf.gz -c calls.vcf.gz -o bench_out
kd-truvari --memory-budget 2G collapse -i cohort.vcf.gz -o collapsed.vcf -c removed.vcf
```

## License and attribution

Preserves the upstream MIT License (`LICENSE`) and Adam English's authorship verbatim. See `THIRD_PARTY_NOTICES.md` for full dependency licensing.
