"""
kd-truvari (PointerSV) - Apple Silicon ARM64 & RAM-aware structural variant comparison toolkit.

Derived from upstream ACEnglish/truvari v5.5.0 (MIT License).
Installs side-by-side in the `kd_truvari` namespace without shadowing stock `truvari`.
"""
# pylint: disable=undefined-all-variable

__version__ = "0.1.0rc1"
__codename__ = "PointerSV"
__upstream_version__ = "5.5.0"
__upstream_commit__ = "fa97db45fd8a892953f9196408b3966427bf4b1e"

__all__ = [
    # Metadata and acceleration
    "__version__", "__codename__", "__upstream_version__", "__upstream_commit__",
    "backend_info",
    # Classes
    "Bench", "BenchOutput", "StatsBox", "MatchResult", "GT", "LogFileStderr",
    "SV", "VariantFile", "VariantParams", "VariantRecord",
    # Methods
    "bed_ranges", "benchdir_count_entries", "best_seqsim", "build_region_tree", "check_vcf_index",
    "chunker", "cmd_exe", "compress_index_vcf", "coords_within", "count_entries", "extend_region_tree",
    "file_zipper", "help_unknown_cmd", "get_gt", "get_scalebin", "get_sizebin", "get_svtype",
    "make_temp_filename", "merge_region_tree_overlaps", "msa2vcf", "opt_gz_open", "optimize_df_memory",
    "overlap_percent", "overlaps", "performance_metrics", "read_bed_tree", "reciprocal_overlap",
    "restricted_float", "restricted_int", "ref_ranges", "roll_seqsim", "seqsim", "setup_logging",
    "sizesim", "unroll_seqsim", "vcf_ranges", "vcf_to_df",
    # Data
    "HEADERMAT", "QUALBINS", "SVTYTYPE", "SZBINMAX", "SZBINS", "SZBINTYPE",
]

import importlib

_lazy_map = {
    # Acceleration / Kairyu runtime
    "backend_info": ("kd_truvari._accel", "backend_info"),

    # Pure-stdlib core enums and bins (avoids importing pandas for bench/collapse)
    "GT": ("kd_truvari.types", "GT"),
    "SV": ("kd_truvari.types", "SV"),
    "QUALBINS": ("kd_truvari.types", "QUALBINS"),
    "SZBINMAX": ("kd_truvari.types", "SZBINMAX"),
    "SZBINS": ("kd_truvari.types", "SZBINS"),
    "get_gt": ("kd_truvari.types", "get_gt"),
    "get_scalebin": ("kd_truvari.types", "get_scalebin"),
    "get_sizebin": ("kd_truvari.types", "get_sizebin"),
    "get_svtype": ("kd_truvari.types", "get_svtype"),

    # Classes
    "Bench": ("kd_truvari.bench", "Bench"),
    "BenchOutput": ("kd_truvari.bench", "BenchOutput"),
    "StatsBox": ("kd_truvari.bench", "StatsBox"),
    "MatchResult": ("kd_truvari.matching", "MatchResult"),
    "LogFileStderr": ("kd_truvari.utils", "LogFileStderr"),
    "VariantFile": ("kd_truvari.variant_file", "VariantFile"),
    "VariantParams": ("kd_truvari.variant_params", "VariantParams"),
    "VariantRecord": ("kd_truvari.variant_record", "VariantRecord"),

    # comparisons
    "best_seqsim": ("kd_truvari.comparisons", "best_seqsim"),
    "best_seqsim_at_least": ("kd_truvari.comparisons", "best_seqsim_at_least"),
    "coords_within": ("kd_truvari.comparisons", "coords_within"),
    "overlap_percent": ("kd_truvari.comparisons", "overlap_percent"),
    "overlaps": ("kd_truvari.comparisons", "overlaps"),
    "reciprocal_overlap": ("kd_truvari.comparisons", "reciprocal_overlap"),
    "roll_seqsim": ("kd_truvari.comparisons", "roll_seqsim"),
    "seqsim": ("kd_truvari.comparisons", "seqsim"),
    "sizesim": ("kd_truvari.comparisons", "sizesim"),
    "unroll_seqsim": ("kd_truvari.comparisons", "unroll_seqsim"),

    # matching
    "chunker": ("kd_truvari.matching", "chunker"),
    "file_zipper": ("kd_truvari.matching", "file_zipper"),

    # msatovcf
    "msa2vcf": ("kd_truvari.msatovcf", "msa2vcf"),

    # region_vcf_iter
    "build_region_tree": ("kd_truvari.region_vcf_iter", "build_region_tree"),
    "read_bed_tree": ("kd_truvari.region_vcf_iter", "read_bed_tree"),
    "merge_region_tree_overlaps": ("kd_truvari.region_vcf_iter", "merge_region_tree_overlaps"),
    "extend_region_tree": ("kd_truvari.region_vcf_iter", "extend_region_tree"),

    # stratify
    "count_entries": ("kd_truvari.stratify", "count_entries"),
    "benchdir_count_entries": ("kd_truvari.stratify", "benchdir_count_entries"),

    # utils
    "HEADERMAT": ("kd_truvari.utils", "HEADERMAT"),
    "bed_ranges": ("kd_truvari.utils", "bed_ranges"),
    "check_vcf_index": ("kd_truvari.utils", "check_vcf_index"),
    "cmd_exe": ("kd_truvari.utils", "cmd_exe"),
    "compress_index_vcf": ("kd_truvari.utils", "compress_index_vcf"),
    "help_unknown_cmd": ("kd_truvari.utils", "help_unknown_cmd"),
    "make_temp_filename": ("kd_truvari.utils", "make_temp_filename"),
    "opt_gz_open": ("kd_truvari.utils", "opt_gz_open"),
    "performance_metrics": ("kd_truvari.utils", "performance_metrics"),
    "ref_ranges": ("kd_truvari.utils", "ref_ranges"),
    "restricted_float": ("kd_truvari.utils", "restricted_float"),
    "restricted_int": ("kd_truvari.utils", "restricted_int"),
    "setup_logging": ("kd_truvari.utils", "setup_logging"),
    "vcf_ranges": ("kd_truvari.utils", "vcf_ranges"),

    # vcf2df (optional pandas/joblib extras)
    "SVTYTYPE": ("kd_truvari.vcf2df", "SVTYTYPE"),
    "SZBINTYPE": ("kd_truvari.vcf2df", "SZBINTYPE"),
    "optimize_df_memory": ("kd_truvari.vcf2df", "optimize_df_memory"),
    "vcf_to_df": ("kd_truvari.vcf2df", "vcf_to_df"),
}


def __getattr__(name):
    if name in _lazy_map:
        module_name, attr_name = _lazy_map[name]
        module = importlib.import_module(module_name)
        value = getattr(module, attr_name)
        globals()[name] = value
        return value
    raise AttributeError(f"module 'kd_truvari' has no attribute '{name}'")
