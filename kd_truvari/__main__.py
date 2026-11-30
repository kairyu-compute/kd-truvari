#!/usr/bin/env python3
"""
kd-truvari (PointerSV) main CLI entrypoint with lazy subcommand dispatch.
"""
from __future__ import annotations

import argparse
import importlib
import re
import sys

from kd_truvari import __codename__, __upstream_version__, __version__
from kd_truvari.kairyu import apply_memory_budget, run_doctor

_RICH_TAG_RE = re.compile(r"\[/?[a-z ]+\]")

# Lazy (module_name, callable_name, optional_extra_hint) table so `bench` and `collapse`
# never pay the startup cost of importing pandas, pyarrow, pyabpoa, pywfa, or rich.
TOOL_SPECS = {
    "bench": ("kd_truvari.bench", "bench_main", None),
    "collapse": ("kd_truvari.collapse", "collapse_main", None),
    "consistency": ("kd_truvari.consistency", "consistency_main", None),
    "segment": ("kd_truvari.segmentation", "segment_main", None),
    "anno": ("kd_truvari.anno", "anno_main", None),
    "vcf2df": ("kd_truvari.vcf2df", "vcf2df_main", "analysis"),
    "stratify": ("kd_truvari.stratify", "stratify_main", "analysis"),
    "divide": ("kd_truvari.divide", "divide_main", "analysis"),
    "ga4gh": ("kd_truvari.make_ga4gh", "make_ga4gh_main", "analysis"),
    "stratp": ("kd_truvari.stratp_test", "stratp_main", "analysis"),
    "phab": ("kd_truvari.phab", "phab_main", "phab"),
    "refine": ("kd_truvari.refine", "refine_main", "phab"),
    "doctor": (None, "doctor", None),
    "version": (None, "version", None),
}

USAGE = f"""\
kd-truvari v{__version__} ({__codename__}; upstream Truvari v{__upstream_version__}) - Structural Variant Benchmarking and Annotation

Global options:
  --version, -V               Print the kd-truvari version and exit
  --doctor                    Run environment, accelerator, and Kairyu-DNA tool diagnostics
  --memory-budget SIZE        Advisory RAM cap (e.g. 512M, 2G, 4GiB) tuning sort memory and threads

Benchmarking
  bench        Performance metrics from comparison of two VCFs
  refine       Automated bench result refinement with phab (requires [phab] extra)

Merging
  collapse     Collapse redundant VCF entries
  phab         Variant harmonization using MSA (requires [phab] extra)

Analysis
  consistency  Consistency report between multiple VCFs
  stratify     Count VCF entries inside BED regions (requires [analysis] extra)
  vcf2df       Turn VCF into pandas DataFrame (requires [analysis] extra)
  stratp       Stratification performance test (requires [analysis] extra)

Annotation
  anno         VCF Annotations

Misc
  segment      Normalization of SVs into disjointed genomic regions
  divide       Divide a VCF into independent shards (requires [analysis] extra)
  ga4gh        Convert Truvari result to GA4GH (requires [analysis] extra)
  doctor       Run environment, accelerator, and Kairyu-DNA tool diagnostics
  version      Print the kd-truvari version and exit
"""


def flat_version(args):
    """Print the kd-truvari version."""
    if args and any("-v" in a for a in args):
        print(
            f"kd-truvari {__version__} ({__codename__}; upstream ACEnglish/truvari {__upstream_version__})"
        )
    else:
        print(f"kd-truvari v{__version__} (Truvari v{__upstream_version__})")


def _print_err(message: str) -> None:
    clean = _RICH_TAG_RE.sub("", message)
    sys.stderr.write(clean if clean.endswith("\n") else clean + "\n")


class ArgumentParser(argparse.ArgumentParser):
    """Custom argument parser with command suggestion on typos."""

    def error(self, message):
        _print_err(f"{self.prog}: error: {message}")
        if message.startswith("argument CMD: invalid choice") and len(sys.argv) > 1:
            import kd_truvari
            guess = kd_truvari.help_unknown_cmd(sys.argv[1], TOOL_SPECS.keys())
            if guess:
                _print_err(f"\nThe most similar command is\n\t{guess}\n")
        self.exit(2)

    def _print_message(self, message, file=None):
        if message:
            target = file or sys.stderr
            target.write(message)


def _dispatch(cmd: str, options: list[str]) -> int:
    if cmd == "version":
        flat_version(options)
        return 0
    if cmd == "doctor":
        return run_doctor(options)

    mod_name, fn_name, extra = TOOL_SPECS[cmd]
    try:
        mod = importlib.import_module(mod_name)
    except ImportError as exc:
        if extra:
            sys.stderr.write(
                f"kd-truvari {cmd}: missing optional dependency ({exc}). "
                f"Install with: pip install 'kd-truvari[{extra}]'\n"
            )
            return 2
        raise
    fn = getattr(mod, fn_name)
    res = fn(options)
    return int(res) if isinstance(res, int) else 0


def main(argv: list[str] | None = None):
    """Main entrypoint for kd-truvari CLI."""
    argv = list(sys.argv[1:] if argv is None else argv)

    parser = ArgumentParser(
        prog="kd-truvari",
        description=USAGE,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "-V", "--version",
        action="store_true",
        help="Print the kd-truvari version and exit",
    )
    parser.add_argument(
        "--doctor",
        action="store_true",
        help="Run environment, accelerator, and Kairyu-DNA tool diagnostics",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Emit JSON output when used with --doctor",
    )
    parser.add_argument(
        "--memory-budget",
        type=str,
        default=None,
        metavar="SIZE",
        help="Advisory memory budget (e.g. 512M, 2G, 4GiB)",
    )
    parser.add_argument(
        "cmd",
        metavar="CMD",
        nargs="?",
        choices=list(TOOL_SPECS.keys()),
        default=None,
        help="Command to execute",
    )
    parser.add_argument(
        "options",
        metavar="OPTIONS",
        nargs=argparse.REMAINDER,
        help="Options to pass to the command",
    )

    if not argv:
        parser.print_help(sys.stderr)
        sys.exit(0)

    args = parser.parse_args(argv)

    if args.memory_budget is not None:
        try:
            apply_memory_budget(args.memory_budget, announce=(not args.json))
        except ValueError as exc:
            sys.stderr.write(f"kd-truvari: error: {exc}\n")
            sys.exit(2)

    if args.version:
        flat_version(["-v"])
        sys.exit(0)

    if args.doctor:
        doc_opts = ["--json"] if args.json else []
        doc_opts.extend(args.options)
        sys.exit(run_doctor(doc_opts))

    if args.cmd is None:
        parser.print_help(sys.stderr)
        sys.exit(0)

    rc = _dispatch(args.cmd, args.options)
    if rc:
        sys.exit(rc)


if __name__ == "__main__":
    main()
