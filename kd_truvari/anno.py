"""
Wrapper around the different annotations available (lazy dispatch; rich optional).
"""
import argparse
import importlib
import sys

ANNO_SPECS = {
    "addid": ("Set ID field", "kd_truvari.annotations.addid", "addid_main", None),
    "chunks": ("Chunk Boundaries and Variant Counts", "kd_truvari.annotations.chunks", "chunks_main", None),
    "density": ("Variant Density", "kd_truvari.annotations.density", "density_main", "analysis"),
    "dpcnt": ("Call Depth Counts", "kd_truvari.annotations.dpcnt", "dpcnt_main", None),
    "gcpct": ("GC Percent", "kd_truvari.annotations.gccontent", "gcpct_main", None),
    "grpaf": ("Sample Group Allele Frequency", "kd_truvari.annotations.grpaf", "grpaf_main", "analysis"),
    "gtcnt": ("Genotype Counts", "kd_truvari.annotations.gtcnt", "gtcnt_main", None),
    "hompct": ("Homozygous Percent", "kd_truvari.annotations.hompct", "hompct_main", None),
    "lcr": ("Low-complexity Regions", "kd_truvari.annotations.lcr", "lcr_main", None),
    "numneigh": ("Number of Neighbors", "kd_truvari.annotations.numneigh", "numneigh_main", None),
    "repmask": ("Repeats", "kd_truvari.annotations.repmask", "rmk_main", None),
    "svinfo": ("SVINFO Fields", "kd_truvari.annotations.svinfo", "svinfo_main", None),
    "trf": ("Tandem Repeats", "kd_truvari.annotations.trf", "trf_main", None),
}

USAGE = "kd-truvari annotations:\n" + "\n".join(
    [f"    {k:9} {t[0]}" for k, t in ANNO_SPECS.items()]
)


class ArgumentParser(argparse.ArgumentParser):
    """Custom ArgumentParser."""

    def _print_message(self, message, file=None):
        if message:
            target = file or sys.stderr
            target.write(message)


def parseArgs(args):
    """Argument parsing."""
    parser = ArgumentParser(
        prog="kd-truvari anno",
        description=USAGE,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "cmd",
        metavar="CMD",
        choices=list(ANNO_SPECS.keys()),
        type=str,
        help="Annotation to run",
    )
    parser.add_argument(
        "options",
        metavar="OPTIONS",
        nargs=argparse.REMAINDER,
        help="Options to pass to the annotation",
    )
    return parser.parse_args(args)


def anno_main(args):
    """Lazy dispatch wrapper around annotation subcommands."""
    parsed = parseArgs(args)
    _, mod_name, fn_name, extra = ANNO_SPECS[parsed.cmd]
    try:
        mod = importlib.import_module(mod_name)
    except ImportError as exc:
        if extra:
            sys.stderr.write(
                f"kd-truvari anno {parsed.cmd}: missing optional dependency ({exc}). "
                f"Install with: pip install 'kd-truvari[{extra}]'\n"
            )
            sys.exit(2)
        raise
    getattr(mod, fn_name)(parsed.options)
