"""
Kairyu-DNA (PointerSV) runtime helpers: --memory-budget planning, sibling tool detection
(kd-bcftools, kd-sniffles2, kd-samtools), and --doctor diagnostics.
"""
from __future__ import annotations

import importlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

from kd_truvari._accel import backend_info, get_rust_core

_MEM_RE = re.compile(r"^\s*(\d+(?:\.\d+)?)\s*([kKmMgGtT]i?[bB]?|[bB])?\s*$")
_UNIT_MULT = {
    "": 1,
    "b": 1,
    "k": 1024,
    "kb": 1000,
    "kib": 1024,
    "m": 1024 ** 2,
    "mb": 1000 ** 2,
    "mib": 1024 ** 2,
    "g": 1024 ** 3,
    "gb": 1000 ** 3,
    "gib": 1024 ** 3,
    "t": 1024 ** 4,
    "tb": 1000 ** 4,
    "tib": 1024 ** 4,
}
MIN_BUDGET_BYTES = 16 * 1024 * 1024  # 16 MiB minimum sensible advisory budget


@dataclass(frozen=True)
class MemoryBudgetPlan:
    raw: str
    budget_bytes: int
    sort_mem_arg: str
    max_threads: int

    def to_dict(self) -> dict:
        return {
            "raw": self.raw,
            "budget_bytes": self.budget_bytes,
            "budget_mib": round(self.budget_bytes / (1024 * 1024), 2),
            "sort_mem_arg": self.sort_mem_arg,
            "max_threads": self.max_threads,
        }


_ACTIVE_PLAN: MemoryBudgetPlan | None = None


def parse_memory_budget(spec: str) -> int:
    """Parse a human-readable memory budget string (e.g. '512M', '2G', '4GiB') to bytes."""
    if not isinstance(spec, str) or not spec.strip():
        raise ValueError("Memory budget must be a non-empty size such as 512M or 2G.")
    m = _MEM_RE.match(spec)
    if not m:
        raise ValueError(
            f"Invalid --memory-budget value {spec!r}. Expected a positive size such as 512M, 2G, or 4GiB."
        )
    value = float(m.group(1))
    unit = (m.group(2) or "").lower()
    if unit not in _UNIT_MULT:
        raise ValueError(
            f"Unsupported --memory-budget unit in {spec!r}. Use B, K, M, G, T, KiB, MiB, GiB, or TiB."
        )
    total = int(value * _UNIT_MULT[unit])
    if total < MIN_BUDGET_BYTES:
        raise ValueError(
            f"--memory-budget {spec!r} ({total} bytes) is below the 16M minimum advisory floor."
        )
    return total


def build_memory_budget_plan(spec: str) -> MemoryBudgetPlan:
    """Derive safe advisory sort-memory and worker-thread caps from a budget string."""
    budget_bytes = parse_memory_budget(spec)
    mib = budget_bytes // (1024 * 1024)
    # Allocate up to 1/8 of the advisory budget to bcftools sort buffers (clamped 16M..512M).
    sort_mib = max(16, min(512, mib // 8))
    sort_mem_arg = f"{sort_mib}M"
    cpu_cnt = os.cpu_count() or 1
    if mib <= 512:
        max_threads = 1
    elif mib <= 2048:
        max_threads = min(2, cpu_cnt)
    elif mib <= 8192:
        max_threads = min(4, cpu_cnt)
    else:
        max_threads = min(4, cpu_cnt)
    return MemoryBudgetPlan(
        raw=spec.strip(),
        budget_bytes=budget_bytes,
        sort_mem_arg=sort_mem_arg,
        max_threads=max_threads,
    )


def apply_memory_budget(spec: str | None, *, announce: bool = True) -> MemoryBudgetPlan | None:
    """Activate an advisory memory budget for the current kd-truvari invocation."""
    global _ACTIVE_PLAN
    if spec is None:
        return _ACTIVE_PLAN
    plan = build_memory_budget_plan(spec)
    _ACTIVE_PLAN = plan
    os.environ["KD_TRUVARI_MEMORY_BUDGET_BYTES"] = str(plan.budget_bytes)
    os.environ["KD_TRUVARI_MAX_THREADS"] = str(plan.max_threads)
    if announce:
        sys.stderr.write(
            f"[kd-truvari] advisory --memory-budget {plan.raw} "
            f"({plan.budget_bytes // (1024 * 1024)} MiB): "
            f"sort_mem={plan.sort_mem_arg}, max_threads={plan.max_threads}\n"
        )
    return plan


def get_memory_budget_plan() -> MemoryBudgetPlan | None:
    """Return the active advisory memory budget plan, if configured."""
    return _ACTIVE_PLAN


def effective_max_threads() -> int:
    """Return the worker thread limit for parallel Rust batch scoring."""
    if _ACTIVE_PLAN is not None:
        return _ACTIVE_PLAN.max_threads
    env_val = os.environ.get("KD_TRUVARI_MAX_THREADS")
    if env_val:
        try:
            return max(1, int(env_val))
        except ValueError:
            pass
    return min(4, os.cpu_count() or 1)


def _find_candidate_tool(env_var: str | None, names: list[str], rel_candidates: list[str] | None = None) -> dict:
    """Locate a sibling or system tool via explicit env var, PATH, or relative workspace dist."""
    if env_var:
        override = os.environ.get(env_var)
        if override and os.path.isfile(override) and os.access(override, os.X_OK):
            return {"found": True, "name": Path(override).name, "path": override, "source": f"env:{env_var}"}

    for name in names:
        hit = shutil.which(name)
        if hit:
            return {"found": True, "name": name, "path": hit, "source": "PATH"}

    # Optional relative check when running from a source checkout alongside sibling Kairyu projects
    if rel_candidates:
        pkg_root = Path(__file__).resolve().parent
        for parent in pkg_root.parents:
            projects_dir = parent / "projects"
            if projects_dir.is_dir():
                for rel in rel_candidates:
                    cand = projects_dir / rel
                    if cand.is_file() and os.access(cand, os.X_OK):
                        return {
                            "found": True,
                            "name": cand.name,
                            "path": str(cand),
                            "source": "workspace-sibling",
                        }
                break

    return {"found": False, "name": names[0], "path": None, "source": None}


def detect_tools() -> dict[str, dict]:
    """Detect Kairyu-DNA sibling tools and external CLI dependencies."""
    return {
        "bcftools": _find_candidate_tool(
            "KD_BCFTOOLS",
            ["kd-bcftools", "akitavcf", "bcftools"],
            ["akitavcf/dist/kd-bcftools", "akitavcf/dist/akitavcf"],
        ),
        "sniffles2": _find_candidate_tool(
            "KD_SNIFFLES2",
            ["kd-sniffles2", "lagottosv", "sniffles"],
            ["lagottosv/dist/kd-sniffles2"],
        ),
        "samtools": _find_candidate_tool(
            "KD_SAMTOOLS",
            ["kd-samtools", "colliebam", "samtools"],
            ["colliebam/dist/kd-samtools", "colliebam/dist/colliebam"],
        ),
        "bgzip": _find_candidate_tool(None, ["bgzip"]),
        "tabix": _find_candidate_tool(None, ["tabix"]),
        "mafft": _find_candidate_tool(None, ["mafft"]),
    }


def resolve_kd_bcftools() -> str | None:
    """
    Return the path to native kd-bcftools (or akitavcf) if present and not disabled.

    Returns None when only stock bcftools or no external binary is present so
    compress_index_vcf falls back to pysam.bcftools.
    """
    if os.environ.get("KD_TRUVARI_USE_PYSAM_BCFTOOLS", "").strip().lower() in {"1", "true", "yes"}:
        return None
    info = detect_tools()["bcftools"]
    if info["found"] and info["name"] in {"kd-bcftools", "akitavcf"}:
        return info["path"]
    return None


def _probe_module(name: str) -> dict:
    try:
        mod = importlib.import_module(name)
        ver = getattr(mod, "__version__", "installed")
        return {"available": True, "version": str(ver)}
    except Exception as exc:  # pylint: disable=broad-except
        return {"available": False, "version": None, "reason": type(exc).__name__}


def _check_rust_self_test() -> dict:
    core = get_rust_core()
    if core is None:
        return {"ran": False, "passed": True, "detail": "python fallback active"}
    d = core.edit_distance("ACGTACGTACGT", "GTACGTACGTAC")
    bs = core.best_seqsim("ACGTACGTACGT", "GTACGTACGTAC", 2)
    rot = core.smallest_rotation("GCTAGCTA")
    ok = (d == 4) and (abs(bs - 1.0) < 1e-12) and (rot == "AGCTAGCT")
    return {
        "ran": True,
        "passed": ok,
        "edit_distance_check": d,
        "best_seqsim_check": bs,
        "smallest_rotation_check": rot,
    }


def _probe_binary_version(path: str | None) -> str | None:
    if not path:
        return None
    try:
        res = subprocess.run(
            [path, "--version"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            timeout=3,
            check=False,
        )
        out = (res.stdout or res.stderr).strip().splitlines()
        return out[0] if out else None
    except Exception:  # pylint: disable=broad-except
        return None


def collect_doctor_report() -> dict:
    """Gather structured diagnostics for `kd-truvari --doctor`."""
    import kd_truvari

    tools = detect_tools()
    for key in ("bcftools", "sniffles2", "samtools"):
        if tools[key]["found"]:
            tools[key]["version_line"] = _probe_binary_version(tools[key]["path"])

    stock_truvari = _probe_module("truvari")
    core_deps = {
        pkg: _probe_module(pkg)
        for pkg in ("pysam", "numpy", "intervaltree")
    }
    optional_deps = {
        pkg: _probe_module(pkg)
        for pkg in ("pandas", "pyarrow", "joblib", "edlib", "pyabpoa", "pywfa", "psutil", "rich")
    }

    report = {
        "package": "kd-truvari",
        "codename": kd_truvari.__codename__,
        "version": kd_truvari.__version__,
        "upstream": {
            "repo": "ACEnglish/truvari",
            "version": kd_truvari.__upstream_version__,
            "commit": kd_truvari.__upstream_commit__,
            "license": "MIT",
        },
        "runtime": {
            "python": platform.python_version(),
            "implementation": platform.python_implementation(),
            "platform": platform.platform(),
            "machine": platform.machine(),
            "cpu_count": os.cpu_count(),
        },
        "backend": backend_info(),
        "self_test": _check_rust_self_test(),
        "memory_budget": _ACTIVE_PLAN.to_dict() if _ACTIVE_PLAN else None,
        "core_dependencies": core_deps,
        "optional_dependencies": optional_deps,
        "kairyu_tools": tools,
        "coexistence": {
            "stock_truvari_importable": stock_truvari["available"],
            "stock_truvari_version": stock_truvari["version"],
            "namespace_isolated": True,
        },
    }
    return report


def run_doctor(args: list[str] | None = None) -> int:
    """Print human-readable or JSON diagnostics for kd-truvari."""
    args = args or []
    as_json = "--json" in args
    report = collect_doctor_report()
    if as_json:
        print(json.dumps(report, indent=2))
    else:
        b = report["backend"]
        rt = report["runtime"]
        up = report["upstream"]
        print(f"kd-truvari {report['version']} ({report['codename']})")
        print(f"  Upstream baseline : {up['repo']} v{up['version']} ({up['commit']}, {up['license']})")
        print(f"  Python runtime    : {rt['implementation']} {rt['python']} on {rt['machine']} ({rt['cpu_count']} CPUs)")
        print(
            f"  Accelerator       : active={b['active']} "
            f"(rust_available={b['rust_available']}, forced_python={b['forced_python']}, "
            f"abi3={b['abi3']}, libhts_linked={b['libhts_linked']})"
        )
        st = report["self_test"]
        print(f"  Self-test         : {'PASS' if st['passed'] else 'FAIL'} (ran={st['ran']})")
        if report["memory_budget"]:
            mb = report["memory_budget"]
            print(
                f"  Memory budget     : {mb['raw']} ({mb['budget_mib']} MiB; "
                f"sort_mem={mb['sort_mem_arg']}, max_threads={mb['max_threads']})"
            )
        print("  Core dependencies :")
        for pkg, info in report["core_dependencies"].items():
            status = info["version"] if info["available"] else f"MISSING ({info.get('reason')})"
            print(f"    - {pkg:14s}: {status}")
        print("  Kairyu-DNA / CLI tools:")
        for key, info in report["kairyu_tools"].items():
            if info["found"]:
                extra = f" [{info['version_line']}]" if info.get("version_line") else ""
                print(f"    - {key:14s}: {info['name']} ({info['source']}){extra}")
            else:
                print(f"    - {key:14s}: not found on PATH")
        co = report["coexistence"]
        print(
            f"  Coexistence       : namespace_isolated={co['namespace_isolated']}, "
            f"stock_truvari={co['stock_truvari_version'] or 'not installed'}"
        )

    core_ok = all(v["available"] for v in report["core_dependencies"].values())
    test_ok = bool(report["self_test"]["passed"])
    return 0 if (core_ok and test_ok) else 1
