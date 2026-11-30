"""Unit, coexistence, CLI, and mathematical exactness tests for kd-truvari (PointerSV)."""
from __future__ import annotations

import json
import os
import random
import subprocess
import sys
from pathlib import Path

import pytest

import kd_truvari
from kd_truvari._accel import (
    backend_info,
    py_best_seqsim,
    py_edit_distance,
    py_roll_seqsim,
    py_seqsim,
    py_smallest_rotation,
    py_unroll_seqsim,
)
from kd_truvari.kairyu import build_memory_budget_plan, detect_tools, parse_memory_budget


def _cli_path() -> str:
    cand = Path(sys.executable).parent / "kd-truvari"
    if cand.exists():
        return str(cand)
    return "kd-truvari"


def test_backend_active_and_no_libhts():
    info = backend_info()
    assert info["libhts_linked"] is False
    if os.environ.get("KD_TRUVARI_FORCE_PYTHON", "").strip().lower() in {"1", "true", "yes", "on"}:
        assert info["active"] == "python"
    else:
        assert info["active"] == "rust"
        assert info["rust_available"] is True


def test_namespace_coexistence_with_stock_truvari():
    truvari = pytest.importorskip("truvari")
    assert Path(kd_truvari.__file__).resolve() != Path(truvari.__file__).resolve()
    assert kd_truvari.SV is not truvari.SV
    assert kd_truvari.GT is not truvari.GT
    assert kd_truvari.__version__ == "0.1.0rc1"
    assert truvari.__version__ == "5.5.0"


def test_exact_parity_against_edlib_and_stock_comparisons():
    edlib = pytest.importorskip("edlib")
    truvari = pytest.importorskip("truvari")
    from truvari import comparisons as stock_cmp
    from kd_truvari import _rust_core

    rng = random.Random(20261130)
    alpha = "ACGTNacgt"
    for length in [5, 19, 63, 64, 65, 130, 300, 499, 620]:
        for _ in range(12):
            unit = "".join(rng.choices("ACGT", k=rng.choice([4, 9, 17])))
            a = (unit * (length // len(unit) + 2))[:length]
            shift = rng.randint(0, length - 1)
            b_list = list(a[shift:] + a[:shift])
            for _ in range(max(1, length // 40)):
                pos = rng.randrange(len(b_list))
                b_list[pos] = rng.choice(alpha)
            b = "".join(b_list)
            st_dist = rng.randint(-300, 300)

            ed_stock = edlib.align(a.upper(), b.upper())["editDistance"]
            assert _rust_core.edit_distance(a.upper(), b.upper()) == ed_stock
            assert py_edit_distance(a.upper(), b.upper()) == ed_stock

            s_stock = stock_cmp.seqsim(a, b)
            assert _rust_core.seqsim(a, b) == s_stock
            assert py_seqsim(a, b) == s_stock

            u_stock = stock_cmp.unroll_seqsim(a, b, st_dist)
            assert _rust_core.unroll_seqsim(a, b, st_dist) == u_stock
            assert py_unroll_seqsim(a, b, st_dist) == u_stock

            if length < 500:
                r_stock = stock_cmp.roll_seqsim(a, b)
                assert _rust_core.roll_seqsim(a, b) == r_stock
                assert py_roll_seqsim(a, b) == r_stock
                assert _rust_core.smallest_rotation(a) == py_smallest_rotation(a)

            b_stock = stock_cmp.best_seqsim(a, b, st_dist)
            assert _rust_core.best_seqsim(a, b, st_dist) == b_stock
            assert py_best_seqsim(a, b, st_dist) == b_stock

            # Threshold pruning must agree exactly at and above b_stock
            assert _rust_core.best_seqsim_at_least(a, b, st_dist, b_stock, False) == b_stock
            if b_stock < 1.0:
                above = min(1.0, b_stock + 1e-6)
                assert _rust_core.best_seqsim_at_least(a, b, st_dist, above, False) is None


def test_memory_budget_parsing_and_validation():
    assert parse_memory_budget("512M") == 512 * 1024 * 1024
    assert parse_memory_budget("2G") == 2 * 1024 ** 3
    assert parse_memory_budget("4GiB") == 4 * 1024 ** 3
    plan = build_memory_budget_plan("512M")
    assert plan.sort_mem_arg == "64M"
    assert plan.max_threads == 1

    for bad in ["", "0", "-2G", "1M", "bogus", "2Z"]:
        with pytest.raises(ValueError):
            parse_memory_budget(bad)


def test_cli_version_doctor_and_force_python(tmp_path):
    cli = _cli_path()
    res_ver = subprocess.run([cli, "--version"], capture_output=True, text=True, check=True)
    assert "kd-truvari" in res_ver.stdout
    assert "PointerSV" in res_ver.stdout

    res_doc = subprocess.run([cli, "--doctor", "--json"], capture_output=True, text=True, check=True)
    doc = json.loads(res_doc.stdout)
    assert doc["package"] == "kd-truvari"
    assert doc["codename"] == "PointerSV"
    assert doc["upstream"]["commit"] == "fa97db45fd8a892953f9196408b3966427bf4b1e"
    assert doc["backend"]["libhts_linked"] is False
    assert doc["self_test"]["passed"] is True

    # Invalid memory budget must exit non-zero
    res_bad = subprocess.run([cli, "--memory-budget", "not_a_size", "--version"], capture_output=True, text=True)
    assert res_bad.returncode != 0

    # Escape hatch switches active backend to python cleanly
    env = os.environ.copy()
    env["KD_TRUVARI_FORCE_PYTHON"] = "1"
    res_py = subprocess.run([cli, "--doctor", "--json"], capture_output=True, text=True, env=env, check=True)
    doc_py = json.loads(res_py.stdout)
    assert doc_py["backend"]["active"] == "python"
    assert doc_py["backend"]["forced_python"] is True


def test_kairyu_tool_detection_env_override(tmp_path, monkeypatch):
    fake_bcf = tmp_path / "kd-bcftools"
    fake_snf = tmp_path / "kd-sniffles2"
    for p in (fake_bcf, fake_snf):
        p.write_text("#!/bin/sh\necho fake 1.0\n", encoding="utf-8")
        p.chmod(0o755)
    monkeypatch.setenv("KD_BCFTOOLS", str(fake_bcf))
    monkeypatch.setenv("KD_SNIFFLES2", str(fake_snf))
    tools = detect_tools()
    assert tools["bcftools"]["found"] is True
    assert tools["bcftools"]["source"] == "env:KD_BCFTOOLS"
    assert tools["sniffles2"]["found"] is True
    assert tools["sniffles2"]["source"] == "env:KD_SNIFFLES2"


def test_core_bench_import_avoids_heavy_optional_deps():
    # Spawn clean python to verify bench/collapse do not pull in pandas/pyabpoa/pywfa
    code = (
        "import sys; "
        "import kd_truvari.bench, kd_truvari.collapse; "
        "bad = [m for m in ('pandas', 'pyarrow', 'pyabpoa', 'pywfa', 'rich') if m in sys.modules]; "
        "assert not bad, f'Unexpected heavy imports: {bad}'"
    )
    res = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr
