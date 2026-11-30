#!/usr/bin/env python3
"""
Differential scientific parity harness: stock ACEnglish/truvari v5.5.0 vs kd-truvari 0.1.0rc1.

Verifies 0 scientific diffs across:
- `bench`: summary.json (exact keys, counts, gt_matrix, and floats) + tp-base.vcf.gz,
  tp-comp.vcf.gz, fn.vcf.gz, fp.vcf.gz (all non-volatile header lines and every variant record).
- `collapse`: kept output VCF and removed collapsed VCF (all non-volatile header lines and
  every variant record).

Volatile header exclusion rule (explicit and minimal):
Only `##bcftools_sortVersion=` and `##bcftools_sortCommand=` metadata header lines are excluded
from VCF header diffs, because `bcftools sort` embeds wall-clock timestamps, temp-dir paths,
and bcftools/akitavcf version strings. Every `#CHROM` column header, `##INFO`/`##FORMAT`
definition, and every variant record line is compared byte-for-byte verbatim.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import random
import subprocess
import sys
import tempfile
from pathlib import Path

import pysam

VOLATILE_HEADER_PREFIXES = (
    "##bcftools_sortVersion=",
    "##bcftools_sortCommand=",
)


def read_vcf_lines(path: Path) -> tuple[list[str], list[str]]:
    """Read VCF or VCF.GZ into (non_volatile_header_lines, variant_record_lines)."""
    opener = gzip.open if str(path).endswith(".gz") else open
    headers: list[str] = []
    records: list[str] = []
    with opener(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith("#"):
                if any(line.startswith(pref) for pref in VOLATILE_HEADER_PREFIXES):
                    continue
                headers.append(line)
            elif line:
                records.append(line)
    return headers, records


def diff_vcfs(stock_vcf: Path, kd_vcf: Path, label: str) -> list[str]:
    h_s, r_s = read_vcf_lines(stock_vcf)
    h_k, r_k = read_vcf_lines(kd_vcf)
    diffs: list[str] = []
    if h_s != h_k:
        diffs.append(f"{label}: header mismatch (stock={len(h_s)} vs kd={len(h_k)})")
        for idx, (a, b) in enumerate(zip(h_s, h_k)):
            if a != b:
                diffs.append(f"  header line {idx}: stock={a!r} vs kd={b!r}")
                break
    if len(r_s) != len(r_k):
        diffs.append(f"{label}: record count mismatch (stock={len(r_s)} vs kd={len(r_k)})")
    for idx, (a, b) in enumerate(zip(r_s, r_k)):
        if a != b:
            diffs.append(f"{label}: record {idx} differs:\n  stock: {a}\n  kd   : {b}")
            break
    return diffs


def diff_summary_json(stock_json: Path, kd_json: Path, label: str) -> list[str]:
    s_obj = json.loads(stock_json.read_text(encoding="utf-8"))
    k_obj = json.loads(kd_json.read_text(encoding="utf-8"))
    if s_obj == k_obj:
        return []
    return [f"{label}: summary.json differs:\n  stock={s_obj}\n  kd={k_obj}"]


def write_bgzip_vcf(raw_path: Path, gz_path: Path, header: str, records: list[tuple]) -> None:
    records_sorted = sorted(records, key=lambda r: (r[0], r[1], r[2]))
    with raw_path.open("w", encoding="utf-8") as fh:
        fh.write(header)
        for rec in records_sorted:
            fh.write("\t".join(str(x) for x in rec) + "\n")
    pysam.tabix_compress(str(raw_path), str(gz_path), force=True)
    pysam.tabix_index(str(gz_path), preset="vcf", force=True)
    raw_path.unlink()


def generate_synthetic_suite(workdir: Path) -> dict[str, Path]:
    """Generate rich synthetic SV VCFs + FASTA + BED covering INS/DEL/DUP/INV/BND and Sniffles2 tags."""
    rng = random.Random(20260919)
    bases = "ACGT"

    # Build a 200kb reference across chr1 and chr2 so symbolic SVs can resolve
    ref_seqs = {
        "chr1": "".join(rng.choices(bases, k=120000)),
        "chr2": "".join(rng.choices(bases, k=120000)),
    }
    ref_fa = workdir / "ref.fa"
    with ref_fa.open("w", encoding="utf-8") as fh:
        for chrom, seq in ref_seqs.items():
            fh.write(f">{chrom}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")
    pysam.faidx(str(ref_fa))

    def repeat_seq(unit_len: int, total_len: int) -> str:
        u = "".join(rng.choices(bases, k=unit_len))
        return (u * (total_len // unit_len + 2))[:total_len]

    def mutate(seq: str, rate: float = 0.02) -> str:
        out = list(seq)
        for i in range(1, len(out)):
            if rng.random() < rate:
                r = rng.random()
                if r < 0.6:
                    out[i] = rng.choice(bases)
                elif r < 0.8 and len(out) > 20:
                    out[i] = ""
                else:
                    out[i] = out[i] + rng.choice(bases)
        return "".join(out)

    header = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=120000>\n"
        "##contig=<ID=chr2,length=120000>\n"
        "##FILTER=<ID=LowQual,Description=\"Low quality SV call\">\n"
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n"
        "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"SV length\">\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n"
        "##INFO=<ID=SUPPORT,Number=1,Type=Integer,Description=\"Sniffles2 read support\">\n"
        "##INFO=<ID=COVERAGE,Number=.,Type=Integer,Description=\"Sniffles2 flanking coverage\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n"
        "##FORMAT=<ID=DR,Number=1,Type=Integer,Description=\"Ref reads\">\n"
        "##FORMAT=<ID=DV,Number=1,Type=Integer,Description=\"Alt reads\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
    )

    base_recs = []
    comp_recs = []
    collap_single_recs = []
    bed_lines = []

    for ci, chrom in enumerate(["chr1", "chr2"]):
        seq = ref_seqs[chrom]
        pos = 2000
        bed_lines.append(f"{chrom}\t1500\t110000\n")
        for locus in range(40):
            # Mix single and dense multi-variant clusters (1..4 variants per cluster)
            cluster_sz = [1, 2, 3, 4][locus % 4]
            for k in range(cluster_sz):
                p = pos + k * rng.randint(8, 90)
                if p + 2500 >= len(seq):
                    break
                svlen = rng.choice([55, 110, 240, 460, 620, 1200])
                kind = rng.choice(["INS", "DEL", "INS", "DEL", "SYM_DEL", "SYM_DUP"])
                gt = rng.choice(["0/1", "1/1"])
                filt = "PASS" if rng.random() < 0.92 else "LowQual"
                qual = rng.randint(25, 60)

                if kind == "INS":
                    body = repeat_seq(rng.choice([7, 15, 31]), svlen) if rng.random() < 0.65 else "".join(rng.choices(bases, k=svlen))
                    anchor = seq[p - 1]
                    ref, alt = anchor, anchor + body
                    info = f"SVTYPE=INS;SVLEN={svlen};END={p};SUPPORT=18;COVERAGE=30,31,29"
                elif kind == "DEL":
                    ref = seq[p - 1 : p - 1 + svlen + 1]
                    alt = ref[0]
                    info = f"SVTYPE=DEL;SVLEN={-svlen};END={p + svlen};SUPPORT=16;COVERAGE=28,15,29"
                elif kind == "SYM_DEL":
                    ref = seq[p - 1]
                    alt = "<DEL>"
                    info = f"SVTYPE=DEL;SVLEN={-svlen};END={p + svlen};SUPPORT=15;COVERAGE=30,14,31"
                else:
                    ref = seq[p - 1]
                    alt = "<DUP>"
                    info = f"SVTYPE=DUP;SVLEN={svlen};END={p + svlen};SUPPORT=14;COVERAGE=30,45,30"

                fmt_val = f"{gt}:60:15:16"
                bid = f"Sniffles2.{kind}.{ci}_{locus}_{k}"
                base_recs.append((chrom, p, bid, ref, alt, qual, filt, info, "GT:GQ:DR:DV", fmt_val))
                collap_single_recs.append((chrom, p, f"s0_{bid}", ref, alt, qual, filt, info, "GT:GQ:DR:DV", fmt_val))

                # Build perturbed comparison call (shifted, rotated, mutated, or FP/FN)
                roll = rng.random()
                if roll < 0.80:
                    shift = rng.randint(-120, 120)
                    p2 = max(100, p + shift)
                    gt2 = gt if rng.random() < 0.85 else ("1/1" if gt == "0/1" else "0/1")
                    qual2 = rng.randint(20, 60)
                    if kind == "INS":
                        rot = shift % len(body)
                        body2 = mutate(body[rot:] + body[:rot], rate=0.025)
                        anchor2 = seq[p2 - 1]
                        ref2, alt2 = anchor2, anchor2 + body2
                        info2 = f"SVTYPE=INS;SVLEN={len(body2)};END={p2};SUPPORT=17;COVERAGE=29,30,28"
                    elif kind == "DEL":
                        sl2 = max(50, svlen + rng.randint(-12, 12))
                        ref2 = seq[p2 - 1 : p2 - 1 + sl2 + 1]
                        alt2 = ref2[0]
                        info2 = f"SVTYPE=DEL;SVLEN={-sl2};END={p2 + sl2};SUPPORT=15;COVERAGE=29,14,30"
                    elif kind == "SYM_DEL":
                        sl2 = max(50, svlen + rng.randint(-10, 10))
                        ref2 = seq[p2 - 1]
                        alt2 = "<DEL>"
                        info2 = f"SVTYPE=DEL;SVLEN={-sl2};END={p2 + sl2};SUPPORT=14;COVERAGE=28,15,28"
                    else:
                        sl2 = max(50, svlen + rng.randint(-10, 10))
                        ref2 = seq[p2 - 1]
                        alt2 = "<DUP>"
                        info2 = f"SVTYPE=DUP;SVLEN={sl2};END={p2 + sl2};SUPPORT=13;COVERAGE=28,42,29"
                    cid = f"Call.{kind}.{ci}_{locus}_{k}"
                    comp_recs.append((chrom, p2, cid, ref2, alt2, qual2, filt, info2, "GT:GQ:DR:DV", f"{gt2}:55:14:15"))
                    collap_single_recs.append((chrom, p2, f"s1_{cid}", ref2, alt2, qual2, filt, info2, "GT:GQ:DR:DV", f"{gt2}:55:14:15"))
                elif roll < 0.90:
                    # Genuine FP at nearby coordinate with unrelated sequence
                    p2 = p + rng.randint(20, 180)
                    body2 = "".join(rng.choices(bases, k=rng.choice([85, 320, 700])))
                    anchor2 = seq[p2 - 1]
                    comp_recs.append((
                        chrom, p2, f"FP_{ci}_{locus}_{k}", anchor2, anchor2 + body2, 40, "PASS",
                        f"SVTYPE=INS;SVLEN={len(body2)};END={p2};SUPPORT=8;COVERAGE=25,25,25",
                        "GT:GQ:DR:DV", "0/1:40:18:8",
                    ))
            pos += 2500

        # Add a pair of BND records on each chromosome to verify BND + cpx_match parity
        bnd_p = 112000
        base_recs.append((
            chrom, bnd_p, f"BND_base_{ci}", seq[bnd_p - 1], f"{seq[bnd_p - 1]}[chr2:115000[",
            50, "PASS", "SVTYPE=BND;SUPPORT=12", "GT:GQ:DR:DV", "0/1:50:15:12",
        ))
        comp_recs.append((
            chrom, bnd_p + 25, f"BND_comp_{ci}", seq[bnd_p + 24], f"{seq[bnd_p + 24]}[chr2:115018[",
            48, "PASS", "SVTYPE=BND;SUPPORT=11", "GT:GQ:DR:DV", "0/1:48:16:11",
        ))

    # Also build a 3-sample cohort VCF for multi-sample collapse (--gt all, --keep common/maxqual, --chain)
    cohort_header = (
        "##fileformat=VCFv4.2\n"
        "##contig=<ID=chr1,length=120000>\n"
        "##contig=<ID=chr2,length=120000>\n"
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n"
        "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"SV length\">\n"
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n"
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
        "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\n"
    )
    cohort_recs = []
    for idx, rec in enumerate(collap_single_recs):
        chrom, p, vid, ref, alt, qual, filt, info, _, _ = rec
        if "<" in alt or "[" in alt or "]" in alt:
            continue
        # Strip Sniffles2 extra tags not in cohort_header
        info_short = ";".join(kv for kv in info.split(";") if kv.startswith(("SVTYPE=", "SVLEN=", "END=")))
        gts = [
            ("0/1:50", "0/0:40", "./.:."),
            ("./.:.", "0/1:55", "0/0:45"),
            ("0/0:40", "./.:.", "1/1:60"),
            ("0/1:52", "0/1:49", "0/0:41"),
        ][idx % 4]
        cohort_recs.append((chrom, p, vid, ref, alt, qual, "PASS", info_short, "GT:GQ", *gts))

    # Single-sample phased VCF for --hap collapse test
    hap_recs = []
    for idx, rec in enumerate(collap_single_recs[:80]):
        chrom, p, vid, ref, alt, qual, filt, info, fmt, _ = rec
        if "<" in alt:
            continue
        gt = "0|1:60:15:15" if idx % 2 == 0 else "1|0:58:14:16"
        hap_recs.append((chrom, p, vid, ref, alt, qual, "PASS", info, fmt, gt))

    base_vcf = workdir / "synth_base.vcf.gz"
    comp_vcf = workdir / "synth_comp.vcf.gz"
    cohort_vcf = workdir / "synth_cohort.vcf.gz"
    hap_vcf = workdir / "synth_hap.vcf.gz"
    bed_path = workdir / "regions.bed"
    bed_path.write_text("".join(bed_lines), encoding="utf-8")

    write_bgzip_vcf(workdir / "b.vcf", base_vcf, header, base_recs)
    write_bgzip_vcf(workdir / "c.vcf", comp_vcf, header, comp_recs)
    write_bgzip_vcf(workdir / "m.vcf", cohort_vcf, cohort_header, cohort_recs)
    write_bgzip_vcf(workdir / "h.vcf", hap_vcf, header, hap_recs)

    return {
        "ref": ref_fa,
        "base": base_vcf,
        "comp": comp_vcf,
        "cohort": cohort_vcf,
        "hap": hap_vcf,
        "bed": bed_path,
    }


def run_cmd(cmd: list[str], env: dict[str, str] | None = None) -> None:
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env)
    if res.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={res.returncode}): {' '.join(cmd)}\n"
            f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )


def verify_bench_mode(
    stock_cli: str,
    kd_cli: str,
    base: Path,
    comp: Path,
    extra_args: list[str],
    kd_extra_args: list[str],
    label: str,
    td: Path,
    env: dict[str, str],
) -> dict:
    s_out = td / f"stock_{label}"
    k_out = td / f"kd_{label}"
    run_cmd([stock_cli, "bench", "-b", str(base), "-c", str(comp), "-o", str(s_out), *extra_args], env=env)
    run_cmd([kd_cli, "bench", "-b", str(base), "-c", str(comp), "-o", str(k_out), *extra_args, *kd_extra_args], env=env)

    diffs: list[str] = []
    diffs.extend(diff_summary_json(s_out / "summary.json", k_out / "summary.json", label))
    for fn in ("tp-base.vcf.gz", "tp-comp.vcf.gz", "fn.vcf.gz", "fp.vcf.gz"):
        diffs.extend(diff_vcfs(s_out / fn, k_out / fn, f"{label}/{fn}"))
    if diffs:
        raise AssertionError("\n".join(diffs))

    summary = json.loads((k_out / "summary.json").read_text(encoding="utf-8"))
    print(
        f"[PASS] bench/{label:22s}: TP-base={summary['TP-base']} TP-comp={summary['TP-comp']} "
        f"FP={summary['FP']} FN={summary['FN']} F1={summary['f1']} (0 diffs)"
    )
    return summary


def verify_collapse_mode(
    stock_cli: str,
    kd_cli: str,
    inp: Path,
    extra_args: list[str],
    kd_extra_args: list[str],
    label: str,
    td: Path,
    env: dict[str, str],
) -> None:
    s_out = td / f"stock_{label}.vcf"
    s_rem = td / f"stock_{label}.rem.vcf"
    k_out = td / f"kd_{label}.vcf"
    k_rem = td / f"kd_{label}.rem.vcf"

    run_cmd([stock_cli, "collapse", "-i", str(inp), "-o", str(s_out), "-c", str(s_rem), *extra_args], env=env)
    run_cmd([kd_cli, "collapse", "-i", str(inp), "-o", str(k_out), "-c", str(k_rem), *extra_args, *kd_extra_args], env=env)

    diffs: list[str] = []
    diffs.extend(diff_vcfs(s_out, k_out, f"{label}/kept.vcf"))
    diffs.extend(diff_vcfs(s_rem, k_rem, f"{label}/removed.vcf"))
    if diffs:
        raise AssertionError("\n".join(diffs))

    _, kept = read_vcf_lines(k_out)
    _, rem = read_vcf_lines(k_rem)
    print(f"[PASS] collapse/{label:19s}: kept={len(kept)} collapsed={len(rem)} (0 diffs)")


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify 0-diff parity between stock truvari and kd-truvari")
    parser.add_argument("--stock-cli", required=True, help="Path to stock truvari CLI")
    parser.add_argument("--kd-cli", required=True, help="Path to kd-truvari CLI")
    parser.add_argument("--real-base", type=Path, default=None, help="Optional real GIAB HG002 base VCF.gz")
    parser.add_argument("--real-comp", type=Path, default=None, help="Optional real GIAB HG002 comp VCF.gz")
    args = parser.parse_args()

    env = os.environ.copy()
    mode_tag = "FORCE_PYTHON=1" if env.get("KD_TRUVARI_FORCE_PYTHON") == "1" else "RUST_DEFAULT"
    print(f"=== kd-truvari differential parity suite ({mode_tag}) ===")

    with tempfile.TemporaryDirectory(prefix="kd_truvari_parity_") as td_str:
        td = Path(td_str)
        fx = generate_synthetic_suite(td)

        # Synthetic SV + Sniffles2 + symbolic + BND bench modes
        verify_bench_mode(args.stock_cli, args.kd_cli, fx["base"], fx["comp"], [], [], "synth_default", td, env)
        verify_bench_mode(args.stock_cli, args.kd_cli, fx["base"], fx["comp"], ["--pick", "ac"], [], "synth_pick_ac", td, env)
        verify_bench_mode(args.stock_cli, args.kd_cli, fx["base"], fx["comp"], ["--pick", "multi"], [], "synth_pick_multi", td, env)
        verify_bench_mode(args.stock_cli, args.kd_cli, fx["base"], fx["comp"], ["--short"], [], "synth_short", td, env)
        verify_bench_mode(args.stock_cli, args.kd_cli, fx["base"], fx["comp"], ["--no-roll"], [], "synth_no_roll", td, env)
        verify_bench_mode(
            args.stock_cli, args.kd_cli, fx["base"], fx["comp"],
            ["-f", str(fx["ref"]), "--dup-to-ins", "-w", "--passonly"],
            ["--memory-budget", "512M"],
            "synth_ref_dup_budget", td, env,
        )
        verify_bench_mode(
            args.stock_cli, args.kd_cli, fx["base"], fx["comp"],
            ["--includebed", str(fx["bed"]), "--extend", "100"],
            [],
            "synth_includebed", td, env,
        )

        # Synthetic collapse modes
        verify_collapse_mode(args.stock_cli, args.kd_cli, fx["cohort"], [], [], "cohort_default", td, env)
        verify_collapse_mode(args.stock_cli, args.kd_cli, fx["cohort"], ["--keep", "maxqual", "--median-info"], [], "cohort_maxqual_med", td, env)
        verify_collapse_mode(args.stock_cli, args.kd_cli, fx["cohort"], ["--chain", "--gt", "all"], ["--memory-budget", "512M"], "cohort_chain_gt_budget", td, env)
        verify_collapse_mode(args.stock_cli, args.kd_cli, fx["hap"], ["--hap"], [], "single_hap", td, env)

        # Optional real GIAB HG002 VCF parity (split multi-allelic records per Truvari requirement, -s 5)
        if args.real_base and args.real_comp:
            from pysam import bcftools as pysam_bcftools

            norm_base = td / "real_base.norm.vcf.gz"
            norm_comp = td / "real_comp.norm.vcf.gz"
            pysam_bcftools.norm("-m", "-any", "-O", "z", "-o", str(norm_base), str(args.real_base), catch_stdout=False)
            pysam_bcftools.norm("-m", "-any", "-O", "z", "-o", str(norm_comp), str(args.real_comp), catch_stdout=False)
            pysam.tabix_index(str(norm_base), preset="vcf", force=True)
            pysam.tabix_index(str(norm_comp), preset="vcf", force=True)

            verify_bench_mode(
                args.stock_cli, args.kd_cli, norm_base, norm_comp,
                ["-s", "5"], ["--memory-budget", "1G"],
                "real_hg002_s5", td, env,
            )
            verify_collapse_mode(
                args.stock_cli, args.kd_cli, norm_base,
                ["-s", "5"], ["--memory-budget", "1G"],
                "real_hg002_collapse_s5", td, env,
            )

    print(f"=== ALL PARITY CHECKS PASSED ({mode_tag}, 0 diffs) ===")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
