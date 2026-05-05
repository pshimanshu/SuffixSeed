#!/usr/bin/env python3
"""
benchmark.py — config-driven benchmark runner for SuffixSeed.

Produces a CSV in results/<config_name>.csv with one row per measurement.
All timing is wall-time via the suffixseed binary's own output; memory is
measured via /usr/bin/time -l (macOS) or /usr/bin/time -v (Linux).

Usage:
    python scripts/benchmark.py --config configs/repetitive_small.yaml
    python scripts/benchmark.py --config configs/repetitive_small.yaml --output results/custom.csv
"""

import argparse
import csv
import os
import re
import subprocess
import sys
import time
from pathlib import Path

try:
    import yaml
except ImportError:
    sys.exit("PyYAML required: pip install pyyaml")


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def run(cmd: list[str], capture: bool = True) -> tuple[str, str, int]:
    """Run command, return (stdout, stderr, returncode)."""
    result = subprocess.run(cmd, capture_output=capture, text=True)
    return result.stdout, result.stderr, result.returncode


def peak_mem_cmd() -> list[str]:
    """Return prefix for measuring peak memory (platform-specific)."""
    if sys.platform == "darwin":
        return ["/usr/bin/time", "-l"]
    return ["/usr/bin/time", "-v"]


def parse_peak_kb(stderr: str) -> float | None:
    """Extract peak RSS in KB from /usr/bin/time output."""
    # macOS: "maximum resident set size" in bytes
    m = re.search(r"(\d+)\s+maximum resident set size", stderr)
    if m:
        return int(m.group(1)) / 1024.0
    # Linux: "Maximum resident set size (kbytes)"
    m = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", stderr)
    if m:
        return float(m.group(1))
    return None


def parse_build_output(stdout: str) -> dict:
    """Parse key metrics from 'index build' stdout."""
    out = {}
    for line in stdout.splitlines():
        if "text len" in line:
            m = re.search(r"(\d+)", line)
            if m: out["text_len"] = int(m.group(1))
        elif "SA built in" in line:
            m = re.search(r"([\d.]+)\s*ms", line)
            if m: out["sa_build_ms"] = float(m.group(1))
        elif "RLE-BWT runs" in line:
            m = re.search(r":\s*(\d+)", line)
            if m: out["rle_runs"] = int(m.group(1))
        elif "RLE total" in line:
            m = re.search(r":\s*(\d+)", line)
            if m: out["rle_total_bytes"] = int(m.group(1))
        elif "SA size" in line:
            m = re.search(r":\s*(\d+)", line)
            if m: out["sa_bytes"] = int(m.group(1))
            m2 = re.search(r"rate=(\d+)", line)
            if m2: out["sa_sample_rate"] = int(m2.group(1))
        elif "build time" in line:
            m = re.search(r"([\d.]+)\s*ms", line)
            if m: out["build_total_ms"] = float(m.group(1))
    return out


def parse_exact_output(stdout: str) -> dict:
    """Parse key metrics from 'query exact' stdout."""
    out = {}
    for line in stdout.splitlines():
        if line.startswith("count"):
            m = re.search(r":\s*(\d+)", line)
            if m: out["count"] = int(m.group(1))
        elif "query" in line and "ms" in line:
            m = re.search(r"([\d.]+)\s*ms", line)
            if m: out["query_ms"] = float(m.group(1))
    return out


def parse_approx_output(stdout: str) -> dict:
    """Parse summary block from 'query approx' stdout."""
    out = {}
    for line in stdout.splitlines():
        if line.startswith("reads"):
            m = re.search(r":\s*(\d+)", line)
            if m: out["reads"] = int(m.group(1))
        elif line.startswith("candidates"):
            m = re.search(r":\s*(\d+)", line)
            if m: out["candidates"] = int(m.group(1))
        elif line.startswith("verified_hits"):
            m = re.search(r":\s*(\d+)", line)
            if m: out["verified_hits"] = int(m.group(1))
        elif line.startswith("cands_per_read"):
            m = re.search(r":\s*([\d.]+)", line)
            if m: out["cands_per_read"] = float(m.group(1))
        elif line.startswith("verif_rate"):
            m = re.search(r":\s*([\d.]+)", line)
            if m: out["verif_rate_pct"] = float(m.group(1))
        elif line.startswith("total_ms"):
            m = re.search(r":\s*([\d.]+)", line)
            if m: out["approx_total_ms"] = float(m.group(1))
    return out


def approx_query_blocks(cfg: dict) -> list[dict]:
    """Return approx query blocks, accepting legacy dict or newer list config."""
    aq = cfg.get("approx_queries")
    if not aq:
        return []
    if isinstance(aq, list):
        return aq
    return [aq]


def approx_applies_to(aq: dict, ds_id: str) -> bool:
    datasets = aq.get("datasets")
    if datasets is None:
        return True
    if isinstance(datasets, str):
        return datasets == ds_id
    return ds_id in datasets


# ---------------------------------------------------------------------------
# Benchmark logic
# ---------------------------------------------------------------------------

def benchmark(config_path: str,
              output_csv: str,
              only_datasets: set[str] | None = None,
              merge_output: bool = False,
              skip_build_if_index_exists: bool = False,
              skip_exact: bool = False) -> None:
    with open(config_path) as f:
        cfg = yaml.safe_load(f)

    binary = cfg.get("binary", "./build/suffixseed")
    repeats = cfg.get("repeats", 3)
    rows: list[dict] = []

    datasets = cfg.get("datasets", [])
    if only_datasets:
        datasets = [ds for ds in datasets if ds["id"] in only_datasets]

    for ds in datasets:
        ds_id   = ds["id"]
        fasta   = ds["fasta"]
        idx_out = ds["index_out"]

        Path(idx_out).parent.mkdir(parents=True, exist_ok=True)

        # --- index build ---
        idx_file = Path(f"{idx_out}.ssidx")
        if skip_build_if_index_exists and idx_file.exists():
            print(f"\n[build] {ds_id} skipped — existing index: {idx_file}")
        else:
            print(f"\n[build] {ds_id}")
            build_cmd = [binary, "index", "build", "--input", fasta, "--out", idx_out]
            for rep in range(repeats):
                mem_cmd = peak_mem_cmd() + build_cmd
                stdout, stderr, rc = run(mem_cmd)
                if rc != 0:
                    print(f"  ERROR: {stderr[:200]}", file=sys.stderr)
                    continue
                metrics = parse_build_output(stdout)
                metrics["peak_kb"] = parse_peak_kb(stderr)
                row = {"config": cfg["name"], "dataset": ds_id, "op": "build",
                       "rep": rep + 1, **metrics}
                rows.append(row)
                print(f"  rep {rep+1}: build_total_ms={metrics.get('build_total_ms'):.2f}  "
                      f"rle_runs={metrics.get('rle_runs')}  peak_kb={metrics.get('peak_kb')}")

        # --- exact queries ---
        if not skip_exact:
            for eq in cfg.get("exact_queries", []):
                pattern = eq["pattern"]
                label   = eq.get("description", pattern[:12])
                print(f"\n[exact] {ds_id} pattern={pattern!r}")
                for rep in range(repeats):
                    cmd = [binary, "query", "exact", "--index", idx_out, "--pattern", pattern]
                    stdout, _, rc = run(cmd)
                    if rc != 0:
                        continue
                    metrics = parse_exact_output(stdout)
                    row = {"config": cfg["name"], "dataset": ds_id, "op": "exact",
                           "pattern": pattern, "label": label, "rep": rep + 1, **metrics}
                    rows.append(row)
                    print(f"  rep {rep+1}: count={metrics.get('count')}  query_ms={metrics.get('query_ms')}")

        # --- approx queries ---
        for aq in approx_query_blocks(cfg):
            if not approx_applies_to(aq, ds_id):
                continue
            reads = aq["reads"]
            if not Path(reads).exists():
                print(f"\n[approx] skipped — reads file not found: {reads}")
                continue
            k        = aq.get("k", 15)
            band     = aq.get("band", 8)
            thresh   = aq.get("edit_threshold", 0)
            label    = aq.get("description", Path(reads).stem)
            print(f"\n[approx] {ds_id} reads={reads} k={k} band={band}")
            for rep in range(repeats):
                cmd = [binary, "query", "approx",
                       "--index", idx_out,
                       "--reads", reads,
                       "--k", str(k),
                       "--band", str(band),
                       "--edit-threshold", str(thresh)]
                stdout, _, rc = run(cmd)
                if rc != 0:
                    continue
                metrics = parse_approx_output(stdout)
                row = {"config": cfg["name"], "dataset": ds_id, "op": "approx",
                       "reads_file": reads, "label": label, "k": k, "band": band,
                       "rep": rep + 1, **metrics}
                rows.append(row)
                print(f"  rep {rep+1}: verified_hits={metrics.get('verified_hits')}  "
                      f"cands_per_read={metrics.get('cands_per_read')}  "
                      f"approx_total_ms={metrics.get('approx_total_ms')}")

    # Write CSV
    if not rows:
        print("\nNo results collected.", file=sys.stderr)
        return

    if merge_output and only_datasets and Path(output_csv).exists():
        with open(output_csv, newline="") as f:
            existing_rows = [
                r for r in csv.DictReader(f)
                if r.get("dataset") not in only_datasets
            ]
        rows = existing_rows + rows

    all_keys: list[str] = []
    for r in rows:
        for k in r:
            if k not in all_keys:
                all_keys.append(k)

    Path(output_csv).parent.mkdir(parents=True, exist_ok=True)
    with open(output_csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=all_keys, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nResults written to {output_csv}  ({len(rows)} rows)")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="SuffixSeed benchmark runner")
    parser.add_argument("--config", required=True, help="YAML config file")
    parser.add_argument("--output", default=None, help="Output CSV path (default: results/<name>.csv)")
    parser.add_argument("--dataset", action="append", default=None,
                        help="Dataset id to run. May be repeated. Default: all datasets.")
    parser.add_argument("--merge-output", action="store_true",
                        help="Merge selected dataset rows into an existing output CSV.")
    parser.add_argument("--skip-build-if-index-exists", action="store_true",
                        help="Skip index build when <index_out>.ssidx already exists.")
    parser.add_argument("--skip-exact", action="store_true",
                        help="Skip exact query measurements.")
    args = parser.parse_args()

    with open(args.config) as f:
        name = yaml.safe_load(f).get("name", "bench")
    out_csv = args.output or f"results/{name}.csv"

    benchmark(args.config, out_csv, set(args.dataset) if args.dataset else None,
              args.merge_output, args.skip_build_if_index_exists, args.skip_exact)
