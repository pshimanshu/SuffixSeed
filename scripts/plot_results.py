#!/usr/bin/env python3
"""
plot_results.py — plot benchmark CSV output from benchmark.py.

Produces:
  - build_time.png    : build time per dataset (bar chart, mean ± std over reps)
  - index_size.png    : index size breakdown (SA bytes, RLE total bytes)
  - exact_qps.png     : exact query throughput (queries/sec per pattern)
  - approx_metrics.png: cands_per_read and verif_rate for approx mode

Usage:
    python scripts/plot_results.py --input results/repetitive_small.csv
    python scripts/plot_results.py --input results/repetitive_small.csv --outdir results/plots
"""

import argparse
import csv
from pathlib import Path

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
except ImportError:
    import sys
    sys.exit("matplotlib and numpy required: pip install matplotlib numpy")


def load_csv(path: str) -> list[dict]:
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def float_or(val, default=0.0) -> float:
    try:
        return float(val)
    except (TypeError, ValueError):
        return default


def group_mean_std(rows: list[dict], key: str) -> tuple[float, float]:
    vals = [float_or(r.get(key)) for r in rows if r.get(key)]
    if not vals:
        return 0.0, 0.0
    arr = np.array(vals)
    return float(arr.mean()), float(arr.std())


def plot_build_time(rows: list[dict], outdir: Path) -> None:
    build_rows = [r for r in rows if r.get("op") == "build"]
    if not build_rows:
        return

    datasets = sorted({r["dataset"] for r in build_rows})
    means, stds = [], []
    for ds in datasets:
        ds_rows = [r for r in build_rows if r["dataset"] == ds]
        m, s = group_mean_std(ds_rows, "build_total_ms")
        means.append(m)
        stds.append(s)

    fig, ax = plt.subplots(figsize=(max(4, len(datasets) * 1.5), 4))
    x = np.arange(len(datasets))
    ax.bar(x, means, yerr=stds, capsize=4, color="steelblue")
    ax.set_xticks(x)
    ax.set_xticklabels(datasets)
    ax.set_ylabel("Build time (ms)")
    ax.set_title("Index build time")
    fig.tight_layout()
    fig.savefig(outdir / "build_time.png", dpi=150)
    plt.close(fig)
    print(f"  saved {outdir / 'build_time.png'}")


def plot_index_size(rows: list[dict], outdir: Path) -> None:
    build_rows = [r for r in rows if r.get("op") == "build"]
    if not build_rows:
        return

    datasets = sorted({r["dataset"] for r in build_rows})
    sa_means, rle_means = [], []
    for ds in datasets:
        ds_rows = [r for r in build_rows if r["dataset"] == ds]
        sa_means.append(group_mean_std(ds_rows, "sa_bytes")[0] / 1024)
        rle_means.append(group_mean_std(ds_rows, "rle_total_bytes")[0] / 1024)

    fig, ax = plt.subplots(figsize=(max(4, len(datasets) * 1.5), 4))
    x = np.arange(len(datasets))
    w = 0.35
    ax.bar(x - w/2, sa_means,  w, label="SA (KB)",      color="steelblue")
    ax.bar(x + w/2, rle_means, w, label="RLE-BWT (KB)", color="tomato")
    ax.set_xticks(x)
    ax.set_xticklabels(datasets)
    ax.set_ylabel("Size (KB)")
    ax.set_title("Index size breakdown")
    ax.legend()
    fig.tight_layout()
    fig.savefig(outdir / "index_size.png", dpi=150)
    plt.close(fig)
    print(f"  saved {outdir / 'index_size.png'}")


def plot_exact_latency(rows: list[dict], outdir: Path) -> None:
    """Per-dataset mean exact query latency (ms), median-filtered to drop outliers."""
    exact_rows = [r for r in rows if r.get("op") == "exact"]
    if not exact_rows:
        return

    datasets = sorted({r["dataset"] for r in exact_rows})
    lat_means, lat_stds = [], []
    for ds in datasets:
        ds_rows = [r for r in exact_rows if r["dataset"] == ds]
        vals = [float_or(r.get("query_ms")) for r in ds_rows]
        # Drop outliers > median * 50 (catches timer spikes like 5.0ms)
        if vals:
            med = float(np.median(vals))
            vals = [v for v in vals if v <= max(med * 50, 0.001)]
        if vals:
            lat_means.append(float(np.mean(vals)))
            lat_stds.append(float(np.std(vals)))
        else:
            lat_means.append(0.0)
            lat_stds.append(0.0)

    fig, ax = plt.subplots(figsize=(max(4, len(datasets) * 1.5), 4))
    x = np.arange(len(datasets))
    ax.bar(x, lat_means, yerr=lat_stds, capsize=4, color="mediumseagreen")
    ax.set_xticks(x)
    ax.set_xticklabels(datasets)
    ax.set_ylabel("Query latency (ms)")
    ax.set_title("Exact query latency per dataset (mean ± std)")
    fig.tight_layout()
    fig.savefig(outdir / "exact_latency.png", dpi=150)
    plt.close(fig)
    print(f"  saved {outdir / 'exact_latency.png'}")


def plot_exact_qps(rows: list[dict], outdir: Path) -> None:
    """Per-dataset exact query throughput derived from nonzero latency rows."""
    exact_rows = [r for r in rows if r.get("op") == "exact"]
    if not exact_rows:
        return

    datasets = sorted({r["dataset"] for r in exact_rows})
    qps_means, qps_stds = [], []
    for ds in datasets:
        ds_rows = [r for r in exact_rows if r["dataset"] == ds]
        vals = []
        for r in ds_rows:
            ms = float_or(r.get("query_ms"))
            if ms > 0:
                vals.append(1000.0 / ms)
        if vals:
            arr = np.array(vals)
            qps_means.append(float(arr.mean()))
            qps_stds.append(float(arr.std()))
        else:
            qps_means.append(0.0)
            qps_stds.append(0.0)

    fig, ax = plt.subplots(figsize=(max(4, len(datasets) * 1.5), 4))
    x = np.arange(len(datasets))
    ax.bar(x, qps_means, yerr=qps_stds, capsize=4, color="slateblue")
    ax.set_xticks(x)
    ax.set_xticklabels(datasets)
    ax.set_ylabel("Queries / sec")
    ax.set_title("Exact query throughput per dataset")
    fig.tight_layout()
    fig.savefig(outdir / "exact_qps.png", dpi=150)
    plt.close(fig)
    print(f"  saved {outdir / 'exact_qps.png'}")


def plot_approx_metrics(rows: list[dict], outdir: Path) -> None:
    approx_rows = [r for r in rows if r.get("op") == "approx"]
    if not approx_rows:
        return

    datasets = sorted({r["dataset"] for r in approx_rows})
    cpr_means, vr_means = [], []
    for ds in datasets:
        ds_rows = [r for r in approx_rows if r["dataset"] == ds]
        cpr_means.append(group_mean_std(ds_rows, "cands_per_read")[0])
        vr_means.append(group_mean_std(ds_rows, "verif_rate_pct")[0])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(max(6, len(datasets) * 3), 4))
    x = np.arange(len(datasets))

    ax1.bar(x, cpr_means, color="orchid")
    ax1.set_xticks(x)
    ax1.set_xticklabels(datasets)
    ax1.set_ylabel("Candidates / read")
    ax1.set_title("Candidates per read")

    ax2.bar(x, vr_means, color="coral")
    ax2.set_xticks(x)
    ax2.set_xticklabels(datasets)
    ax2.set_ylabel("Verification rate (%)")
    ax2.set_title("Verification rate")

    fig.tight_layout()
    fig.savefig(outdir / "approx_metrics.png", dpi=150)
    plt.close(fig)
    print(f"  saved {outdir / 'approx_metrics.png'}")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="SuffixSeed result plotter")
    parser.add_argument("--input",  required=True, help="CSV from benchmark.py")
    parser.add_argument("--outdir", default=None,  help="Output directory for plots")
    args = parser.parse_args()

    csv_path = Path(args.input)
    outdir   = Path(args.outdir) if args.outdir else csv_path.parent / "plots"
    outdir.mkdir(parents=True, exist_ok=True)

    rows = load_csv(args.input)
    print(f"Loaded {len(rows)} rows from {args.input}")

    plot_build_time(rows, outdir)
    plot_index_size(rows, outdir)
    plot_exact_latency(rows, outdir)
    plot_exact_qps(rows, outdir)
    plot_approx_metrics(rows, outdir)
