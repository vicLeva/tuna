"""Coverage sweep (Fig. 2) and partition-count sweep (Fig. 3) of the tuna paper.

Reads the CSVs run_paper_suite.sh writes at the root of its ROOT:

    python3 make_fig23.py --root $ROOT --out-cov fig2.pdf --out-nsweep fig3.pdf

coverage_sweep.csv holds both tools; --cov-tuna / --cov-kmc take them from two
different CSVs instead (a tuna-only re-run against an earlier KMC set).

Tables footprint (Fig. 3, bottom) = 8 threads x mean table capacity x 16 bytes
(one unordered_dense value slot: 8-byte k-mer + 4-byte count, padded), read
from nsweep_parts.csv. When a dataset has no table statistics there, those of
--old-parts are used.
"""
import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FuncFormatter, MultipleLocator, NullLocator

TUNA_C, KMC_C = "#2a9d8f", "#e76f51"
TOT_C, P1_C, P2_C, FP_C = "#1a1a1a", "#2e8b57", "#2f6fbf", "#e67e00"
L3_BYTES = 48e6
THREADS = 8
SLOT_BYTES = 16


def rows(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def fmt_s(v, _=None):
    """Seconds as 50s / 2m / 100m, as in the original figures."""
    if v == 0:
        return "0"
    if v < 600:
        return f"{v:.0f}s"
    return f"{v / 60:.0f}m"


def fmt_bytes(v, _=None):
    for unit, d in (("GB", 2 ** 30), ("MB", 2 ** 20)):
        if v >= d:
            return f"{v / d:.0f} {unit}"
    return f"{v / 2 ** 10:.0f} kB"


# ── Fig. 2: coverage sweep ────────────────────────────────────────────────────
def fig_coverage(tuna_csv, kmc_csv, out):
    data = {"Tuna": [r for r in rows(tuna_csv) if r["tool"] == "tuna" and r["mode"] == "bin"],
            "KMC3": [r for r in rows(kmc_csv) if r["tool"] == "kmc" and r["mode"] == "bin"]}
    color = {"Tuna": TUNA_C, "KMC3": KMC_C}
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.4, 3.9))
    for tool, rs in data.items():
        rs = sorted((r for r in rs if r["status"] == "ok"), key=lambda r: float(r["coverage"]))
        cov = [float(r["coverage"]) for r in rs]
        kw = dict(color=color[tool], marker="o", ms=3.5, lw=1.6)
        ax1.plot(cov, [fnum(r["phase1_s"]) for r in rs], ls="--", **kw)
        ax1.plot(cov, [fnum(r["phase2_s"]) for r in rs], ls="-", **kw)
        ax2.plot(cov, [(fnum(r["peak_disk_mb"]) or 0) / 1024 for r in rs], ls="--", **kw)
        ax2.plot(cov, [fnum(r["rss_mb"]) / 1024 for r in rs], ls="-", **kw)
    for ax in (ax1, ax2):
        ax.axvline(5, color="0.55", ls=":", lw=1)
        ax.set_xticks([1, 20, 40, 60, 80, 100])
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.0f}x"))
        ax.set_xlabel("Coverage (artificial)")
        ax.grid(color="0.88", lw=0.8)
        ax.set_axisbelow(True)
    ax1.yaxis.set_major_formatter(FuncFormatter(lambda v, _: "0" if v == 0 else f"{v / 60:.0f}m"))
    top = ax1.get_ylim()[1]
    ax1.yaxis.set_major_locator(MultipleLocator(120 if top < 1500 else 300))
    ax1.set_ylim(-0.04 * top, top)
    ax1.set_ylabel("Phase time")
    ax2.set_ylim(bottom=0)
    ax2.set_ylabel("Peak RSS and disk (GB)")
    style = lambda ls: Line2D([], [], color="0.3", ls=ls, lw=1.6)
    ax1.legend([style("--"), style("-")], ["Phase 1", "Phase 2"], loc="upper center",
               bbox_to_anchor=(0.5, -0.22), ncol=2, frameon=False)
    ax2.legend([style("--"), style("-")], ["Peak disk", "Peak RSS"], loc="upper center",
               bbox_to_anchor=(0.5, -0.22), ncol=2, frameon=False)
    fig.legend([Patch(color=TUNA_C), Patch(color=KMC_C)], ["Tuna", "KMC3"], loc="lower center",
               ncol=2, frameon=False, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(out, bbox_inches="tight")
    print(f"wrote {out}")


# ── Fig. 3: partition-count sweep ─────────────────────────────────────────────
def fig_nsweep(ns_csv, parts_csv, old_parts_csv, out):
    timing = [r for r in rows(ns_csv) if r["status"] == "ok"]
    parts = rows(parts_csv) if parts_csv and Path(parts_csv).exists() else []
    old = rows(old_parts_csv) if old_parts_csv else []
    datasets = [("gallus", "Gallus"), ("human3", "Human3")]
    fig, axes = plt.subplots(2, 2, figsize=(10.2, 7.2))
    for col, (ds, title) in enumerate(datasets):
        t = {r["n"]: r for r in timing if r["dataset"] == ds}
        auto = t.get("auto")
        pts = sorted((int(n), r) for n, r in t.items() if n != "auto")
        if not pts:
            continue
        xs = [n for n, _ in pts]
        ds_parts = [r for r in parts if r["dataset"] == ds and r["cap_mean"]]
        src = ds_parts or [r for r in old if r["dataset"] == ds and r["cap_mean"]]
        cap = {int(r["n"]): float(r["cap_mean"]) for r in src if r["n"] != "auto"}
        auto_n = int(auto["n_parts"]) if auto and auto.get("n_parts") else None

        ax = axes[0][col]
        ax.plot(xs, [float(r["wall_s"]) for _, r in pts], color=TOT_C, marker="D", ms=4, lw=1.6)
        ax.plot(xs, [float(r["phase1_s"]) for _, r in pts], color=P1_C, marker="o", ms=4, lw=1.6)
        ax.plot(xs, [float(r["phase2_s"]) for _, r in pts], color=P2_C, marker="s", ms=4, lw=1.6)
        ax.set_ylim(bottom=0)
        top = ax.get_ylim()[1]
        ax.yaxis.set_major_locator(MultipleLocator(100 if top < 600 else 3000))
        ax.set_title(title, fontsize=11, bbox=dict(facecolor="0.92", edgecolor="0.75", pad=4))
        if col == 0:
            ax.set_ylabel("Wall time")

        ax = axes[1][col]
        ax.plot(xs, [float(r["phase2_s"]) for _, r in pts], color=P2_C, marker="s", ms=4, lw=1.6)
        ax.set_yscale("log")
        ax.tick_params(axis="y", colors=P2_C, which="both")
        if col == 0:
            ax.set_ylabel("Phase 2 time", color=P2_C)
        ax.set_xlabel("Number of partitions")
        twin = ax.twinx()
        fx = [n for n in xs if n in cap]
        twin.plot(fx, [THREADS * cap[n] * SLOT_BYTES for n in fx], color=FP_C, marker="o", ms=4, lw=1.6)
        twin.set_yscale("log")
        twin.axhline(L3_BYTES, color="#c0392b", ls=":", lw=1.2)
        twin.text(xs[0], L3_BYTES * 1.12, "L3 (48 MB)", color="#c0392b", fontsize=8.5)
        twin.yaxis.set_major_locator(FixedLocator([2 * 2 ** 20 * 8 ** i for i in range(8)]))
        twin.yaxis.set_minor_locator(NullLocator())
        twin.yaxis.set_major_formatter(FuncFormatter(fmt_bytes))
        twin.tick_params(axis="y", colors=FP_C)
        if col == 1:
            twin.set_ylabel("Tables footprint", color=FP_C)
        lo, hi = ax.get_ylim()
        ax.yaxis.set_major_locator(FixedLocator([v for v in (10, 20, 50, 100, 200, 600, 1200, 3000, 6000)
                                                 if lo <= v <= hi]))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.yaxis.set_major_formatter(FuncFormatter(fmt_s))

        for row in (0, 1):
            a = axes[row][col]
            a.set_xscale("log", base=2)
            a.set_xticks([2 ** e for e in range(5, 22, 2) if 2 ** e <= xs[-1]])
            a.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"$2^{{{int(round(__import__('math').log2(v)))}}}$"))
            a.xaxis.set_minor_locator(NullLocator())
            a.grid(color="0.88", lw=0.8)
            a.set_axisbelow(True)
            if auto_n:
                a.axvline(auto_n, color="0.6", ls="--", lw=1.2)
        if auto_n:
            axes[0][col].text(auto_n, axes[0][col].get_ylim()[1] * 0.97, "auto-tuned n ", color="0.5",
                              fontsize=9, ha="right", va="top")
        axes[0][col].yaxis.set_major_formatter(FuncFormatter(fmt_s))
    handles = [Line2D([], [], color=TOT_C, marker="D", ms=4, lw=1.6),
               Line2D([], [], color=P1_C, marker="o", ms=4, lw=1.6),
               Line2D([], [], color=P2_C, marker="s", ms=4, lw=1.6),
               Line2D([], [], color=FP_C, marker="o", ms=4, lw=1.6)]
    fig.legend(handles, ["Total", "Phase 1", "Phase 2", "Tables footprint"], loc="lower center",
               ncol=4, frameon=False)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(out, bbox_inches="tight")
    print(f"wrote {out}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, help="ROOT of run_paper_suite.sh: sets the four CSVs below")
    p.add_argument("--cov-tuna", type=Path, help="coverage_sweep.csv holding the tuna rows")
    p.add_argument("--cov-kmc", type=Path, help="coverage_sweep.csv holding the KMC3 rows")
    p.add_argument("--nsweep", type=Path, help="nsweep.csv")
    p.add_argument("--parts", type=Path, help="nsweep_parts.csv")
    p.add_argument("--old-parts", type=Path, help="fallback nsweep_parts.csv")
    p.add_argument("--out-cov", type=Path, default=Path("fig2_coverage.pdf"))
    p.add_argument("--out-nsweep", type=Path, default=Path("fig3_nsweep.pdf"))
    a = p.parse_args()
    if a.root:
        a.cov_tuna = a.cov_tuna or a.root / "coverage_sweep.csv"
        a.cov_kmc = a.cov_kmc or a.root / "coverage_sweep.csv"
        a.nsweep = a.nsweep or a.root / "nsweep.csv"
        a.parts = a.parts or a.root / "nsweep_parts.csv"
    a.cov_kmc = a.cov_kmc or a.cov_tuna
    if a.cov_tuna and not a.cov_tuna.exists():
        print(f"no {a.cov_tuna}: Fig. 2 skipped"); a.cov_tuna = None
    if a.nsweep and not a.nsweep.exists():
        print(f"no {a.nsweep}: Fig. 3 skipped"); a.nsweep = None
    if a.cov_tuna:
        fig_coverage(a.cov_tuna, a.cov_kmc, a.out_cov)
    if a.nsweep:
        fig_nsweep(a.nsweep, a.parts, a.old_parts, a.out_nsweep)


if __name__ == "__main__":
    main()
