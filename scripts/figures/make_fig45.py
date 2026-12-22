"""Per-file (Fig. 4) and whole-collection (Fig. 5) bar charts of the tuna paper.

Reads all_datasets.csv as run_paper_suite.sh writes it, at the root of its ROOT:

    python3 make_fig45.py --root $ROOT --out-per-file fig4.pdf --out-collection fig5.pdf

--tuna-csv, --competitors-csv (KMC3 and FastK rows) and --mkc-csv take a tool's
rows from another CSV instead, for instance a tuna-only re-run merged with an
earlier set of competitor runs. MKC is drawn as a fourth bar when it has rows.
Per-file bars are medians over the files; whole-collection bars one run each.
"""
import argparse
import csv
import statistics
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

DATASETS = [("ecoli", "Ecoli", 3500), ("salmonella", "Salmonella", 25000), ("gut", "Gut", 10000),
            ("human", "Human", 60), ("tara", "Tara", 12)]
TOOLS = [("tuna", "Tuna", "#2a9d8f"), ("kmc", "KMC3", "#e76f51"), ("fastk", "FastK", "#264653")]
MKC_TOOL = ("mkc", "MKC", "#8e6bbf")


def read_rows(path, tool):
    """Rows of one tool from a bench CSV."""
    with open(path, newline="") as fh:
        return [r for r in csv.DictReader(fh) if r["tool"] == tool]


def wall(rows, dataset, collection):
    """Median wall time per file, or the collection wall time; None if no successful run."""
    sel = [r for r in rows if r["dataset"] == dataset and (r["key"] == "all") == collection]
    ok = [float(r["wall_s"]) for r in sel if r["status"] == "ok" and r["wall_s"]]
    if not ok:
        return None
    return statistics.median(ok)


def fmt_time(seconds):
    """Bar label: seconds below 100 s, minutes above."""
    if seconds < 1:
        return f"{seconds:.2f}s"
    if seconds < 100:
        return f"{seconds:.0f}s"
    return f"{seconds / 60:.1f}m"


def draw(values, collection, out_path, tools):
    """Draw one row of five panels."""
    fig, axes = plt.subplots(1, len(DATASETS), figsize=(10.18, 3.03))
    for ax, (key, name, nfiles) in zip(axes, DATASETS):
        vals = values[key]
        if all(v is None for v in vals.values()):
            ax.set_title(name, fontsize=10.5); ax.set_xticks([])
            continue
        top = max(v for v in vals.values() if v is not None)
        in_minutes = top > 300
        scale = 60.0 if in_minutes else 1.0
        for i, (tool, label, color) in enumerate(tools):
            v = vals[tool]
            if v is None:
                ax.plot(i, top / scale * 0.04, marker="x", color="grey", markersize=7, mew=1.5)
                continue
            ax.bar(i, v / scale, width=0.62, color=color, zorder=2)
            ax.text(i, v / scale + top / scale * 0.025, fmt_time(v), ha="center", va="bottom", fontsize=9,
                    color="#333333")
        head = 1.4 if len(tools) <= 3 else 1.6
        ax.set_ylim(0, top / scale * head)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
        ax.set_xticks(range(len(tools)), [t[1] for t in tools], fontsize=10 if len(tools) <= 3 else 8.5)
        unit = "m" if in_minutes else "s"
        ticks = [t for t in ax.get_yticks() if 0 <= t <= top / scale * head]
        ax.set_yticks(ticks, ["0" if t == 0 else f"{t:g}{unit}" for t in ticks], fontsize=10)
        ax.grid(axis="y", color="#dddddd", lw=0.8, zorder=0)
        for side in ("top", "right", "left", "bottom"):
            ax.spines[side].set_color("#555555")
        title = f"{name}\n{nfiles} files" if collection else name
        ax.set_title(title, fontsize=10.5, bbox={"facecolor": "#ececec", "edgecolor": "#cccccc", "pad": 4})
        lines = [f"{label}: {vals[tool] / vals['tuna']:.1f}x" for tool, label, _ in tools[1:]
                 if vals[tool] is not None and vals["tuna"]]
        ax.text(0.03, 0.97, "\n".join(lines), transform=ax.transAxes, ha="left", va="top", fontsize=8.5,
                family="DejaVu Sans Mono", color="#333333")
    axes[0].set_ylabel("Wall time (whole collection)" if collection else "Wall time per file (median)",
                       fontsize=10)
    fig.tight_layout(w_pad=1.2)
    fig.savefig(out_path)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, help="ROOT of run_paper_suite.sh (all_datasets.csv)")
    parser.add_argument("--tuna-csv", type=Path, help="CSV holding the tuna rows.")
    parser.add_argument("--competitors-csv", type=Path, help="CSV holding the KMC3 and FastK rows.")
    parser.add_argument("--mkc-csv", type=Path, help="CSV holding the MKC rows.")
    parser.add_argument("--out-per-file", type=Path, default=Path("fig4_per_file.pdf"))
    parser.add_argument("--out-collection", type=Path, default=Path("fig5_whole_collection.pdf"))
    args = parser.parse_args()
    main_csv = args.root / "all_datasets.csv" if args.root else None
    args.tuna_csv = args.tuna_csv or main_csv
    args.competitors_csv = args.competitors_csv or main_csv
    args.mkc_csv = args.mkc_csv or main_csv
    if args.tuna_csv is None or args.competitors_csv is None:
        parser.error("give --root, or both --tuna-csv and --competitors-csv")
    rows = {"tuna": read_rows(args.tuna_csv, "tuna"),
            "kmc": read_rows(args.competitors_csv, "kmc"),
            "fastk": read_rows(args.competitors_csv, "fastk")}
    tools = list(TOOLS)
    if args.mkc_csv is not None and args.mkc_csv.exists():
        rows["mkc"] = read_rows(args.mkc_csv, "mkc")
        if rows["mkc"]:
            tools.append(MKC_TOOL)
    for collection, out in ((False, args.out_per_file), (True, args.out_collection)):
        values = {key: {tool: wall(rows[tool], key, collection) for tool, _, _ in tools}
                  for key, _, _ in DATASETS}
        for key, v in values.items():
            print(("collection" if collection else "per-file  "), key,
                  {t: (round(x, 3) if x is not None else None) for t, x in v.items()})
        draw(values, collection, out, tools)


if __name__ == "__main__":
    main()
