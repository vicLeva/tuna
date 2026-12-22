"""Tab. 3 of the tuna paper (big_data): LaTeX body rows from run_paper_suite.sh.

    python3 make_tab3.py --root $ROOT > tab3_rows.tex

Reads $ROOT/big_data_k{27,31}_ram{B}/big_data.csv for every budget B found, and
prints one row per (dataset, budget, tool), k=27 columns then k=31 columns:
Phase 1, Phase 2 and total time in minutes, peak RSS and peak disk in GB. Bold
marks the best time of each column within a dataset. mkc, which takes no
memory budget, gets its own row whatever budget directory it was measured in,
labelled with its default workspace (6.4 GB). A tool without a successful run
at either k is left out (FastK on Gallus).

The paste-ready rows only: the header and caption stay in the paper. The
ratios quoted in the text are printed to stderr.
"""
import argparse
import csv
import re
import sys
from pathlib import Path

DATASETS = [("gallus", r"\gallus"), ("human3", r"\humanthree")]
TOOLS = [("tuna", r"\tuna"), ("kmc", r"\kmc"), ("fastk", r"\fastk")]
KS = (27, 31)
MKC_WORKSPACE_GB = "6.4"


def load(root):
    """{(k, budget, dataset, tool): row} for every ok bin row."""
    out = {}
    for d in sorted(root.glob("big_data_k*_ram*")):
        m = re.fullmatch(r"big_data_k(\d+)_ram(\d+)", d.name)
        f = d / "big_data.csv"
        if not m or not f.exists():
            continue
        k, ram = int(m.group(1)), int(m.group(2))
        with open(f, newline="") as fh:
            for r in csv.DictReader(fh):
                if r["status"] == "ok" and r["mode"] == "bin":
                    out[(k, ram, r["dataset"], r["tool"])] = r
    return out


def num(r, col, div):
    v = r.get(col) if r else None
    return float(v) / div if v not in (None, "") else None


def cells(r):
    """Phase 1, Phase 2, total (min), RSS, disk (GB); None where missing."""
    return [num(r, "phase1_s", 60), num(r, "phase2_s", 60), num(r, "wall_s", 60),
            num(r, "rss_mb", 1024), num(r, "peak_disk_mb", 1024)]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, required=True)
    a = p.parse_args()
    data = load(a.root)
    budgets = sorted({b for (_, b, _, _) in data})
    if not data:
        sys.exit(f"no big_data_k*_ram*/big_data.csv with ok rows under {a.root}")

    for di, (ds, dsname) in enumerate(DATASETS):
        lines = []  # (budget label, tool label, {k: cells}, phases known)
        for b in budgets:
            for tool, tname in TOOLS:
                per_k = {k: cells(data.get((k, b, ds, tool))) for k in KS}
                if all(c[2] is None for c in per_k.values()):
                    continue
                lines.append((f"${b}$", tname, per_k, tool != "fastk"))
        mkc = {}
        for k in KS:
            r = next((data[x] for x in sorted(data) if x[0] == k and x[2] == ds and x[3] == "mkc"), None)
            mkc[k] = cells(r)
        if any(c[2] is not None for c in mkc.values()):
            lines.append((f"${MKC_WORKSPACE_GB}$", r"\mkc", mkc, False))
        if not lines:
            continue
        # best time of each (k, column) within the dataset
        best = {(k, j): min((l[2][k][j] for l in lines if l[2][k][j] is not None
                             and (j == 2 or l[3])), default=None)
                for k in KS for j in range(3)}
        if di:
            print(r"\midrule")
        prev_budget = None
        for budget, tname, per_k, phases in lines:
            if prev_budget is not None and budget != prev_budget:
                print(r"\addlinespace")
            first = prev_budget is None
            show_budget = budget != prev_budget
            prev_budget = budget
            row = [f"{dsname:<11}" if first else " " * 11, budget if show_budget else "", tname]
            for k in KS:
                for j, v in enumerate(per_k[k]):
                    if j < 2 and not phases:
                        row.append("n/a"); continue
                    if v is None:
                        row.append("--"); continue
                    s = f"{v:.1f}"
                    if j < 3 and best[(k, j)] is not None and round(v, 1) == round(best[(k, j)], 1):
                        s = rf"\textbf{{{s}}}"
                    row.append(s)
            print(" & ".join(row) + r" \\")

    # ratios quoted in the text: competitor total / tuna total, same k and budget
    for ds, _ in DATASETS:
        for k in KS:
            for b in budgets:
                t = data.get((k, b, ds, "tuna"))
                if not t:
                    continue
                for tool in ("kmc", "fastk", "mkc"):
                    c = data.get((k, b, ds, tool))
                    if tool == "mkc":  # measured at one budget only
                        c = next((data[x] for x in sorted(data)
                                  if x[0] == k and x[2] == ds and x[3] == "mkc"), None)
                    if c:
                        print(f"[ratio] {ds} k={k} ram={b}: {tool}/tuna = "
                              f"{float(c['wall_s']) / float(t['wall_s']):.2f}", file=sys.stderr)


if __name__ == "__main__":
    main()
