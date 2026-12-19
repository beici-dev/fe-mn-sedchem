"""从 results/tables 重画全部图件。

规则：每张图都必须能由 `make figures` 重画。
"""
from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"
OUT = ROOT / "results" / "figures"


def ef_plane() -> None:
    with (TABLES / "samples.csv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    enriched = [(float(r["ef_fe"]), float(r["ef_mn"])) for r in rows if r["enriched"] == "1"]
    other = [(float(r["ef_fe"]), float(r["ef_mn"])) for r in rows if r["enriched"] != "1"]

    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    ax.scatter([x for x, _ in other], [y for _, y in other],
               s=4, alpha=0.25, color="#8a94a0", label=f"other (n={len(other)})")
    ax.scatter([x for x, _ in enriched], [y for _, y in enriched],
               s=10, alpha=0.8, color="#b23b3b", label=f"Fe-Mn enriched (n={len(enriched)})")
    ax.axhline(3, color="#555", lw=0.8, ls="--")
    ax.axvline(3, color="#555", lw=0.8, ls="--")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("EF Fe (Al-normalised)")
    ax.set_ylabel("EF Mn (Al-normalised)")
    ax.legend(fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "ef_plane.png", dpi=180)
    plt.close(fig)


def inflation_vs_block() -> None:
    with (TABLES / "sensitivity.csv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    by_threshold = defaultdict(list)
    for r in rows:
        if r["feature_set"] != "ti-ba-k":
            continue
        by_threshold[float(r["threshold"])].append((float(r["block_km"]), float(r["inflation"])))

    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    for threshold, pts in sorted(by_threshold.items()):
        pts.sort()
        ax.plot([x for x, _ in pts], [y for _, y in pts], "o-", label=f"EF > {threshold:g}")
    ax.set_xlabel("block size (km)")
    ax.set_ylabel("CV inflation (random - blocked)")
    ax.legend(fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "inflation_vs_block.png", dpi=180)
    plt.close(fig)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    ef_plane()
    inflation_vs_block()
    print("wrote", OUT / "ef_plane.png", "and", OUT / "inflation_vs_block.png")


if __name__ == "__main__":
    main()
