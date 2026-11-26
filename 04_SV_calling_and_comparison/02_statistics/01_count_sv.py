"""Fig1: SpeedSeq and DELLY SV counts for every sample and SV class."""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

from sv_common import (  # noqa: E402
    CALLER_COLORS, COMMON_SAMPLES, TYPE_LABELS, TYPE_ORDER, load_all_callers,
)


CALLERS = ["SpeedSeq", "DELLY"]
from sv_common import SV_ROOT
OUTPUT = SV_ROOT / "statistics"
FIGURES = OUTPUT / "figures"
TABLES = OUTPUT / "tables"
FIGURES.mkdir(parents=True, exist_ok=True)
TABLES.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "Arial", "font.size": 8.5, "axes.linewidth": 0.8,
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})


def save_figure(fig: plt.Figure, stem: str) -> None:
    for suffix in ("png", "pdf", "svg"):
        fig.savefig(FIGURES / f"{stem}.{suffix}", dpi=600, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    events = load_all_callers(common_only=True, quality_pass=False)
    events = events.loc[events.caller.isin(CALLERS)].copy()

    full_index = pd.MultiIndex.from_product(
        [CALLERS, COMMON_SAMPLES, TYPE_ORDER], names=["caller", "sample", "sv_class"]
    )
    counts = (
        events.groupby(["caller", "sample", "sv_class"]).size()
        .reindex(full_index, fill_value=0).rename("SV_count").reset_index()
    )
    counts.to_csv(TABLES / "Fig1_SV_counts_by_sample_type.tsv", sep="\t", index=False)

    fig, axes = plt.subplots(2, 2, figsize=(7.3, 5.25), constrained_layout=True)
    x = np.arange(len(COMMON_SAMPLES))
    width = 0.36
    panel_letters = "ABCD"
    for axis, sv_class, letter in zip(axes.flat, TYPE_ORDER, panel_letters):
        subset = counts.loc[counts.sv_class == sv_class]
        maximum = 0
        for caller_index, caller in enumerate(CALLERS):
            values = (
                subset.loc[subset.caller == caller].set_index("sample")
                .reindex(COMMON_SAMPLES).SV_count.to_numpy()
            )
            positions = x + (caller_index - 0.5) * width
            bars = axis.bar(
                positions, values, width=width, color=CALLER_COLORS[caller],
                edgecolor="white", linewidth=0.5, label=caller,
            )
            maximum = max(maximum, int(values.max(initial=0)))
            if maximum <= 100:
                axis.bar_label(bars, labels=[str(int(v)) for v in values], padding=1.5, fontsize=6.6)
        axis.set_title(f"{letter}  {TYPE_LABELS[sv_class]}", loc="left", fontweight="bold")
        axis.set_xticks(x, COMMON_SAMPLES, rotation=35, ha="right")
        axis.set_ylabel("Number of SVs")
        axis.set_ylim(0, max(1, maximum * (1.23 if maximum <= 100 else 1.10)))
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", color="#E8E8E8", linewidth=0.55, zorder=0)
        axis.set_axisbelow(True)
    axes[0, 0].legend(frameon=False, ncol=2, loc="upper right", handlelength=1.2)
    save_figure(fig, "Fig1_SV_counts_by_sample_and_type")



if __name__ == "__main__":
    main()
