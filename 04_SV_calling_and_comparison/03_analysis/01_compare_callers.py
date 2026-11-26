"""Fig2: type-stratified directional concordance between SpeedSeq and DELLY."""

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

from sv_common import TYPE_LABELS, TYPE_ORDER, load_all_callers  # noqa: E402


CALLERS = ["SpeedSeq", "DELLY"]
MATCH_DISTANCE_BP = 500
from sv_common import SV_ROOT
OUTPUT = SV_ROOT / "analysis/01_compare_callers"
FIGURES = OUTPUT / "figures"
TABLES = OUTPUT / "tables"
FIGURES.mkdir(parents=True, exist_ok=True)
TABLES.mkdir(parents=True, exist_ok=True)

import matching

plt.rcParams.update({
    "font.family": "Arial", "font.size": 8.5, "axes.linewidth": 0.8,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})


def save_figure(fig: plt.Figure, stem: str) -> None:
    for suffix in ("png", "pdf", "svg"):
        fig.savefig(FIGURES / f"{stem}.{suffix}", dpi=600, bbox_inches="tight")
    plt.close(fig)


def directional_table(events: pd.DataFrame, matches: pd.DataFrame) -> pd.DataFrame:
    rows: list[dict[str, object]] = []
    for sv_class in TYPE_ORDER:
        class_events = events.loc[events.sv_class == sv_class]
        class_matches = matches.loc[matches.sv_class == sv_class] if not matches.empty else matches
        for source in CALLERS:
            source_events = class_events.loc[class_events.caller == source]
            for target in CALLERS:
                if source == target:
                    matched_ids = set(source_events.event_id)
                else:
                    left = class_matches.loc[
                        (class_matches.caller_a == source) & (class_matches.caller_b == target), "event_id_a"
                    ]
                    right = class_matches.loc[
                        (class_matches.caller_b == source) & (class_matches.caller_a == target), "event_id_b"
                    ]
                    matched_ids = set(left) | set(right)
                total = len(source_events)
                rows.append({
                    "sv_class": sv_class, "source_caller": source, "target_caller": target,
                    "source_event_n": total, "matched_source_event_n": len(matched_ids),
                    "matched_fraction": len(matched_ids) / total if total else np.nan,
                    "matching_tolerance_bp": MATCH_DISTANCE_BP,
                })
    return pd.DataFrame(rows)


def main() -> None:
    events = load_all_callers(common_only=True, quality_pass=False)
    events = events.loc[events.caller.isin(CALLERS)].copy()
    matches, _clusters, _membership = matching.calculate_matches(events, MATCH_DISTANCE_BP)
    table = directional_table(events, matches)
    table.to_csv(TABLES / "Fig2_directional_concordance_by_type.tsv", sep="\t", index=False)

    fig, axes = plt.subplots(2, 2, figsize=(6.55, 5.65), constrained_layout=True)
    image = None
    for axis, sv_class, letter in zip(axes.flat, TYPE_ORDER, "ABCD"):
        subset = table.loc[table.sv_class == sv_class]
        matrix = subset.pivot(index="source_caller", columns="target_caller", values="matched_fraction").reindex(
            index=CALLERS, columns=CALLERS
        )
        image = axis.imshow(matrix.to_numpy(dtype=float), vmin=0, vmax=1, cmap="YlGnBu", aspect="equal")
        for row_index, source in enumerate(CALLERS):
            for col_index, target in enumerate(CALLERS):
                row = subset.loc[(subset.source_caller == source) & (subset.target_caller == target)].iloc[0]
                value = float(row.matched_fraction)
                color = "white" if value >= 0.62 else "#222222"
                axis.text(
                    col_index, row_index,
                    f"{value * 100:.1f}%\n{int(row.matched_source_event_n)}/{int(row.source_event_n)}",
                    ha="center", va="center", color=color, fontsize=8.2, fontweight="bold",
                )
        axis.set_xticks(range(2), CALLERS)
        axis.set_yticks(range(2), CALLERS)
        axis.set_xlabel("Target caller")
        axis.set_ylabel("Source caller")
        axis.set_title(f"{letter}  {TYPE_LABELS[sv_class]}", loc="left", fontweight="bold")
        axis.tick_params(length=0)
    colorbar = fig.colorbar(image, ax=axes, shrink=0.76, pad=0.03)
    colorbar.set_label("Directional concordance")
    save_figure(fig, "Fig2_directional_concordance_heatmap_by_type")



if __name__ == "__main__":
    main()
