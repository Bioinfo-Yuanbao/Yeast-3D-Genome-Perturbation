"""Fig3: stability of loxP breakpoint enrichment across window sizes."""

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
    CALLER_COLORS, GENE_LOCATION, LOXP_PATH, TYPE_LABELS, TYPE_ORDER,
    load_all_callers, nearest_distance,
)


CALLERS = ["SpeedSeq", "DELLY"]
WINDOWS = np.array([100, 500, 1000, 2000, 5000, 10000], dtype=int)
N_PERMUTATIONS = 5000
SEED = 20260716
from sv_common import SV_ROOT
OUTPUT = SV_ROOT / "analysis/02_loxp_enrichment"
FIGURES = OUTPUT / "figures"
TABLES = OUTPUT / "tables"
FIGURES.mkdir(parents=True, exist_ok=True)
TABLES.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "Arial", "font.size": 8.5, "axes.linewidth": 0.8,
    "pdf.fonttype": 42, "svg.fonttype": "none",
})


def save_figure(fig: plt.Figure, stem: str) -> None:
    for suffix in ("png", "pdf", "svg"):
        fig.savefig(FIGURES / f"{stem}.{suffix}", dpi=600, bbox_inches="tight")
    plt.close(fig)


def load_reference() -> tuple[dict[str, np.ndarray], dict[str, int]]:
    loxp = pd.read_csv(LOXP_PATH, sep="\t", header=None, names=["chrom", "start", "end"])
    loxp["center"] = ((loxp.start + loxp.end) / 2).astype(int)
    site_map = {chrom: np.sort(group.center.to_numpy()) for chrom, group in loxp.groupby("chrom")}
    genes = pd.read_csv(
        GENE_LOCATION, sep="\t", header=None, names=["chrom", "start", "end", "strand", "gene_id"]
    )
    chrom_lengths = genes.groupby("chrom").end.max().astype(int).to_dict()
    for chrom, group in loxp.groupby("chrom"):
        chrom_lengths[chrom] = max(chrom_lengths.get(chrom, 0), int(group.end.max()))
    return site_map, chrom_lengths


def make_breakpoints(events: pd.DataFrame, site_map: dict[str, np.ndarray]) -> pd.DataFrame:
    left = events[["caller", "sample", "event_id", "sv_class", "chrom1", "pos1"]].rename(
        columns={"chrom1": "chrom", "pos1": "position"}
    )
    right = events[["caller", "sample", "event_id", "sv_class", "chrom2", "pos2"]].rename(
        columns={"chrom2": "chrom", "pos2": "position"}
    )
    endpoints = pd.concat([left, right], ignore_index=True)
    endpoints = endpoints.loc[endpoints.chrom.isin(site_map)].copy()
    endpoints["nearest_loxP_bp"] = np.nan
    for chrom, indices in endpoints.groupby("chrom").groups.items():
        endpoints.loc[indices, "nearest_loxP_bp"] = nearest_distance(
            endpoints.loc[indices, "position"].to_numpy(), site_map[chrom]
        )
    return endpoints


def analyze_group(
    subset: pd.DataFrame,
    site_map: dict[str, np.ndarray],
    chrom_lengths: dict[str, int],
    rng: np.random.Generator,
) -> list[dict[str, object]]:
    observed_counts = np.array([(subset.nearest_loxP_bp <= window).sum() for window in WINDOWS], dtype=int)
    null_counts = np.zeros((N_PERMUTATIONS, len(WINDOWS)), dtype=int)
    for chrom, group in subset.groupby("chrom"):
        simulated = rng.integers(1, chrom_lengths[chrom] + 1, size=(N_PERMUTATIONS, len(group)))
        distances = nearest_distance(simulated, site_map[chrom])
        for index, window in enumerate(WINDOWS):
            null_counts[:, index] += np.count_nonzero(distances <= window, axis=1)

    rows = []
    for index, window in enumerate(WINDOWS):
        observed_fraction = observed_counts[index] / len(subset)
        null_fraction = null_counts[:, index] / len(subset)
        random_mean = float(null_fraction.mean())
        p_high = (1 + np.count_nonzero(null_fraction >= observed_fraction)) / (N_PERMUTATIONS + 1)
        rows.append({
            "window_bp": int(window), "n_breakpoints": len(subset),
            "observed_count": int(observed_counts[index]), "observed_fraction": observed_fraction,
            "random_mean_fraction": random_mean,
            "random_ci_low": float(np.quantile(null_fraction, 0.025)),
            "random_ci_high": float(np.quantile(null_fraction, 0.975)),
            "log2_enrichment": float(np.log2((observed_fraction + 1e-6) / (random_mean + 1e-6))),
            "empirical_p_enrichment_raw": p_high,
        })
    return rows


def significance(p_value: float) -> str:
    if p_value < 0.001:
        return "***"
    if p_value < 0.01:
        return "**"
    if p_value < 0.05:
        return "*"
    return ""


def main() -> None:
    events = load_all_callers(common_only=True, quality_pass=False)
    events = events.loc[events.caller.isin(CALLERS)].copy()
    site_map, chrom_lengths = load_reference()
    endpoints = make_breakpoints(events, site_map)
    rng = np.random.default_rng(SEED)

    rows = []
    for sv_class in TYPE_ORDER:
        for caller in CALLERS:
            subset = endpoints.loc[(endpoints.sv_class == sv_class) & (endpoints.caller == caller)]
            if subset.empty:
                continue
            for row in analyze_group(subset, site_map, chrom_lengths, rng):
                row.update({"caller": caller, "sv_class": sv_class})
                rows.append(row)
    results = pd.DataFrame(rows)
    results.to_csv(TABLES / "Fig3_loxP_enrichment_across_windows.tsv", sep="\t", index=False)

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.25), constrained_layout=True)
    x = WINDOWS / 1000
    for axis, sv_class, letter in zip(axes.flat, TYPE_ORDER, "ABCD"):
        panel = results.loc[results.sv_class == sv_class]
        for caller_index, caller in enumerate(CALLERS):
            data = panel.loc[panel.caller == caller].set_index("window_bp").reindex(WINDOWS)
            y = data.log2_enrichment.to_numpy(dtype=float)
            axis.plot(
                x, y, marker="o", markersize=4.2, linewidth=1.55,
                color=CALLER_COLORS[caller], label=caller, zorder=3,
            )
            for x_value, y_value, p_value in zip(x, y, data.empirical_p_enrichment_raw):
                marker = significance(float(p_value))
                if marker:
                    if x_value <= 0.1:
                        offset = (0, -10 - 6 * caller_index)
                        vertical_alignment = "top"
                    else:
                        offset = (0, 5 + 5 * caller_index)
                        vertical_alignment = "bottom"
                    axis.annotate(
                        marker, (x_value, y_value), xytext=offset,
                        textcoords="offset points", ha="center", va=vertical_alignment,
                        color=CALLER_COLORS[caller], fontsize=7.5, fontweight="bold",
                    )
        axis.axhline(0, color="#777777", linewidth=0.75, linestyle="--")
        axis.set_xscale("log")
        axis.set_xticks(x, ["0.1", "0.5", "1", "2", "5", "10"])
        axis.set_xlabel("loxP window (kb)")
        axis.set_ylabel(r"log$_2$(observed / random)")
        axis.set_title(f"{letter}  {TYPE_LABELS[sv_class]}", loc="left", fontweight="bold")
        axis.margins(y=0.12)
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", color="#E8E8E8", linewidth=0.55)
    axes[0, 0].legend(frameon=False, ncol=2, loc="best")
    save_figure(fig, "Fig3_loxP_enrichment_stability_by_type")



if __name__ == "__main__":
    main()
