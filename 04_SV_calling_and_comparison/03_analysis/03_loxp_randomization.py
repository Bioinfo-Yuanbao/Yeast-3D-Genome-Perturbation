"""Fig4: observed versus chromosome-matched random breakpoints within +/-2 kb of loxP."""

from __future__ import annotations

import colorsys
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.colors as mcolors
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
WINDOW_BP = 2000
N_PERMUTATIONS = 5000
SEED = 20260716
from sv_common import SV_ROOT
OUTPUT = SV_ROOT / "analysis/03_loxp_randomization"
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


def lighten(color: str, amount: float = 0.62) -> tuple[float, float, float]:
    hue, lightness, saturation = colorsys.rgb_to_hls(*mcolors.to_rgb(color))
    return colorsys.hls_to_rgb(hue, 1 - amount * (1 - lightness), saturation * 0.7)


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
) -> dict[str, object]:
    observed_count = int((subset.nearest_loxP_bp <= WINDOW_BP).sum())
    observed_fraction = observed_count / len(subset)
    null_counts = np.zeros(N_PERMUTATIONS, dtype=int)
    for chrom, group in subset.groupby("chrom"):
        simulated = rng.integers(1, chrom_lengths[chrom] + 1, size=(N_PERMUTATIONS, len(group)))
        distances = nearest_distance(simulated, site_map[chrom])
        null_counts += np.count_nonzero(distances <= WINDOW_BP, axis=1)
    null_fraction = null_counts / len(subset)
    random_mean = float(null_fraction.mean())
    p_high = (1 + np.count_nonzero(null_fraction >= observed_fraction)) / (N_PERMUTATIONS + 1)
    return {
        "window_bp": WINDOW_BP, "n_breakpoints": len(subset),
        "observed_count": observed_count, "observed_fraction": observed_fraction,
        "random_mean_fraction": random_mean,
        "random_ci_low": float(np.quantile(null_fraction, 0.025)),
        "random_ci_high": float(np.quantile(null_fraction, 0.975)),
        "fold_enrichment": (observed_fraction + 1e-6) / (random_mean + 1e-6),
        "empirical_p_enrichment_raw": p_high,
    }


def significance(p_value: float) -> str:
    if p_value < 0.001:
        return "***"
    if p_value < 0.01:
        return "**"
    if p_value < 0.05:
        return "*"
    return "ns"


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
            row = analyze_group(subset, site_map, chrom_lengths, rng)
            row.update({"caller": caller, "sv_class": sv_class})
            rows.append(row)
    results = pd.DataFrame(rows)
    results.to_csv(TABLES / "Fig4_loxP_observed_vs_random_2kb.tsv", sep="\t", index=False)

    fig, axes = plt.subplots(2, 2, figsize=(7.15, 5.25), constrained_layout=True)
    x = np.arange(len(CALLERS))
    width = 0.31
    for axis, sv_class, letter in zip(axes.flat, TYPE_ORDER, "ABCD"):
        panel = results.loc[results.sv_class == sv_class].set_index("caller").reindex(CALLERS)
        observed = panel.observed_fraction.to_numpy(dtype=float) * 100
        random = panel.random_mean_fraction.to_numpy(dtype=float) * 100
        ci_low = panel.random_ci_low.to_numpy(dtype=float) * 100
        ci_high = panel.random_ci_high.to_numpy(dtype=float) * 100
        observed_bars = axis.bar(
            x - width / 2, observed, width, color=[CALLER_COLORS[c] for c in CALLERS],
            edgecolor="white", linewidth=0.5, label="Observed", zorder=3,
        )
        axis.bar(
            x + width / 2, random, width, color=[lighten(CALLER_COLORS[c]) for c in CALLERS],
            edgecolor="white", linewidth=0.5, label="Random mean", zorder=3,
        )
        axis.errorbar(
            x + width / 2, random, yerr=np.vstack([random - ci_low, ci_high - random]),
            fmt="none", ecolor="#333333", elinewidth=0.8, capsize=2.2, zorder=4,
        )
        top = max(float(np.nanmax(observed)), float(np.nanmax(ci_high)), 0.5)
        for index, caller in enumerate(CALLERS):
            row = panel.loc[caller]
            axis.text(
                index - width / 2, observed[index] + top * 0.025,
                significance(float(row.empirical_p_enrichment_raw)),
                ha="center", va="bottom", fontsize=7.5, fontweight="bold",
                color=CALLER_COLORS[caller],
            )
        axis.set_ylim(0, top * 1.23)
        axis.set_xticks(x, CALLERS)
        axis.set_ylabel("Breakpoints within +/-2 kb (%)")
        axis.set_title(f"{letter}  {TYPE_LABELS[sv_class]}", loc="left", fontweight="bold")
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", color="#E8E8E8", linewidth=0.55)
        axis.set_axisbelow(True)
    axes[0, 0].legend([observed_bars[0], axes[0, 0].patches[2]], ["Observed", "Random mean"], frameon=False)
    save_figure(fig, "Fig4_loxP_observed_vs_random_2kb_by_type")



if __name__ == "__main__":
    main()
