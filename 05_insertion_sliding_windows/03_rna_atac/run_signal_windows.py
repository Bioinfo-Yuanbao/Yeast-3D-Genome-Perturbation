"""RNA and ATAC correlations in matched 30-kb host windows.

Track-table columns: assay, group, replicate, file, normalization_unit.
"""
from __future__ import annotations
import math
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "shared"))
from paths import DATA_ROOT, INSERTION_DATA, INSERTION_RESULTS
from exact_bigwig import ExactLocalBigWig

HERE = INSERTION_RESULTS / "rna_atac"
OLD_CACHE = INSERTION_RESULTS / "preparation"
STRUCTURE = INSERTION_RESULTS / "hic" / "hic_window_shift_correlations.tsv"
TABLE5 = INSERTION_DATA / "supplementary_table5.xlsx"
TRACKS = INSERTION_DATA / "tracks.tsv"



CONFIG = {
    "mCh-Chr4-2k": ("mCh-Chr4-2k", "mCh-Chr4-2k", "chr4", 107, 108, 87, 119, 1760, 2),
    "mCh-Chr9-2k": ("mCh-Chr9-2k", "mCh-Chr9-2k", "chr9", 123, 124, 55, 55, 1760, 6),
    "BC-Chr4-10k": ("BC-Chr4-10k", "BC-Chr4-10k", "chr4", 107, 112, 87, 119, 10000, 4),
    "GL-Chr2-35k": ("GL-Chr2-35k", "GL-Chr2-35k", "chr2", 247, 265, 127, 127, 35360, 9),
    "GL-Chr5-35k": ("GL-Chr5-35k", "GL-Chr5-35k", "chr5", 235, 253, 158, 34, 35360, 11),
}
WIDTH_BP, STEP_BP, PROFILE_BP = 30000, 2000, 100
FIGURE_NAME = "Fig1_RNA_window_correlation_w15"
BOOK_NAME = "rna_atac_window_correlations.xlsx"
FIGURE_WIDTH_IN, FIGURE_HEIGHT_IN = 7.18 * .75, 4.35
ASSAYS = ("RNA", "ATAC")
PLOT_X = "original_window_offset_bins"
ORIGINAL_LOCATION_TICKS = {
    "mCh-Chr4-2k": [-50, 0, 50, 100],
    "mCh-Chr9-2k": [-60, -30, 0, 30, 60],
    "BC-Chr4-10k": [-50, 0, 50, 100],
    "GL-Chr2-35k": [-100, -50, 0, 50, 100],
    "GL-Chr5-35k": [-150, -100, -50, 0],
}
LOESS_OPTIONS = {"span": .5, "degree": 2, "family": "gaussian", "normalize": True,
                 "parametric": False, "drop_square": False, "surface": "interpolate",
                 "statistics": "approximate", "trace_hat": "exact", "cell": .2, "iterations": 4}



def fit_original_loess(x, y, prediction_x):
    """Match stats::loess defaults with span=.5; no plotting outside Python."""
    from skmisc.loess import loess
    model = loess(np.asarray(x, dtype=float), np.asarray(y, dtype=float), **LOESS_OPTIONS)
    model.fit()
    return np.asarray(model.predict(np.asarray(prediction_x, dtype=float), stderror=False).values)


def correlation(a, b):
    a, b = np.asarray(a), np.asarray(b)
    if (len(a) < 3 or not np.isfinite(a).all() or not np.isfinite(b).all()
            or np.ptp(a) == 0 or np.ptp(b) == 0):
        return np.nan
    return float(np.corrcoef(a, b)[0, 1])


def track_manifest(assay):
    manifest = pd.read_csv(TRACKS, sep="\t", keep_default_na=False)
    manifest = manifest.loc[manifest.assay.eq(assay)].copy()
    manifest["replicate"] = manifest.replicate.astype(int)
    return manifest.sort_values(["group", "replicate"]).reset_index(drop=True)



def windows_from_original():
    raw = pd.read_csv(STRUCTURE, sep="\t")
    raw = raw[(raw.down_shift == 0) & (raw.window_size == 15)].copy()
    old = pd.read_csv(OLD_CACHE / "structure_windows_all_w15.tsv", sep="\t").set_index("window_id")
    junctions = pd.read_csv(OLD_CACHE / "coordinate_junction_audit.tsv", sep="\t").set_index("strain")
    wb = load_workbook(TABLE5, read_only=True, data_only=True)
    sheet = wb.worksheets[0]
    rows = []
    for strain, cfg in CONFIG.items():
        label, source_name, chrom, left, right, up_n, down_n, shift, table_row = cfg
        junction = junctions.loc[strain]
        start = int(sheet.cell(table_row, 3).value) - 1
        end = int(sheet.cell(table_row, 4).value)
        source = raw[raw["sample"] == source_name]
        for src in source.itertuples():
            location, side = int(src.location), src.direction
            i = abs(location) - 1
            if side == "upstream":
                first_row, last_row = left - 15 - i, left - 1 - i
                native_shift, old_shift = 0, 0
            else:
                first_row, last_row = left + 1 + i, left + 15 + i
                native_shift, old_shift = shift, (right - left) * STEP_BP
            wt_start, wt_end = (first_row - 1) * STEP_BP, last_row * STEP_BP
            mut_start, mut_end = wt_start + native_shift, wt_end + native_shift
            bound = start if side == "upstream" else end
            wid = f"{strain}|{side}|{location:+d}"
            oldrow = old.loc[wid]
            host_valid = ((0 <= wt_start < wt_end <= start and mut_end <= start)
                          if side == "upstream" else
                          (end <= wt_start < wt_end <= int(junction.WT_chr_length_bp)
                           and end + shift <= mut_start < mut_end <= int(junction.mutant_chr_length_bp)))
            rows.append({
                "window_id": wid, "strain": strain, "label": label, "chr": chrom, "side": side,
                "original_window_offset_bins": location, "original_window_offset_kb": location * 2,
                "window_bp": WIDTH_BP, "step_bp": STEP_BP, "profile_bin_bp": PROFILE_BP,
                "WT_start0": wt_start, "WT_end0": wt_end,
                "mutant_start0": mut_start, "mutant_end0": mut_end,
                "WT_junction_start0": start, "WT_junction_end0": end,
                "native_shift_used_bp": native_shift, "native_chromosome_delta_bp": shift,
                "old_matrix_shift_bp": old_shift, "old_matrix_minus_exact_shift_bp": old_shift - native_shift,
                "distance_kb": ((wt_start + wt_end) / 2 - bound) / 1000,
                "near_distance_kb": min(abs(wt_start - bound), abs(wt_end - bound)) / 1000,
                "far_distance_kb": max(abs(wt_start - bound), abs(wt_end - bound)) / 1000,
                "r_structure_original_reference_only": src.corr,
                "valid_host_window": host_valid,
                "near_junction_2kb": bool(oldrow.near_junction_2kb),
            })
    wb.close()
    return pd.DataFrame(rows)


def extract_signals(windows, assay="RNA"):
    manifest = track_manifest(assay)
    profiles = np.full((len(windows), 6, WIDTH_BP // PROFILE_BP), np.nan)
    for track in manifest.itertuples():
        with ExactLocalBigWig(DATA_ROOT / track.file, max_cached_chromosomes=4) as reader:
            selected = windows if track.group == "WT" else windows[windows.strain == track.group]
            slot = int(track.replicate) - 1 + (0 if track.group == "WT" else 3)
            for idx, row in selected.iterrows():
                start = int(row.WT_start0 if track.group == "WT" else row.mutant_start0)
                end = int(row.WT_end0 if track.group == "WT" else row.mutant_end0)
                values = reader.values(row.chr, start, end).reshape(-1, PROFILE_BP)
                complete = np.isfinite(values).all(axis=1)
                profiles[idx, slot, complete] = values[complete].mean(axis=1)
    return profiles


def calculate(windows, profiles, assay="RNA"):
    assert assay in ASSAYS
    rows, repeats = [], []
    for idx, row in windows.iterrows():
        block = profiles[idx]
        complete = bool(np.isfinite(block).all())
        result = row.to_dict()
        result.update({"n_bins_required": 300, "n_bins_complete_all_six": int(np.isfinite(block).all(axis=0).sum()),
                       "status": "ok" if complete else "incomplete_100bp_bin_in_one_or_more_tracks"})
        # Whole-window eligibility: never improve correlation by deleting inconvenient bins.
        wt, mutant = block[:3].mean(axis=0), block[3:].mean(axis=0)
        result[f"r_{assay}_log2_mean3"] = correlation(np.log2(wt + 1), np.log2(mutant + 1)) if complete else np.nan
        result[f"r_{assay}_raw_mean3"] = correlation(wt, mutant) if complete else np.nan
        result[f"rho_{assay}_mean3"] = correlation(rankdata(wt), rankdata(mutant)) if complete else np.nan
        coarse = block.reshape(6, 15, 20).mean(axis=2)
        result[f"r_{assay}_2kb_log2_mean3_sensitivity"] = correlation(np.log2(coarse[:3].mean(axis=0) + 1), np.log2(coarse[3:].mean(axis=0) + 1)) if complete else np.nan
        result[f"r_{assay}_2kb_raw_mean3_sensitivity"] = correlation(coarse[:3].mean(axis=0), coarse[3:].mean(axis=0)) if complete else np.nan
        result["n_zero_both_mean_profiles"] = int(((wt == 0) & (mutant == 0)).sum())
        if complete and not np.isfinite(result[f"r_{assay}_log2_mean3"]):
            result["status"] = "zero_variance_profile"
        for rep in range(3):
            rr = correlation(np.log2(wt + 1), np.log2(block[rep + 3] + 1)) if complete else np.nan
            other = block[[k for k in range(3) if k != rep]].mean(axis=0)
            baseline = correlation(np.log2(other + 1), np.log2(block[rep] + 1)) if complete else np.nan
            result[f"r_{assay}_insert_culture{rep + 1}_vs_WTmean3"] = rr
            result[f"r_WT_culture{rep + 1}_vs_otherWTmean2_reference"] = baseline
            for comparison, value in [("Insert culture vs WT mean3", rr), ("WT culture vs other WT mean2", baseline)]:
                repeats.append({"window_id": row.window_id, "strain": row.strain, "side": row.side,
                                "replicate": rep + 1, "comparison": comparison, "r_log2": value})
        rows.append(result)
    data = pd.DataFrame(rows)
    primary = f"r_{assay}_log2_mean3"
    summaries = []
    for strain, subset in data.groupby("strain", sort=False):
        common_limit = subset.groupby("side").far_distance_kb.max().min()
        for scope in ["all_original_structure_windows", "equal_flank_distance_sensitivity"]:
            selected = subset if scope.startswith("all_") else subset[subset.far_distance_kb <= common_limit + 1e-9]
            for side, group in selected.groupby("side", sort=False):
                summaries.append({"strain": strain, "label": CONFIG[strain][0], "scope": scope, "side": side,
                                  "n_windows": len(group), "n_finite_r": int(group[primary].notna().sum()),
                                  "distance_min_kb": group.distance_kb.min(), "distance_max_kb": group.distance_kb.max(),
                                  "common_flank_limit_kb": common_limit,
                                  f"{assay}_log2_r_median": group[primary].median(),
                                  f"{assay}_log2_r_q1": group[primary].quantile(.25),
                                  f"{assay}_log2_r_q3": group[primary].quantile(.75),
                                  f"{assay}_raw_r_median": group[f"r_{assay}_raw_mean3"].median(),
                                  f"{assay}_2kb_log2_r_median_sensitivity": group[f"r_{assay}_2kb_log2_mean3_sensitivity"].median()})
    return data, pd.DataFrame(repeats), pd.DataFrame(summaries)


def plot(data, assay="RNA"):
    plt.rcParams.update({"font.family": "Arial", "font.size": 7, "axes.titlesize": 8,
                         "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
                         "pdf.fonttype": 42, "ps.fonttype": 42, "axes.linewidth": .75,
                         "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False})
    fig = plt.figure(figsize=(FIGURE_WIDTH_IN, FIGURE_HEIGHT_IN), facecolor="white")
    grid = fig.add_gridspec(2, 6, left=.09, right=.985, bottom=.16, top=.785, hspace=.67, wspace=.95)
    slots = [(0, 0, 2), (0, 2, 4), (0, 4, 6), (1, 1, 3), (1, 3, 5)]
    smooth_rows = []
    primary = f"r_{assay}_log2_mean3"
    repcols = [f"r_{assay}_insert_culture{i}_vs_WTmean3" for i in [1, 2, 3]]
    minimum = float(np.nanmin(data[[primary] + repcols].to_numpy()))
    point_color, line_color = ("#71A8C8", "#285D99") if assay == "RNA" else ("#92BCAE", "#367B6C")
    low = min(.5, math.floor(minimum * 10) / 10)
    if low == minimum:
        low -= .05
    for panel, (strain, slot) in enumerate(zip(CONFIG, slots)):
        row, start, end = slot
        ax = fig.add_subplot(grid[row, start:end])
        selected = data[data.strain == strain]
        group = selected[selected[primary].notna()].sort_values(PLOT_X)
        # The joint LOESS fit spans both flanks, including the unobserved central gap.
        prediction_x = np.unique(np.r_[np.linspace(group[PLOT_X].min(), group[PLOT_X].max(), 401), 0.])
        culture_predictions = []
        for rep, col in enumerate(repcols, 1):
            valid = group[col].notna()
            prediction_y = fit_original_loess(group.loc[valid, PLOT_X], group.loc[valid, col], prediction_x)
            culture_predictions.append(prediction_y)
            ax.plot(prediction_x, prediction_y, color="#A3ADB7", linewidth=.65, alpha=.75, zorder=1)
        ax.scatter(group[PLOT_X], group[primary], color=point_color, s=4.5, alpha=.7,
                   edgecolors="none", zorder=2)
        prediction_y = fit_original_loess(group[PLOT_X], group[primary], prediction_x)
        ax.plot(prediction_x, prediction_y, color=line_color, linewidth=1.5, zorder=3)
        left_location = group.loc[group[PLOT_X] < 0, PLOT_X].max()
        right_location = group.loc[group[PLOT_X] > 0, PLOT_X].min()
        for j, (x, y) in enumerate(zip(prediction_x, prediction_y)):
            smooth_rows.append({"strain": strain, "location": x, "r_loess_display_only": y,
                                "r_culture1_loess_prediction": float(culture_predictions[0][j]),
                                "r_culture2_loess_prediction": float(culture_predictions[1][j]),
                                "r_culture3_loess_prediction": float(culture_predictions[2][j]),
                                "inside_unobserved_centre_gap": bool(left_location < x < right_location)})
        ax.axvline(0, color="#8C969F", linewidth=.75, linestyle=(0, (3, 3)), zorder=0)
        ax.axhline(1, color="#D5DBE0", linewidth=.7, zorder=0)
        ax.grid(axis="y", color="#E5E9ED", linewidth=.6)
        ax.set_ylim(low, 1.01)
        ax.set_yticks(np.arange(math.ceil(low * 10) / 10, 1.001, .1))
        margin = (selected[PLOT_X].max() - selected[PLOT_X].min()) * .05
        ax.set_xlim(selected[PLOT_X].min() - margin, selected[PLOT_X].max() + margin)
        ax.set_xticks(ORIGINAL_LOCATION_TICKS[strain])
        ax.set_title(CONFIG[strain][0], pad=5)
        ax.tick_params(length=3, width=.7, pad=2)
        ax.text(-.16, 1.06, chr(ord("a") + panel), transform=ax.transAxes, fontsize=9, fontweight="bold")
    fig.suptitle(f"Host {assay}-profile correlation with WT", x=.52, y=.985, fontsize=10, fontweight="bold")
    fig.text(.52, .918, "30 kb windows  |  2 kb steps  |  all five insertion strains", ha="center", fontsize=7)
    handles = [Line2D([], [], marker="o", color="none", markerfacecolor=point_color, markeredgecolor="none", markersize=3.5, label="Window r"),
               Line2D([], [], color=line_color, linewidth=1.5, label="Mean profile"),
               Line2D([], [], color="#A3ADB7", linewidth=.7, label="Cultures")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(.52, .895), ncol=3,
               fontsize=6.5, columnspacing=1.4, handlelength=1.6)
    fig.text(.018, .49, f"{assay} Pearson r with WT", rotation=90, va="center", fontsize=8)
    fig.text(.52, .095, "Location (2 kb bins)", ha="center", fontsize=7.5)
    fig.text(.52, .046, "Pearson r: log2(signal + 1), 300 host-only 100 bp bins; n = 3 cultures/group.", ha="center", fontsize=6)
    fig.text(.52, .012, "Location = signed sliding step; LOESS span 0.5; across 0 = fitted, not observed.", ha="center", fontsize=6)
    figure_name = FIGURE_NAME if assay == "RNA" else "Fig2_ATAC_window_correlation_w15"
    for suffix in ["pdf", "png"]:
        fig.savefig(HERE / "figures" / f"{figure_name}.{suffix}", dpi=600, facecolor="white")
    plt.close(fig)
    return pd.DataFrame(smooth_rows)


def main():
    (HERE / "figures").mkdir(parents=True, exist_ok=True)
    (HERE / "profiles").mkdir(exist_ok=True)
    windows = windows_from_original()
    with pd.ExcelWriter(HERE / BOOK_NAME, engine="openpyxl") as writer:
        for assay in ASSAYS:
            profiles = extract_signals(windows, assay)
            data, repeats, summary = calculate(windows, profiles, assay)
            smooth = plot(data, assay)
            np.savez_compressed(HERE / "profiles" / f"{assay.lower()}_window_profiles_100bp.npz",
                                window_ids=data.window_id.to_numpy(dtype=str), profiles=profiles)
            for suffix, frame in [("windows", data), ("cultures", repeats),
                                  ("summary", summary), ("smooths", smooth)]:
                frame.to_excel(writer, sheet_name=f"{assay}_{suffix}", index=False)


if __name__ == "__main__":
    main()
