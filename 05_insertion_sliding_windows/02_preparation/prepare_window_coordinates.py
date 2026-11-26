"""Map 15-bin host windows to WT and insertion-strain coordinates."""

from __future__ import annotations

import argparse
import csv
import math
import struct
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "shared"))
from paths import DATA_ROOT, INSERTION_RESULTS


BIN_SIZE = 2_000
WINDOW_BINS = 15
CONFIG = (
    dict(strain="mCh-Chr4-2k", source_sample="mCh-Chr4-2k", label="mCh-Chr4-2k", chr="chr4", bin_up=107, bin_down=108, track_delta_bp=1760),
    dict(strain="BC-Chr4-10k", source_sample="BC-Chr4-10k", label="BC-Chr4-10k", chr="chr4", bin_up=107, bin_down=112, track_delta_bp=10000),
    dict(strain="mCh-Chr9-2k", source_sample="mCh-Chr9-2k", label="mCh-Chr9-2k", chr="chr9", bin_up=123, bin_down=124, track_delta_bp=1760),
    dict(strain="GL-Chr2-35k", source_sample="GL-Chr2-35k", label="GL-Chr2-35k", chr="chr2", bin_up=247, bin_down=265, track_delta_bp=35360),
    dict(strain="GL-Chr5-35k", source_sample="GL-Chr5-35k", label="GL-Chr5-35k", chr="chr5", bin_up=235, bin_down=253, track_delta_bp=35360),
)
NS = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


def read_table5(path: Path) -> dict[str, dict]:
    """Read sheet 1 with the standard library; retain sequence-length caveats."""
    with zipfile.ZipFile(path) as archive:
        strings = []
        if "xl/sharedStrings.xml" in archive.namelist():
            shared = ET.fromstring(archive.read("xl/sharedStrings.xml"))
            strings = ["".join(node.itertext()) for node in shared.findall("s:si", NS)]
        sheet = ET.fromstring(archive.read("xl/worksheets/sheet1.xml"))
        records = {}
        for row in sheet.findall("s:sheetData/s:row", NS):
            cells = {}
            for cell in row.findall("s:c", NS):
                column = "".join(c for c in cell.attrib["r"] if c.isalpha())
                value_node = cell.find("s:v", NS)
                value = "" if value_node is None else (value_node.text or "")
                if cell.attrib.get("t") == "s":
                    value = strings[int(value)]
                elif cell.attrib.get("t") == "inlineStr":
                    value = "".join(cell.find("s:is", NS).itertext())
                cells[column] = value
            label = cells.get("A", "")
            if label not in {item["label"] for item in CONFIG}:
                continue
            records[label] = {
                "label": label,
                "chr": cells["B"],
                "table_start1": int(cells["C"]),
                "table_end1": int(cells["D"]),
                "WT_junction_start0": int(cells["C"]) - 1,
                "WT_junction_end0": int(cells["D"]),
                "table5_sheet": "sheet1",
                "table5_row": int(row.attrib["r"]),
                "table5_coordinate_cells": f"C{row.attrib['r']}:D{row.attrib['r']}",
                "table5_sequence_cell_length": len(cells.get("F", "")),
                "table5_sequence_at_excel_cell_limit": len(cells.get("F", "")) == 32767,
            }
    if set(records) != {item["label"] for item in CONFIG}:
        raise ValueError("Table 5 does not contain exactly the five expected labels")
    return records


def read_exact(handle, size: int) -> bytes:
    value = handle.read(size)
    if len(value) != size:
        raise ValueError("Unexpected end of binary header")
    return value


def c_string(handle) -> str:
    value = bytearray()
    while True:
        char = read_exact(handle, 1)
        if char == b"\0":
            return value.decode("utf-8", errors="replace")
        value.extend(char)
        if len(value) > 1_000_000:
            raise ValueError("Implausibly long binary-header string")


def read_hic_header(path: Path) -> dict:
    """Read the public .hic v6-v9 header without accessing contact blocks."""
    with path.open("rb") as handle:
        if read_exact(handle, 4) != b"HIC\0":
            raise ValueError(f"Not a .hic file: {path}")
        version = struct.unpack("<i", read_exact(handle, 4))[0]
        if not 6 <= version <= 9:
            raise ValueError(f"Unsupported .hic header version: {version}")
        master_index = struct.unpack("<q", read_exact(handle, 8))[0]
        genome_id = c_string(handle)
        nvi_position = nvi_length = None
        if version > 8:
            nvi_position, nvi_length = struct.unpack("<qq", read_exact(handle, 16))
        attribute_count = struct.unpack("<i", read_exact(handle, 4))[0]
        attributes = {}
        for _ in range(attribute_count):
            key, value = c_string(handle), c_string(handle)
            attributes[key] = value
        chromosome_count = struct.unpack("<i", read_exact(handle, 4))[0]
        chromosomes = {}
        for _ in range(chromosome_count):
            name = c_string(handle)
            length = struct.unpack("<q" if version > 8 else "<i", read_exact(handle, 8 if version > 8 else 4))[0]
            chromosomes[name] = length
        resolution_count = struct.unpack("<i", read_exact(handle, 4))[0]
        resolutions = list(struct.unpack("<" + "i" * resolution_count, read_exact(handle, resolution_count * 4)))
        return {
            "path": str(path), "file_bytes": path.stat().st_size,
            "version": version, "master_index_position": master_index,
            "genome_id": genome_id, "attributes": attributes,
            "nvi_position": nvi_position, "nvi_length": nvi_length,
            "chromosomes": chromosomes, "bp_resolutions": resolutions,
            "header_bytes_read": handle.tell(),
        }


def write_tsv(path: Path, rows: list[dict]) -> None:
    if not rows:
        raise ValueError(f"Refusing to write a headerless empty table: {path}")
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def within_side(start: int, end: int, side: str, left: int, right: int) -> bool:
    return end <= left if side == "upstream" else start >= right


def overlaps(start: int, end: int, left: int, right: int) -> bool:
    return start < right and end > left


def prepare(root: Path, output: Path) -> dict:
    source = INSERTION_RESULTS / "hic" / "hic_window_shift_correlations.tsv"
    table_path = root / "insertion" / "supplementary_table5.xlsx"
    table5 = read_table5(table_path)
    hic_dir = root / "insertion" / "hic"
    headers = {"BY4741": read_hic_header(hic_dir / "BY4741-R-merge.allValidPairs.hic")}
    for config in CONFIG:
        headers[config["strain"]] = read_hic_header(hic_dir / f"{config['strain']}-merge.allValidPairs.hic")
    baseline = headers["BY4741"]
    audit_rows, header_rows = [], []
    by_sample = {config["source_sample"]: config for config in CONFIG}
    for sample, header in headers.items():
        if BIN_SIZE not in header["bp_resolutions"]:
            raise ValueError(f"Missing 2 kb resolution for {sample}")
        for chromosome, length in header["chromosomes"].items():
            header_rows.append({
                "strain": sample, "hic_file": header["path"], "hic_version": header["version"],
                "chr": chromosome, "chromosome_length_bp": length,
                "WT_chromosome_length_bp": baseline["chromosomes"].get(chromosome, ""),
                "delta_vs_WT_bp": length - baseline["chromosomes"][chromosome] if chromosome in baseline["chromosomes"] else "",
                "has_2kb_resolution": BIN_SIZE in header["bp_resolutions"],
                "bp_resolutions": ",".join(str(item) for item in header["bp_resolutions"]),
            })
    for config in CONFIG:
        bounds = table5[config["label"]]
        if bounds["chr"] != config["chr"]:
            raise ValueError(f"Chromosome mismatch for {config['strain']}")
        chromosome = config["chr"]
        wt_length = baseline["chromosomes"][chromosome]
        mutant_length = headers[config["strain"]]["chromosomes"][chromosome]
        delta = mutant_length - wt_length
        if delta != config["track_delta_bp"]:
            raise ValueError(f"Unexpected native track delta for {config['strain']}: {delta}")
        matrix_shift = config["bin_down"] - config["bin_up"]
        audit_rows.append({
            "strain": config["strain"], "label": config["label"], "chr": chromosome,
            **{key: value for key, value in bounds.items() if key not in ("label", "chr")},
            "mutant_junction_bound_start0": bounds["WT_junction_start0"],
            "mutant_junction_bound_end0": bounds["WT_junction_end0"] + delta,
            "junction_status": "junction_bound_from_table_not_exact_cut_site",
            "WT_chr_length_bp": wt_length, "mutant_chr_length_bp": mutant_length,
            "hic_delta_bp": delta, "track_delta_bp": config["track_delta_bp"],
            "track_delta_basis": "hic_header; matches previously audited native BigWig chromosome lengths",
            "matrix_bin_up": config["bin_up"], "matrix_bin_down": config["bin_down"],
            "matrix_bin_shift": matrix_shift, "matrix_grid_shift_bp": matrix_shift * BIN_SIZE,
            "old_grid_residual_downstream_bp": matrix_shift * BIN_SIZE - delta,
            "table5_source": str(table_path),
        })

    with source.open(encoding="utf-8-sig", newline="") as handle:
        source_rows = list(csv.DictReader(handle, delimiter="\t"))
    selected = [row for row in source_rows if int(row["down_shift"]) == 0 and int(row["window_size"]) == WINDOW_BINS]
    windows = []
    for row in selected:
        config = by_sample[row["sample"]]
        bounds = table5[config["label"]]
        location, side = int(row["location"]), row["direction"]
        if int(row["bin_loc_up"]) != config["bin_up"] or int(row["bin_loc_down_original"]) != config["bin_down"]:
            raise ValueError(f"Cached bin metadata differs from expected config: {row}")
        if side not in ("upstream", "downstream") or (location < 0) != (side == "upstream") or location == 0:
            raise ValueError(f"Invalid signed location: {row}")
        if float(row["location_kb"]) != location * 2:
            raise ValueError("Cached location_kb is not the expected near-edge bin offset")
        nearest_row = config["bin_up"] + location
        wt_first, wt_last = ((nearest_row - WINDOW_BINS + 1, nearest_row) if side == "upstream"
                             else (nearest_row, nearest_row + WINDOW_BINS - 1))
        wt_start, wt_end = (wt_first - 1) * BIN_SIZE, wt_last * BIN_SIZE
        shift_bp = (config["bin_down"] - config["bin_up"]) * BIN_SIZE if side == "downstream" else 0
        exact_shift = config["track_delta_bp"] if side == "downstream" else 0
        old_start, old_end = wt_start + shift_bp, wt_end + shift_bp
        exact_start, exact_end = wt_start + exact_shift, wt_end + exact_shift
        left, right = bounds["WT_junction_start0"], bounds["WT_junction_end0"]
        mutant_left, mutant_right = left, right + config["track_delta_bp"]
        center = (wt_start + wt_end) / 2
        junction_edge = left if side == "upstream" else right
        wt_safe = within_side(wt_start, wt_end, side, left, right)
        old_safe = within_side(old_start, old_end, side, mutant_left, mutant_right)
        exact_safe = within_side(exact_start, exact_end, side, mutant_left, mutant_right)
        wt_length = baseline["chromosomes"][config["chr"]]
        mutant_length = headers[config["strain"]]["chromosomes"][config["chr"]]
        reasons = []
        for condition, reason in ((not wt_safe, "WT_window_overlaps_junction_bound_or_wrong_side"),
                                  (not old_safe, "legacy_mutant_window_overlaps_foreign_or_junction_bound"),
                                  (not exact_safe, "mapped_mutant_window_overlaps_foreign_or_junction_bound"),
                                  (not (0 <= wt_start < wt_end <= wt_length), "WT_window_outside_chromosome"),
                                  (not (0 <= old_start < old_end <= mutant_length), "legacy_mutant_window_outside_chromosome"),
                                  (not (0 <= exact_start < exact_end <= mutant_length), "mapped_mutant_window_outside_chromosome")):
            if condition:
                reasons.append(reason)
        correlation = float(row["corr"])
        if not math.isfinite(correlation) or not -1 <= correlation <= 1:
            reasons.append("nonfinite_or_invalid_structure_correlation")
        near_wt = overlaps(wt_start, wt_end, left - BIN_SIZE, right + BIN_SIZE)
        near_old = overlaps(old_start, old_end, mutant_left - BIN_SIZE, mutant_right + BIN_SIZE)
        near_exact = overlaps(exact_start, exact_end, mutant_left - BIN_SIZE, mutant_right + BIN_SIZE)
        near = near_wt or near_old or near_exact
        windows.append({
            "window_id": f"{config['strain']}|{side}|{location:+d}",
            "strain": config["strain"], "label": config["label"], "chr": config["chr"], "side": side,
            "location_original_bin": location, "location_original_kb": float(row["location_kb"]),
            "window_bins": WINDOW_BINS, "bin_size_bp": BIN_SIZE,
            "WT_first_matrix_row1": wt_first, "WT_last_matrix_row1": wt_last,
            "WT_start0": wt_start, "WT_end0": wt_end, "WT_center0": center,
            "WT_junction_start0": left, "WT_junction_end0": right,
            "junction_bound_from_table": True,
            "distance_from_junction_kb_signed": (center - junction_edge) / 1000,
            "midpoint_distance_kb_signed": (center - (left + right) / 2) / 1000,
            "mutant_old_start0": old_start, "mutant_old_end0": old_end,
            "mutant_old_center0": (old_start + old_end) / 2,
            "mutant_exactBW_start0": exact_start, "mutant_exactBW_end0": exact_end,
            "mutant_exactBW_center0": (exact_start + exact_end) / 2,
            "mutant_junction_bound_start0": mutant_left, "mutant_junction_bound_end0": mutant_right,
            "track_delta_bp": config["track_delta_bp"],
            "matrix_bin_shift": config["bin_down"] - config["bin_up"],
            "matrix_grid_shift_bp": (config["bin_down"] - config["bin_up"]) * BIN_SIZE,
            "old_grid_residual_bp": shift_bp - exact_shift,
            "old_grid_start_residual_bp": old_start - exact_start,
            "old_grid_end_residual_bp": old_end - exact_end,
            "old_grid_mapped_WT_start0": old_start - exact_shift,
            "old_grid_mapped_WT_end0": old_end - exact_shift,
            "r_structure_original": correlation,
            "structure_coordinate_basis": "legacy_grid",
            "expression_coordinate_basis": "host_fragment_liftover_using_native_track_delta",
            "WT_entire_window_host_on_declared_side": wt_safe,
            "mutant_old_entire_window_host_on_declared_side": old_safe,
            "mutant_exactBW_entire_window_host_on_declared_side": exact_safe,
            "valid_host_window": not reasons,
            "exclusion_reason": ";".join(reasons),
            "near_junction_2kb_WT": near_wt, "near_junction_2kb_legacy_mutant": near_old,
            "near_junction_2kb_mapped_mutant": near_exact, "near_junction_2kb": near,
            "valid_host_window_exclude_near2kb": not reasons and not near,
            "sensitivity_exclusion_reason": ";".join(reasons + (["window_intersects_junction_bound_plus_minus_2kb"] if near else [])),
        })
    if len(windows) != 978 or len({row["window_id"] for row in windows}) != 978:
        raise ValueError("Expected exactly 978 unique legacy w15/shift0 windows")
    for row in windows:
        if row["WT_end0"] - row["WT_start0"] != 30_000:
            raise ValueError("Unexpected window width")
        if row["old_grid_start_residual_bp"] != row["old_grid_end_residual_bp"]:
            raise ValueError("Native-to-WT edge residuals disagree")
    main_rows = [row for row in windows if row["valid_host_window"]]
    far_rows = [row for row in windows if row["valid_host_window_exclude_near2kb"]]
    summary = []
    for config in CONFIG:
        for side in ("upstream", "downstream"):
            subset = [row for row in windows if row["strain"] == config["strain"] and row["side"] == side]
            summary.append({
                "strain": config["strain"], "label": config["label"], "chr": config["chr"], "side": side,
                "n_windows_all": len(subset), "n_valid_host_windows": sum(row["valid_host_window"] for row in subset),
                "n_near_junction_2kb": sum(row["near_junction_2kb"] for row in subset),
                "n_valid_host_windows_exclude_near2kb": sum(row["valid_host_window_exclude_near2kb"] for row in subset),
                "min_WT_start0": min(row["WT_start0"] for row in subset),
                "max_WT_end0": max(row["WT_end0"] for row in subset),
                "min_signed_center_distance_kb": min(row["distance_from_junction_kb_signed"] for row in subset),
                "max_signed_center_distance_kb": max(row["distance_from_junction_kb_signed"] for row in subset),
                "old_grid_residual_bp": subset[0]["old_grid_residual_bp"],
                "structure_coordinate_basis": "legacy_grid",
            })
    output.mkdir(parents=True, exist_ok=True)
    write_tsv(output / "structure_windows_all_w15.tsv", windows)
    write_tsv(output / "structure_windows_host_main.tsv", main_rows)
    write_tsv(output / "structure_windows_host_exclude_near2kb.tsv", far_rows)
    write_tsv(output / "structure_window_summary.tsv", summary)
    write_tsv(output / "coordinate_junction_audit.tsv", audit_rows)
    write_tsv(output / "coordinate_hic_headers.tsv", header_rows)
    metadata = {
        "selected_rows_shift0_w15": len(windows),
        "valid_host_windows": len(main_rows), "valid_host_windows_exclude_near2kb": len(far_rows),
    }
    return metadata


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=DATA_ROOT)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    root = args.root.resolve()
    output = args.out or INSERTION_RESULTS / "preparation"
    prepare(root, output)


if __name__ == "__main__":
    main()
