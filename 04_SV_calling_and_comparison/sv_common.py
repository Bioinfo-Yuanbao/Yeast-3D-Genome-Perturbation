"""Shared SpeedSeq/DELLY parsers and unchanged SV event-matching definitions."""
from __future__ import annotations
import csv
import gzip
import re
from pathlib import Path
from typing import Iterable
import numpy as np
import pandas as pd

DATA_ROOT = Path("data")
RESULTS_ROOT = Path("results")
SV_ROOT = RESULTS_ROOT / "sv"
CALLING_DIR = SV_ROOT / "calling"
STANDARD_DIR = SV_ROOT / "standardized"
SPEEDSEQ_PATH = STANDARD_DIR / "speedseq_events.tsv"
LOXP_PATH = DATA_ROOT / "annotations" / "loxp_sites.bed"
GENE_LOCATION = DATA_ROOT / "annotations" / "gene_locations.tsv"
MIN_SV_SIZE = 50
MATCH_DISTANCE_BP = 500
TYPE_ORDER = ["del", "dup", "inversion", "translocation"]
TYPE_LABELS = {"del": "DEL", "dup": "DUP", "inversion": "INV", "translocation": "TRA"}
CALLER_ORDER = ["SpeedSeq", "DELLY"]
CALLER_COLORS = {"SpeedSeq": "#3B6FB6", "DELLY": "#4F8A5B"}
SOURCE_TO_SAMPLE = {
    "yK20_Cr": "yKJP020", "yK48_FC": "yK48_FC", "yK58_Na": "yKJP058",
    "yX48_Na": "yZH048", "yX79_Na": "yZH079", "yZ025": "yZSJ025",
    "yZ269_Cr": "yZSJ269", "yZ323_Cr": "YZ323",
}
COMMON_SAMPLES = ["yKJP020", "yKJP058", "yZH048", "yZH079", "yZSJ025", "yZSJ269", "YZ323"]
BND_MATE = re.compile(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]")


def sample_rows(path):
    path = Path(path)
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = [r for r in reader if r["sample"].strip() and not r["sample"].startswith("#")]
    return rows


def open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else path.open(encoding="utf-8")

def validate_vcf_sample(path: Path, expected: str) -> None:
    """Reject switched samples; accept the recorded historical sample aliases."""
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                names = line.rstrip().split("\t")[9:]
                if len(names) != 1 or SOURCE_TO_SAMPLE.get(names[0], names[0]) != expected:
                    raise ValueError(f"VCF sample mismatch: {path.name}: {names}, expected {expected}")
                return
    raise ValueError(f"VCF sample header missing: {path.name}")

def parse_info(text: str) -> dict[str, str]:
    result: dict[str, str] = {}
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            result[key] = value
        elif item:
            result[item] = "True"
    return result

def as_int(value: str | int | float | None, default: int = 0) -> int:
    try:
        return int(float(value)) if value not in (None, "", ".") else default
    except (TypeError, ValueError):
        return default

def parse_gt(format_text: str, sample_text: str) -> tuple[str, dict[str, str]]:
    keys = format_text.split(":") if format_text else []
    values = sample_text.split(":") if sample_text else []
    data = dict(zip(keys, values))
    return data.get("GT", "./."), data

def nonreference_gt(gt: str) -> bool:
    if gt in ("", ".", "./.", ".|."):
        return True
    alleles = re.split(r"[/|]", gt)
    return any(allele not in ("0", ".") for allele in alleles)

def alternate_support(value: str | None) -> int:
    if not value:
        return 0
    parts = value.split(",")
    return as_int(parts[-1])

def confidence_width(info: dict[str, str]) -> int:
    values: list[int] = []
    for key in ("CIPOS", "CIEND", "CIPOS95", "CIEND95"):
        values.extend(abs(as_int(item)) for item in info.get(key, "").split(",") if item)
    return max(values, default=0)

def canonical_breakpoints(chrom1: str, pos1: int, chrom2: str, pos2: int) -> tuple[str, int, str, int]:
    if (chrom2, pos2) < (chrom1, pos1):
        return chrom2, pos2, chrom1, pos1
    return chrom1, pos1, chrom2, pos2

def bnd_orientation(alt: str) -> str:
    """Return one of the four VCF breakend bracket patterns."""
    if alt.startswith("["):
        return "[s"
    if alt.startswith("]"):
        return "]s"
    if "[" in alt:
        return "s["
    if "]" in alt:
        return "s]"
    return ""

def make_event(
    caller: str, sample: str, source_sample: str, source_file: str, event_id: str,
    sv_class: str, original_svtype: str, chrom1: str, pos1: int, chrom2: str, pos2: int,
    record_filter: str, genotype: str, qual: str, pe: int, sr: int, su: int,
    orientation: str = "", source_record_ids: str = "", component_count: int = 1,
    precise: bool = False, ci_bp: int = 0, note: str = "",
) -> dict[str, object]:
    chrom1, pos1, chrom2, pos2 = canonical_breakpoints(chrom1, pos1, chrom2, pos2)
    same_chrom = chrom1 == chrom2
    length = abs(pos2 - pos1) if same_chrom else pd.NA
    caller_quality_pass = (
        True if caller == "SpeedSeq" else
        (record_filter in ("PASS", ".") and nonreference_gt(genotype))
    )
    return {
        "caller": caller, "sample": sample, "source_sample": source_sample,
        "source_file": source_file, "event_id": event_id, "sv_class": sv_class,
        "original_svtype": original_svtype, "chrom1": chrom1, "pos1": pos1,
        "chrom2": chrom2, "pos2": pos2, "sv_length_or_span": length,
        "orientation": orientation, "source_record_ids": source_record_ids or event_id,
        "component_count": component_count, "FILTER": record_filter,
        "genotype": genotype, "QUAL": qual, "SU": su, "PE": pe, "SR": sr,
        "precise": precise, "breakpoint_confidence_bp": ci_bp,
        "caller_quality_pass": caller_quality_pass, "classification_note": note,
    }

def read_vcf_records(path: Path) -> tuple[list[str], list[dict[str, object]]]:
    samples: list[str] = []
    records: list[dict[str, object]] = []
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
                continue
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            if len(fields) < 8:
                continue
            records.append({
                "chrom": fields[0], "pos": as_int(fields[1]), "id": fields[2],
                "ref": fields[3], "alt": fields[4], "qual": fields[5],
                "filter": fields[6], "info": parse_info(fields[7]),
                "format": fields[8] if len(fields) > 8 else "",
                "sample_text": fields[9] if len(fields) > 9 else "",
            })
    return samples, records

def parse_delly(path: Path, source_sample: str) -> list[dict[str, object]]:
    sample = SOURCE_TO_SAMPLE.get(source_sample, source_sample)
    _samples, records = read_vcf_records(path)
    events: list[dict[str, object]] = []
    for record in records:
        info = record["info"]
        svtype = str(info.get("SVTYPE", ""))
        if svtype not in {"DEL", "DUP", "INV", "BND"}:
            continue
        gt, fmt = parse_gt(str(record["format"]), str(record["sample_text"]))
        if svtype == "BND":
            mate_hit = BND_MATE.search(str(record["alt"]))
            chrom2 = str(info.get("CHR2", mate_hit.group(1) if mate_hit else record["chrom"]))
            pos2 = as_int(info.get("POS2", mate_hit.group(2) if mate_hit else info.get("END", record["pos"])))
            sv_class = "translocation"
        else:
            chrom2, pos2 = str(record["chrom"]), as_int(info.get("END"))
            sv_class = {"DEL": "del", "DUP": "dup", "INV": "inversion"}[svtype]
        pe = as_int(info.get("PE"), alternate_support(fmt.get("DV")))
        sr = as_int(info.get("SR"), alternate_support(fmt.get("RV")))
        events.append(make_event(
            "DELLY", sample, source_sample, str(Path("sv/calling/delly") / path.name), f"DELLY:{sample}:{record['id']}",
            sv_class, svtype, str(record["chrom"]), as_int(record["pos"]), chrom2, pos2,
            str(record["filter"]), gt, str(record["qual"]), pe, sr, pe + sr,
            orientation=str(info.get("CT", "")), source_record_ids=str(record["id"]),
            precise="PRECISE" in info, ci_bp=confidence_width(info),
            note=f"Direct DELLY SVTYPE={svtype} call.",
        ))
    return events

def filter_events(events: Iterable[dict[str, object]]) -> tuple[pd.DataFrame, pd.DataFrame]:
    frame = pd.DataFrame(events)
    if frame.empty:
        return frame, frame
    reasons = np.full(len(frame), "retained", dtype=object)
    unsupported = ~frame["sv_class"].isin(TYPE_ORDER)
    mitochondrial = frame["chrom1"].isin(["chrMT", "MT", "chrM"]) | frame["chrom2"].isin(["chrMT", "MT", "chrM"])
    reference_gt = ~frame["genotype"].map(nonreference_gt)
    short = (frame["chrom1"] == frame["chrom2"]) & (pd.to_numeric(frame["sv_length_or_span"], errors="coerce") < MIN_SV_SIZE)
    reasons[unsupported.to_numpy()] = "unsupported_SV_type"
    reasons[reference_gt.to_numpy()] = "reference_genotype"
    reasons[short.to_numpy()] = "same_chromosome_span_lt_50bp"
    reasons[mitochondrial.to_numpy()] = "chrMT_involved"
    frame["filter_reason"] = reasons
    retained = frame.loc[frame.filter_reason == "retained"].copy()
    retained["analysis_set"] = "nuclear_ge50bp_common_filter"
    return retained.reset_index(drop=True), frame.loc[frame.filter_reason != "retained"].reset_index(drop=True)

def load_speedseq() -> pd.DataFrame:
    source = pd.read_csv(SPEEDSEQ_PATH, sep="\t")
    source["caller"] = "SpeedSeq"
    source["source_sample"] = source["sample"]
    source["original_svtype"] = source["sv_class"].map({
        "del": "DEL", "dup": "DUP", "inversion": "INV", "translocation": "BND"
    })
    source["FILTER"] = "."
    source["genotype"] = "./."
    source["QUAL"] = "."
    source["precise"] = source["breakpoint_confidence_bp"].fillna(0).eq(0)
    source["caller_quality_pass"] = True
    source["filter_reason"] = "retained"
    columns = [
        "caller", "sample", "source_sample", "source_file", "event_id", "sv_class", "original_svtype",
        "chrom1", "pos1", "chrom2", "pos2", "sv_length_or_span", "orientation", "source_record_ids",
        "component_count", "FILTER", "genotype", "QUAL", "SU", "PE", "SR", "precise",
        "breakpoint_confidence_bp", "caller_quality_pass", "classification_note", "analysis_set", "filter_reason",
    ]
    return source.reindex(columns=columns)

def interval_match(left, right, distance_bp: int = MATCH_DISTANCE_BP) -> bool:
    if left.sv_class != right.sv_class:
        return False
    if (left.chrom1, left.chrom2) != (right.chrom1, right.chrom2):
        return False
    d1, d2 = abs(int(left.pos1) - int(right.pos1)), abs(int(left.pos2) - int(right.pos2))
    if left.sv_class == "translocation" or left.chrom1 != left.chrom2:
        return d1 <= distance_bp and d2 <= distance_bp
    l1, l2 = max(1, int(left.pos2) - int(left.pos1)), max(1, int(right.pos2) - int(right.pos1))
    overlap = max(0, min(int(left.pos2), int(right.pos2)) - max(int(left.pos1), int(right.pos1)))
    reciprocal = min(overlap / l1, overlap / l2)
    length_ratio = max(l1, l2) / min(l1, l2)
    return reciprocal >= 0.5 or (d1 <= distance_bp and d2 <= distance_bp and length_ratio <= 2.0)

def nearest_distance(points: np.ndarray, sites: np.ndarray) -> np.ndarray:
    sites = np.sort(np.asarray(sites))
    points = np.asarray(points)
    indices = np.searchsorted(sites, points)
    left = np.where(indices > 0, sites[np.maximum(indices - 1, 0)], -np.inf)
    right = np.where(indices < len(sites), sites[np.minimum(indices, len(sites) - 1)], np.inf)
    return np.minimum(np.abs(points - left), np.abs(points - right))

def load_all_callers(common_only=True, quality_pass=False):
    frames = [load_speedseq()]
    delly_path = STANDARD_DIR / "delly_events.tsv"
    frames.append(pd.read_csv(delly_path, sep="\t"))
    events = pd.concat(frames, ignore_index=True, sort=False)
    if common_only:
        events = events.loc[events["sample"].isin(COMMON_SAMPLES)].copy()
    if quality_pass:
        events = events.loc[events["caller_quality_pass"].astype(str).str.lower().isin(["true", "1"])].copy()
    for column in ("pos1", "pos2", "SU", "PE", "SR"):
        events[column] = pd.to_numeric(events[column], errors="coerce").fillna(0).astype(int)
    events["sv_length_or_span"] = pd.to_numeric(events["sv_length_or_span"], errors="coerce")
    return events.reset_index(drop=True)
