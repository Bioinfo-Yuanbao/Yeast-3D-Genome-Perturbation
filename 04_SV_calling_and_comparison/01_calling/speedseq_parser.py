"""SpeedSeq VCF classification: original BND pairing and >=50-bp nuclear filters."""
from __future__ import annotations
import re
from pathlib import Path
import pandas as pd
MIN_SV_SIZE = 50
BND_MATE = re.compile(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]")
EVENT_COLUMNS = ["sample", "source_file", "event_id", "sv_class", "subtype", "chrom1", "pos1", "chrom2", "pos2", "sv_length_or_span", "orientation", "source_record_ids", "component_count", "SU", "PE", "SR", "breakpoint_confidence_bp", "classification_note", "analysis_set"]

def number(value: str | None) -> int:
    try:
        return int(value) if value not in (None, "", ".") else 0
    except ValueError:
        return 0

def parse_info(text: str) -> dict[str, str]:
    result: dict[str, str] = {}
    for item in text.split(";"):
        if "=" in item:
            key, value = item.split("=", 1)
            result[key] = value
        elif item:
            result[item] = "True"
    return result

def confidence(info: dict[str, str]) -> int:
    values = []
    for key in ("CIPOS", "CIEND", "CIPOS95", "CIEND95"):
        values.extend(abs(number(value)) for value in info.get(key, "").split(","))
    return max(values, default=0)

def sample_name(path: Path) -> str:
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                fields = line.rstrip().split("\t")
                return fields[9] if len(fields) > 9 else path.stem
    return path.stem

def mate_from_alt(alt: str) -> tuple[str, int] | None:
    hit = BND_MATE.search(alt)
    return (hit.group(1), number(hit.group(2))) if hit else None

def event_row(sample: str, source: str, event_id: str, sv_class: str, subtype: str,
              chrom1: str, pos1: int, chrom2: str, pos2: int, orientation: str,
              source_ids: str, component_count: int, su: int, pe: int, sr: int,
              ci: int, note: str) -> dict[str, object]:
    if (chrom2, pos2) < (chrom1, pos1):
        chrom1, pos1, chrom2, pos2 = chrom2, pos2, chrom1, pos1
    return {
        "sample": sample, "source_file": source, "event_id": event_id,
        "sv_class": sv_class, "subtype": subtype, "chrom1": chrom1, "pos1": pos1,
        "chrom2": chrom2, "pos2": pos2,
        "sv_length_or_span": abs(pos2 - pos1) if chrom1 == chrom2 else pd.NA,
        "orientation": orientation, "source_record_ids": source_ids,
        "component_count": component_count, "SU": su, "PE": pe, "SR": sr,
        "breakpoint_confidence_bp": ci, "classification_note": note,
        "analysis_set": "raw_speedseq_including_parent",
    }

def parse_vcf(path: Path) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    sample = sample_name(path)
    direct, bnds = [], []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            if len(fields) < 8:
                continue
            chrom, pos_text, record_id, _ref, alt, _qual, _filter, info_text = fields[:8]
            info = parse_info(info_text)
            svtype = info.get("SVTYPE", "")
            pos = number(pos_text)
            su, pe, sr = (number(info.get(key)) for key in ("SU", "PE", "SR"))
            strands = info.get("STRANDS", "").split(":", 1)[0]
            if svtype == "BND":
                if "SECONDARY" not in info:
                    mate = mate_from_alt(alt)
                    if mate:
                        bnds.append({"chrom": chrom, "pos": pos, "mate_chrom": mate[0], "mate_pos": mate[1],
                                     "record_id": record_id, "event": info.get("EVENT", record_id),
                                     "strands": strands, "SU": su, "PE": pe, "SR": sr, "ci": confidence(info)})
                continue
            if svtype == "DUP:TANDEM":
                svtype = "DUP"
            mapping = {"DEL": ("del", "direct_del"), "DUP": ("dup", "direct_dup"),
                       "INV": ("inversion", "direct_inversion")}
            if svtype not in mapping or "END" not in info:
                continue
            sv_class, subtype = mapping[svtype]
            direct.append(event_row(sample, path.name, f"{sample}:{record_id}", sv_class, subtype,
                                    chrom, pos, chrom, number(info["END"]), strands, record_id, 1, su, pe, sr,
                                    confidence(info), f"Direct VCF SVTYPE={svtype} call."))

    used: set[int] = set()
    paired = []
    candidates = []
    for i, left in enumerate(bnds):
        for j in range(i + 1, len(bnds)):
            right = bnds[j]
            if left["chrom"] != left["mate_chrom"] or right["chrom"] != right["mate_chrom"]:
                continue
            if left["chrom"] != right["chrom"] or {left["strands"], right["strands"]} != {"++", "--"}:
                continue
            mismatch = max(abs(min(left["pos"], left["mate_pos"]) - min(right["pos"], right["mate_pos"])),
                           abs(max(left["pos"], left["mate_pos"]) - max(right["pos"], right["mate_pos"])))
            if mismatch <= 500:
                candidates.append((mismatch, i, j))
    for mismatch, i, j in sorted(candidates):
        if i in used or j in used:
            continue
        left, right = bnds[i], bnds[j]
        used.update({i, j})
        paired.append(event_row(sample, path.name, f"{sample}:BNDINV:{left['event']}+{right['event']}",
                                "inversion", "paired_bnd_inversion", left["chrom"], left["pos"],
                                left["mate_chrom"], left["mate_pos"], f"{left['strands']}/{right['strands']}",
                                f"{left['record_id']},{right['record_id']}", 2, left["SU"] + right["SU"],
                                left["PE"] + right["PE"], left["SR"] + right["SR"],
                                max(left["ci"], right["ci"]),
                                f"Paired same-chromosome BNDs (++/--) within {mismatch} bp."))
    for i, bnd in enumerate(bnds):
        if i in used:
            continue
        inter = bnd["chrom"] != bnd["mate_chrom"]
        subtype = "confirmed_trans" if inter else "candidate_trans"
        note = "Interchromosomal primary BND." if inter else "Unpaired same-chromosome BND; candidate trans/complex SV."
        paired.append(event_row(sample, path.name, f"{sample}:BND:{bnd['event']}", "translocation", subtype,
                                bnd["chrom"], bnd["pos"], bnd["mate_chrom"], bnd["mate_pos"], bnd["strands"],
                                bnd["record_id"], 1, bnd["SU"], bnd["PE"], bnd["SR"], bnd["ci"], note))
    return direct + paired, []

def apply_filters(events: list[dict[str, object]]) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    frame = pd.DataFrame(events, columns=EVENT_COLUMNS)
    mitochondrial = (frame["chrom1"] == "chrMT") | (frame["chrom2"] == "chrMT")
    short = (frame["chrom1"] == frame["chrom2"]) & (frame["sv_length_or_span"].fillna(MIN_SV_SIZE) < MIN_SV_SIZE)
    retained = frame.loc[~mitochondrial & ~short].copy()
    return retained, frame.loc[short & ~mitochondrial].copy(), frame.loc[mitochondrial].copy()
