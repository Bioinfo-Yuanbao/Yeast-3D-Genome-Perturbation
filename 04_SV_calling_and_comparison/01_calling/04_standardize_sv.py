"""Standardize already-called SpeedSeq and DELLY VCFs without PASS-only filtering."""
from __future__ import annotations
import argparse
import sys
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import sv_common as common
from speedseq_parser import parse_vcf, apply_filters


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=Path, required=True)
    args = parser.parse_args()
    rows = common.sample_rows(args.samples)
    speedseq_events, delly_events = [], []
    for row in rows:
        sample = row["sample"]
        speedseq = common.CALLING_DIR / "speedseq" / f"{sample}.vcf"
        delly = common.CALLING_DIR / "delly" / f"{sample}.vcf"
        for path in (speedseq, delly):
            common.validate_vcf_sample(path, sample)
        events, _ = parse_vcf(speedseq)
        for event in events:
            event["sample"] = sample
        speedseq_events.extend(events)
        delly_events.extend(common.parse_delly(delly, sample))
    speedseq, excluded_small, excluded_mito = apply_filters(speedseq_events)
    delly, excluded_delly = common.filter_events(delly_events)
    if delly.empty and not len(delly.columns):
        schema = common.make_event("DELLY", "", "", "", "", "del", "DEL", "chr1", 1, "chr1", 51, ".", "./.", ".", 0, 0, 0)
        delly = pd.DataFrame(columns=[*schema, "filter_reason", "analysis_set"])
    common.STANDARD_DIR.mkdir(parents=True, exist_ok=True)
    speedseq.sort_values(["sample", "chrom1", "pos1", "event_id"]).to_csv(common.SPEEDSEQ_PATH, sep="\t", index=False)
    delly.to_csv(common.STANDARD_DIR / "delly_events.tsv", sep="\t", index=False)
    excluded_small.to_csv(common.STANDARD_DIR / "speedseq_excluded_short.tsv", sep="\t", index=False)
    excluded_mito.to_csv(common.STANDARD_DIR / "speedseq_excluded_mitochondrial.tsv", sep="\t", index=False)
    excluded_delly.to_csv(common.STANDARD_DIR / "delly_excluded.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
