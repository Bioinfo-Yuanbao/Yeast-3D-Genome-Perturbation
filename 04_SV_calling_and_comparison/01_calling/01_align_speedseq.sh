#!/usr/bin/env bash
# Sample-sheet columns: sample, r1, r2, reference, bam (tab-separated).
SAMPLES="$1"
while IFS=$'\t' read -r sample r1 r2 reference bam; do
    prefix="results/sv/alignments/$sample/$sample"
    mkdir -p "$(dirname "$prefix")"
    speedseq align -t 15 -o "$prefix" -R "@RG\tID:$sample\tSM:$sample\tLB:lib" \
        "00_raw_sequencing_processing/01_reference_genomes/$reference.fna" "data/$r1" "data/$r2"
done < <(sed '1d;s/\r$//' "$SAMPLES")
