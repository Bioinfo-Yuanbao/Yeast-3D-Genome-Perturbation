#!/usr/bin/env bash
# Sample-sheet columns: sample, r1, r2, reference, bam (tab-separated).
# DELLY v1.5.0: https://github.com/dellytools/delly/blob/v1.5.0/README.md
SAMPLES="$1"
export OMP_NUM_THREADS=1
mkdir -p results/sv/calling/delly
while IFS=$'\t' read -r sample r1 r2 reference bam; do
    out="results/sv/calling/delly/$sample"
    delly call -g "00_raw_sequencing_processing/01_reference_genomes/$reference.fna" -o "$out.bcf" "results/$bam"
    bcftools view -Ov -o "$out.vcf" "$out.bcf"
done < <(sed '1d;s/\r$//' "$SAMPLES")
