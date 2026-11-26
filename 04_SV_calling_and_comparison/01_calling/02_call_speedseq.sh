#!/usr/bin/env bash
# Sample-sheet columns: sample, r1, r2, reference, bam (tab-separated).
SAMPLES="$1"
mkdir -p results/sv/calling/speedseq/raw
while IFS=$'\t' read -r sample r1 r2 reference bam; do
    alignment="results/sv/alignments/$sample/$sample"
    out="results/sv/calling/speedseq/raw/$sample"
    speedseq sv -o "$out" -B "$alignment.bam" -D "$alignment.discordants.bam" \
        -S "$alignment.splitters.bam" -R "00_raw_sequencing_processing/01_reference_genomes/$reference.fna"
    if [[ -f "$out.sv.vcf.gz" ]]; then
        gzip -dc "$out.sv.vcf.gz" > "results/sv/calling/speedseq/$sample.vcf"
    else
        cp "$out.sv.vcf" "results/sv/calling/speedseq/$sample.vcf"
    fi
done < <(sed '1d;s/\r$//' "$SAMPLES")
