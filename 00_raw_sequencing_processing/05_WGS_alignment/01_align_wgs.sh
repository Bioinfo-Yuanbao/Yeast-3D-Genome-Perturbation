#!/usr/bin/env bash
# Sample-sheet columns: sample, r1, r2, reference (tab-separated).
SAMPLES="$1"

for reference in $(sed '1d;s/\r$//' "$SAMPLES" | cut -f4 | sort -u); do
    index="results/reference/$reference/bowtie2"
    mkdir -p "$index"
    bowtie2-build "00_raw_sequencing_processing/01_reference_genomes/$reference.fna" "$index/$reference"
done

while IFS=$'\t' read -r sample r1 r2 reference; do
    out="results/wgs/$sample"
    index="results/reference/$reference/bowtie2/$reference"
    mkdir -p "$out/trimmed" "$out/tmp"
    trim_galore -q 20 --phred33 --length 35 -e 0.1 --stringency 4 --paired \
        --basename "$sample" -o "$out/trimmed" -j 15 "data/$r1" "data/$r2"
    bowtie2 -p 10 --very-sensitive -x "$index" --rg-id "$sample" --rg "SM:$sample" \
        -1 "$out/trimmed/${sample}_val_1.fq.gz" -2 "$out/trimmed/${sample}_val_2.fq.gz" | \
        samtools sort -O bam -@ 10 -o "$out/${sample}.raw.bam" -

    # Mark duplicates; retain discordant and supplementary reads for SV calling.
    sambamba markdup --overflow-list-size 600000 --tmpdir "$out/tmp" \
        "$out/${sample}.raw.bam" "$out/${sample}.markdup.bam"
    samtools index "$out/${sample}.markdup.bam"
    samtools flagstat "$out/${sample}.markdup.bam" > "$out/${sample}.flagstat.txt"
done < <(sed '1d;s/\r$//' "$SAMPLES")
