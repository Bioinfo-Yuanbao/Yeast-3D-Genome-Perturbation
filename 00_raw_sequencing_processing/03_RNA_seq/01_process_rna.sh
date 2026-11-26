#!/usr/bin/env bash
# Sample-sheet columns: sample, r1, r2, reference, annotation (tab-separated).
SAMPLES="$1"

# Build one STAR/RSEM reference per reference/annotation pair.
while IFS=$'\t' read -r reference annotation; do
    fasta="00_raw_sequencing_processing/01_reference_genomes/$reference.fna"
    index="results/reference/$reference"
    mkdir -p "$index/star" "$index/rsem"
    STAR --runThreadN 15 --runMode genomeGenerate --genomeDir "$index/star" \
        --genomeFastaFiles "$fasta" --sjdbGTFfile "data/$annotation" \
        --genomeSAindexNbases 10 --sjdbOverhang 149
    rsem-prepare-reference --gtf "data/$annotation" "$fasta" "$index/rsem/$reference"
done < <(sed '1d;s/\r$//' "$SAMPLES" | cut -f4,5 | sort -u)

while IFS=$'\t' read -r sample r1 r2 reference annotation; do
    out="results/rna/$sample"
    index="results/reference/$reference"
    mkdir -p "$out/trimmed" "$out/star" "$out/rsem" "$out/tmp"
    trim_galore -q 20 --phred33 --length 35 -e 0.1 --stringency 4 --paired \
        --basename "$sample" -o "$out/trimmed" -j 15 "data/$r1" "data/$r2"
    STAR --runThreadN 15 --genomeDir "$index/star" --readFilesCommand zcat \
        --readFilesIn "$out/trimmed/${sample}_val_1.fq.gz" "$out/trimmed/${sample}_val_2.fq.gz" \
        --outFileNamePrefix "$out/star/${sample}." --outSAMtype BAM SortedByCoordinate \
        --outBAMsortingThreadN 5 --quantMode TranscriptomeSAM GeneCounts \
        --limitBAMsortRAM 1455972183 --outTmpDir "$out/tmp/star"
    bam="$out/star/${sample}.Aligned.sortedByCoord.out.bam"
    samtools index "$bam"
    bamCoverage -p 20 --normalizeUsing CPM -b "$bam" -o "$out/${sample}.cpm.bw"
    rsem-calculate-expression --paired-end --no-bam-output --alignments -p 20 -q \
        "$out/star/${sample}.Aligned.toTranscriptome.out.bam" "$index/rsem/$reference" "$out/rsem/$sample"
done < <(sed '1d;s/\r$//' "$SAMPLES")
