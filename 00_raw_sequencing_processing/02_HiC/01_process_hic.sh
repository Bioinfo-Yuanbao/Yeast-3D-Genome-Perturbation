#!/usr/bin/env bash
# Sample-sheet columns: sample, group, r1, r2, reference, hicpro_config (tab-separated).
# Run from the repository root; optionally select trim, reference, process, hic or h5.
SAMPLES="$1"
STEP=${2:-all}
DATA="$PWD/data"
RESULTS="$PWD/results"
REFERENCES="$PWD/00_raw_sequencing_processing/01_reference_genomes"
HICPRO_UTILS=${HICPRO_UTILS:-$HICPRO_HOME/bin/utils}
HICPRO_TO_HIC=${HICPRO_TO_HIC:-$HICPRO_UTILS/hicpro2juicebox-add2kb.sh}
H5_RESOLUTION=${H5_RESOLUTION:-2000}

# 1. Trim paired reads; each sample keeps its own HiC-Pro input folder.
if [[ "$STEP" == all || "$STEP" == trim ]]; then
    while IFS=$'\t' read -r sample group r1 r2 reference config; do
        out="$RESULTS/hic/trimmed/$sample"
        reads="$RESULTS/hic/reads/$group/$sample"
        mkdir -p "$out" "$reads"
        trim_galore -q 20 --phred33 --length 35 -e 0.1 --stringency 4 --paired \
            --basename "$sample" -o "$out" -j 4 --fastqc "$DATA/$r1" "$DATA/$r2"
        for mate in 1 2; do
            ln -s "$out/${sample}_val_${mate}.fq.gz" "$reads/${sample}_R${mate}.fq.gz"
        done
    done < <(sed '1d;s/\r$//' "$SAMPLES")
fi

# 2. Build one index and MboI fragment file per reference.
if [[ "$STEP" == all || "$STEP" == reference ]]; then
    for reference in $(sed '1d;s/\r$//' "$SAMPLES" | cut -f5 | sort -u); do
        fasta="$REFERENCES/$reference.fna"
        ref="$RESULTS/reference/$reference"
        mkdir -p "$ref/bowtie2" "$ref/hic" "$DATA/references"
        bowtie2-build "$fasta" "$ref/bowtie2/$reference"
        ln -s "$fasta" "$ref/hic/$reference.fna"
        samtools faidx "$ref/hic/$reference.fna"
        cut -f1,2 "$ref/hic/$reference.fna.fai" > "$ref/hic/$reference.sizes"
        python3 "$HICPRO_UTILS/digest_genome.py" -r '^GATC' -o "$ref/hic/$reference.mboi.bed" "$fasta"
        ln -s "$ref/hic/$reference.sizes" "$DATA/references/$reference.chrom.sizes"
    done
fi

# 3. Run each group once; retain the scientific settings in the supplied config.
if [[ "$STEP" == all || "$STEP" == process ]]; then
    mkdir -p "$RESULTS/hic/config"
    while IFS=$'\t' read -r sample group r1 r2 reference config; do
        ref="$RESULTS/reference/$reference"
        generated="$RESULTS/hic/config/$group.txt"
        sed -E \
            -e "s|^[[:space:]]*BOWTIE2_IDX_PATH[[:space:]]*=.*|BOWTIE2_IDX_PATH = $ref/bowtie2|" \
            -e "s|^[[:space:]]*REFERENCE_GENOME[[:space:]]*=.*|REFERENCE_GENOME = $reference|" \
            -e "s|^[[:space:]]*GENOME_FRAGMENT[[:space:]]*=.*|GENOME_FRAGMENT = $ref/hic/$reference.mboi.bed|" \
            -e "s|^[[:space:]]*GENOME_SIZE[[:space:]]*=.*|GENOME_SIZE = $ref/hic/$reference.sizes|" \
            -e 's|^[[:space:]]*PAIR1_EXT[[:space:]]*=.*|PAIR1_EXT = _R1|' \
            -e 's|^[[:space:]]*PAIR2_EXT[[:space:]]*=.*|PAIR2_EXT = _R2|' \
            "$DATA/$config" > "$generated"
        HiC-Pro -i "$RESULTS/hic/reads/$group" -o "$RESULTS/hic/hicpro/$group" -c "$generated"
    done < <(sed '1d;s/\r$//' "$SAMPLES" | awk -F '\t' '!seen[$2]++')
fi

# 4. Convert actual valid-pairs outputs with the original 2-kb-capable converter.
if [[ "$STEP" == all || "$STEP" == hic ]]; then
    mkdir -p "$DATA/hic/valid_pairs"
    while IFS=$'\t' read -r sample group r1 r2 reference config; do
        while IFS= read -r pairs; do
            sample=$(basename "$pairs" .allValidPairs)
            out="$RESULTS/hic/hic/$group/$sample"
            mkdir -p "$out"
            bash "$HICPRO_TO_HIC" -i "$pairs" -j "$JUICER_JAR" \
                -g "$RESULTS/reference/$reference/hic/$reference.sizes" -o "$out"
            ln -s "$pairs" "$DATA/hic/valid_pairs/$sample.allValidPairs"
            if [[ "$sample" == *-merge ]]; then
                ln -s "$pairs" "$DATA/hic/valid_pairs/$group.allValidPairs"
            fi
        done < <(find "$RESULTS/hic/hicpro/$group/hic_results/data" -type f -name '*.allValidPairs')
    done < <(sed '1d;s/\r$//' "$SAMPLES" | awk -F '\t' '!seen[$2]++')
fi

# 5. Export matrix/bin pairs; convert the selected resolution to .h5.
if [[ "$STEP" == all || "$STEP" == h5 ]]; then
    for group in $(sed '1d;s/\r$//' "$SAMPLES" | cut -f2 | sort -u); do
        while IFS= read -r matrix; do
            sample_root=$(dirname "$(dirname "$(dirname "$matrix")")")
            sample=$(basename "$sample_root")
            resolution=$(basename "$(dirname "$matrix")")
            prefix=$(basename "$matrix" _iced.matrix)
            bed="$sample_root/raw/$resolution/${prefix}_abs.bed"
            export_dir="$DATA/hic/matrices/$sample/$resolution"
            mkdir -p "$export_dir"
            ln -s "$matrix" "$export_dir/contacts.matrix"
            ln -s "$bed" "$export_dir/bins.bed"
            if [[ "$sample" == *-merge ]]; then
                mkdir -p "$DATA/hic/matrices/$group"
                ln -s "$export_dir" "$DATA/hic/matrices/$group/$resolution"
            fi
            if [[ "$resolution" == "$H5_RESOLUTION" ]]; then
                out="$RESULTS/hic/h5/$group"
                mkdir -p "$out"
                hicConvertFormat -m "$matrix" --bedFileHicpro "$bed" \
                    --inputFormat hicpro --outputFormat h5 -o "$out/${prefix}_iced.h5"
            fi
        done < <(find "$RESULTS/hic/hicpro/$group/hic_results/matrix" -type f -path '*/iced/*/*_iced.matrix')
    done
fi
