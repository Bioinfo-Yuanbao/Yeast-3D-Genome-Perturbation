#!/usr/bin/env bash
chrom_sizes=${CHROM_SIZES:-data/references/S288C.chrom.sizes}
for retained in 90 80 70 60 50 40 30 20 10; do
    input="results/robustness/downsampling/pairs/retained_${retained}.allValidPairs"
    out="results/robustness/downsampling/hic/retained_${retained}"
    mkdir -p "$out"
    bash "$HICPRO_TO_JUICEBOX" -i "$input" -j "$JUICER_JAR" -g "$chrom_sizes" -o "$out"
    for hic in "$out"/*.hic; do
        [[ "$hic" == "$out/contacts.hic" ]] || mv "$hic" "$out/contacts.hic"
    done
done
