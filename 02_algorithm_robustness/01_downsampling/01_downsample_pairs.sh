#!/usr/bin/env bash
input=${1:-data/hic/valid_pairs/BY4741.allValidPairs}
out=results/robustness/downsampling/pairs
mkdir -p "$out"
for retained in 90 80 70 60 50 40 30 20 10; do
    awk -v fraction="$retained" -v seed="$((123 + retained))" \
        'BEGIN{srand(seed)} rand() <= fraction/100' "$input" > "$out/retained_${retained}.allValidPairs"
done
