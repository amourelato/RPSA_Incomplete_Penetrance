#!/bin/bash

#Paths to input and output maps
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
INPUT="${REPO_ROOT}/data/Genetic_Maps/chr3.b38.gmap"
OUTPUT="${REPO_ROOT}/results/Genetic_Maps_IBIS/chr3.b38.gmap.ibis"


#calculate Recombination rate and re-order columns to match IBIS expected
awk -v OFS="\t" '
NR == 1 {
    # Print the header exactly as expected
    print "Chromosome", "Position(bp)", "Rate(cM/Mb)", "Map(cM)"
    next
}
{
    pos[NR] = $1
    chr[NR] = $2
    cm[NR]  = $3
}
END {
    for (i = 2; i <= NR; i++) {
        # Compute rate for all but last line
        if (i < NR) {
            rate = (cm[i+1] - cm[i]) / ((pos[i+1] - pos[i]) / 1000000)
        } else {
            rate = 0.0
        }
        # Format chromosome with "chr" prefix
        printf "chr%s\t%d\t%.6f\t%.6f\n", chr[i], pos[i], rate, cm[i]
    }
}' "$INPUT" > "$OUTPUT"

echo "Done. Results saved to $OUTPUT"
