#!/bin/bash
# sweep1.sh -- Monte Carlo curves of the block-event probabilities (estimates only, not proofs)
B="$(dirname "$0")/blocks"
for L in 3 4 6; do $B mc B $L 20000 $L 0.80 0.85 0.88 0.90 0.92 0.94 0.96 0.98; done
for L in 8 12 16; do $B mc B $L 8000 $L 0.68 0.70 0.72 0.74 0.76 0.78 0.80 0.84; done
for L in 24 32; do $B mc B $L 3000 $L 0.66 0.67 0.68 0.69 0.70 0.71 0.72 0.74; done
[ "$1" = B ] && exit 0   # "sweep1.sh B": only design B, the block event of the paper
for L in 2 4 6 8 12 16; do $B mc A $L 20000 $L 0.80 0.84 0.86 0.88 0.90 0.92 0.94 0.96 0.98; done
echo SWEEP1 DONE
