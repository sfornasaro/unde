#!/bin/bash
# Runs the full benchmark keeping the Mac awake, then writes tables and figures.
# Usage: ./run_full.sh 8      (8 = number of cores to use)
cd "$(dirname "$0")"
CORES=${1:-6}
caffeinate -i -s Rscript run_benchmark.R full "$CORES" > results/full.log 2>&1
Rscript report.R full >> results/full.log 2>&1
echo "Finished: $(date)" >> results/full.log
