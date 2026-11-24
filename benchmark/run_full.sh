#!/bin/bash
# Lancia il benchmark completo senza che il Mac vada in stop, poi crea tabelle e figure.
# Uso: ./run_full.sh 8      (8 = numero di core da usare)
cd "$(dirname "$0")"
CORES=${1:-6}
caffeinate -i -s Rscript run_benchmark.R full "$CORES" > results/full.log 2>&1
Rscript report.R full >> results/full.log 2>&1
echo "Finito: $(date)" >> results/full.log
