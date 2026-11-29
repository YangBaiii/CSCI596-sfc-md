#!/usr/bin/env bash
# bench.sh — time the MD force loop for each ordering, size and thread count.
# Writes results/bench.csv with the best (minimum) per-step time of REPEAT runs.
#
# Usage: scripts/bench.sh [max_threads]   (defaults to nproc)
set -euo pipefail
cd "$(dirname "$0")/.."
make -s md

MAXT=${1:-$(nproc)}
REPEAT=${REPEAT:-3}
SIZES=${SIZES:-"10 16 24 32 40"}
OUT=${OUT:-results/bench.csv}
mkdir -p results

# label : md options
CONFIGS=(
  "row_nosort:-o row -k 0"
  "row_sort:-o row -k 10"
  "morton_sort:-o morton -k 10"
  "hilbert_sort:-o hilbert -k 10"
)

echo "config,ucell,atoms,threads,steps,per_step_s,force_s,sort_s" > "$OUT"
for u in $SIZES; do
  steps=$(( 400000 / (4*u*u*u) )); (( steps < 10 )) && steps=10
  for th in $(seq 1 "$MAXT"); do
    for cfg in "${CONFIGS[@]}"; do
      label=${cfg%%:*}; opts=${cfg#*:}
      best=""
      for _ in $(seq 1 "$REPEAT"); do
        line=$(OMP_NUM_THREADS=$th ./md -u "$u" -s "$steps" -a "$steps" $opts | grep time_total)
        per=$(awk '{print $12}' <<<"$line")
        frc=$(awk '{print $6}' <<<"$line")
        srt=$(awk '{print $9}' <<<"$line")
        if [[ -z $best ]] || awk "BEGIN{exit !($per < ${best%%,*})}"; then
          best="$per,$frc,$srt"
        fi
      done
      echo "$label,$u,$((4*u*u*u)),$th,$steps,$best" | tee -a "$OUT"
    done
  done
done
echo "wrote $OUT"
