#!/bin/bash
# Full benchmark : every configuration runs once per round, rounds are
# repeated so that thermal drift is spread over all configurations.
cd "$(dirname "$0")"
gcc -O3 -march=native -Wall -Wextra -o gauss gauss_pthreads.c -lpthread -lm || exit 1
mkdir -p results
OUT=results/results.csv
LOG=results/bench.log
echo "mode,dist,n,threads,rep,total,elim,backsub,relres,maxerr" > $OUT
: > $LOG

ROUNDS=3
THREADS="1 2 4 6 8 16"
for n in 500 1000 2000 3000 4000; do
  for r in $(seq 0 $((ROUNDS - 1))); do
    configs=("0 cyclic fused")
    for p in $THREADS; do
      for d in block cyclic dynamic; do configs+=("$p $d fused"); done
      if [ $n -le 2000 ]; then
        configs+=("$p cyclic basic" "$p dynamic basic")
      fi
    done
    for c in "${configs[@]}"; do
      ./gauss $n $c 1 | tee -a $LOG | awk -F, -v OFS=, -v r=$r '/^RESULT/ { $6 = r; sub(/^RESULT,/, ""); print }' >> $OUT
    done
  done
  echo "n=$n done" >&2
done
