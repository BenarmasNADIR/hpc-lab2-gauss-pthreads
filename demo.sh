#!/bin/bash
# Short run for the "proof of execution" screenshots (Appendix B).
cd "$(dirname "$0")"
set -x
gcc --version | head -1
gcc -O3 -march=native -Wall -Wextra -o gauss gauss_pthreads.c -lpthread -lm
./gauss 2000 0 cyclic fused 1                        # sequential reference
for p in 2 4 6 8 16; do ./gauss 2000 $p dynamic fused 1; done
./gauss 2000 8 block  fused 1                        # partitioning comparison
./gauss 2000 8 cyclic fused 1
./gauss 2000 8 cyclic basic 1                        # mutex + 3 barriers/step
./gauss 4000 0 cyclic fused 1
./gauss 4000 8 dynamic fused 1
