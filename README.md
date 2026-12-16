# HPC Lab 2 – Part III: Gaussian elimination with Pthreads

ESI 2CS, 2026/2027 – Benarmas Nadir & Lasfer Mohammed Djawed, group SID2.

Solves Ax = b by Gaussian elimination with partial pivoting, with a sequential
reference version and a POSIX threads version. The full report is
[`HPC_Lab2_Part3_Report.pdf`](HPC_Lab2_Part3_Report.pdf).

## Files

| File | Content |
| --- | --- |
| `gauss_pthreads.c` | Sequential and Pthreads solver (block / cyclic / dynamic rows, basic / fused synchronization) |
| `barrier_cost.c` | Measures the cost of one `pthread_barrier_wait` for 2–16 threads |
| `bench.sh` | Full benchmark: n = 500–4000, 1–16 threads, 3 rounds → `results/results.csv` |
| `demo.sh` | Short run used for the screenshots of Appendix B |
| `analyze.py` | Median times, speedups and efficiencies from `results/results.csv` |
| `rebuild_csv.py` | Rebuilds `results/results.csv` from `results/bench.log` |
| `results/` | Raw times (`results.csv`, 393 runs), full log (`bench.log`) and terminal screenshots |

## Build and run

Tested with GCC 16.2 in MSYS2 UCRT64 (Windows 11, Intel Core Ultra 7 268V).

```sh
gcc -O3 -march=native -Wall -Wextra -o gauss gauss_pthreads.c -lpthread -lm
./gauss <n> <threads> [block|cyclic|dynamic] [fused|basic] [reps]
./gauss 2000 0                 # sequential reference
./gauss 2000 6 dynamic fused   # best parallel version
```

The matrix is random and b = A·(1, …, 1), so the program checks that x = 1 and
prints the relative residual.

```sh
bash bench.sh                  # full benchmark
python analyze.py              # tables of the report
gcc -O2 -o barrier_cost barrier_cost.c -lpthread && ./barrier_cost
```

## Main result

The fused + dynamic version is 3.9× faster than the sequential code at n = 2000
and 3.8× at n = 4000, both with 6 threads.
