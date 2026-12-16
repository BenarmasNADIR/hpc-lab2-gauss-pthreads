"""Median times, speedups and efficiencies from results/results.csv."""
import csv
import statistics
import sys
from collections import defaultdict

path = sys.argv[1] if len(sys.argv) > 1 else "results/results.csv"
times = defaultdict(list)
elim = defaultdict(list)
bsub = defaultdict(list)
worst_res = 0.0
with open(path) as f:
    for r in csv.DictReader(f):
        key = (r["mode"], r["dist"], int(r["n"]), int(r["threads"]))
        times[key].append(float(r["total"]))
        elim[key].append(float(r["elim"]))
        bsub[key].append(float(r["backsub"]))
        worst_res = max(worst_res, float(r["relres"]))

med = {k: statistics.median(v) for k, v in times.items()}
sizes = sorted({k[2] for k in med})
threads = sorted({k[3] for k in med if k[3] > 0})
variants = [("fused", "block"), ("fused", "cyclic"), ("fused", "dynamic"),
            ("basic", "cyclic"), ("basic", "dynamic")]

print(f"worst relative residual: {worst_res:.2e}")
print("max relative spread (max-min)/median per config:",
      f"{max((max(v) - min(v)) / statistics.median(v) for v in times.values()):.2f}")
for n in sizes:
    ts = med[("seq", "-", n, 0)]
    print(f"\nn = {n}   sequential median {ts:.4f} s   "
          f"(min {min(times[('seq', '-', n, 0)]):.4f}, max {max(times[('seq', '-', n, 0)]):.4f})")
    print(f"{'variant':16s}" + "".join(f"{p:>16d}" for p in threads))
    for m, d in variants:
        if (m, d, n, threads[0]) not in med:
            continue
        cells = []
        for p in threads:
            t = med[(m, d, n, p)]
            cells.append(f"{t:7.4f}s {ts / t:4.2f}x")
        print(f"{m + '-' + d:16s}" + "".join(f"{c:>16s}" for c in cells))
    # back-substitution share for the fused-dynamic version
    bs = [statistics.median(bsub[("fused", "dynamic", n, p)]) for p in threads]
    print("backsub (fused-dynamic):", " ".join(f"{b*1000:.1f}ms" for b in bs),
          f"| seq {statistics.median(bsub[('seq', '-', n, 0)])*1000:.1f}ms")

# rows for the report charts
print("\nCSV speedup rows (variant,n,threads,median_time,speedup,efficiency)")
for n in sizes:
    ts = med[("seq", "-", n, 0)]
    for m, d in variants:
        for p in threads:
            if (m, d, n, p) in med:
                t = med[(m, d, n, p)]
                print(f"{m}-{d},{n},{p},{t:.4f},{ts / t:.3f},{ts / t / p:.3f}")
