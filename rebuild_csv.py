"""Rebuilds results/results.csv from the RESULT lines of results/bench.log
(round index = order of appearance of each configuration)."""
from collections import Counter

seen = Counter()
rows = ["mode,dist,n,threads,rep,total,elim,backsub,relres,maxerr"]
with open("results/bench.log") as f:
    for line in f:
        if not line.startswith("RESULT,"):
            continue
        fields = line.strip().split(",")[1:]
        key = tuple(fields[:4])
        fields[4] = str(seen[key])
        seen[key] += 1
        rows.append(",".join(fields))
with open("results/results.csv", "w") as f:
    f.write("\n".join(rows) + "\n")
print(len(rows) - 1, "rows")
