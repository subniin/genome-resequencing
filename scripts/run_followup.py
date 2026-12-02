"""2nd-meeting follow-up: N sweep and SNP-ratio sweep.
Base: L=100, coverage 10, o=50, D=2, no sequencing errors, no repeats.
Run from the repo root: python -u scripts/run_followup.py. Writes data/runC.json.
"""
import json

import run_experiments as R

R.build_tools()
L = 100
TOOLS = ["ssake", "greedy_overlap"]
rows = []
for N in [10000, 20000, 50000, 100000]:
    for t in TOOLS:
        rows.append(R.run_case("C", "N", N, t, N, L, 10, round(N * 0.001), 50, D=2, err=0.0))
for ratio in [0.001, 0.002, 0.005, 0.01, 0.02]:
    for t in TOOLS:
        rows.append(R.run_case("C", "snp", ratio, t, 100000, L, 10, round(100000 * ratio), 50, D=2, err=0.0))
json.dump(rows, open("data/runC.json", "w"))
print("DONE")
