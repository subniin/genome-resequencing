"""Current baseline experiments (2nd meeting): N=100000, M=10000, L=100, coverage 10,
SNP 0.1%, o=50, D=2, no repeats. One variable changes at a time: N, SNP ratio,
sequencing error rate, D (at error 1%). The SNP sweep is repeated with seeds 2 and 3.

Run from the repo root: python -u scripts/run_followup.py   (writes results/meeting.csv)
"""
import csv
import os

import run_experiments as R

N, L, COV, O = 100000, 100, 10, 50
TOOLS = ["ssake", "greedy_overlap"]
rows = []


def run(variable, value, tool, n=N, ratio=0.001, D=2, err=0.0):
    rows.append(R.run_case("meeting", variable, value, tool, n, L, COV, round(n * ratio), O, D=D, err=err))


R.build_tools()
for t in TOOLS:
    for n in [10000, 20000, 50000, 100000]:
        run("N", n, t, n=n)
    for ratio in [0.001, 0.002, 0.005, 0.01, 0.02]:
        run("snp", ratio, t, ratio=ratio)
    for err in [0, 0.005, 0.01, 0.02]:
        run("err", err, t, err=err)
    for d in [0, 1, 2, 3]:
        run("D", d, t, D=d, err=0.01)
for seed in [2, 3]:
    R.SEED = seed
    for ratio in [0.001, 0.002, 0.005, 0.01, 0.02]:
        run(f"snp_seed{seed}", ratio, "ssake", ratio=ratio)

os.makedirs(R.RESULTS, exist_ok=True)
with open(os.path.join(R.RESULTS, "meeting.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=R.COLUMNS, extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)
print("DONE")
