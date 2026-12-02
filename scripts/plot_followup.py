"""Plots data/runC.json to data/meeting_N.png and data/meeting_snp.png (run from the repo root)."""
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

rows = json.load(open("data/runC.json"))
for var, xl in [("N", "N (reference length)"), ("snp", "SNP ratio")]:
    R = [r for r in rows if r["variable"] == var]
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
    for t, m in [("ssake", "o-"), ("greedy_overlap", "s--")]:
        s = sorted([r for r in R if r["tool"] == t], key=lambda r: float(r["value"]))
        x = [float(r["value"]) for r in s]
        for a, k, yl in zip(ax, ["seconds", "snp_recall", "accuracy"], ["time (s)", "SNP recall", "accuracy"]):
            a.plot(x, [float(r[k]) for r in s], m, label=t)
            a.set_xlabel(xl)
            a.set_ylabel(yl)
    ax[0].legend()
    if var == "N":
        ax[0].set_yscale("log")
    fig.tight_layout()
    fig.savefig(f"data/meeting_{var}.png", dpi=110)
