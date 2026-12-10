"""Plots results/meeting.csv to results/meeting_{N,snp,err,D}.png (run from the repo root)."""
import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

rows = list(csv.DictReader(open("results/meeting.csv")))
labels = {"N": "N (reference length)", "snp": "SNP ratio", "err": "error rate", "D": "D (error 1%)"}
metrics = [("seconds", "time (s)"), ("accuracy", "accuracy"), ("snp_recall", "SNP recall"),
           ("snp_precision", "SNP precision")]
for var, xl in labels.items():
    fig, axes = plt.subplots(1, 4, figsize=(17, 3.6))
    for tool, style in [("ssake", "o-"), ("greedy_overlap", "s--")]:
        pts = sorted((r for r in rows if r["variable"] == var and r["tool"] == tool),
                     key=lambda r: float(r["value"]))
        x = [float(r["value"]) for r in pts]
        for ax, (key, yl) in zip(axes, metrics):
            ax.plot(x, [float(r[key]) for r in pts], style, label=tool)
            ax.set_xlabel(xl)
            ax.set_ylabel(yl)
    axes[0].set_yscale("log")
    for ax in axes[1:]:
        ax.set_ylim(-0.02, 1.05)
    axes[1].set_ylim(0.95, 1.005)
    axes[0].legend()
    fig.tight_layout()
    fig.savefig(f"results/meeting_{var}.png", dpi=110)
