"""Helix result for the slides: AB negativity and smallest canonical rate, 0 <= Jt <= 500.

Reads only the archived N=10 run (N10_results/Helix.csv, Helix_crossings.csv).
"""

import csv
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA = HERE / "N10_results"
T_END = 500.0


def load(columns):
    with (DATA / "Helix.csv").open(encoding="utf-8", newline="") as handle:
        rows = csv.DictReader(handle)
        return np.array([[float(row[c]) for c in columns] for row in rows])


def crossings():
    with (DATA / "Helix_crossings.csv").open(encoding="utf-8", newline="") as handle:
        return sorted(float(row["Time"]) for row in csv.DictReader(handle))


def main():
    data = load(["Time", "Negativity", "Rate1Active", "Rate2Active", "Rate3Active"])
    data = data[data[:, 0] <= T_END]
    t, negativity, rate = data[:, 0], data[:, 1], data[:, 2]
    rates = data[:, 2:5]
    edges = crossings() + [T_END]  # last window is open at the end of the run
    windows = list(zip(edges[0::2], edges[1::2]))

    plt.rcParams.update({
        "font.size": 13, "axes.titlesize": 14,
        "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42,
    })
    fig, (left, right) = plt.subplots(1, 2, figsize=(12.5, 4.4), layout="constrained")
    for ax in (left, right):
        ax.set_xlim(0, T_END)
        ax.set_xlabel(r"$Jt$")
        ax.grid(axis="y", alpha=0.2)
        for a, b in windows:
            ax.axvspan(a, b, color="#e8a07f", alpha=0.35, lw=0)

    left.plot(t, negativity, color="#005b85", lw=1.3)
    left.set(title=r"Edge entanglement $\mathcal{N}_{AB}(t)$", ylim=(0, None))

    for k, color in enumerate(("#713e88", "#b05f14", "#176851")):
        right.plot(t, rates[:, k], color=color, lw=0.9, label=rf"$\gamma_{k + 1}$")
    right.legend(frameon=False, loc="upper left", ncols=3, fontsize=11)
    right.axhline(0, color="0.35", ls="--", lw=0.9)
    right.set_yscale("symlog", linthresh=1e-2)
    right.set(title=r"Non-zero canonical rates $\gamma_k(t)/J$", ylim=(-20, 60))

    out = HERE / "helix_result.pdf"
    fig.savefig(out)
    print(f"wrote {out}; windows {windows}; max N {negativity.max():.6f} at "
          f"Jt={t[negativity.argmax()]:.2f}; min rate {rate.min():.4f} at Jt={t[rate.argmin()]:.2f}")


if __name__ == "__main__":
    main()
