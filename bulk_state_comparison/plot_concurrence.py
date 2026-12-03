"""Wootters concurrence ingredients for the four bulk preparations, 0 <= Jt <= 500.

rho_AB = Gamma/4 from the archived CSVs; rho_tilde = (sy x sy) rho* (sy x sy);
r_1 >= ... >= r_4 are square roots of eig(rho rho_tilde); C = max(0, r1 - r2 - r3 - r4).
"""

import csv
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
DATA = HERE / "N10_results"
PAIRS = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
NAMES = ["00_01", "00_10", "00_11", "01_10", "01_11", "10_11"]
PREPS = [("Helix", "Helix"), ("RandomProduct", "Fixed random product"),
         ("PolarizedZ", r"Polarized along $+z$"), ("NeelZ", r"N\'eel along $z$".replace("\\'e", "é"))]
SY = np.array([[0, -1j], [1j, 0]])
YY = np.kron(SY, SY)


def load(name):
    cols = ["Time", "Negativity"] + [f"{c}Gamma_{p}" for c in ("Re", "Im") for p in NAMES]
    with (DATA / f"{name}.csv").open(encoding="utf-8", newline="") as handle:
        d = np.array([[float(r[c]) for c in cols] for r in csv.DictReader(handle)])
    return d[:, 0], d[:, 1], d[:, 2:8] + 1j * d[:, 8:14]


def roots(overlaps):
    rho = np.tile(np.eye(4, dtype=complex) / 4, (len(overlaps), 1, 1))
    for k, (a, b) in enumerate(PAIRS):
        rho[:, a, b] = overlaps[:, k] / 4
        rho[:, b, a] = np.conj(overlaps[:, k]) / 4
    tilde = YY @ rho.conj() @ YY
    ev = np.linalg.eigvals(rho @ tilde).real.clip(min=0)
    return -np.sort(-np.sqrt(ev), axis=1)


def main():
    plt.rcParams.update({"font.size": 12, "axes.spines.top": False,
                         "axes.spines.right": False, "pdf.fonttype": 42})
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 6.2), sharex=True, sharey=True,
                             layout="constrained")
    for ax, (name, label) in zip(axes.ravel(), PREPS):
        t, neg, g = load(name)
        r = roots(g)
        r1, rest = r[:, 0], r[:, 1:].sum(axis=1)
        conc = np.maximum(0, r1 - rest)
        ax.fill_between(t, rest, r1, where=r1 > rest, color="#e8a07f", alpha=0.6, lw=0,
                        label=r"$C>0$")
        ax.plot(t, r1, color="#005b85", lw=1.1, label=r"$r_1$")
        ax.plot(t, rest, color="#b05f14", lw=1.1, label=r"$r_2+r_3+r_4$")
        ax.set(title=label, xlim=(0, 500), ylim=(0, None))
        ax.grid(axis="y", alpha=0.2)
        # consistency with the archived negativity
        mismatch = np.mean((conc > 1e-8) != (neg > 1e-8))
        print(f"{name}: max C={conc.max():.6f} at Jt={t[conc.argmax()]:.2f}; "
              f"min(rest-r1)={np.min(rest - r1):.3e}; sign mismatch vs negativity {mismatch:.2e}")
    for ax in axes[1]:
        ax.set_xlabel(r"$Jt$")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="outside upper center", ncols=3, frameon=False)
    fig.savefig(HERE / "concurrence_roots.pdf")


if __name__ == "__main__":
    main()
