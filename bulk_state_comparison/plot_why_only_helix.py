"""Generate the three-panel diagnostic figure explaining why only the helix
entangles among the four preparations on 0 <= Jt <= 500.
"""

import argparse
import re
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from plot_control_dynamics import (
    DELTA,
    G,
    HERE,
    J,
    N,
    PHI,
    conditional_spectra,
    control_kets,
    load_run,
)


def build_bulk_and_ops():
    basis = np.arange(2**N)
    masks = 1 << np.arange(N - 1, -1, -1)
    sigma_z = 1.0 - 2.0 * ((basis[:, None] & masks) != 0)
    bulk = np.diag(
        J * DELTA / 4 * np.sum(sigma_z[:, :-1] * sigma_z[:, 1:], axis=1)
    ).astype(complex)
    for j in range(N - 1):
        flips = basis[sigma_z[:, j] != sigma_z[:, j + 1]]
        bulk[flips ^ (masks[j] | masks[j + 1]), flips] += J / 2
    bulk[basis ^ masks[0], basis] += J / 4
    bulk[basis ^ masks[-1], basis] += (J / 4) * np.exp(1j * PHI * sigma_z[:, -1])
    sz1 = 0.5 * sigma_z[:, 0]
    szN = 0.5 * sigma_z[:, -1]
    return bulk, sz1, szN


def negativity_from_spectra(ket, spectra, times, batch_size=2000):
    weights = [vecs.conj().T @ ket for _, vecs in spectra]
    neg = np.empty(len(times))
    for start in range(0, len(times), batch_size):
        bt = times[start : start + batch_size]
        branches = np.stack(
            [
                (np.exp(-1j * bt[:, None] * evals) * w) @ vecs.T
                for (evals, vecs), w in zip(spectra, weights)
            ],
            axis=1,
        )
        gamma = branches @ branches.conj().transpose(0, 2, 1)
        rho_pt = (
            (gamma / 4.0)
            .reshape(-1, 2, 2, 2, 2)
            .transpose(0, 1, 4, 3, 2)
            .reshape(-1, 4, 4)
        )
        lmin = np.linalg.eigvalsh(rho_pt)[:, 0]
        neg[start : start + batch_size] = np.maximum(0.0, -lmin)
    return neg


def negativity_top_k_dressed(ket, spectra, times, k=8):
    branches = []
    for evals, vecs in spectra:
        c = vecs.conj().T @ ket
        keep = np.argsort(np.abs(c))[-k:]
        b = (np.exp(-1j * times[:, None] * evals[keep]) * c[keep]) @ vecs[:, keep].T
        branches.append(b)
    branches = np.stack(branches, axis=1)
    gamma = branches @ branches.conj().transpose(0, 2, 1)
    for d_i in range(4):
        gamma[:, d_i, d_i] = 1.0
    rho_pt = (
        (gamma / 4.0)
        .reshape(-1, 2, 2, 2, 2)
        .transpose(0, 1, 4, 3, 2)
        .reshape(-1, 4, 4)
    )
    lmin = np.linalg.eigvalsh(rho_pt)[:, 0]
    return np.maximum(0.0, -lmin)


def load_spin_cur_max():
    source = (HERE.parent / "xxz_helix_states" / "XXZ_Phantom_edge_dynamics.m").read_text()
    block = source.split('10-><|"Phi"->', 1)[1]
    ket_text = block.split('"UploadedSpinCurMax"->{', 1)[1].split("}", 1)[0]
    scm = np.array(
        [
            complex(*map(float, re.findall(r"\(([^)]+)\)", entry.replace("*^", "e"))))
            for entry in ket_text.split(",")
        ]
    )
    return scm / np.linalg.norm(scm)


def family2_minus_helix():
    angles = -np.arange(1, N + 1) * (np.pi / 3)
    ket = np.array([1.0 + 0j])
    for theta in angles:
        ket = np.kron(ket, [1.0 / np.sqrt(2), np.exp(1j * theta) / np.sqrt(2)])
    return ket


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path, default=HERE / "why_only_helix.pdf")
    args = parser.parse_args()

    bulk, sz1, szN = build_bulk_and_ops()
    evals_E, evecs_E = np.linalg.eigh(bulk)
    spectra, _ = conditional_spectra()
    kets = control_kets()
    helix = kets["Helix"]
    scm = load_spin_cur_max()
    helix_f2 = family2_minus_helix()
    ground = evecs_E[:, 0]

    # Exact archived helix curve on [0, 500] and dense plotting grid (dt = 0.1)
    helix_data, _, _ = load_run("Helix")
    t500_full = helix_data[:, 0]
    neg_helix_full = np.maximum(0.0, -helix_data[:, 3])
    t500 = t500_full[::10]
    neg_helix_500 = neg_helix_full[::10]

    # Schrieffer-Wolff inside the E = 7/8 octet D
    deg_idx = np.where(np.abs(evals_E - 0.875) < 1e-10)[0]
    outside = np.abs(evals_E - 0.875) >= 1e-10
    P_D = evecs_E[:, deg_idx]
    P_Q = evecs_E[:, outside]
    denom_Q = 0.875 - evals_E[outside]
    c_D = P_D.conj().T @ helix

    fields_1d = [(G / 2) * (a * sz1 + b * szN) for a, b in [(1, 1), (1, -1), (-1, 1), (-1, -1)]]
    W_list = [P_D.conj().T @ (f[:, None] * P_D) for f in fields_1d]
    K_list = []
    for f in fields_1d:
        V_QD = P_Q.conj().T @ (f[:, None] * P_D)
        K_a = V_QD.conj().T @ (V_QD / denom_Q[:, None])
        K_list.append(0.5 * (K_a + K_a.conj().T))

    spec_sw1 = [np.linalg.eigh(W) for W in W_list]
    spec_sw2 = [np.linalg.eigh(W + K) for W, K in zip(W_list, K_list)]
    neg_sw1 = negativity_from_spectra(c_D, spec_sw1, t500)
    neg_sw2 = negativity_from_spectra(c_D, spec_sw2, t500)
    neg_top8 = negativity_top_k_dressed(helix, spectra, t500, k=8)

    first_nz_top8 = t500[np.where(neg_top8 > 1e-8)[0][0]]
    print(f"Top-8 dressed all 4 branches: first birth ~ {first_nz_top8:.1f}, peak = {np.max(neg_top8):.5f} at Jt = {t500[np.argmax(neg_top8)]:.1f}")

    neg_gs_500 = negativity_from_spectra(ground, spectra, t500)
    neg_f2_500 = negativity_from_spectra(helix_f2, spectra, t500)

    # Extended window [0, 3000] with dt = 0.5
    t3k = np.linspace(0.0, 3000.0, 6001)
    neg_scm_3k = negativity_from_spectra(scm, spectra, t3k)
    neg_helix_3k = negativity_from_spectra(helix, spectra, t3k)
    neg_neel_3k = negativity_from_spectra(kets["NeelZ"], spectra, t3k)

    plt.rcParams.update(
        {
            "font.size": 11.5,
            "axes.titlesize": 12.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
        }
    )
    fig, axes = plt.subplots(1, 3, figsize=(13.8, 3.95), layout="constrained")

    # Panel (a): Subspace mechanism on [0, 500]
    ax = axes[0]
    ax.plot(t500, neg_sw2, ls="-.", lw=1.25, color="#713e88", label=r"2nd-order SW ($W_a + K_a$)")
    ax.plot(t500, neg_helix_500, lw=1.6, color="#005b85", label=r"Exact helix $|\Psi_1^+\rangle$")
    ax.plot(t500, neg_top8, ls="--", lw=1.35, color="#b05f14", label="8 dressed states / branch")
    ax.plot(t500, neg_sw1, ls=":", lw=1.75, color="#176851", label=r"1st-order SW ($W_a$ only)")
    ax.set(
        title=r"Mechanism inside $E=7/8$ octet",
        xlabel=r"$Jt$",
        ylabel=r"Probe negativity $\mathcal{N}$",
        xlim=(0, 500),
        ylim=(-0.004, 0.095),
    )
    ax.grid(axis="y", alpha=0.22)
    ax.legend(frameon=False, fontsize=9.0, loc="upper left")

    # Panel (b): Eigenstates vs non-eigenstate controls on [0, 500]
    ax = axes[1]
    ax.plot(t500, neg_gs_500, lw=1.35, color="#713e88", label=r"$H_E$ ground state ($d=1$)")
    ax.plot(t500, neg_f2_500, lw=1.35, color="#176851", label=r"Helix $|\Psi_2^-\rangle$ ($E=11/8$)")
    ax.plot(t500, neg_helix_500, lw=1.5, color="#005b85", label=r"Helix $|\Psi_1^+\rangle$ ($E=7/8$)")
    ax.plot([0, 500], [0, 0], ls="--", lw=1.4, color="#b05f14", label="3 non-eigenstate controls")
    ax.set(
        title=r"Eigenstates vs. controls ($Jt\leq 500$)",
        xlabel=r"$Jt$",
        xlim=(0, 500),
        ylim=(-0.004, 0.095),
    )
    ax.grid(axis="y", alpha=0.22)
    ax.legend(frameon=False, fontsize=9.2, loc="upper left")

    # Panel (c): Extended time window [0, 3000]
    ax = axes[2]
    ax.plot(t3k, neg_scm_3k, lw=1.25, color="#713e88", label=r"SpinCurMax ($E=7/8$ octet)")
    ax.plot(t3k, neg_helix_3k, lw=1.1, color="#005b85", alpha=0.85, label=r"Helix $|\Psi_1^+\rangle$")
    ax.plot(t3k, neg_neel_3k, lw=1.35, color="#b05f14", label="Néel-$z$ control")
    ax.plot([0, 3000], [0, 0], ls=":", lw=1.45, color="0.35", label=r"Polarized $+z$ & random prod.")
    ax.axvline(500, color="0.45", ls="--", lw=0.95)
    ax.set(
        title=r"Extended window ($Jt\leq 3000$)",
        xlabel=r"$Jt$",
        xlim=(0, 3000),
        ylim=(-0.008, 0.235),
    )
    ax.grid(axis="y", alpha=0.22)
    ax.legend(frameon=False, fontsize=9.0, loc="upper left")

    fig.savefig(args.out, dpi=220)
    plt.close(fig)
    print(f"Saved {args.out}")


if __name__ == "__main__":
    main()
