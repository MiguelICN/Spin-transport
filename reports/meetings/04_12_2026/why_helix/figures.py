"""Generate all vector PDF figures for the why_helix report and Friday Beamer slides."""

from __future__ import annotations

import csv
import time

import matplotlib.pyplot as plt
import numpy as np

from common import (
    COLORS,
    FIGURES_DIR,
    HELIX_WINDOWS,
    PREPARATIONS,
    PREP_LABELS,
    RESULTS_DIR,
    apply_plot_style,
    conditional_spectra,
    control_kets,
)


def shade_helix_windows(ax: plt.Axes, alpha: float = 0.16) -> None:
    for lo, hi in HELIX_WINDOWS:
        ax.axvspan(lo, hi, color=COLORS["blue"], alpha=alpha, lw=0)


def make_fig_chi_coherence() -> None:
    apply_plot_style(font_size=11, title_size=12)
    fig, axes = plt.subplots(4, 2, figsize=(12.6, 6.8), sharex=True, layout="constrained")

    # Downsample 50,001 -> ~2,501 points retaining extrema by stride 10 (5,001 pts is crisp & fast in PDF)
    stride = 10

    for row_idx, name in enumerate(PREPARATIONS):
        arr = np.loadtxt(RESULTS_DIR / f"A1_{name}.csv", delimiter=",", skiprows=1)
        arr = arr[::stride]
        t = arr[:, 0]
        chi = arr[:, 1]
        cohA = arr[:, 4]
        cohB = arr[:, 5]
        purity = arr[:, 6]
        conc = arr[:, 13]
        c_ideal = arr[:, 14]

        ax_l, ax_r = axes[row_idx]
        if name == "Helix":
            shade_helix_windows(ax_l)
            shade_helix_windows(ax_r)

        ax_l.axhline(0.0, color="0.7", lw=0.7, ls=":")
        l1 = ax_l.plot(t, chi, color=COLORS["blue"], lw=1.25, label=r"$\chi(t)$ [rad]")
        ax_l.set_ylabel(f"{PREP_LABELS[name]}\n" + r"$\chi$ (rad)", fontsize=10.5)
        ax_l.grid(axis="y", alpha=0.2)

        ax_l2 = ax_l.twinx()
        ax_l2.spines["top"].set_visible(False)
        l2 = ax_l2.plot(t, c_ideal, color=COLORS["purple"], lw=0.95, ls="--", alpha=0.8, label=r"$C_{\mathrm{ideal}}=|\sin(\chi/2)|$")
        l3 = ax_l2.plot(t, conc, color=COLORS["orange"], lw=1.4, label=r"Concurrence $C(t)$")
        ax_l2.set_ylim(-0.04, 1.05)
        ax_l2.set_yticks([0.0, 0.5, 1.0])
        if row_idx == 1:
            ax_l2.set_ylabel(r"$C_{\mathrm{ideal}},\, C(t)$", fontsize=10.5)

        if row_idx == 0:
            ax_l.set_ylim(-0.15, 3.15)
            ax_l.set_title(r"Entangling phase $\chi(t)$ vs ideal & actual concurrence")
            lines = l1 + l2 + l3
            labels = [ln.get_label() for ln in lines]
            ax_l.legend(lines, labels, loc="upper left", frameon=True, framealpha=0.9, fontsize=9, ncols=3)

        ax_r.plot(t, cohA, color=COLORS["blue"], lw=1.15, label=r"$\mathrm{coh}_A$")
        ax_r.plot(t, cohB, color=COLORS["green"], lw=1.05, ls="--", label=r"$\mathrm{coh}_B$")
        ax_r.plot(t, purity, color=COLORS["orange"], lw=1.15, label=r"Purity $\mathrm{Tr}\,\rho^2$")
        ax_r.set_ylim(-0.03, 1.05)
        ax_r.set_yticks([0.0, 0.5, 1.0])
        ax_r.grid(axis="y", alpha=0.2)
        if row_idx == 0:
            ax_r.set_title(r"Single-probe coherences and purity")
            ax_r.legend(loc="upper right", frameon=True, framealpha=0.9, fontsize=9.5, ncols=3)

    axes[-1, 0].set_xlabel(r"$Jt$")
    axes[-1, 1].set_xlabel(r"$Jt$")
    axes[-1, 0].set_xlim(0, 500)
    fig.savefig(FIGURES_DIR / "fig_chi_coherence.pdf")
    plt.close(fig)


def make_fig_eigenstate_and_perturbation() -> None:
    apply_plot_style(font_size=11, title_size=12)

    # --- Figure 1: fig_eigenstate_scan.pdf (diagnostic) ---
    with (RESULTS_DIR / "A4_1_eigenstates_diagnostic.csv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    E_n = np.array([float(r["E_n"]) for r in rows])
    abs_om = np.array([float(r["abs_omega_exact_n"]) for r in rows])
    peak_neg = np.array([float(r["peak_negativity"]) for r in rows])
    birth = np.array([float(r["first_birth_time"]) if r["first_birth_time"] != "none" else np.nan for r in rows])
    is_ent = peak_neg > 1e-8
    is_deg8 = np.abs(E_n - 0.875) < 1e-8

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(6.1, 5.4), layout="constrained")

    ax1.scatter(
        abs_om[~is_ent] * 1e3,
        peak_neg[~is_ent],
        s=14,
        color="0.72",
        alpha=0.55,
        label=f"Separable ({np.sum(~is_ent)})",
        rasterized=True,
    )
    ax1.scatter(
        abs_om[is_ent & ~is_deg8] * 1e3,
        peak_neg[is_ent & ~is_deg8],
        s=22,
        color=COLORS["blue"],
        alpha=0.85,
        label=f"Entangled $H_E$ eigenstates ({np.sum(is_ent)})",
        rasterized=True,
    )
    if np.any(is_deg8):
        ax1.scatter(
            abs_om[is_deg8] * 1e3,
            peak_neg[is_deg8],
            s=42,
            marker="D",
            color=COLORS["green"],
            edgecolor="black",
            lw=0.5,
            zorder=5,
            label=r"$E=7/8$ basis states (8)",
        )
    # Mark the actual Helix ket (|omega_dressed| = 2.90e-3, peak_neg = 0.0587)
    ax1.scatter([2.8997], [0.058688], s=95, marker="*", color=COLORS["orange"], edgecolor="black", lw=0.6, zorder=6, label="Helix ket")
    ax1.set_xlabel(r"$|\omega_n|\; (\times 10^{-3} J)$")
    ax1.set_ylabel(r"Peak negativity $\mathcal{N}_{\max}$")
    ax1.set_title("All 1,024 $H_E$ eigenstates (diagnostic)")
    ax1.grid(alpha=0.2)
    ax1.legend(loc="upper right", frameon=True, framealpha=0.9, fontsize=8.8)

    ent_valid = is_ent & (abs_om > 1e-6)
    inv_om = 1.0 / np.maximum(abs_om[ent_valid], 1e-12)
    ax2.scatter(
        inv_om,
        birth[ent_valid],
        s=22,
        color=COLORS["blue"],
        alpha=0.82,
        label="Entangling eigenstates",
        rasterized=True,
    )
    deg8_ent = is_deg8 & is_ent & (abs_om > 1e-6)
    if np.any(deg8_ent):
        ax2.scatter(
            1.0 / abs_om[deg8_ent],
            birth[deg8_ent],
            s=42,
            marker="D",
            color=COLORS["green"],
            edgecolor="black",
            lw=0.5,
            zorder=5,
        )
    ax2.scatter([1.0 / 0.0028997], [278.64], s=95, marker="*", color=COLORS["orange"], edgecolor="black", lw=0.6, zorder=6, label=r"Helix ket ($|\omega_{\mathrm{dr}}|^{-1}$)")
    x_guide = np.linspace(10.0, 2000.0, 200)
    ax2.plot(x_guide, 0.8 * x_guide, color="0.4", ls="--", lw=1.0, label=r"$Jt^* = 0.8 / |\omega|$")
    ax2.set_xscale("log")
    ax2.set_xlim(15, max(2500.0, float(np.max(inv_om)) * 1.15 if np.any(ent_valid) else 2500.0))
    ax2.set_ylim(0, 515)
    ax2.set_xlabel(r"$1 / |\omega_n|\; (J^{-1})$")
    ax2.set_ylabel(r"First birth $Jt^*$")
    ax2.grid(alpha=0.2)
    ax2.legend(loc="lower right", frameon=True, framealpha=0.9, fontsize=8.8)

    fig.savefig(FIGURES_DIR / "fig_eigenstate_scan.pdf")
    plt.close(fig)

    # --- Figure 2: fig_helix_perturbation.pdf (diagnostic) ---
    with (RESULTS_DIR / "A4_2_helix_perturbation_diagnostic.csv").open(encoding="utf-8") as f:
        p_rows = list(csv.DictReader(f))

    eps_vals = [float(r["epsilon"]) for r in p_rows]
    x_pos = np.arange(len(eps_vals))
    x_labels = [r["epsilon"] for r in p_rows]
    p_neg = np.array([float(r["peak_negativity"]) for r in p_rows])
    pr_eig = np.array([float(r["PR_eigenspace"]) for r in p_rows])
    pr_can = np.array([float(r["PR"]) for r in p_rows])
    t_births = np.array([float(r["first_birth_refined"]) if r["first_birth_refined"] != "none" else np.nan for r in p_rows])
    w_0875 = np.array([float(r["weight_E_0p875"]) for r in p_rows])

    fig, (bx1, bx2) = plt.subplots(2, 1, figsize=(6.1, 5.4), sharex=True, layout="constrained")

    l_neg = bx1.plot(x_pos, p_neg, "-o", color=COLORS["blue"], lw=1.8, ms=6, label=r"Peak negativity $\mathcal{N}_{\max}$")
    bx1.axhline(0.0, color="0.6", ls=":", lw=0.8)
    bx1.set_ylabel(r"Peak negativity $\mathcal{N}_{\max}$", color=COLORS["blue"])
    bx1.set_title(r"Helix + Gaussian perturbation $\psi \propto \psi_{\mathrm{hel}} + \varepsilon\xi$ (diagnostic)")
    bx1.grid(axis="y", alpha=0.2)

    bx1_r = bx1.twinx()
    bx1_r.spines["top"].set_visible(False)
    l_pr = bx1_r.plot(x_pos, pr_can, "--s", color=COLORS["purple"], lw=1.4, ms=5, label="PR (canonical)")
    bx1_r.set_yscale("log")
    bx1_r.set_ylabel("Participation ratio PR", color=COLORS["purple"])
    lns = l_neg + l_pr
    bx1.legend(lns, [l.get_label() for l in lns], loc="center right", frameon=True, framealpha=0.9, fontsize=9)

    valid_b = ~np.isnan(t_births)
    l_tb = bx2.plot(x_pos[valid_b], t_births[valid_b], "-o", color=COLORS["orange"], lw=1.8, ms=6, label=r"First birth $Jt^*$")
    for xp, nv in zip(x_pos[~valid_b], eps_vals):
        if np.isnan(t_births[xp]):
            bx2.annotate("no birth\n($\\leq 500$)", xy=(xp, 272), ha="center", fontsize=8.8, color=COLORS["red"])
    bx2.set_ylabel(r"First birth $Jt^*$", color=COLORS["orange"])
    bx2.set_ylim(255, 365)
    bx2.grid(axis="y", alpha=0.2)

    bx2_r = bx2.twinx()
    bx2_r.spines["top"].set_visible(False)
    l_wt = bx2_r.plot(x_pos, w_0875, ":^", color=COLORS["green"], lw=1.5, ms=5.5, label=r"Weight in $E=7/8$")
    bx2_r.set_ylim(-0.02, 1.14)
    bx2_r.set_ylabel(r"Weight in $E=7/8$", color=COLORS["green"])
    lns2 = l_tb + l_wt
    bx2.legend(lns2, [l.get_label() for l in lns2], loc="center left", frameon=True, framealpha=0.92, fontsize=9)

    bx2.set_xticks(x_pos)
    bx2.set_xticklabels(x_labels)
    bx2.set_xlabel(r"Perturbation amplitude $\varepsilon$ ($\|\xi\|=1$, seed 12345)")

    fig.savefig(FIGURES_DIR / "fig_helix_perturbation.pdf")
    plt.close(fig)


def make_fig_global() -> None:
    apply_plot_style(font_size=11, title_size=12)

    # Fine early-time signal_N on [0, 30] for crisp light-cone curve
    kets = control_kets()
    spectra, sigma_z = conditional_spectra()
    szN = 0.5 * sigma_z[:, -1]
    t_early = np.linspace(0.0, 30.0, 601)

    early_sig = {}
    for name in ("Helix", "RandomProduct"):
        ket = kets[name]
        weights = [vecs.conj().T @ ket for _, vecs in spectra]
        branches = np.stack(
            [(np.exp(-1j * t_early[:, None] * evals) * w) @ vecs.T for (evals, vecs), w in zip(spectra, weights)],
            axis=1,
        )
        exp_szN = (np.abs(branches) ** 2) @ szN
        early_sig[name] = np.abs(0.5 * ((exp_szN[:, 0] + exp_szN[:, 1]) - (exp_szN[:, 2] + exp_szN[:, 3])))

    a2_hel = np.loadtxt(RESULTS_DIR / "A2_Helix.csv", delimiter=",", skiprows=1)
    a2_rp = np.loadtxt(RESULTS_DIR / "A2_RandomProduct.csv", delimiter=",", skiprows=1)
    a1_hel = np.loadtxt(RESULTS_DIR / "A1_Helix.csv", delimiter=",", skiprows=1)[::50]
    a1_rp = np.loadtxt(RESULTS_DIR / "A1_RandomProduct.csv", delimiter=",", skiprows=1)[::50]

    fig, axes = plt.subplots(2, 2, figsize=(12.4, 5.8), layout="constrained")
    ax_lc, ax_neg = axes[0]
    ax_mi, ax_cond = axes[1]

    # (a) Light cone signal_N
    ax_lc.semilogy(t_early, np.maximum(early_sig["Helix"], 1e-16), color=COLORS["blue"], lw=1.6, label="Helix")
    ax_lc.semilogy(t_early, np.maximum(early_sig["RandomProduct"], 1e-16), color=COLORS["orange"], lw=1.4, ls="--", label="Random product")
    ax_lc.axhline(1e-6, color="0.45", ls=":", lw=0.9, label=r"Thresholds $10^{-6},\,10^{-3}$")
    ax_lc.axhline(1e-3, color="0.45", ls=":", lw=0.9)
    ax_lc.set_xlim(0, 30)
    ax_lc.set_ylim(1e-12, 1e-1)
    ax_lc.set_xlabel(r"$Jt$ (early-time light cone)")
    ax_lc.set_ylabel(r"$|\mathrm{signal}_N(t)|$")
    ax_lc.set_title(r"Far-end response at site $N=10$ to probe $A$")
    ax_lc.grid(alpha=0.2)
    ax_lc.legend(loc="lower right", frameon=True, framealpha=0.9)

    # (b) Probe-bulk negativity neg_AE, neg_BE vs 5 * neg_AB
    shade_helix_windows(ax_neg)
    ax_neg.plot(a2_hel[:, 0], a2_hel[:, 2], color=COLORS["blue"], lw=1.25, label=r"Helix $\mathcal{N}_{A|E}=\mathcal{N}_{B|E}$")
    ax_neg.plot(a2_rp[:, 0], a2_rp[:, 2], color=COLORS["orange"], lw=1.1, ls="--", label=r"Random prod. $\mathcal{N}_{A|E}$")
    ax_neg.plot(a2_hel[:, 0], 5.0 * a2_hel[:, 1], color=COLORS["purple"], lw=1.5, label=r"Helix $5\times \mathcal{N}_{A|B}$")
    ax_neg.set_xlim(0, 500)
    ax_neg.set_ylim(-0.02, 0.52)
    ax_neg.set_xlabel(r"$Jt$")
    ax_neg.set_ylabel("Negativity")
    ax_neg.set_title(r"Monogamy: probe–bulk $\mathcal{N}_{A|E}$ vs probe–probe $\mathcal{N}_{A|B}$")
    ax_neg.grid(axis="y", alpha=0.2)
    ax_neg.legend(loc="lower right", frameon=True, framealpha=0.9, fontsize=9)

    # (c) Mutual information I_AB
    shade_helix_windows(ax_mi)
    ax_mi.plot(a1_hel[:, 0], a1_hel[:, 10], color=COLORS["blue"], lw=1.35, label="Helix")
    ax_mi.plot(a1_rp[:, 0], a1_rp[:, 10], color=COLORS["orange"], lw=1.15, ls="--", label="Random product")
    ax_mi.set_xlim(0, 500)
    ax_mi.set_ylim(-0.02, 0.78)
    ax_mi.set_xlabel(r"$Jt$")
    ax_mi.set_ylabel(r"$I(A:B)$ (bits)")
    ax_mi.set_title(r"Probe–probe mutual information $I(A:B)$")
    ax_mi.grid(axis="y", alpha=0.2)
    ax_mi.legend(loc="upper left", frameon=True, framealpha=0.9)

    # (d) Conditional entropy S(A|B) = S_AB - S_B
    shade_helix_windows(ax_cond)
    ax_cond.axhline(0.0, color="0.4", ls=":", lw=0.9)
    ax_cond.plot(a1_hel[:, 0], a1_hel[:, 11], color=COLORS["blue"], lw=1.35, label="Helix")
    ax_cond.plot(a1_rp[:, 0], a1_rp[:, 11], color=COLORS["orange"], lw=1.15, ls="--", label="Random product")
    ax_cond.set_xlim(0, 500)
    ax_cond.set_ylim(-0.05, 1.05)
    ax_cond.set_xlabel(r"$Jt$")
    ax_cond.set_ylabel(r"$S(A|B) = S_{AB} - S_B$ (bits)")
    ax_cond.set_title(r"Conditional von Neumann entropy $S(A|B)$")
    ax_cond.grid(axis="y", alpha=0.2)
    ax_cond.legend(loc="lower right", frameon=True, framealpha=0.9)

    fig.savefig(FIGURES_DIR / "fig_global.pdf")
    plt.close(fig)


def make_fig_toy_models() -> None:
    apply_plot_style(font_size=11, title_size=12)

    # Load B2 trajectories and B1 separability boundary
    b2 = np.loadtxt(RESULTS_DIR / "B2_two_site_trajectories.csv", delimiter=",", skiprows=1)
    # Columns: Time(0), Singlet ana(1)/num(2), Triplet ana(3)/num(4), Neel ana(5)/num(6), Pol ana(7)/num(8), Prod ana(9)/num(10)
    t = b2[:, 0]
    m500 = t <= 700.0
    t_v = t[m500]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 4.9), gridspec_kw={"width_ratios": [1.35, 1.0]}, layout="constrained")

    # Analytic curves (lines) + sparse numeric markers (every 45th sample)
    mk = slice(0, len(t_v), 50)
    ax1.axhline(0.0, color="0.45", ls=":", lw=0.9)
    ax1.plot(t_v, b2[m500, 1], color=COLORS["blue"], lw=1.7, label=r"(i) Singlet $|S\rangle$ / $|T_0\rangle$ (analytic)")
    ax1.plot(t_v[mk], b2[m500, 2][mk], "o", mfc="none", mec=COLORS["blue"], ms=5.5, mew=1.1, label=r"(i) Numeric $H_a$")

    ax1.plot(t_v, b2[m500, 9], color=COLORS["purple"], lw=1.35, label=r"(iv) Generic product (analytic)")
    ax1.plot(t_v[mk], b2[m500, 10][mk], "s", mfc="none", mec=COLORS["purple"], ms=4.8, mew=1.0, label=r"(iv) Numeric $H_a$")

    ax1.plot(t_v, b2[m500, 5], color=COLORS["green"], lw=1.4, ls="--", label=r"(ii) Néel $|\uparrow\downarrow\rangle$ ($\lambda_{\min}\equiv 0$)")
    ax1.plot(t_v, b2[m500, 7], color=COLORS["orange"], lw=1.2, ls="-.", label=r"(iii) Polarized $|\uparrow\uparrow\rangle$ ($\lambda_{\min}\equiv 0$)")
    ax1.plot(t_v[mk], b2[m500, 6][mk], "^", mfc="none", mec=COLORS["green"], ms=4.8, mew=1.0)

    ax1.axvline(629.9, color=COLORS["blue"], ls=":", lw=0.9, alpha=0.65)
    ax1.annotate(r"$t_{\mathrm{peak}} = \pi/\omega \approx 630/J$", xy=(629.9, -0.492), xytext=(395, -0.32), fontsize=9.2, color=COLORS["blue"], arrowprops=dict(arrowstyle="->", color=COLORS["blue"], lw=0.85))

    ax1.set_xlim(0, 700)
    ax1.set_ylim(-0.53, 0.05)
    ax1.set_xlabel(r"$Jt$ ($N=2$ XXZ bulk, $J=1,\,\Delta=1/2,\,g=0.1$)")
    ax1.set_ylabel(r"$\lambda_{\min}(\rho_{AB}^{T_B})$")
    ax1.set_title("Two-site XXZ bulk: closed-form vs numerical evolution")
    ax1.grid(axis="y", alpha=0.2)
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=8.8)

    # Panel 2: B1 exact separability boundary theta_c(p) + Helix trajectory overlay
    b1_rows = []
    with (RESULTS_DIR / "B1_separability_boundary.csv").open(encoding="utf-8") as f:
        for row in csv.DictReader(f):
            b1_rows.append(row)
    p_vals = np.array([float(r["p"]) for r in b1_rows])
    th_r1 = np.array([float(r["theta_c_r1"]) if r["theta_c_r1"] != "" else np.nan for r in b1_rows])
    th_R70 = np.array([float(r["theta_c_R0p70"]) if r["theta_c_R0p70"] != "" else np.nan for r in b1_rows])
    th_R85 = np.array([float(r["theta_c_R0p85"]) if r["theta_c_R0p85"] != "" else np.nan for r in b1_rows])

    ax2.plot(p_vals, th_r1, color=COLORS["red"], lw=1.8, label=r"Uncorrelated $r=1$ ($R=p^2$)")
    ax2.axvline(np.sqrt(2.0) - 1.0, color=COLORS["red"], ls=":", lw=1.0, alpha=0.75)
    ax2.annotate(r"$p_c=\sqrt{2}-1$", xy=(0.4142, 2.85), xytext=(0.46, 2.85), fontsize=9, color=COLORS["red"])
    ax2.plot(p_vals, th_R70, color=COLORS["blue"], lw=1.6, ls="--", label=r"Correlated $R=pqr=0.70$")
    ax2.plot(p_vals, th_R85, color=COLORS["green"], lw=1.5, ls="-.", label=r"Correlated $R=pqr=0.85$")

    # Overlay Helix at first birth Jt=278.64 and peak Jt=298.23
    ax2.scatter([0.2743, 0.3112], [2.3294, 2.411], s=55, marker="*", color=COLORS["orange"], edgecolor="black", lw=0.6, zorder=6, label=r"Helix ($Jt=278.6,\,298.2$)")

    ax2.set_xlim(0.0, 1.02)
    ax2.set_ylim(0.0, np.pi + 0.12)
    ax2.set_yticks([0, np.pi / 4, np.pi / 2, 3 * np.pi / 4, np.pi])
    ax2.set_yticklabels([r"$0$", r"$\pi/4$", r"$\pi/2$", r"$3\pi/4$", r"$\pi$"])
    ax2.set_xlabel(r"Single-probe coherence $p = q$")
    ax2.set_ylabel(r"Critical entangling phase $\theta_c$ (rad)")
    ax2.set_title(r"B1 separability boundary $\theta_c(p,q,r)$")
    ax2.grid(alpha=0.2)
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=8.8)

    fig.savefig(FIGURES_DIR / "fig_toy_two_site.pdf")
    plt.close(fig)


def main() -> None:
    t0 = time.perf_counter()
    make_fig_chi_coherence()
    make_fig_eigenstate_and_perturbation()
    make_fig_global()
    make_fig_toy_models()
    print(f"Generated all 5 PDF figures in {time.perf_counter()-t0:.2f}s:")
    for pdf in sorted(FIGURES_DIR.glob("*.pdf")):
        print(f"  {pdf.name} ({pdf.stat().st_size} bytes)")


if __name__ == "__main__":
    main()
