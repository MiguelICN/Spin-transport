"""Stage S4 (Plan v2): Generate all per-state, small-multiples grid, waterfall, and scatter PDFs."""

from __future__ import annotations

import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["NUMEXPR_MAX_THREADS"] = "1"

import argparse
import csv
import json
import re
import time

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec

from v2_common import (
    BRANCHES,
    COLORS,
    CONTROL_META,
    FIGURES_DIR,
    N,
    PAIRS,
    RESULTS_DIR,
    V1_RESULTS_DIR,
    apply_plot_style,
    bond_entanglement_entropies,
    control_kets,
)

HEATMAP_STRIDE = 10  # Drawing-only downsample on [0, 500] (5,001 columns)


def parse_windows(win_str: str) -> list[tuple[float, float]]:
    if not win_str or win_str == "[]":
        return []
    matches = re.findall(r"\[([0-9.+eE-]+),\s*([0-9.+eE-]+)\]", win_str)
    return [(float(a), float(b)) for a, b in matches]


def verify_card_consistency(s1_row: dict, s3_row: dict) -> None:
    """Assert that every state card field matches S1_selected_states.csv exactly."""
    assert s1_row["label"] == s3_row["label"]
    assert s1_row["set"] == s3_row["set"]
    assert abs(float(s1_row["E"]) - float(s3_row["E"])) < 1e-12
    assert int(s1_row["d_k"]) == int(s3_row["d_k"])
    assert abs(float(s1_row["S_max"]) - float(s3_row["S_max"])) < 1e-12
    assert abs(float(s1_row["overlap_with_helix"]) - float(s3_row["overlap_with_helix"])) < 1e-12
    if s1_row["label"] == "A0":
        assert "Family 1" in s1_row["card_description"] and "η=+1" in s1_row["card_description"]
    if s1_row["label"] == "B0":
        assert "Family 2" in s1_row["card_description"] and "η=−1" in s1_row["card_description"]


def plot_single_state_v2(
    label: str,
    s1_row: dict,
    s3_row: dict,
    npz_data: dict,
    ppt_ylim: tuple[float, float],
    rate_ylim: tuple[float, float],
) -> dict:
    verify_card_consistency(s1_row, s3_row)
    apply_plot_style(font_size=11, title_size=12)

    t = npz_data["Time"]
    ov = npz_data["overlaps"]
    bulk_ret = npz_data["BulkReturn"]
    full_ret = npz_data["FullReturn"]
    mz = npz_data["Mz"]
    min_ppt = npz_data["MinPPT"]
    rates = npz_data["Rates"]
    gamma1 = np.minimum(rates[:, 0], 0.0)

    max_abs_mz = float(np.max(np.abs(mz)))
    need_expanded = max_abs_mz < 0.05

    fig = plt.figure(figsize=(14.2, 6.6))
    gs = GridSpec(2, 3, figure=fig, hspace=0.36, wspace=0.26, left=0.055, right=0.98, top=0.92, bottom=0.11)

    mz_draw = mz[::HEATMAP_STRIDE]
    t_draw = t[::HEATMAP_STRIDE]
    dt_draw = float(t_draw[1] - t_draw[0]) if len(t_draw) > 1 else 0.1
    extent = (float(t_draw[0]) - 0.5 * dt_draw, float(t_draw[-1]) + 0.5 * dt_draw, 0.5, N + 0.5)

    if not need_expanded:
        ax_mz = fig.add_subplot(gs[0, 0])
        im = ax_mz.imshow(
            mz_draw.T,
            extent=extent,
            origin="lower",
            aspect="auto",
            cmap="RdBu_r",
            vmin=-1.0,
            vmax=1.0,
            interpolation="nearest",
            rasterized=True,
        )
        ax_mz.set(title=r"Bulk magnetization $2\langle S_j^z\rangle$", xlabel=r"$Jt$", ylabel="Site $j$", xlim=(0, 500))
        ax_mz.set_yticks([1, 3, 5, 7, 10])
        fig.colorbar(im, ax=ax_mz, ticks=[-1, 0, 1], pad=0.02)
    else:
        exp_lim = max(1e-4, float(np.ceil(max_abs_mz * 1000.0) / 1000.0))
        sub_gs = GridSpecFromSubplotSpec(2, 1, subplot_spec=gs[0, 0], hspace=0.28)
        ax_mz_top = fig.add_subplot(sub_gs[0, 0])
        ax_mz_bot = fig.add_subplot(sub_gs[1, 0])
        im1 = ax_mz_top.imshow(
            mz_draw.T,
            extent=extent,
            origin="lower",
            aspect="auto",
            cmap="RdBu_r",
            vmin=-1.0,
            vmax=1.0,
            interpolation="nearest",
            rasterized=True,
        )
        ax_mz_top.set(title=r"Bulk magnetization $2\langle S_j^z\rangle$ ($\pm 1$ & expanded)", ylabel="Site $j$", xlim=(0, 500))
        ax_mz_top.set_yticks([1, 5, 10])
        ax_mz_top.tick_params(labelbottom=False)
        fig.colorbar(im1, ax=ax_mz_top, ticks=[-1, 0, 1], pad=0.02)

        im2 = ax_mz_bot.imshow(
            mz_draw.T,
            extent=extent,
            origin="lower",
            aspect="auto",
            cmap="RdBu_r",
            vmin=-exp_lim,
            vmax=exp_lim,
            interpolation="nearest",
            rasterized=True,
        )
        ax_mz_bot.set(xlabel=r"$Jt$", ylabel="Site $j$", xlim=(0, 500))
        ax_mz_bot.set_yticks([1, 5, 10])
        fig.colorbar(im2, ax=ax_mz_bot, ticks=[-exp_lim, 0.0, exp_lim], pad=0.02)

    # Top-middle: Return probabilities
    ax_ret = fig.add_subplot(gs[0, 1])
    ax_ret.plot(t, bulk_ret, label=r"$F_E$", color=COLORS["blue"], lw=1.05)
    ax_ret.plot(t, full_ret, label=r"$F_{ABE}$", ls="--", color=COLORS["orange"], lw=1.0)
    ax_ret.set(title="Return to initial state", xlabel=r"$Jt$", xlim=(0, 500), ylim=(-0.02, 1.05))
    ax_ret.grid(axis="y", alpha=0.22)
    ax_ret.legend(frameon=False, loc="upper right", ncols=2)

    # Top-right: State card verified against S1_selected_states.csv
    ax_card = fig.add_subplot(gs[0, 2])
    ax_card.axis("off")
    ax_card.set_title("State card", pad=6)

    g1_val = float(s3_row["gamma1_min"])
    g1_str = f"{g1_val:.4f}" if abs(g1_val) < 1000 else f"{g1_val:.3e}"
    card_lines = [
        f"State: {label}  (set {s1_row['set']}, n={s1_row['n_index']})",
        s1_row["card_description"],
        rf"Eigenenergy $E = {float(s1_row['E']):.8g}\,J$  ($d_k = {s1_row['d_k']}$)",
        rf"Cut entropy $S_{{\max}} = {float(s1_row['S_max']):.4f}$, $S_{{\mathrm{{mean}}}} = {float(s1_row['S_mean']):.4f}$ bits",
        rf"Helix overlap $|\langle\psi_{{\mathrm{{hel}}}}|\psi_0\rangle| = {float(s1_row['overlap_with_helix']):.6f}$",
        rf"Peak $\mathcal{{N}}_{{\max}} = {float(s3_row['peak_negativity']):.6f}$ (birth: {s3_row['first_birth_time']})",
        rf"Min $\gamma_1/J = {g1_str}$ ($Jt={s3_row['t_gamma1_min']}$)",
        rf"Min $|\Gamma_{{ab}}| = {float(s3_row['min_overlap']):.3e}$ ({s3_row['pair_min_overlap'].replace('_', ',')})",
    ]
    ax_card.text(
        0.02,
        0.96,
        "\n".join(card_lines),
        transform=ax_card.transAxes,
        va="top",
        ha="left",
        fontsize=9.8,
        linespacing=1.35,
        bbox={"boxstyle": "round,pad=0.42", "facecolor": "#f5f7f9", "edgecolor": "#cbd4dc", "lw": 0.9},
    )

    # Bottom-left: Schur overlaps
    ax_ov = fig.add_subplot(gs[1, 0])
    for k, (a, b) in enumerate(PAIRS):
        ax_ov.plot(t, np.abs(ov[:, k]), label=f"{BRANCHES[a]},{BRANCHES[b]}", lw=0.95)
    ax_ov.set(title=r"Schur overlaps $|\Gamma_{ab}|$", xlabel=r"$Jt$", xlim=(0, 500), ylim=(-0.02, 1.05))
    ax_ov.grid(axis="y", alpha=0.22)
    ax_ov.legend(frameon=True, framealpha=0.9, ncols=2, fontsize=9, loc="upper right")

    # Bottom-middle: Partial transpose lambda_min
    ax_ppt = fig.add_subplot(gs[1, 1])
    for b_win, d_win in parse_windows(s3_row["entangled_windows"]):
        ax_ppt.axvspan(b_win, d_win, color=COLORS["blue"], alpha=0.13, lw=0)
    ax_ppt.axhline(0.0, color="0.35", ls="--", lw=0.9)
    ax_ppt.plot(t, min_ppt, color=COLORS["blue"], lw=1.05)
    ax_ppt.fill_between(t, min_ppt, 0.0, where=(min_ppt < 0.0), color="#d97a54", alpha=0.35)
    ax_ppt.set(title=r"Partial transpose $\lambda_{\min}$", xlabel=r"$Jt$", xlim=(0, 500), ylim=ppt_ylim)
    ax_ppt.grid(axis="y", alpha=0.22)

    # Bottom-right: Smallest canonical rate gamma_1 / J
    ax_rate = fig.add_subplot(gs[1, 2])
    ax_rate.axhline(0.0, color="0.35", ls="--", lw=0.9)
    ax_rate.plot(t, gamma1, color=COLORS["purple"], lw=1.0)
    ax_rate.set(title=r"Smallest canonical rate $\gamma_1/J$", xlabel=r"$Jt$", xlim=(0, 500), ylim=rate_ylim)
    ax_rate.grid(axis="y", alpha=0.22)

    cap = f"Full 50,001-point grid Jt in [0, 500] (N=10, J=1, Delta=1/2, g=0.1); heatmap drawn at every {HEATMAP_STRIDE}th sample."
    if need_expanded:
        cap += f" Expanded magnetization subpanel shown (max|2<S_j^z>| = {max_abs_mz:.4f} < 0.05)."
    fig.text(0.5, 0.015, cap, ha="center", va="bottom", fontsize=9.5, color="#4a5866")

    fig.savefig(FIGURES_DIR / f"fig_state_{label}.pdf", dpi=220)
    plt.close(fig)
    return {"used_expanded_mz": need_expanded, "max_abs_mz": max_abs_mz}


def plot_small_multiples_grid(
    labels: list[str],
    nrows: int,
    ncols: int,
    quantity: str,
    out_name: str,
    suptitle: str,
    s1_rows: dict[str, dict],
    s3_rows: dict[str, dict],
    npz_cache: dict[str, dict],
    shared_ylim: tuple[float, float],
    highlight_label: str | None = None,
    title_mode: str = "level",
) -> None:
    """Plot small-multiples grid of lambda_min, gamma_1, or min|Gamma| on [0, 500]."""
    apply_plot_style(font_size=10, title_size=10.5)
    fig_w = 14.0 if ncols >= 4 else 12.5
    fig_h = 2.45 * nrows + 0.8
    fig, axes = plt.subplots(nrows, ncols, figsize=(fig_w, fig_h), sharex=True, sharey=True, layout="constrained")
    axes_flat = np.atleast_1d(axes).ravel()

    for idx, lbl in enumerate(labels):
        ax = axes_flat[idx]
        dat = npz_cache[lbl]
        t = dat["Time"]
        r1 = s1_rows[lbl]
        r3 = s3_rows[lbl]
        is_hi = lbl == highlight_label

        if quantity == "lambda":
            for bw, dw in parse_windows(r3["entangled_windows"]):
                ax.axvspan(bw, dw, color=COLORS["blue"], alpha=0.14, lw=0)
            ax.axhline(0.0, color="0.35", ls="--", lw=0.8)
            col = COLORS["orange"] if is_hi else COLORS["blue"]
            ax.plot(t, dat["MinPPT"], color=col, lw=1.25 if is_hi else 0.95)
            ax.fill_between(t, dat["MinPPT"], 0.0, where=(dat["MinPPT"] < 0.0), color="#d97a54", alpha=0.38)
            badge = rf"$\mathcal{{N}}_{{\max}}={float(r3['peak_negativity']):.4f}$"
        elif quantity == "gamma1":
            ax.axhline(0.0, color="0.35", ls="--", lw=0.8)
            g1 = np.minimum(dat["Rates"][:, 0], 0.0)
            col = COLORS["orange"] if is_hi else COLORS["purple"]
            ax.plot(t, g1, color=col, lw=1.2 if is_hi else 0.9)
            gv = float(r3["gamma1_min"])
            badge = rf"$\gamma_{{1,\min}}={gv:.2f}J$" if abs(gv) < 100 else rf"$\gamma_{{1,\min}}={gv:.1e}J$"
        elif quantity == "minGamma":
            col = COLORS["orange"] if is_hi else COLORS["green"]
            ax.plot(t, np.maximum(dat["MinOverlap"], 1e-16), color=col, lw=1.2 if is_hi else 0.9)
            ax.set_yscale("log")
            badge = rf"$\min|\Gamma|={float(r3['min_overlap']):.2e}$"
        else:
            raise ValueError(f"Unknown quantity {quantity}")

        ax.set_xlim(0, 500)
        ax.set_ylim(shared_ylim)
        ax.grid(axis="y", alpha=0.22)

        if title_mode == "B":
            p_title = f"{lbl}: E={float(r1['E']):+.3f}J, d={r1['d_k']}"
        else:
            if is_hi:
                p_title = f"{lbl} (product ref, S=0)"
            else:
                p_title = f"{lbl}: K={float(r1['K_eigenvalue']):+.3f}, S̄={float(r1['S_mean']):.2f}"
        ax.set_title(p_title, fontweight="bold" if is_hi else "normal", color="#8c460a" if is_hi else "#192b3c")

        if is_hi:
            for sp_name, sp in ax.spines.items():
                sp.set_visible(True)
                sp.set_edgecolor(COLORS["orange"])
                sp.set_linewidth(1.6)

        ax.text(
            0.03,
            0.06 if quantity != "lambda" else 0.86,
            badge,
            transform=ax.transAxes,
            fontsize=8.5,
            bbox={"boxstyle": "round,pad=0.2", "facecolor": "white", "alpha": 0.85, "edgecolor": "0.8"},
        )

        if idx // ncols == nrows - 1:
            ax.set_xlabel(r"$Jt$")
        if idx % ncols == 0:
            ylab = {
                "lambda": r"$\lambda_{\min}(\rho_{AB}^{T_B})$",
                "gamma1": r"$\gamma_1/J$",
                "minGamma": r"$\min_{a<b}|\Gamma_{ab}|$",
            }[quantity]
            ax.set_ylabel(ylab)

    for extra_idx in range(len(labels), len(axes_flat)):
        axes_flat[extra_idx].axis("off")

    fig.suptitle(suptitle, fontsize=13, fontweight="bold")
    fig.savefig(FIGURES_DIR / out_name, dpi=220)
    plt.close(fig)


def plot_waterfall(
    labels: list[str],
    out_name: str,
    title: str,
    s1_rows: dict[str, dict],
    s3_rows: dict[str, dict],
    npz_cache: dict[str, dict],
) -> None:
    """Plot diverging heatmap of lambda_min(t) centred at 0 across states x Jt in [0, 500]."""
    apply_plot_style(font_size=10.5, title_size=12)
    stride_w = 5  # 10,001 columns (dJt = 0.05) for crisp waterfall rendering
    mat = np.vstack([npz_cache[lbl]["MinPPT"][::stride_w] for lbl in labels])
    t_w = npz_cache[labels[0]]["Time"][::stride_w]
    dt_w = float(t_w[1] - t_w[0])

    vmin = min(-0.08, float(np.min(mat)))
    vmax = max(0.14, float(np.max(mat)))
    norm = TwoSlopeNorm(vmin=vmin, vcenter=0.0, vmax=vmax)

    fig_h = max(3.8, 0.34 * len(labels) + 1.5)
    fig, ax = plt.subplots(figsize=(12.2, fig_h), layout="constrained")
    im = ax.imshow(
        mat,
        extent=(float(t_w[0]) - 0.5 * dt_w, float(t_w[-1]) + 0.5 * dt_w, -0.5, len(labels) - 0.5),
        origin="lower",
        aspect="auto",
        cmap="RdBu",
        norm=norm,
        interpolation="nearest",
        rasterized=True,
    )
    ax.set_yticks(np.arange(len(labels)))
    ylabels = [
        f"{lbl} (E={float(s1_rows[lbl]['E']):+.3f}, d={s1_rows[lbl]['d_k']}, Nmax={float(s3_rows[lbl]['peak_negativity']):.3f})"
        for lbl in labels
    ]
    ax.set_yticklabels(ylabels, fontsize=9.2)
    ax.set(xlabel=r"$Jt$", xlim=(0, 500), title=title)
    cbar = fig.colorbar(im, ax=ax, pad=0.02)
    cbar.set_label(r"$\lambda_{\min}(\rho_{AB}^{T_B})$  (red $< 0$: entangled)")

    fig.savefig(FIGURES_DIR / out_name, dpi=220)
    plt.close(fig)


def plot_summary_scatter(s1_rows: dict[str, dict], s3_rows: dict[str, dict], ctrl_rows: list[dict]) -> None:
    """Plot fig_summary_scatter.pdf: 4 panels of peak N against E, S_mean, d_k, and protection_norm."""
    apply_plot_style(font_size=11, title_size=12)
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 8.8), sharey=True, layout="constrained")
    ax_e, ax_s = axes[0]
    ax_d, ax_p = axes[1]

    prod_labels = ["A0", "B0"]
    ent_a_labels = [k for k in s3_rows if k.startswith("A") and k != "A0"] + [
        k for k in s3_rows if k.startswith("B") and not k.startswith("B_") and k != "B0"
    ]
    ent_b_labels = [k for k in s3_rows if k.startswith("B_")]

    rng = np.random.default_rng(20261211)

    d_pos_map = {1: 1.0, 2: 2.0, 4: 3.0, 8: 4.0}

    def _scatter_group(lbl_list, marker, size, color, label_txt, zord):
        if not lbl_list:
            return
        e_v = np.array([float(s1_rows[k]["E"]) for k in lbl_list])
        s_v = np.array([float(s1_rows[k]["S_mean"]) for k in lbl_list])
        d_v = np.array([d_pos_map[int(s1_rows[k]["d_k"])] for k in lbl_list])
        d_jit = d_v + rng.uniform(-0.14, 0.14, size=len(lbl_list)) * (0.0 if len(lbl_list) <= 2 else 1.0)
        p_v = np.array([float(s1_rows[k]["protection_norm"]) for k in lbl_list])
        n_v = np.array([float(s3_rows[k]["peak_negativity"]) for k in lbl_list])

        kw = dict(marker=marker, s=size, color=color, edgecolors="black", linewidths=0.65, label=label_txt, zorder=zord, alpha=0.9)
        ax_e.scatter(e_v, n_v, **kw)
        ax_s.scatter(s_v, n_v, **kw)
        ax_d.scatter(d_jit, n_v, **kw)
        ax_p.scatter(p_v, n_v, **kw)

    _scatter_group(ent_b_labels, "o", 62, COLORS["blue"], "Entangled eigenstates: Set B (20 across spectrum)", 3)
    _scatter_group(ent_a_labels, "D", 64, COLORS["green"], "Entangled eigenstates: Sets A & A' (14 in d=8)", 4)
    _scatter_group(prod_labels, "*", 210, COLORS["orange"], "Product eigenstates: A0 (P0) & B0 (P2_01)", 6)

    # Controls (3 non-eigenstate product preparations loaded from v1)
    c_e = np.array([c["E"] for c in ctrl_rows])
    c_s = np.array([c["S_mean"] for c in ctrl_rows])
    c_n = np.array([c["peak_negativity"] for c in ctrl_rows])
    c_d = np.array([-0.14, 0.0, 0.14])  # dedicated x=0 slot ("ctrl") on degeneracy panel
    c_p = np.array([c["state_sum_sz"] for c in ctrl_rows])  # |<psi|S_1^z + S_10^z|psi>| for reference

    kw_c = dict(marker="s", s=72, color=COLORS["gray"], edgecolors="black", linewidths=0.65, label="Non-eigenstate controls (3)", zorder=5)
    ax_e.scatter(c_e, c_n, **kw_c)
    ax_s.scatter(c_s, c_n, **kw_c)
    ax_d.scatter(c_d, c_n, **kw_c)
    ax_p.scatter(c_p, c_n, **kw_c)

    # Annotate product eigenstates & top entanglers
    for k in prod_labels:
        ax_e.annotate(k, (float(s1_rows[k]["E"]), float(s3_rows[k]["peak_negativity"])), xytext=(6, 4), textcoords="offset points", fontsize=9, fontweight="bold")
        ax_s.annotate(k, (float(s1_rows[k]["S_mean"]), float(s3_rows[k]["peak_negativity"])), xytext=(6, 4 if k == "B0" else -10), textcoords="offset points", fontsize=9, fontweight="bold")

    top3_b = sorted(ent_b_labels, key=lambda k: float(s3_rows[k]["peak_negativity"]), reverse=True)[:3]
    for k in top3_b:
        ax_e.annotate(k, (float(s1_rows[k]["E"]), float(s3_rows[k]["peak_negativity"])), xytext=(5, 3), textcoords="offset points", fontsize=8.5)
        dx_s = -28 if float(s1_rows[k]["S_mean"]) > 1.85 else 6
        ax_s.annotate(k, (float(s1_rows[k]["S_mean"]), float(s3_rows[k]["peak_negativity"])), xytext=(dx_s, 3), textcoords="offset points", fontsize=8.5)

    for ax in axes.ravel():
        ax.axhline(0.0, color="0.4", ls="--", lw=0.8)
        ax.set_ylim(-0.014, 0.308)
        ax.grid(alpha=0.24)

    ax_e.set(xlabel=r"Energy $E/J$ ($\langle H_E\rangle/J$ for controls)", ylabel=r"Peak probe negativity $\mathcal{N}_{\max}$", title=r"(a) Peak $\mathcal{N}_{\max}$ vs energy $E/J$")
    ax_s.set(xlabel=r"Mean cut entanglement entropy $S_{\mathrm{mean}}$ (bits)", title=r"(b) Peak $\mathcal{N}_{\max}$ vs bulk entanglement $S_{\mathrm{mean}}$")
    ax_s.legend(frameon=True, framealpha=0.93, fontsize=9.0, loc="upper left")

    ax_d.axvline(0.5, color="0.55", ls=":", lw=1.0)
    ax_d.set_xticks([0, 1, 2, 3, 4])
    ax_d.set_xticklabels(["ctrl\n(non-eig)", "1", "2", "4", "8"])
    ax_d.set_xlim(-0.45, 4.45)
    ax_d.set(xlabel=r"Eigenspace degeneracy $d_k$", ylabel=r"Peak probe negativity $\mathcal{N}_{\max}$", title=r"(c) Peak $\mathcal{N}_{\max}$ vs eigenspace degeneracy $d_k$")

    ax_p.set_xscale("symlog", linthresh=1e-4)
    ax_p.set_xlim(-2e-5, 2.0)
    ax_p.set(
        xlabel=r"Protection norm $\|P_k(S_1^z + S_{10}^z)P_k\|_F$ ($|\langle S_1^z+S_{10}^z\rangle|$ for ctrl)",
        title=r"(d) Peak $\mathcal{N}_{\max}$ vs subspace protection norm",
    )

    fig.suptitle("Probe entanglement across all 36 bulk eigenstates and 3 non-eigenstate controls", fontsize=13.5, fontweight="bold")
    fig.savefig(FIGURES_DIR / "fig_summary_scatter.pdf", dpi=220)
    plt.close(fig)


def load_v1_controls_metadata() -> list[dict]:
    """Load the 3 non-eigenstate control summaries from eigenstate_scan/results/S3_summary.csv without recomputing."""
    v1_sum = {}
    with (V1_RESULTS_DIR / "S3_summary.csv").open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            if r["set"] == "C":
                v1_sum[r["label"]] = r

    ref_kets = control_kets()
    basis = np.arange(1 << N)
    s1z = 0.5 * (1.0 - 2.0 * (((basis >> (N - 1)) & 1) != 0))
    s10z = 0.5 * (1.0 - 2.0 * ((basis & 1) != 0))

    out = []
    for c_lbl, arch_name, _ in CONTROL_META:
        ket = ref_kets[arch_name]
        s_cuts, s_max = bond_entanglement_entropies(ket)
        prob = np.abs(ket) ** 2
        sum_sz = float(abs(prob @ (s1z + s10z)))
        r = v1_sum[c_lbl]
        out.append(
            {
                "label": c_lbl,
                "E": float(r["E"]),
                "S_max": s_max,
                "S_mean": float(np.mean(s_cuts)),
                "peak_negativity": float(r["peak_negativity"]),
                "gamma1_min": float(r["gamma1_min"]),
                "min_overlap": float(r["min_overlap"]),
                "state_sum_sz": sum_sz,
            }
        )
    return out


def compute_set_ylims(labels: list[str], npz_cache: dict[str, dict]) -> tuple[tuple[float, float], tuple[float, float], tuple[float, float]]:
    lmin = min(float(np.min(npz_cache[k]["MinPPT"])) for k in labels)
    lmax = max(float(np.max(npz_cache[k]["MinPPT"])) for k in labels)
    ppt_ylim = (min(-0.065, lmin * 1.08), max(0.127, lmax * 1.08))

    gmin = min(float(np.nanmin(np.minimum(npz_cache[k]["Rates"][:, 0], 0.0))) for k in labels)
    rate_ylim = (min(-0.5, gmin * 1.06), max(0.25, 0.03 * abs(min(-0.5, gmin))))

    omin = min(float(np.min(npz_cache[k]["MinOverlap"])) for k in labels)
    ov_ylim = (max(1e-16, omin * 0.55), 1.35)
    return ppt_ylim, rate_ylim, ov_ylim


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stride", type=int, default=1)
    args = parser.parse_args()

    t0 = time.perf_counter()
    suffix = "" if args.stride == 1 else f"_stride{args.stride}"

    s1_rows: dict[str, dict] = {}
    with (RESULTS_DIR / "S1_selected_states.csv").open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            s1_rows[r["label"]] = r

    s3_rows: dict[str, dict] = {}
    with (RESULTS_DIR / f"S3_summary{suffix}.csv").open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            s3_rows[r["label"]] = r

    npz_cache: dict[str, dict] = {}
    for lbl in s3_rows:
        with np.load(RESULTS_DIR / f"S3_{lbl}{suffix}.npz") as z:
            npz_cache[lbl] = {k: z[k] for k in z.files}

    set_a = [f"A{i}" for i in range(8) if f"A{i}" in s3_rows]
    set_ap = [f"B{i}" for i in range(8) if f"B{i}" in s3_rows]
    set_b = [f"B_{i:02d}" for i in range(20) if f"B_{i:02d}" in s3_rows]

    ylims_map: dict[str, tuple[tuple[float, float], tuple[float, float], tuple[float, float]]] = {}
    if set_a:
        ylims_map["A"] = compute_set_ylims(set_a, npz_cache)
    if set_ap:
        ylims_map["Aprime"] = compute_set_ylims(set_ap, npz_cache)
    if set_b:
        ylims_map["B"] = compute_set_ylims(set_b, npz_cache)

    per_state_meta = {}
    for lbl, r3 in s3_rows.items():
        st_set = r3["set"]
        ppt_ylim, rate_ylim, _ = ylims_map[st_set]
        per_state_meta[lbl] = plot_single_state_v2(lbl, s1_rows[lbl], r3, npz_cache[lbl], ppt_ylim, rate_ylim)

    if len(set_a) == 8:
        ppt_a, rate_a, ov_a = ylims_map["A"]
        plot_small_multiples_grid(
            set_a, 2, 4, "lambda", "fig_A_lambda_grid.pdf",
            r"Set A ($E = 7/8$, $d = 8$): partial transpose $\lambda_{\min}(t)$ across all 8 orthonormal basis states",
            s1_rows, s3_rows, npz_cache, ppt_a, highlight_label="A0", title_mode="level"
        )
        plot_small_multiples_grid(
            set_a, 2, 4, "gamma1", "fig_A_gamma1_grid.pdf",
            r"Set A ($E = 7/8$, $d = 8$): smallest canonical rate $\gamma_1(t)/J$ across all 8 basis states",
            s1_rows, s3_rows, npz_cache, rate_a, highlight_label="A0", title_mode="level"
        )
        plot_small_multiples_grid(
            set_a, 2, 4, "minGamma", "fig_A_minGamma_grid.pdf",
            r"Set A ($E = 7/8$, $d = 8$): minimum Schur overlap $\min_{a<b}|\Gamma_{ab}(t)|$ across all 8 basis states",
            s1_rows, s3_rows, npz_cache, ov_a, highlight_label="A0", title_mode="level"
        )
        plot_waterfall(
            set_a, "fig_A_waterfall.pdf",
            r"Set A ($E = 7/8$, $d = 8$): waterfall heat map of $\lambda_{\min}(t)$ across all 8 states",
            s1_rows, s3_rows, npz_cache
        )

    if len(set_ap) == 8:
        ppt_ap, rate_ap, ov_ap = ylims_map["Aprime"]
        plot_small_multiples_grid(
            set_ap, 2, 4, "lambda", "fig_Aprime_lambda_grid.pdf",
            r"Set A' ($E = 11/8$, $d = 8$): partial transpose $\lambda_{\min}(t)$ across all 8 orthonormal basis states",
            s1_rows, s3_rows, npz_cache, ppt_ap, highlight_label="B0", title_mode="level"
        )
        plot_small_multiples_grid(
            set_ap, 2, 4, "gamma1", "fig_Aprime_gamma1_grid.pdf",
            r"Set A' ($E = 11/8$, $d = 8$): smallest canonical rate $\gamma_1(t)/J$ across all 8 basis states",
            s1_rows, s3_rows, npz_cache, rate_ap, highlight_label="B0", title_mode="level"
        )
        plot_small_multiples_grid(
            set_ap, 2, 4, "minGamma", "fig_Aprime_minGamma_grid.pdf",
            r"Set A' ($E = 11/8$, $d = 8$): minimum Schur overlap $\min_{a<b}|\Gamma_{ab}(t)|$ across all 8 basis states",
            s1_rows, s3_rows, npz_cache, ov_ap, highlight_label="B0", title_mode="level"
        )
        plot_waterfall(
            set_ap, "fig_Aprime_waterfall.pdf",
            r"Set A' ($E = 11/8$, $d = 8$): waterfall heat map of $\lambda_{\min}(t)$ across all 8 states",
            s1_rows, s3_rows, npz_cache
        )

    if len(set_b) == 20:
        ppt_b, rate_b, _ = ylims_map["B"]
        plot_small_multiples_grid(
            set_b, 4, 5, "lambda", "fig_B_lambda_grid.pdf",
            r"Set B (20 eigenstates from ground state to top of spectrum): partial transpose $\lambda_{\min}(t)$",
            s1_rows, s3_rows, npz_cache, ppt_b, highlight_label=None, title_mode="B"
        )
        plot_small_multiples_grid(
            set_b, 4, 5, "gamma1", "fig_B_gamma1_grid.pdf",
            r"Set B (20 eigenstates from ground state to top of spectrum): smallest canonical rate $\gamma_1(t)/J$",
            s1_rows, s3_rows, npz_cache, rate_b, highlight_label=None, title_mode="B"
        )
        plot_waterfall(
            set_b, "fig_B_waterfall.pdf",
            r"Set B (20 eigenstates sorted by energy $E$): waterfall heat map of $\lambda_{\min}(t)$",
            s1_rows, s3_rows, npz_cache
        )

    if len(s3_rows) == 36:
        ctrl_rows = load_v1_controls_metadata()
        plot_summary_scatter(s1_rows, s3_rows, ctrl_rows)

    (RESULTS_DIR / f"S4_v2_figure_metadata{suffix}.json").write_text(
        json.dumps(
            {
                "stride": args.stride,
                "n_state_figures": len(s3_rows),
                "per_state": per_state_meta,
                "elapsed_seconds": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"S4_v2 generated {len(s3_rows)} state PDFs + grid/waterfall/scatter PDFs in {time.perf_counter()-t0:.2f}s")


if __name__ == "__main__":
    main()
