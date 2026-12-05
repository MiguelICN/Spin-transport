"""Stage S4: Generate per-state 2x3 diagnostic PDFs and P1/P2 comparison figures."""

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
from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec

from scan_common import (
    BRANCHES,
    COLORS,
    CONTROL_META,
    FIGURES_DIR,
    N,
    PAIRS,
    RESULTS_DIR,
    apply_plot_style,
)

HEATMAP_STRIDE = 10  # Drawing-only downsample on [0, 500] (5,001 columns, dJt=0.10)


def parse_windows(win_str: str) -> list[tuple[float, float]]:
    if not win_str or win_str == "[]":
        return []
    matches = re.findall(r"\[([0-9.+eE-]+),\s*([0-9.+eE-]+)\]", win_str)
    return [(float(a), float(b)) for a, b in matches]


def plot_single_state(
    label: str,
    s3_row: dict,
    s2_row: dict | None,
    npz_data: dict,
    ppt_ylim: tuple[float, float],
    rate_ylim: tuple[float, float],
) -> tuple[bool, float]:
    """Render 2x3 state figure over Jt in [0, 500]. Returns (used_expanded_mz, max_abs_mz)."""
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

    # 1. Top-left: Bulk magnetization 2<S^z_j> over [0, 500] (drawing stride = HEATMAP_STRIDE)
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

    # 2. Top-middle: Return to initial state F_E and F_ABE on [0, 500]
    ax_ret = fig.add_subplot(gs[0, 1])
    ax_ret.plot(t, bulk_ret, label=r"$F_E$", color=COLORS["blue"], lw=1.05)
    ax_ret.plot(t, full_ret, label=r"$F_{ABE}$", ls="--", color=COLORS["orange"], lw=1.0)
    ax_ret.set(title="Return to initial state", xlabel=r"$Jt$", xlim=(0, 500), ylim=(-0.02, 1.05))
    ax_ret.grid(axis="y", alpha=0.22)
    ax_ret.legend(frameon=False, loc="upper right", ncols=2)

    # 3. Top-right: State card (replaces removed projected helical order)
    ax_card = fig.add_subplot(gs[0, 2])
    ax_card.axis("off")
    ax_card.set_title("State card", pad=6)

    st_set = s3_row["set"]
    if st_set == "C":
        ctrl_desc = dict((k, desc) for k, _, desc in CONTROL_META).get(label, "Control (non-eigenstate)")
        e_line = rf"$\langle H_E\rangle = {float(s3_row['E']):.6g}\,J$ (non-eigenstate)"
        d_line = "Eigenspace dim: N/A (control)"
        sub_line = f"Type: {ctrl_desc}"
    else:
        e_line = rf"Eigenenergy $E = {float(s3_row['E']):.8g}\,J$"
        d_line = rf"Eigenspace dim $d_k = {s3_row['d_k']}$"
        ph_raw = s2_row["phantom_helix_match"] if s2_row is not None else "no"
        if ph_raw.startswith("yes"):
            # Compact card formatting so box stays well inside right margin
            ph_short = (
                ph_raw.replace("yes (", "")
                .replace(")", "")
                .replace("family=", "fam ")
                .replace("gamma=", "γ=")
                .replace("eta=", "η=")
                .replace("z_rot=", "rot=")
            )
            sub_line = f"Phantom: {ph_short}"
        else:
            sub_line = "Phantom helix seed: no"

    card_lines = [
        f"State: {label}  (set {st_set})",
        sub_line,
        e_line,
        d_line,
        rf"Max cut entropy $S_{{\max}} = {float(s3_row['S_max']):.3e}$ bits",
        rf"Helix overlap $|\langle\psi_{{\mathrm{{hel}}}}|\psi_0\rangle| = {float(s3_row['overlap_with_helix']):.6f}$",
        rf"Peak $\mathcal{{N}}_{{\max}} = {float(s3_row['peak_negativity']):.6f}$ (birth: {s3_row['first_birth_time']})",
        rf"Min $\gamma_1/J = {float(s3_row['gamma1_min']):.4f}$ ($Jt={s3_row['t_gamma1_min']}$)",
        rf"Min $|\Gamma_{{ab}}| = {float(s3_row['min_overlap']):.3e}$ ({s3_row['pair_min_overlap'].replace('_', ',')})",
    ]
    card_text = "\n".join(card_lines)
    ax_card.text(
        0.02,
        0.96,
        card_text,
        transform=ax_card.transAxes,
        va="top",
        ha="left",
        fontsize=10.0,
        linespacing=1.33,
        bbox={"boxstyle": "round,pad=0.42", "facecolor": "#f5f7f9", "edgecolor": "#cbd4dc", "lw": 0.9},
    )

    # 4. Bottom-left: Schur overlaps |Gamma_ab| on [0, 500]
    ax_ov = fig.add_subplot(gs[1, 0])
    for k, (a, b) in enumerate(PAIRS):
        ax_ov.plot(t, np.abs(ov[:, k]), label=f"{BRANCHES[a]},{BRANCHES[b]}", lw=0.95)
    ax_ov.set(title=r"Schur overlaps $|\Gamma_{ab}|$", xlabel=r"$Jt$", xlim=(0, 500), ylim=(-0.02, 1.05))
    ax_ov.grid(axis="y", alpha=0.22)
    ax_ov.legend(frameon=True, framealpha=0.9, ncols=2, fontsize=9, loc="upper right")

    # 5. Bottom-middle: Partial transpose lambda_min on [0, 500], shading entangled windows
    ax_ppt = fig.add_subplot(gs[1, 1])
    windows = parse_windows(s3_row["entangled_windows"])
    for b_win, d_win in windows:
        ax_ppt.axvspan(b_win, d_win, color=COLORS["blue"], alpha=0.13, lw=0)
    ax_ppt.axhline(0.0, color="0.35", ls="--", lw=0.9)
    ax_ppt.plot(t, min_ppt, color=COLORS["blue"], lw=1.05)
    ax_ppt.fill_between(t, min_ppt, 0.0, where=(min_ppt < 0.0), color="#d97a54", alpha=0.35)
    ax_ppt.set(
        title=r"Partial transpose $\lambda_{\min}$",
        xlabel=r"$Jt$",
        xlim=(0, 500),
        ylim=ppt_ylim,
    )
    ax_ppt.grid(axis="y", alpha=0.22)

    # 6. Bottom-right: Smallest canonical rate gamma_1 / J on [0, 500]
    ax_rate = fig.add_subplot(gs[1, 2])
    ax_rate.axhline(0.0, color="0.35", ls="--", lw=0.9)
    ax_rate.plot(t, gamma1, color=COLORS["purple"], lw=1.0)
    ax_rate.set(
        title=r"Smallest canonical rate $\gamma_1/J$",
        xlabel=r"$Jt$",
        xlim=(0, 500),
        ylim=rate_ylim,
    )
    ax_rate.grid(axis="y", alpha=0.22)

    # Footer note documenting drawing downsample & expanded scale
    cap = f"All quantities computed on full 50,001-point grid Jt in [0, 500] (S=sigma/2, J=1, Delta=1/2, g=0.1); heatmap drawn at every {HEATMAP_STRIDE}th sample."
    if need_expanded:
        cap += f" Expanded magnetization subpanel shown because max|2<S_j^z>| = {max_abs_mz:.4f} < 0.05."
    fig.text(0.5, 0.015, cap, ha="center", va="bottom", fontsize=9.5, color="#4a5866")

    fig.savefig(FIGURES_DIR / f"fig_state_{label}.pdf", dpi=220)
    plt.close(fig)
    return need_expanded, max_abs_mz


def plot_p1_overview(
    p0_p1_labels: list[str],
    s3_rows: dict[str, dict],
    npz_cache: dict[str, dict],
    ppt_ylim: tuple[float, float],
    rate_ylim: tuple[float, float],
) -> None:
    """Plot fig_P1_overview.pdf: lambda_min(t), gamma_1(t), and min_{a<b}|Gamma_ab|(t) (log y) on [0, 500]."""
    apply_plot_style(font_size=11, title_size=12)
    fig, axes = plt.subplots(3, 1, figsize=(12.2, 8.2), sharex=True, layout="constrained")
    palette = ["#005b85", "#b05f14", "#176851", "#713e88", "#a63636", "#3b6fb6", "#7a5c2e", "#2b8cbe"]

    for idx, lbl in enumerate(p0_p1_labels):
        dat = npz_cache[lbl]
        t = dat["Time"]
        col = palette[idx % len(palette)]
        lw = 1.35 if lbl == "P0" else 1.0
        ls = "-" if lbl == "P0" else "--"
        ov_h = float(s3_rows[lbl]["overlap_with_helix"])
        disp_lbl = f"{lbl} (helix ref)" if lbl == "P0" else f"{lbl} (|<helix|psi>|={ov_h:.3f})"

        axes[0].plot(t, dat["MinPPT"], color=col, lw=lw, ls=ls, label=disp_lbl)
        axes[1].plot(t, np.minimum(dat["Rates"][:, 0], 0.0), color=col, lw=lw, ls=ls, label=disp_lbl)
        axes[2].plot(t, np.maximum(dat["MinOverlap"], 1e-16), color=col, lw=lw, ls=ls, label=disp_lbl)

    axes[0].axhline(0.0, color="0.35", ls="--", lw=0.9)
    axes[0].set(ylabel=r"$\lambda_{\min}(\rho_{AB}^{T_B})$", title=r"$E = 7/8$ product eigenstates: partial transpose $\lambda_{\min}(t)$", xlim=(0, 500), ylim=ppt_ylim)
    axes[0].grid(axis="y", alpha=0.22)
    axes[0].legend(frameon=True, framealpha=0.9, ncols=min(4, max(1, len(p0_p1_labels))), loc="upper right")

    axes[1].axhline(0.0, color="0.35", ls="--", lw=0.9)
    axes[1].set(ylabel=r"$\gamma_1(t)/J$", title=r"Smallest canonical rate $\gamma_1(t)/J$", xlim=(0, 500), ylim=rate_ylim)
    axes[1].grid(axis="y", alpha=0.22)

    axes[2].set_yscale("log")
    axes[2].set(ylabel=r"$\min_{a<b}|\Gamma_{ab}(t)|$", xlabel=r"$Jt$", title=r"Minimum Schur branch overlap $\min_{a<b}|\Gamma_{ab}(t)|$", xlim=(0, 500))
    axes[2].grid(axis="y", which="both", alpha=0.22)

    if len(p0_p1_labels) == 1:
        axes[0].text(
            0.015,
            0.88,
            "Note: P0 (Helix) is the unique zero-entropy product eigenstate in E = 7/8 (P1 is empty).",
            transform=axes[0].transAxes,
            fontsize=10.5,
            bbox={"boxstyle": "round,pad=0.3", "facecolor": "#fff8e8", "edgecolor": "#d8b365"},
        )

    fig.savefig(FIGURES_DIR / "fig_P1_overview.pdf", dpi=220)
    plt.close(fig)


def plot_summary_table(ordered_labels: list[str], s3_rows: dict[str, dict]) -> None:
    """Plot fig_P1_table.pdf: summary metrics heat-map table across evaluated states."""
    apply_plot_style(font_size=11, title_size=12)
    cols = [
        ("E", r"$E/J$"),
        ("overlap_with_helix", r"$|\langle\psi_{\mathrm{hel}}|\psi_0\rangle|$"),
        ("peak_negativity", r"$\mathcal{N}_{\max}$"),
        ("peak_concurrence", r"$C_{\max}$"),
        ("gamma1_min", r"$\gamma_{1,\min}/J$"),
        ("min_overlap", r"$\min|\Gamma_{ab}|$"),
        ("min_FE", r"$\min F_E$"),
    ]
    n_r = len(ordered_labels)
    n_c = len(cols)
    raw = np.zeros((n_r, n_c), dtype=float)
    for i, lbl in enumerate(ordered_labels):
        for j, (key, _) in enumerate(cols):
            raw[i, j] = float(s3_rows[lbl][key])

    # Column-wise min-max normalize for subtle background tint
    normed = np.zeros_like(raw)
    for j in range(n_c):
        col_v = raw[:, j]
        lo, hi = float(np.nanmin(col_v)), float(np.nanmax(col_v))
        if hi - lo > 1e-15:
            normed[:, j] = (col_v - lo) / (hi - lo)
        else:
            normed[:, j] = 0.5

    fig_h = max(3.6, 0.48 * n_r + 1.6)
    fig, ax = plt.subplots(figsize=(11.5, fig_h), layout="constrained")
    ax.imshow(normed, aspect="auto", cmap="YlGnBu", vmin=0.0, vmax=1.0, alpha=0.32)

    ax.set_xticks(np.arange(n_c))
    ax.set_xticklabels([hdr for _, hdr in cols], fontsize=11)
    ax.set_yticks(np.arange(n_r))
    ax.set_yticklabels([f"{lbl} ({s3_rows[lbl]['set']})" for lbl in ordered_labels], fontsize=10.5)
    ax.set_title("Summary metrics across evaluated product eigenstates and controls (Jt in [0, 500])")

    for i in range(n_r):
        for j, (key, _) in enumerate(cols):
            val = raw[i, j]
            if key in ("min_overlap", "peak_negativity", "peak_concurrence") and 0 < abs(val) < 1e-3:
                txt = f"{val:.2e}"
            else:
                txt = f"{val:.4f}"
            ax.text(j, i, txt, ha="center", va="center", fontsize=10, color="#192b3c")

    fig.savefig(FIGURES_DIR / "fig_P1_table.pdf", dpi=220)
    plt.close(fig)


def plot_p2_scatter(s3_rows: dict[str, dict]) -> None:
    """Plot fig_P2_scatter.pdf: peak negativity vs d_k and vs E, marking P0, P1, and P2."""
    p2_rows = [r for r in s3_rows.values() if r["set"] == "P2"]
    if not p2_rows:
        return

    apply_plot_style(font_size=11, title_size=12)
    fig, (ax_d, ax_e) = plt.subplots(1, 2, figsize=(12.2, 4.8), sharey=True, layout="constrained")

    styles = {
        "P0": ("*", 190, COLORS["orange"], "P0 (Helix, E=7/8)"),
        "P1": ("D", 80, COLORS["blue"], "P1 (other E=7/8)"),
        "P2": ("o", 80, COLORS["green"], "P2 (other eigenspaces)"),
    }

    for st_set in ("P2", "P1", "P0"):
        sub = [r for r in s3_rows.values() if r["set"] == st_set]
        if not sub:
            continue
        marker, sz, col, leg = styles[st_set]
        dk_vals = [int(r["d_k"]) for r in sub]
        e_vals = [float(r["E"]) for r in sub]
        neg_vals = [float(r["peak_negativity"]) for r in sub]
        ax_d.scatter(dk_vals, neg_vals, marker=marker, s=sz, color=col, edgecolors="black", linewidths=0.7, label=leg, zorder=4 if st_set == "P0" else 3)
        ax_e.scatter(e_vals, neg_vals, marker=marker, s=sz, color=col, edgecolors="black", linewidths=0.7, label=leg, zorder=4 if st_set == "P0" else 3)
        for r in sub:
            lbl = r["label"]
            e_v = float(r["E"])
            n_v = float(r["peak_negativity"])
            d_v = int(r["d_k"])
            ax_d.annotate(lbl, (d_v, n_v), textcoords="offset points", xytext=(8, -3 if lbl == "P0" else 4), fontsize=9.5)
            dx_e = -36 if e_v > 1.25 else 8
            ax_e.annotate(lbl, (e_v, n_v), textcoords="offset points", xytext=(dx_e, 5), fontsize=9.5)

    all_dk = sorted({int(r["d_k"]) for r in s3_rows.values() if r["set"] != "C"})
    all_e = [float(r["E"]) for r in s3_rows.values() if r["set"] != "C"]
    all_n = [float(r["peak_negativity"]) for r in s3_rows.values() if r["set"] != "C"]

    ax_d.axhline(0.0, color="0.45", ls="--", lw=0.8)
    ax_d.set(
        xlabel=r"Eigenspace dimension $d_k$",
        ylabel=r"Peak probe negativity $\mathcal{N}_{\max}$",
        title=r"Peak negativity vs eigenspace degeneracy $d_k$",
        xlim=(min(all_dk) - 1.5, max(all_dk) + 1.5),
        ylim=(-0.003, max(all_n) * 1.15),
    )
    ax_d.set_xticks(all_dk)
    ax_d.grid(alpha=0.25)

    e_span = max(0.2, max(all_e) - min(all_e))
    ax_e.axhline(0.0, color="0.45", ls="--", lw=0.8)
    ax_e.set(
        xlabel=r"Bulk eigenenergy $E/J$",
        title=r"Peak negativity vs bulk eigenenergy $E/J$",
        xlim=(min(all_e) - 0.14 * e_span, max(all_e) + 0.16 * e_span),
    )
    ax_e.grid(alpha=0.25)
    ax_e.legend(frameon=True, framealpha=0.92, loc="lower right")

    fig.savefig(FIGURES_DIR / "fig_P2_scatter.pdf", dpi=220)
    plt.close(fig)


def plot_d1_entropy_hist() -> None:
    """Plot fig_d1_entropy_hist.pdf: histogram of S_max across all non-degenerate (d_k=1) eigenstates."""
    cache_path = RESULTS_DIR / "S1_spectrum_cache.npz"
    if not cache_path.exists():
        return
    cache = np.load(cache_path)
    dk = cache["d_k"]
    starts = cache["group_starts"]
    smax_all = cache["s_max_eigh"]
    smax_d1 = np.array([float(smax_all[starts[k]]) for k in range(len(dk)) if dk[k] == 1])

    apply_plot_style(font_size=11, title_size=12)
    fig, ax = plt.subplots(figsize=(8.6, 4.5), layout="constrained")
    bins = np.linspace(0.0, 4.0, 25)
    ax.hist(smax_d1, bins=bins, color=COLORS["blue"], alpha=0.82, edgecolor="white", lw=0.8)
    ax.axvline(float(np.min(smax_d1)), color=COLORS["red"], ls="--", lw=1.2, label=rf"Min $S_{{\max}} = {np.min(smax_d1):.4f}$ bits")
    ax.axvline(float(np.median(smax_d1)), color=COLORS["orange"], ls="-.", lw=1.2, label=rf"Median $S_{{\max}} = {np.median(smax_d1):.4f}$ bits")
    ax.set(
        title=rf"Bipartite entanglement entropy $S_{{\max}}$ across all {len(smax_d1)} non-degenerate ($d_k=1$) eigenstates",
        xlabel=r"Maximum bond-cut entanglement entropy $S_{\max} = \max_\ell S_\ell$ (bits)",
        ylabel="Number of eigenstates",
        xlim=(0.0, 4.0),
    )
    ax.grid(axis="y", alpha=0.25)
    ax.legend(frameon=True, framealpha=0.92, loc="upper left")
    fig.savefig(FIGURES_DIR / "fig_d1_entropy_hist.pdf", dpi=220)
    plt.close(fig)


def plot_p0_vs_p2_overview(s3_rows: dict[str, dict], npz_cache: dict[str, dict]) -> None:
    """Plot fig_P0_vs_P2_overview.pdf: direct comparison of P0 (E=7/8) and P2_01 (E=11/8) on [0, 500]."""
    prod_labels = [lbl for lbl, r in s3_rows.items() if r["set"] in ("P0", "P1", "P2") and lbl in npz_cache]
    if len(prod_labels) < 2:
        return

    apply_plot_style(font_size=11, title_size=12)
    fig, axes = plt.subplots(3, 1, figsize=(12.2, 8.2), sharex=True, layout="constrained")
    palette = {"P0": COLORS["blue"], "P2_01": COLORS["green"]}

    for idx, lbl in enumerate(prod_labels):
        dat = npz_cache[lbl]
        t = dat["Time"]
        col = palette.get(lbl, COLORS["orange"])
        lw = 1.25
        e_v = float(s3_rows[lbl]["E"])
        n_v = float(s3_rows[lbl]["peak_negativity"])
        g_v = float(s3_rows[lbl]["gamma1_min"])
        disp = rf"{lbl} ($E={e_v:.3f}J$, $\mathcal{{N}}_{{\max}}={n_v:.4f}$, $\gamma_{{1,\min}}={g_v:.2f}J$)"
        axes[0].plot(t, dat["MinPPT"], color=col, lw=lw, label=disp)
        axes[1].plot(t, np.minimum(dat["Rates"][:, 0], 0.0), color=col, lw=lw, label=disp)
        axes[2].plot(t, np.maximum(dat["MinOverlap"], 1e-16), color=col, lw=lw, label=disp)

    axes[0].axhline(0.0, color="0.35", ls="--", lw=0.9)
    axes[0].set(ylabel=r"$\lambda_{\min}(\rho_{AB}^{T_B})$", title=r"All bulk product eigenstates ($P_0$ vs $P_{2,01}$): partial transpose $\lambda_{\min}(t)$", xlim=(0, 500))
    axes[0].grid(axis="y", alpha=0.22)
    axes[0].legend(frameon=True, framealpha=0.92, loc="upper right")

    axes[1].axhline(0.0, color="0.35", ls="--", lw=0.9)
    axes[1].set(ylabel=r"$\gamma_1(t)/J$", title=r"Smallest canonical rate $\gamma_1(t)/J$ (rate spike in $P_0$ is absent in $P_{2,01}$)", xlim=(0, 500))
    axes[1].grid(axis="y", alpha=0.22)

    axes[2].set_yscale("log")
    axes[2].set(ylabel=r"$\min_{a<b}|\Gamma_{ab}(t)|$", xlabel=r"$Jt$", title=r"Minimum Schur branch overlap $\min_{a<b}|\Gamma_{ab}(t)|$", xlim=(0, 500))
    axes[2].grid(axis="y", which="both", alpha=0.22)

    fig.savefig(FIGURES_DIR / "fig_P0_vs_P2_overview.pdf", dpi=220)
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stride", type=int, default=1)
    args = parser.parse_args()

    t0 = time.perf_counter()
    suffix = "" if args.stride == 1 else f"_stride{args.stride}"

    s3_rows: dict[str, dict] = {}
    with (RESULTS_DIR / f"S3_summary{suffix}.csv").open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            s3_rows[r["label"]] = r

    s2_rows: dict[str, dict] = {}
    with (RESULTS_DIR / "S2_product_states.csv").open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            s2_rows[r["label"]] = r

    # Determine which P2 states to plot individually (all if <= 40; top 12 N_max + 12 lowest E if > 40)
    p2_all = [lbl for lbl, r in s3_rows.items() if r["set"] == "P2"]
    if len(p2_all) > 40:
        by_neg = sorted(p2_all, key=lambda k: float(s3_rows[k]["peak_negativity"]), reverse=True)[:12]
        by_e = sorted(p2_all, key=lambda k: float(s3_rows[k]["E"]))[:12]
        p2_plot = list(dict.fromkeys(by_neg + by_e))
    else:
        p2_plot = p2_all

    plot_labels = [
        lbl
        for lbl, r in s3_rows.items()
        if r["set"] in ("P0", "P1", "C") or lbl in p2_plot
    ]

    npz_cache: dict[str, dict] = {}
    for lbl in plot_labels:
        with np.load(RESULTS_DIR / f"S3_{lbl}{suffix}.npz") as z:
            npz_cache[lbl] = {k: z[k] for k in z.files}

    # Shared y-limits across P0 and all P1 states (per section 6.1)
    p0_p1 = [lbl for lbl in plot_labels if s3_rows[lbl]["set"] in ("P0", "P1")]
    ppt_min_p1 = min(float(np.min(npz_cache[k]["MinPPT"])) for k in p0_p1)
    ppt_max_p1 = max(float(np.max(npz_cache[k]["MinPPT"])) for k in p0_p1)
    ppt_ylim_shared = (min(-0.065, ppt_min_p1 * 1.08), max(0.127, ppt_max_p1 * 1.08))

    rate_min_p1 = min(float(np.nanmin(np.minimum(npz_cache[k]["Rates"][:, 0], 0.0))) for k in p0_p1)
    rate_ylim_shared = (min(-10.2, rate_min_p1 * 1.06), 0.35)

    fig_meta = {}
    for lbl in plot_labels:
        st_set = s3_rows[lbl]["set"]
        if st_set in ("P0", "P1"):
            pylim = ppt_ylim_shared
            rylim = rate_ylim_shared
        else:
            lmin_v = float(np.min(npz_cache[lbl]["MinPPT"]))
            lmax_v = float(np.max(npz_cache[lbl]["MinPPT"]))
            pylim = (min(-0.065, lmin_v * 1.08), max(0.127, lmax_v * 1.08))
            gmin_v = float(np.nanmin(np.minimum(npz_cache[lbl]["Rates"][:, 0], 0.0)))
            rylim = (min(-0.5, gmin_v * 1.08), 0.03 * abs(min(-0.5, gmin_v)))
        used_exp, max_mz = plot_single_state(lbl, s3_rows[lbl], s2_rows.get(lbl), npz_cache[lbl], pylim, rylim)
        fig_meta[lbl] = {"used_expanded_mz": used_exp, "max_abs_mz": max_mz}

    plot_p1_overview(p0_p1, s3_rows, npz_cache, ppt_ylim_shared, rate_ylim_shared)
    plot_summary_table(list(s3_rows.keys()), s3_rows)
    plot_p2_scatter(s3_rows)
    plot_d1_entropy_hist()
    plot_p0_vs_p2_overview(s3_rows, npz_cache)

    (RESULTS_DIR / f"S4_figure_metadata{suffix}.json").write_text(
        json.dumps(
            {
                "stride": args.stride,
                "heatmap_draw_stride": HEATMAP_STRIDE,
                "plotted_states": plot_labels,
                "p2_total": len(p2_all),
                "p2_plotted": p2_plot,
                "per_state": fig_meta,
                "elapsed_seconds": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"S4 generated {len(plot_labels)} state PDFs + comparison PDFs in {time.perf_counter()-t0:.2f}s")


if __name__ == "__main__":
    main()
