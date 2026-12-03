"""A4. Counterfactual diagnostics (ALL outputs explicitly labeled 'diagnostic').

Diagnostics:
  A4.1: All 1024 eigenstates of H_E as initial bulk states on [0, 500], dJt = 0.5.
  A4.2: Helix + perturbation psi = normalize(psi_helix + eps * xi), seed 12345.
  A4.3: Random-product ensemble across 20 Park-Miller seeds.
  A4.4: g-scaling for the helix only, g in {0.05, 0.1, 0.2} (with g=0.05 also extended to [0, 2000]).
  A4.5: Helix ket evolved without H_bnd (open XXZ chain without boundary fields).
"""

from __future__ import annotations

import csv
import time

import numpy as np

from common import (
    BRANCHES,
    G,
    N,
    PAIRS,
    RESULTS_DIR,
    build_bulk_hamiltonian,
    conditional_spectra,
    control_kets,
    negativity_two_qubit,
)
from a3_spectral import canonicalize_bulk_eigenbasis


THRESH = 1e-8


def conditional_spectra_for_params(bulk: np.ndarray, sigma_z: np.ndarray, g_val: float) -> list[tuple[np.ndarray, np.ndarray]]:
    spectra = []
    for edge in BRANCHES:
        a, b = (1 - 2 * int(bit) for bit in edge)
        fields = (g_val / 4.0) * (a * sigma_z[:, 0] + b * sigma_z[:, -1])
        spectra.append(np.linalg.eigh(bulk + np.diag(fields)))
    return spectra


def eval_single_ket_trajectory(
    ket: np.ndarray, times: np.ndarray, spectra: list[tuple[np.ndarray, np.ndarray]], refine_first_birth: bool = True
) -> tuple[float, float, float, float]:
    """Return (peak_negativity, time_at_peak, first_birth_grid, first_birth_refined)."""
    weights = [vecs.conj().T @ ket for _, vecs in spectra]
    n_pts = len(times)
    neg_all = np.empty(n_pts, dtype=float)
    lam_all = np.empty(n_pts, dtype=float)

    for start in range(0, n_pts, 500):
        stop = min(start + 500, n_pts)
        bt = times[start:stop]
        branches = np.stack(
            [(np.exp(-1j * bt[:, None] * evals) * w) @ vecs.T for (evals, vecs), w in zip(spectra, weights)],
            axis=1,
        )
        gamma = branches @ branches.conj().transpose(0, 2, 1)
        neg, lam_min = negativity_two_qubit(0.25 * gamma)
        neg_all[start:stop] = neg
        lam_all[start:stop] = lam_min

    idx_max = int(np.argmax(neg_all))
    peak_neg = float(neg_all[idx_max])
    t_peak = float(times[idx_max]) if peak_neg > THRESH else np.nan

    born = np.where(neg_all > THRESH)[0]
    if len(born) == 0:
        return peak_neg, t_peak, np.nan, np.nan

    i_b = int(born[0])
    t_birth_grid = float(times[i_b])
    t_birth_ref = t_birth_grid

    if refine_first_birth and i_b > 0:
        lo = float(times[i_b - 1])
        hi = float(times[i_b])
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            b_mid = np.array([(np.exp(-1j * mid * evals) * w) @ vecs.T for (evals, vecs), w in zip(spectra, weights)])
            g_mid = b_mid @ b_mid.conj().T
            _, lam_mid = negativity_two_qubit(0.25 * g_mid)
            if float(lam_mid) < 0.0:
                hi = mid
            else:
                lo = mid
        t_birth_ref = 0.5 * (lo + hi)

    return peak_neg, t_peak, t_birth_grid, t_birth_ref


def park_miller_product_ket(seed_init: int) -> np.ndarray:
    seed = seed_init

    def uniform() -> float:
        nonlocal seed
        seed = (16807 * seed) % 2147483647
        return seed / 2147483647.0

    ket = np.array([1.0 + 0j])
    for _ in range(N):
        u = uniform()
        phi = 2.0 * np.pi * uniform()
        ket = np.kron(ket, [np.sqrt(u), np.exp(1j * phi) * np.sqrt(1.0 - u)])
    return ket


def run_a4_1_eigenstate_scan(
    evals_E: np.ndarray,
    evecs_E: np.ndarray,
    clusters: list[np.ndarray],
    spectra: list[tuple[np.ndarray, np.ndarray]],
    sz1: np.ndarray,
    dt: float = 0.5,
) -> list[dict[str, str]]:
    t0 = time.perf_counter()
    dim = len(evals_E)
    times = np.arange(0.0, 500.0 + 0.5 * dt, dt)

    # Gap and multiplicity per eigenstate
    gap_of = np.zeros(dim, dtype=float)
    mult_of = np.zeros(dim, dtype=int)
    for cl in clusters:
        e_cl = evals_E[cl[0]]
        other = np.ones(dim, dtype=bool)
        other[cl] = False
        g_near = float(np.min(np.abs(evals_E[other] - e_cl)))
        gap_of[cl] = g_near
        mult_of[cl] = len(cl)

    # Exact omega_n and dressed sigma_1 in branch 01
    matched_E = np.zeros((4, dim), dtype=float)
    matched_ov = np.zeros((4, dim), dtype=float)
    for a_idx, (e_a, v_a) in enumerate(spectra):
        ov = np.abs(evecs_E.conj().T @ v_a)
        best = np.argmax(ov, axis=1)
        matched_E[a_idx] = e_a[best]
        matched_ov[a_idx] = ov[np.arange(dim), best]
    omega_exact_n = matched_E[0] + matched_E[3] - matched_E[1] - matched_E[2]
    match_min = np.min(matched_ov, axis=0)

    # Dressed state spread of S_1^z in branch 01 (and energy spread / g)
    e01, v01 = spectra[1]
    sz1_diag_01 = np.real(np.sum(v01.conj() * (sz1[:, None] * v01), axis=0))  # <m_01|S_1^z|m_01>
    w01 = np.abs(v01.conj().T @ evecs_E) ** 2  # (m_01, n)
    mean_sz1_dressed = sz1_diag_01 @ w01
    var_sz1_dressed = (sz1_diag_01**2) @ w01 - mean_sz1_dressed**2
    sigma1_dressed = np.sqrt(np.maximum(var_sz1_dressed, 0.0))

    mean_e01_dressed = e01 @ w01
    var_e01_dressed = (e01**2) @ w01 - mean_e01_dressed**2
    sigmaE01_over_g = np.sqrt(np.maximum(var_e01_dressed, 0.0)) / G

    # Express branch evolutions in H_00 eigenbasis so branch 0 needs no matmul!
    e0, v0 = spectra[0]
    C_branches = [v_a.conj().T @ evecs_E for _, v_a in spectra]
    W_to_0 = [np.eye(dim, dtype=complex)] + [v0.conj().T @ spectra[a][1] for a in (1, 2, 3)]

    peak_neg = np.zeros(dim, dtype=float)
    time_peak = np.full(dim, np.nan, dtype=float)
    birth_time = np.full(dim, np.nan, dtype=float)

    for t_val in times:
        phi0 = np.exp(-1j * t_val * e0)[:, None] * C_branches[0]
        phis = [phi0]
        for a in (1, 2, 3):
            e_a = spectra[a][0]
            phis.append(W_to_0[a] @ (np.exp(-1j * t_val * e_a)[:, None] * C_branches[a]))

        gamma_t = np.zeros((dim, 4, 4), dtype=complex)
        for idx_diag in range(4):
            gamma_t[:, idx_diag, idx_diag] = 1.0
        for a, b in PAIRS:
            ov_ab = np.sum(phis[b].conj() * phis[a], axis=0)
            gamma_t[:, a, b] = ov_ab
            gamma_t[:, b, a] = ov_ab.conj()

        neg_t, _ = negativity_two_qubit(0.25 * gamma_t)
        better = neg_t > peak_neg
        peak_neg[better] = neg_t[better]
        time_peak[better] = t_val

        newly_born = np.isnan(birth_time) & (neg_t > THRESH)
        birth_time[newly_born] = t_val

    rows = []
    for n in range(dim):
        rows.append(
            {
                "mode": "diagnostic",
                "n": str(n + 1),
                "E_n": f"{evals_E[n]:.10g}",
                "multiplicity": str(mult_of[n]),
                "gap_nearest": f"{gap_of[n]:.10g}",
                "omega_exact_n": f"{omega_exact_n[n]:.10g}",
                "abs_omega_exact_n": f"{abs(omega_exact_n[n]):.10g}",
                "match_overlap_min": f"{match_min[n]:.6f}",
                "sigma1_dressed": f"{sigma1_dressed[n]:.10g}",
                "sigmaE01_over_g": f"{sigmaE01_over_g[n]:.10g}",
                "peak_negativity": f"{peak_neg[n]:.10g}",
                "time_peak_negativity": f"{time_peak[n]:.6g}" if peak_neg[n] > THRESH else "none",
                "first_birth_time": f"{birth_time[n]:.6g}" if not np.isnan(birth_time[n]) else "none",
            }
        )

    out_path = RESULTS_DIR / "A4_1_eigenstates_diagnostic.csv"
    with out_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    n_ent = int(np.sum(peak_neg > THRESH))
    n_deg8_ent = int(np.sum((np.abs(evals_E - 0.875) < 1e-8) & (peak_neg > THRESH)))
    print(
        f"A4.1 [diagnostic] 1024 eigenstates ({len(times)} pts, {time.perf_counter()-t0:.2f}s): "
        f"{n_ent}/1024 entangle (>1e-8); max peak_neg = {float(np.max(peak_neg)):.6f}; "
        f"in E=7/8 cluster: {n_deg8_ent}/8 entangle"
    )
    return rows


def main() -> None:
    t_all = time.perf_counter()
    kets = control_kets()
    spectra, sigma_z = conditional_spectra()
    bulk, _ = build_bulk_hamiltonian()
    sz1 = 0.5 * sigma_z[:, 0]
    szN = 0.5 * sigma_z[:, -1]

    evals_raw, evecs_raw = np.linalg.eigh(bulk)
    evals_E, evecs_E, clusters, _ = canonicalize_bulk_eigenbasis(evals_raw, evecs_raw, sz1, szN, deg_tol=1e-8)

    # --- A4.1: All 1024 eigenstates ---
    a4_1_rows = run_a4_1_eigenstate_scan(evals_E, evecs_E, clusters, spectra, sz1, dt=0.5)

    # --- A4.2: Helix + perturbation ---
    times_500 = np.arange(0.0, 500.0 + 0.25, 0.5)
    helix = kets["Helix"]
    rng = np.random.default_rng(12345)
    xi = rng.standard_normal(len(helix)) + 1j * rng.standard_normal(len(helix))
    xi /= np.linalg.norm(xi)

    a4_2_rows = []
    for eps in (0.0, 0.01, 0.03, 0.1, 0.3, 1.0):
        psi = helix + eps * xi
        psi /= np.linalg.norm(psi)
        p_n = np.abs(evecs_E.conj().T @ psi) ** 2
        pr = float(1.0 / np.sum(p_n**2))
        cl_pops = np.array([np.sum(p_n[cl]) for cl in clusters])
        pr_eig = float(1.0 / np.sum(cl_pops**2))
        w_helix_subspace = float(np.sum(p_n[np.abs(evals_E - 0.875) < 1e-8]))
        peak_neg, t_peak, t_birth_grid, t_birth_ref = eval_single_ket_trajectory(psi, times_500, spectra)
        a4_2_rows.append(
            {
                "mode": "diagnostic",
                "seed": "12345",
                "epsilon": f"{eps:g}",
                "weight_E_0p875": f"{w_helix_subspace:.8f}",
                "PR": f"{pr:.8g}",
                "PR_eigenspace": f"{pr_eig:.8g}",
                "peak_negativity": f"{peak_neg:.10g}",
                "time_peak_negativity": f"{t_peak:.6g}" if not np.isnan(t_peak) else "none",
                "first_birth_grid_dJt0p5": f"{t_birth_grid:.6g}" if not np.isnan(t_birth_grid) else "none",
                "first_birth_refined": f"{t_birth_ref:.8f}" if not np.isnan(t_birth_ref) else "none",
            }
        )
        print(f"A4.2 [diagnostic] eps={eps:4g}: PR={pr:.3f} (eig {pr_eig:.3f}), peak_neg={peak_neg:.6e}, t_birth={a4_2_rows[-1]['first_birth_refined']}")

    with (RESULTS_DIR / "A4_2_helix_perturbation_diagnostic.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(a4_2_rows[0].keys()))
        writer.writeheader()
        writer.writerows(a4_2_rows)

    # --- A4.3: Random-product ensemble (20 Park-Miller seeds) ---
    seeds_20 = [
        271828,
        314159,
        161803,
        141421,
        173205,
        223606,
        244949,
        264575,
        100001,
        200003,
        300007,
        400009,
        500009,
        600011,
        700001,
        800011,
        900001,
        123457,
        654321,
        987653,
    ]
    a4_3_rows = []
    for sd in seeds_20:
        rp_ket = park_miller_product_ket(sd)
        p_n = np.abs(evecs_E.conj().T @ rp_ket) ** 2
        pr = float(1.0 / np.sum(p_n**2))
        peak_neg, t_peak, t_birth_grid, _ = eval_single_ket_trajectory(rp_ket, times_500, spectra, refine_first_birth=False)
        a4_3_rows.append(
            {
                "mode": "diagnostic",
                "seed": str(sd),
                "PR": f"{pr:.8g}",
                "peak_negativity": f"{peak_neg:.10g}",
                "entangled_gt_1e8": "yes" if peak_neg > THRESH else "no",
                "first_birth_time": f"{t_birth_grid:.6g}" if not np.isnan(t_birth_grid) else "none",
            }
        )
    max_rp_neg = max(float(r["peak_negativity"]) for r in a4_3_rows)
    n_rp_ent = sum(1 for r in a4_3_rows if r["entangled_gt_1e8"] == "yes")
    print(f"A4.3 [diagnostic] 20 random-product seeds: {n_rp_ent}/20 entangle (>1e-8), max peak_neg = {max_rp_neg:.6e}")

    with (RESULTS_DIR / "A4_3_random_product_seeds_diagnostic.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(a4_3_rows[0].keys()))
        writer.writeheader()
        writer.writerows(a4_3_rows)

    # --- A4.4: g-scaling for the helix only ---
    a4_4_rows = []
    for g_val, window_end, window_label in [
        (0.05, 500.0, "main_window_[0,500]"),
        (0.05, 2000.0, "outside_main_window_[0,2000]"),
        (0.10, 500.0, "main_window_[0,500]_archived"),
        (0.20, 500.0, "main_window_[0,500]"),
    ]:
        spec_g = spectra if abs(g_val - 0.10) < 1e-12 else conditional_spectra_for_params(bulk, sigma_z, g_val)
        t_grid = np.arange(0.0, window_end + 0.25, 0.5)
        peak_neg, t_peak, t_birth_grid, t_birth_ref = eval_single_ket_trajectory(helix, t_grid, spec_g, refine_first_birth=True)
        g2_t_birth = (g_val**2) * t_birth_ref if not np.isnan(t_birth_ref) else np.nan
        g1_t_birth = g_val * t_birth_ref if not np.isnan(t_birth_ref) else np.nan
        a4_4_rows.append(
            {
                "mode": "diagnostic",
                "g": f"{g_val:g}",
                "window": window_label,
                "Jt_max": f"{window_end:g}",
                "peak_negativity": f"{peak_neg:.10g}",
                "time_peak_negativity": f"{t_peak:.6g}" if not np.isnan(t_peak) else "none",
                "first_birth_grid_dJt0p5": f"{t_birth_grid:.6g}" if not np.isnan(t_birth_grid) else "none",
                "first_birth_refined": f"{t_birth_ref:.8f}" if not np.isnan(t_birth_ref) else "none",
                "g2_times_t_birth": f"{g2_t_birth:.8f}" if not np.isnan(g2_t_birth) else "none",
                "g_times_t_birth": f"{g1_t_birth:.8f}" if not np.isnan(g1_t_birth) else "none",
            }
        )
        print(
            f"A4.4 [diagnostic] g={g_val:4g} ({window_label}): peak_neg={peak_neg:.6f} @ {a4_4_rows[-1]['time_peak_negativity']}, "
            f"t_birth={a4_4_rows[-1]['first_birth_refined']}, g^2*t*={a4_4_rows[-1]['g2_times_t_birth']}"
        )

    with (RESULTS_DIR / "A4_4_g_scaling_diagnostic.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(a4_4_rows[0].keys()))
        writer.writeheader()
        writer.writerows(a4_4_rows)

    # --- A4.5: Helix ket without H_bnd ---
    bulk_nobnd, _ = build_bulk_hamiltonian(include_boundary=False)
    ev_nb, evec_nb = np.linalg.eigh(bulk_nobnd)
    p_nb = np.abs(evec_nb.conj().T @ helix) ** 2
    pr_nb = float(1.0 / np.sum(p_nb**2))
    e_mean_nb = float(np.real(helix.conj() @ (bulk_nobnd @ helix)))
    eig_res_nb = float(np.linalg.norm(bulk_nobnd @ helix - e_mean_nb * helix))
    spec_nb = conditional_spectra_for_params(bulk_nobnd, sigma_z, G)
    peak_nb, t_peak_nb, t_birth_nb, t_birth_ref_nb = eval_single_ket_trajectory(helix, times_500, spec_nb)
    a4_5_rows = [
        {
            "mode": "diagnostic",
            "case": "Helix_without_Hbnd",
            "E_mean": f"{e_mean_nb:.10g}",
            "eigenstate_residual": f"{eig_res_nb:.10g}",
            "PR": f"{pr_nb:.10g}",
            "peak_negativity": f"{peak_nb:.10g}",
            "time_peak_negativity": f"{t_peak_nb:.6g}" if not np.isnan(t_peak_nb) else "none",
            "first_birth_refined": f"{t_birth_ref_nb:.8f}" if not np.isnan(t_birth_ref_nb) else "none",
        }
    ]
    with (RESULTS_DIR / "A4_5_no_boundary_diagnostic.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(a4_5_rows[0].keys()))
        writer.writeheader()
        writer.writerows(a4_5_rows)
    print(f"A4.5 [diagnostic] Helix without H_bnd: residual={eig_res_nb:.4f}, PR={pr_nb:.3f}, peak_neg={peak_nb:.6e}")

    # Write A4_summary.md
    ent_rows = [r for r in a4_1_rows if r["first_birth_time"] != "none"]
    ent_rows_sorted = sorted(ent_rows, key=lambda r: float(r["peak_negativity"]), reverse=True)
    md_lines = [
        "# A4 Counterfactual Diagnostics Summary (Diagnostic Runs)",
        "",
        "All runs in A4 modify either the initial state, the coupling $g$, or the boundary Hamiltonian $H_{\\mathrm{bnd}}$, and are strictly **diagnostic**.",
        "",
        "## A4.1 All 1,024 Eigenstates of $H_E$ ($\\Delta Jt = 0.5$, $Jt \\in [0, 500]$, diagnostic)",
        f"- Total eigenstates with peak negativity $> 10^{{-8}}$ on $[0, 500]$: **{len(ent_rows)} / 1024** ({100.0*len(ent_rows)/1024.0:.2f}%).",
        f"- Maximum peak negativity across all 1,024 eigenstates: **{max(float(r['peak_negativity']) for r in a4_1_rows):.8f}**.",
        "",
        "Top 10 entangling eigenstates (diagnostic):",
        "",
        "| $n$ | $E_n$ | Mult. | Nearest gap | $\\omega_n^{\\mathrm{exact}}$ | $\\sigma_1^{\\mathrm{dressed}}$ | Peak negativity | Birth $Jt$ |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for r in ent_rows_sorted[:10]:
        md_lines.append(
            f"| {r['n']} | {r['E_n']} | {r['multiplicity']} | {r['gap_nearest']} | {r['omega_exact_n']} | {r['sigma1_dressed']} | {r['peak_negativity']} | {r['first_birth_time']} |"
        )

    md_lines += [
        "",
        "## A4.2 Helix + Gaussian Perturbation $\\psi \\propto \\psi_{\\mathrm{helix}} + \\varepsilon \\xi$ ($\\|\\xi\\|=1$, seed 12345, diagnostic)",
        "",
        "| $\\varepsilon$ | Weight in $E=7/8$ | PR (canonical) | PR (eigenspace) | Peak negativity | Refined birth $Jt^*$ |",
        "|---:|---:|---:|---:|---:|---:|",
    ]
    for r in a4_2_rows:
        md_lines.append(
            f"| {r['epsilon']} | {r['weight_E_0p875']} | {r['PR']} | {r['PR_eigenspace']} | {r['peak_negativity']} | {r['first_birth_refined']} |"
        )

    md_lines += [
        "",
        "## A4.3 Random-Product Ensemble (20 Park–Miller Seeds, diagnostic)",
        f"- Entangled realizations ($\\mathcal{{N}} > 10^{{-8}}$ on $[0, 500]$): **{n_rp_ent} / 20**.",
        f"- Maximum peak negativity across all 20 seeds: **{max_rp_neg:.6e}**.",
        "- Seeds tested: `" + ", ".join(str(s) for s in seeds_20) + "`.",
        "",
        "| Seed | PR | Peak negativity | Entangled ($>10^{-8}$) |",
        "|---:|---:|---:|---|",
    ]
    for r in a4_3_rows:
        md_lines.append(f"| {r['seed']} | {r['PR']} | {r['peak_negativity']} | {r['entangled_gt_1e8']} |")

    md_lines += [
        "",
        "## A4.4 Coupling $g$-Scaling for Helix Only (diagnostic)",
        "",
        "| $g$ | Window | Peak negativity | Peak $Jt$ | Refined birth $Jt^*$ | $g^2 Jt^*$ | $g Jt^*$ |",
        "|---:|---|---:|---:|---:|---:|---:|",
    ]
    for r in a4_4_rows:
        md_lines.append(
            f"| {r['g']} | `{r['window']}` | {r['peak_negativity']} | {r['time_peak_negativity']} | {r['first_birth_refined']} | {r['g2_times_t_birth']} | {r['g_times_t_birth']} |"
        )

    md_lines += [
        "",
        "## A4.5 Helix Ket with $H_{\\mathrm{bnd}}$ Removed (diagnostic)",
        "",
        "| Case | $\\langle H_E^{\\mathrm{no\\text{-}bnd}}\\rangle$ | $\\|(H_E^{\\mathrm{no\\text{-}bnd}} - \\bar E)\\psi\\|$ | PR | Peak negativity | Birth $Jt^*$ |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for r in a4_5_rows:
        md_lines.append(
            f"| `{r['case']}` | {r['E_mean']} | {r['eigenstate_residual']} | {r['PR']} | {r['peak_negativity']} | {r['first_birth_refined']} |"
        )

    (RESULTS_DIR / "A4_summary.md").write_text("\n".join(md_lines) + "\n", encoding="utf-8")
    print(f"A4 total elapsed: {time.perf_counter()-t_all:.2f}s")


if __name__ == "__main__":
    main()
