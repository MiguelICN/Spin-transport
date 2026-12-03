"""Part B (B1, B2, B3): Exact analytical toy models, numerical verification (<1e-10), and Helix reduced-model fits."""

from __future__ import annotations

import csv
import time

import numpy as np

from common import (
    BRANCHES,
    DELTA,
    G,
    J,
    PAIRS,
    RESULTS_DIR,
    build_bulk_hamiltonian,
    load_run,
    negativity_two_qubit,
    overlaps_to_gamma,
    partial_transpose_b,
)
from a1_reduced import wootters_concurrence


# ---------------------------------------------------------------------------
# B1: Phenomenological dephased CZ(theta)|++> model
# ---------------------------------------------------------------------------
def b1_rho(theta: float | np.ndarray, p: float, q: float, r: float = 1.0) -> np.ndarray:
    """Build 4x4 state rho(theta, p, q, r) with R = p*q*r on double-flip entries."""
    R = p * q * r
    e_m = np.exp(-1j * theta)
    e_p = np.exp(1j * theta)
    rho = 0.25 * np.array(
        [
            [1.0, q, p, R * e_m],
            [q, 1.0, R, p * e_m],
            [p, R, 1.0, q * e_m],
            [R * e_p, p * e_p, q * e_p, 1.0],
        ],
        dtype=complex,
    )
    return rho


def b1_lambda_min_analytic(
    theta: np.ndarray | float, p: np.ndarray | float, q: np.ndarray | float, r: np.ndarray | float = 1.0
) -> np.ndarray | float:
    """Exact closed-form smallest PT eigenvalue of rho(theta, p, q, r).

    On the physical PSD domain max(0, p+q-1) <= R <= 1-|p-q| (with R = p*q*r),
    ev_sym = 1 + R - sqrt(p^2 + q^2 + 2pq cos(theta)) >= 0 always, so every negative
    PT eigenvalue comes from ev_anti = 1 - R - sqrt(p^2 + q^2 - 2pq cos(theta)).
    Taking min(ev_anti, ev_sym)/4 is exact everywhere.
    """
    R = p * q * r
    rad_minus = np.sqrt(np.maximum(0.0, (p - q) ** 2 + 4.0 * p * q * np.sin(0.5 * theta) ** 2))
    rad_plus = np.sqrt(np.maximum(0.0, (p - q) ** 2 + 4.0 * p * q * np.cos(0.5 * theta) ** 2))
    ev_anti = 0.25 * (1.0 - R - rad_minus)
    ev_sym = 0.25 * (1.0 + R - rad_plus)
    return np.minimum(ev_anti, ev_sym)


def b1_theta_c(p: np.ndarray | float, q: np.ndarray | float, r: np.ndarray | float = 1.0) -> np.ndarray | float:
    """Exact separability boundary theta_c(p, q, r) in [0, pi], or NaN if unentanglable for any theta."""
    R = p * q * r
    num = (1.0 - R) ** 2 - (p - q) ** 2
    denom = 4.0 * np.maximum(p * q, 1e-30)
    ratio = num / denom
    ratio_arr = np.asarray(ratio, dtype=float)
    out = np.full_like(ratio_arr, np.nan, dtype=float)
    zero_mask = ratio_arr <= 0.0
    valid_mask = (ratio_arr > 0.0) & (ratio_arr <= 1.0)
    out[zero_mask] = 0.0
    out[valid_mask] = 2.0 * np.arcsin(np.sqrt(ratio_arr[valid_mask]))
    return float(out) if np.ndim(ratio) == 0 else out


def verify_and_fit_b1() -> dict[str, float]:
    rng = np.random.default_rng(20261127)
    max_pt_err = 0.0
    for _ in range(1000):
        p = rng.uniform(0.05, 1.0)
        q = rng.uniform(0.05, 1.0)
        # Physical PSD domain: max(0, p + q - 1) <= R <= 1 - |p - q|
        r_lo = max(0.0, p + q - 1.0)
        r_hi = 1.0 - abs(p - q)
        R = rng.uniform(r_lo, r_hi)
        r = R / (p * q)
        th = rng.uniform(-2.0 * np.pi, 2.0 * np.pi)
        rho = b1_rho(th, p, q, r)
        assert float(np.min(np.linalg.eigvalsh(rho))) >= -1e-14
        _, lam_num = negativity_two_qubit(rho)
        lam_ana = b1_lambda_min_analytic(th, p, q, r)
        # Also verify anti-block formula alone whenever entangled (lam_num < 0)
        if float(lam_num) < -1e-12:
            ev_anti_only = 0.25 * (1.0 - R - np.sqrt((p - q) ** 2 + 4.0 * p * q * np.sin(0.5 * th) ** 2))
            assert abs(float(lam_num) - float(ev_anti_only)) < 1e-13
        max_pt_err = max(max_pt_err, abs(float(lam_num) - float(lam_ana)))
    assert max_pt_err < 1e-12, f"B1 PT eigenvalue formula error: {max_pt_err}"

    # Pure limit p = q = r = 1 concurrence check: C = |sin(theta/2)|
    thetas = np.linspace(-2.0 * np.pi, 2.0 * np.pi, 501)
    rhos_pure = np.stack([b1_rho(th, 1.0, 1.0, 1.0) for th in thetas], axis=0)
    c_num = wootters_concurrence(rhos_pure)
    c_ana = np.abs(np.sin(0.5 * thetas))
    max_conc_err = float(np.max(np.abs(c_num - c_ana)))
    assert max_conc_err < 1e-12, f"B1 pure concurrence error: {max_conc_err}"

    # Save separability boundary curve theta_c(p, p, r) for p in [0.02, 1]
    p_grid = np.linspace(0.02, 1.0, 491)
    th_r1 = b1_theta_c(p_grid, p_grid, 1.0)
    # Also fixed double-flip coherence R = 0.70 (representative of Helix)
    th_R07 = b1_theta_c(p_grid, p_grid, 0.70 / (p_grid**2))
    th_R085 = b1_theta_c(p_grid, p_grid, 0.85 / (p_grid**2))
    with (RESULTS_DIR / "B1_separability_boundary.csv").open("w", encoding="utf-8", newline="") as f:
        f.write("p,theta_c_r1,theta_c_R0p70,theta_c_R0p85\n")
        for pv, tc1, tc7, tc85 in zip(p_grid, th_r1, th_R07, th_R085):
            s1 = f"{tc1:.10g}" if not np.isnan(tc1) else ""
            s7 = f"{tc7:.10g}" if not np.isnan(tc7) else ""
            s85 = f"{tc85:.10g}" if not np.isnan(tc85) else ""
            f.write(f"{pv:.6f},{s1},{s7},{s85}\n")

    # Fit Helix Gamma(t) on stride-10 grid (5001 points) to both:
    # (a) Uncorrelated B1 (r=1, up to local Z rotations alpha, beta): parameters (p, q, theta, alpha, beta)
    # (b) Correlated B1 (general R = p*q*r, up to local Z rotations alpha, beta): parameters (p, q, R, theta, alpha, beta)
    data, overlaps, _ = load_run("Helix")
    sel = slice(None, None, 10)  # 5001 times, dt = 0.1
    times = data[sel, 0]
    min_ppt_true = data[sel, 3]
    ov = overlaps[sel]  # columns: 00_01, 00_10, 00_11, 01_10, 01_11, 10_11

    # Exact closed-form amplitude & phase estimators in local-Z gauge:
    # Model overlaps:
    #   c_00_01 = q * exp(-i beta)
    #   c_10_11 = q * exp(-i (beta + theta))
    #   c_00_10 = p * exp(-i alpha)
    #   c_01_11 = p * exp(-i (alpha + theta))
    #   c_00_11 = R * exp(-i (alpha + beta + theta))
    #   c_01_10 = R * exp(-i (beta - alpha))
    q_fit = 0.5 * (np.abs(ov[:, 0]) + np.abs(ov[:, 5]))
    p_fit = 0.5 * (np.abs(ov[:, 1]) + np.abs(ov[:, 4]))
    R_fit = 0.5 * (np.abs(ov[:, 2]) + np.abs(ov[:, 3]))
    theta_mod = np.angle(ov[:, 0] * np.conj(ov[:, 5]) + ov[:, 1] * np.conj(ov[:, 4]))
    theta_unwrapped = np.unwrap(np.angle(ov[:, 0] * np.conj(ov[:, 5])))

    # Optimal local phases beta, alpha for each t
    beta_fit = -np.angle(ov[:, 0] + ov[:, 5] * np.exp(1j * theta_mod))
    alpha_fit = -np.angle(ov[:, 1] + ov[:, 4] * np.exp(1j * theta_mod))

    def build_model_ov(p_v: np.ndarray, q_v: np.ndarray, R_v: np.ndarray) -> np.ndarray:
        return np.column_stack(
            [
                q_v * np.exp(-1j * beta_fit),
                p_v * np.exp(-1j * alpha_fit),
                R_v * np.exp(-1j * (alpha_fit + beta_fit + theta_mod)),
                R_v * np.exp(-1j * (beta_fit - alpha_fit)),
                p_v * np.exp(-1j * (alpha_fit + theta_mod)),
                q_v * np.exp(-1j * (beta_fit + theta_mod)),
            ]
        )

    # For uncorrelated r=1 (R = p*q), refine (p, q) by 5 Gauss-Newton / coordinate steps on magnitudes
    p_r1 = p_fit.copy()
    q_r1 = q_fit.copy()
    a01 = np.abs(ov[:, 0]) + np.abs(ov[:, 5])
    a10 = np.abs(ov[:, 1]) + np.abs(ov[:, 4])
    # Include projection of double-flip terms onto model phases
    re_double = np.real(
        ov[:, 2] * np.exp(1j * (alpha_fit + beta_fit + theta_mod))
        + ov[:, 3] * np.exp(1j * (beta_fit - alpha_fit))
    )
    for _ in range(12):
        p_r1 = np.clip((a10 + q_r1 * re_double) / (2.0 + 2.0 * q_r1**2), 1e-6, 1.0)
        q_r1 = np.clip((a01 + p_r1 * re_double) / (2.0 + 2.0 * p_r1**2), 1e-6, 1.0)

    ov_mod_r1 = build_model_ov(p_r1, q_r1, p_r1 * q_r1)
    ov_mod_corr = build_model_ov(p_fit, q_fit, R_fit)
    ov_mag_only_err_corr = np.sqrt(
        (
            (np.abs(ov[:, 0]) - q_fit) ** 2
            + (np.abs(ov[:, 5]) - q_fit) ** 2
            + (np.abs(ov[:, 1]) - p_fit) ** 2
            + (np.abs(ov[:, 4]) - p_fit) ** 2
            + (np.abs(ov[:, 2]) - R_fit) ** 2
            + (np.abs(ov[:, 3]) - R_fit) ** 2
        )
        / 6.0
    )

    rms_r1 = np.sqrt(np.mean(np.abs(ov - ov_mod_r1) ** 2, axis=1))
    rms_corr = np.sqrt(np.mean(np.abs(ov - ov_mod_corr) ** 2, axis=1))

    lam_pred_r1 = b1_lambda_min_analytic(theta_unwrapped, p_r1, q_r1, 1.0)
    r_eff = R_fit / np.maximum(p_fit * q_fit, 1e-15)
    lam_pred_corr = b1_lambda_min_analytic(theta_unwrapped, p_fit, q_fit, r_eff)
    th_c_r1 = b1_theta_c(p_r1, q_r1, 1.0)
    th_c_corr = b1_theta_c(p_fit, q_fit, r_eff)

    fit_arr = np.column_stack(
        [
            times,
            theta_unwrapped,
            p_r1,
            q_r1,
            rms_r1,
            lam_pred_r1,
            p_fit,
            q_fit,
            R_fit,
            r_eff,
            rms_corr,
            ov_mag_only_err_corr,
            lam_pred_corr,
            min_ppt_true,
            np.where(np.isnan(th_c_corr), -1.0, th_c_corr),
        ]
    )
    with (RESULTS_DIR / "B1_helix_fit.csv").open("w", encoding="utf-8", newline="") as f:
        f.write(
            "Time,theta,p_r1,q_r1,rms_residual_r1,lam_min_r1,p_corr,q_corr,R_corr,r_corr,"
            "rms_residual_corr,rms_mag_residual_corr,lam_min_corr,lam_min_true,theta_c_corr\n"
        )
        np.savetxt(f, fit_arr, delimiter=",", fmt="%.10g")

    # Check birth time predicted by correlated B1 model: theta_wrapped > theta_c_corr
    born_corr = np.where(lam_pred_corr < -1e-8)[0]
    t_birth_corr = float(times[born_corr[0]]) if len(born_corr) > 0 else np.nan
    born_r1 = np.where(lam_pred_r1 < -1e-8)[0]
    t_birth_r1 = float(times[born_r1[0]]) if len(born_r1) > 0 else np.nan

    return {
        "b1_max_pt_formula_err": max_pt_err,
        "b1_max_pure_conc_err": max_conc_err,
        "b1_mean_rms_r1": float(np.mean(rms_r1)),
        "b1_mean_rms_corr": float(np.mean(rms_corr)),
        "b1_mean_mag_rms_corr": float(np.mean(ov_mag_only_err_corr)),
        "b1_rms_lam_err_corr": float(np.sqrt(np.mean((lam_pred_corr - min_ppt_true) ** 2))),
        "b1_t_birth_r1": t_birth_r1,
        "b1_t_birth_corr": t_birth_corr,
    }


# ---------------------------------------------------------------------------
# B2: Exact two-site bulk (A-1-2-B, no transverse field)
# ---------------------------------------------------------------------------
def b2_analytic_gamma_singlet_triplet(
    times: np.ndarray, j_val: float = J, g_val: float = G, state: str = "singlet"
) -> tuple[np.ndarray, np.ndarray]:
    """Return exact (gamma (T,4,4), lam_min (T,)) for |S> or |T0> with g_A = g_B = g."""
    om = 0.5 * np.sqrt(j_val**2 + g_val**2)
    sgn = 1.0 if state == "singlet" else -1.0
    z = np.exp(1j * sgn * 0.5 * j_val * times) * (
        np.cos(om * times) - 1j * sgn * (0.5 * j_val / om) * np.sin(om * times)
    )
    r12 = (j_val**2 + (g_val**2) * np.cos(2.0 * om * times)) / (j_val**2 + g_val**2)

    t_len = len(times)
    gam = np.zeros((t_len, 4, 4), dtype=complex)
    for k in range(4):
        gam[:, k, k] = 1.0
    gam[:, 0, 1] = z
    gam[:, 0, 2] = z
    gam[:, 0, 3] = 1.0
    gam[:, 1, 2] = r12
    gam[:, 1, 3] = np.conj(z)
    gam[:, 2, 3] = np.conj(z)
    for a, b in PAIRS:
        gam[:, b, a] = np.conj(gam[:, a, b])

    A_t = 0.25 * (1.0 - r12)  # g^2 / (2(J^2+g^2)) * sin^2(om*t) >= 0
    B_t = 0.5 * np.abs(np.imag(z))
    lam_min = 0.5 * (A_t - np.sqrt(A_t**2 + 4.0 * B_t**2))
    return gam, lam_min


def b2_analytic_gamma_neel(times: np.ndarray, j_val: float = J, g_val: float = G) -> tuple[np.ndarray, np.ndarray]:
    """Exact (gamma, lam_min=0) for |up, down> with g_A = g_B = g."""
    om = 0.5 * np.sqrt(j_val**2 + g_val**2)
    denom = np.sqrt(j_val**2 + g_val**2)
    c_j = np.cos(0.5 * j_val * times)
    s_j = np.sin(0.5 * j_val * times)
    c_o = np.cos(om * times)
    s_o = np.sin(om * times)

    g01 = c_j * c_o + (j_val * s_j + 1j * g_val * c_j) * s_o / denom
    g10 = np.conj(g01)
    g01_10 = (j_val**2 + (g_val**2) * np.cos(2.0 * om * times) - 1j * g_val * denom * np.sin(2.0 * om * times)) / (
        j_val**2 + g_val**2
    )

    t_len = len(times)
    gam = np.zeros((t_len, 4, 4), dtype=complex)
    for k in range(4):
        gam[:, k, k] = 1.0
    gam[:, 0, 1] = g01
    gam[:, 0, 2] = g10
    gam[:, 0, 3] = 1.0
    gam[:, 1, 2] = g01_10
    gam[:, 1, 3] = g10
    gam[:, 2, 3] = g01
    for a, b in PAIRS:
        gam[:, b, a] = np.conj(gam[:, a, b])

    lam_min = np.zeros(t_len, dtype=float)
    return gam, lam_min


def b2_analytic_gamma_polarized(
    times: np.ndarray, g_A: float = G, g_B: float = G
) -> tuple[np.ndarray, np.ndarray]:
    """Exact (gamma, lam_min=0) for |up, up>."""
    s_pairs = [(0.5, 0.5), (0.5, -0.5), (-0.5, 0.5), (-0.5, -0.5)]
    phases = np.stack([np.exp(-0.5j * (g_A * sA + g_B * sB) * times) for sA, sB in s_pairs], axis=1)
    gam = phases[:, :, None] * np.conj(phases[:, None, :])
    return gam, np.zeros(len(times), dtype=float)


def b2_analytic_gamma_general_ket(
    psi0: np.ndarray, times: np.ndarray, j_val: float = J, delta_val: float = DELTA, g_A: float = G, g_B: float = G
) -> np.ndarray:
    """Closed-form conditional propagator in S^z = +1, 0, -1 blocks for any 2-site initial ket."""
    s_pairs = [(0.5, 0.5), (0.5, -0.5), (-0.5, 0.5), (-0.5, -0.5)]
    branches = np.zeros((len(times), 4, 4), dtype=complex)
    for a_idx, (sA, sB) in enumerate(s_pairs):
        e_up = 0.25 * j_val * delta_val + 0.5 * (g_A * sA + g_B * sB)
        e_dn = 0.25 * j_val * delta_val - 0.5 * (g_A * sA + g_B * sB)
        branches[:, a_idx, 0] = np.exp(-1j * e_up * times) * psi0[0]
        branches[:, a_idx, 3] = np.exp(-1j * e_dn * times) * psi0[3]

        del_a = 0.5 * (g_A * sA - g_B * sB)
        om_a = np.sqrt(0.25 * j_val**2 + del_a**2)
        pref = np.exp(0.25j * j_val * delta_val * times)
        c_t = np.cos(om_a * times)
        s_over_om = np.sin(om_a * times) / om_a if om_a > 1e-15 else times
        u11 = pref * (c_t - 1j * del_a * s_over_om)
        u12 = pref * (-1j * 0.5 * j_val * s_over_om)
        u22 = pref * (c_t + 1j * del_a * s_over_om)
        branches[:, a_idx, 1] = u11 * psi0[1] + u12 * psi0[2]
        branches[:, a_idx, 2] = u12 * psi0[1] + u22 * psi0[2]

    return branches @ branches.conj().transpose(0, 2, 1)


def verify_and_run_b2() -> dict[str, float]:
    # Build numerical 2-site Hamiltonians via the same code path as N=10
    bulk2, sz2 = build_bulk_hamiltonian(n_sites=2, j_coupling=J, delta=DELTA, include_boundary=False)
    spectra2 = []
    for edge in BRANCHES:
        a, b = (1 - 2 * int(bit) for bit in edge)
        fields = (G / 4.0) * (a * sz2[:, 0] + b * sz2[:, -1])
        spectra2.append(np.linalg.eigh(bulk2 + np.diag(fields)))

    # Initial states (i)-(iv)
    ket_S = np.array([0.0, 1.0, -1.0, 0.0], dtype=complex) / np.sqrt(2.0)
    ket_T0 = np.array([0.0, 1.0, 1.0, 0.0], dtype=complex) / np.sqrt(2.0)
    ket_neel = np.array([0.0, 1.0, 0.0, 0.0], dtype=complex)
    ket_pol = np.array([1.0, 0.0, 0.0, 0.0], dtype=complex)
    # Fixed generic product state (Park-Miller seed 271828 for N=2!)
    seed = 271828

    def pm_u() -> float:
        nonlocal seed
        seed = (16807 * seed) % 2147483647
        return seed / 2147483647.0

    ket_prod = np.array([1.0 + 0j])
    for _ in range(2):
        u = pm_u()
        ph = 2.0 * np.pi * pm_u()
        ket_prod = np.kron(ket_prod, [np.sqrt(u), np.exp(1j * ph) * np.sqrt(1.0 - u)])

    times = np.linspace(0.0, 700.0, 1401)  # dt = 0.5 up to 700 to show full singlet peak at 2*pi/omega ~ 630!

    states = [
        ("Singlet", ket_S),
        ("TripletT0", ket_T0),
        ("Neel", ket_neel),
        ("Polarized", ket_pol),
        ("GenericProduct", ket_prod),
    ]

    verif_rows = []
    traj_cols = ["Time"]
    traj_data = [times]
    max_all_gamma_err = 0.0
    max_all_lam_err = 0.0

    for label, ket in states:
        weights = [vecs.conj().T @ ket for _, vecs in spectra2]
        branches_num = np.stack(
            [(np.exp(-1j * times[:, None] * evals) * w) @ vecs.T for (evals, vecs), w in zip(spectra2, weights)],
            axis=1,
        )
        gam_num = branches_num @ branches_num.conj().transpose(0, 2, 1)
        _, lam_num = negativity_two_qubit(0.25 * gam_num)

        if label == "Singlet":
            gam_ana, lam_ana = b2_analytic_gamma_singlet_triplet(times, J, G, "singlet")
        elif label == "TripletT0":
            gam_ana, lam_ana = b2_analytic_gamma_singlet_triplet(times, J, G, "triplet")
        elif label == "Neel":
            gam_ana, lam_ana = b2_analytic_gamma_neel(times, J, G)
        elif label == "Polarized":
            gam_ana, lam_ana = b2_analytic_gamma_polarized(times, G, G)
        else:
            gam_ana = b2_analytic_gamma_general_ket(ket, times, J, DELTA, G, G)
            _, lam_ana = negativity_two_qubit(0.25 * gam_ana)

        g_err = float(np.max(np.abs(gam_num - gam_ana)))
        l_err = float(np.max(np.abs(lam_num - lam_ana)))
        assert g_err < 1e-12 and l_err < 1e-12, f"B2 {label} mismatch: {g_err}, {l_err}"
        max_all_gamma_err = max(max_all_gamma_err, g_err)
        max_all_lam_err = max(max_all_lam_err, l_err)

        min_lam = float(np.min(lam_num))
        born_idx = np.where(lam_num < -1e-8)[0]
        t_birth_grid = float(times[born_idx[0]]) if len(born_idx) > 0 else np.nan

        verif_rows.append(
            {
                "State": label,
                "MaxAbsGammaError": f"{g_err:.6e}",
                "MaxAbsLambdaMinError": f"{l_err:.6e}",
                "MinLambdaPT_on_0_700": f"{min_lam:.10g}",
                "MaxNegativity_on_0_700": f"{max(0.0, -min_lam):.10g}",
                "FirstBirth_dt0p5_thresh1e8": f"{t_birth_grid:.6g}" if not np.isnan(t_birth_grid) else "never",
            }
        )
        traj_cols.extend([f"lam_ana_{label}", f"lam_num_{label}"])
        traj_data.extend([lam_ana, lam_num])

    with (RESULTS_DIR / "B2_verification.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(verif_rows[0].keys()))
        writer.writeheader()
        writer.writerows(verif_rows)

    with (RESULTS_DIR / "B2_two_site_trajectories.csv").open("w", encoding="utf-8", newline="") as f:
        f.write(",".join(traj_cols) + "\n")
        np.savetxt(f, np.column_stack(traj_data), delimiter=",", fmt="%.10g")

    # Exact singlet threshold birth time at 1e-8 via bisection vs quartic leading term (288 * eps / (g^2 J^2))^(1/4)
    lo, hi = 0.0, 1.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        _, l_mid = b2_analytic_gamma_singlet_triplet(np.array([mid]), J, G, "singlet")
        if float(l_mid[0]) < -1e-8:
            hi = mid
        else:
            lo = mid
    t_sing_exact_1e8 = 0.5 * (lo + hi)
    t_sing_quartic_1e8 = float((288.0 * 1e-8 / (G**2 * J**2)) ** 0.25)

    # Also test unequal couplings g_A = 0.12, g_B = 0.08 (where Gamma_00_11 < 1 gives finite t* > 0 even at zero threshold!)
    t_fine = np.linspace(0.0, 400.0, 8001)
    gam_asym = b2_analytic_gamma_general_ket(ket_S, t_fine, J, DELTA, 0.12, 0.08)
    _, lam_asym = negativity_two_qubit(0.25 * gam_asym)
    asym_born = np.where(lam_asym < -1e-8)[0]
    t_asym_birth = float(t_fine[asym_born[0]]) if len(asym_born) > 0 else np.nan

    return {
        "b2_max_gamma_err": max_all_gamma_err,
        "b2_max_lam_err": max_all_lam_err,
        "b2_singlet_omega_exact": float(np.sqrt(J**2 + G**2) - J),
        "b2_singlet_omega_lead": float(G**2 / (2.0 * J)),
        "b2_singlet_t_peak": float(np.pi / (np.sqrt(J**2 + G**2) - J)),
        "b2_singlet_t_1e8_exact": t_sing_exact_1e8,
        "b2_singlet_t_1e8_quartic": t_sing_quartic_1e8,
        "b2_asym_0p12_0p08_t_birth": t_asym_birth,
        "b2_generic_prod_min_lam": float(verif_rows[-1]["MinLambdaPT_on_0_700"]),
        "b2_generic_prod_t_birth": verif_rows[-1]["FirstBirth_dt0p5_thresh1e8"],
    }


def evaluate_b3_helix_predictions() -> dict[str, float | str]:
    """Compare B3 eigenstate-limit predictions against measured Helix birth time 278.6396."""
    # Read A3_summary.csv and B1_helix_fit.csv
    with (RESULTS_DIR / "A3_summary.csv").open(encoding="utf-8") as f:
        a3_helix = next(csv.DictReader(f))

    omega_pert_ket = -0.0056535752  # direct 2nd-order perturbation on |psi_helix>
    omega_dressed = float(a3_helix["omega_dressed_helix"])  # -0.0028996548
    slope_250 = float(a3_helix["chi_slope_0_250"])  # +0.0079058207
    slope_500 = float(a3_helix["chi_slope_0_500"])  # +0.0028391323

    fit_data = np.loadtxt(RESULTS_DIR / "B1_helix_fit.csv", delimiter=",", skiprows=1)
    # Columns: Time(0), theta(1), p_r1(2), q_r1(3), rms_r1(4), lam_r1(5), p_corr(6), q_corr(7),
    #          R_corr(8), r_corr(9), rms_corr(10), rms_mag_corr(11), lam_corr(12), lam_true(13), th_c_corr(14)
    p_mean = float(np.mean(fit_data[:, 6]))
    q_mean = float(np.mean(fit_data[:, 7]))
    R_mean = float(np.mean(fit_data[:, 8]))
    th_c_mean = float(b1_theta_c(p_mean, q_mean, R_mean / (p_mean * q_mean)))

    # At actual birth Jt = 278.64, what is theta_c_corr?
    idx_278 = int(np.argmin(np.abs(fit_data[:, 0] - 278.6)))
    th_c_at_birth = float(fit_data[idx_278, 14])

    t_pred_pert_meanZ = th_c_mean / abs(omega_pert_ket)
    t_pred_dressed_meanZ = th_c_mean / abs(omega_dressed)
    t_pred_slope250_birthZ = th_c_at_birth / abs(slope_250)

    out = {
        "p_mean_helix": p_mean,
        "q_mean_helix": q_mean,
        "R_mean_helix": R_mean,
        "theta_c_mean_corr": th_c_mean,
        "theta_c_at_278p6": th_c_at_birth,
        "t_pred_pert_meanZ": t_pred_pert_meanZ,
        "t_pred_dressed_meanZ": t_pred_dressed_meanZ,
        "t_pred_slope250_birthZ": t_pred_slope250_birthZ,
        "t_measured": 278.63960081309074,
    }
    with (RESULTS_DIR / "B3_predictions.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(out.keys()))
        writer.writeheader()
        writer.writerow({k: f"{v:.10g}" if isinstance(v, float) else v for k, v in out.items()})
    return out


def main() -> None:
    t0 = time.perf_counter()
    b1_res = verify_and_fit_b1()
    b2_res = verify_and_run_b2()
    b3_res = evaluate_b3_helix_predictions()
    print(f"Part B completed in {time.perf_counter()-t0:.2f}s:")
    for d in (b1_res, b2_res, b3_res):
        for k, v in d.items():
            print(f"  {k:28s} = {v}")


if __name__ == "__main__":
    main()
