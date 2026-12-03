"""A1. Probe-level quantities and canonical generator decomposition on the full archived grid."""

from __future__ import annotations

import argparse
import csv
import time

import numpy as np

from common import (
    G_BASIS,
    PAIRS,
    PREPARATIONS,
    RESULTS_DIR,
    build_field_diagonals,
    conditional_spectra,
    control_kets,
    load_extra_csv_columns,
    load_run,
    overlaps_to_gamma,
)

YY = np.array(
    [
        [0.0, 0.0, 0.0, -1.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [-1.0, 0.0, 0.0, 0.0],
    ],
    dtype=float,
)


def binary_qubit_entropy(coh: np.ndarray) -> np.ndarray:
    """Von Neumann entropy (base 2) of a qubit with diagonal (1/2, 1/2) and coherence |2 rho_01| = coh."""
    c = np.clip(coh, 0.0, 1.0)
    p_plus = 0.5 * (1.0 + c)
    p_minus = 0.5 * (1.0 - c)
    s = np.zeros_like(c)
    for p in (p_plus, p_minus):
        mask = p > 1e-15
        s[mask] -= p[mask] * np.log2(p[mask])
    return s


def von_neumann_entropy_rho(rho: np.ndarray) -> np.ndarray:
    evals = np.linalg.eigvalsh(rho)
    mask = evals > 1e-15
    safe = np.where(mask, evals, 1.0)
    return -np.sum(np.where(mask, safe * np.log2(safe), 0.0), axis=-1)


def wootters_concurrence(rho: np.ndarray) -> np.ndarray:
    evals, evecs = np.linalg.eigh(rho)
    sqrt_evals = np.sqrt(np.where(evals > 1e-14, evals, 0.0))
    sqrt_rho = (evecs * sqrt_evals[:, None, :]) @ evecs.conj().transpose(0, 2, 1)
    rho_tilde = YY[None, :, :] @ rho.conj() @ YY[None, :, :]
    m_mat = sqrt_rho @ rho_tilde @ sqrt_rho
    m_mat = 0.5 * (m_mat + m_mat.conj().transpose(0, 2, 1))
    m_evals = np.linalg.eigvalsh(m_mat)
    r = np.sqrt(np.where(m_evals > 1e-15, m_evals, 0.0))
    return np.maximum(0.0, r[:, 3] - r[:, 2] - r[:, 1] - r[:, 0])


def exact_generator_decomposition(
    ket: np.ndarray,
    times: np.ndarray,
    spectra: list[tuple[np.ndarray, np.ndarray]],
    field_diags: np.ndarray,
    gamma_csv: np.ndarray,
    batch_size: int = 1000,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Compute h_proj (T,3), d_herm (T,3,3), exact chi_dot (T,), and max |gamma_exact - gamma_csv|."""
    t_len = len(times)
    weights = [vecs.conj().T @ ket for _, vecs in spectra]
    h_proj = np.empty((t_len, 3), dtype=float)
    d_herm = np.empty((t_len, 3, 3), dtype=complex)
    chi_dot_exact = np.empty(t_len, dtype=float)
    max_gamma_diff = 0.0

    for start in range(0, t_len, batch_size):
        stop = min(start + batch_size, t_len)
        batch_t = times[start:stop]
        branches = np.stack(
            [
                (np.exp(-1j * batch_t[:, None] * evals) * w) @ vecs.T
                for (evals, vecs), w in zip(spectra, weights)
            ],
            axis=1,
        )
        gamma = branches @ branches.conj().transpose(0, 2, 1)
        max_gamma_diff = max(max_gamma_diff, float(np.max(np.abs(gamma - gamma_csv[start:stop]))))

        vel = -1j * field_diags[None, :, :] * branches
        dgamma = vel @ branches.conj().transpose(0, 2, 1) + branches @ vel.conj().transpose(0, 2, 1)
        eta = np.zeros_like(gamma)
        for a in range(4):
            for b in range(4):
                if a != b:
                    eta[:, a, b] = dgamma[:, a, b] / gamma[:, a, b]
        h = -np.mean(eta.imag, axis=2)  # shape (B, 4)
        h_proj[start:stop] = h @ G_BASIS
        d = np.einsum("ai,tab,bj->tij", G_BASIS, eta, G_BASIS)
        d_herm[start:stop] = 0.5 * (d + d.conj().transpose(0, 2, 1))
        chi_dot_exact[start:stop] = eta[:, 0, 1].imag - eta[:, 2, 3].imag

    return h_proj, d_herm, chi_dot_exact, max_gamma_diff


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stride", type=int, default=1)
    args = parser.parse_args()

    t0 = time.perf_counter()
    kets = control_kets()
    spectra, sigma_z = conditional_spectra()
    field_diags = build_field_diagonals(sigma_z)

    a1_cols = [
        "Time",
        "chi",
        "chi_alt",
        "chi_dot",
        "cohA",
        "cohB",
        "purity",
        "S_A",
        "S_B",
        "S_AB",
        "I_AB",
        "S_A_given_B",
        "corr_norm",
        "concurrence",
        "C_ideal",
        "h_A",
        "h_B",
        "h_AB",
        "d_AA",
        "d_BB",
        "d_ABAB",
        "Re_d_AB",
        "Im_d_AB",
    ]

    summary_rows = []
    suffix = "" if args.stride == 1 else f"_stride{args.stride}"

    for name in PREPARATIONS:
        t_prep = time.perf_counter()
        data, overlaps, _ = load_run(name)
        extra = load_extra_csv_columns(name, ["Jzz", "Negativity"])
        sel = slice(None, None, args.stride)
        times = data[sel, 0]
        dt = float(times[1] - times[0])
        gamma = overlaps_to_gamma(overlaps[sel])
        rho = 0.25 * gamma
        jzz_csv = extra["Jzz"][sel]

        chi = np.unwrap(np.angle(gamma[:, 0, 1] * np.conj(gamma[:, 2, 3])))
        chi_alt = np.unwrap(np.angle(gamma[:, 0, 2] * np.conj(gamma[:, 1, 3])))
        chi_dot = np.gradient(chi, dt)

        cohA = 0.5 * np.abs(gamma[:, 0, 2] + gamma[:, 1, 3])
        cohB = 0.5 * np.abs(gamma[:, 0, 1] + gamma[:, 2, 3])
        purity = np.real(np.einsum("tij,tji->t", rho, rho))

        S_A = binary_qubit_entropy(cohA)
        S_B = binary_qubit_entropy(cohB)
        S_AB = von_neumann_entropy_rho(rho)
        I_AB = S_A + S_B - S_AB
        S_A_given_B = S_AB - S_B

        # Explicit rho_A tensor rho_B for trace norm ||rho - rho_A otimes rho_B||_1
        rho_A = np.zeros((len(times), 2, 2), dtype=complex)
        rho_B = np.zeros((len(times), 2, 2), dtype=complex)
        rho_A[:, 0, 0] = 0.5
        rho_A[:, 1, 1] = 0.5
        rho_A[:, 0, 1] = 0.25 * (gamma[:, 0, 2] + gamma[:, 1, 3])
        rho_A[:, 1, 0] = np.conj(rho_A[:, 0, 1])
        rho_B[:, 0, 0] = 0.5
        rho_B[:, 1, 1] = 0.5
        rho_B[:, 0, 1] = 0.25 * (gamma[:, 0, 1] + gamma[:, 2, 3])
        rho_B[:, 1, 0] = np.conj(rho_B[:, 0, 1])
        rho_prod = np.einsum("tik,tjl->tijkl", rho_A, rho_B).reshape(-1, 4, 4)
        np.testing.assert_allclose(rho_prod[min(10, len(times) - 1)], np.kron(rho_A[min(10, len(times) - 1)], rho_B[min(10, len(times) - 1)]), atol=1e-15)
        corr_norm = np.sum(np.abs(np.linalg.eigvalsh(rho - rho_prod)), axis=-1)

        concurrence = wootters_concurrence(rho)
        C_ideal = np.abs(np.sin(0.5 * chi))

        h_proj, d_herm, chi_dot_exact, max_gamma_diff = exact_generator_decomposition(
            kets[name], times, spectra, field_diags, gamma
        )
        h_A, h_B, h_AB = h_proj[:, 0], h_proj[:, 1], h_proj[:, 2]
        d_AA = d_herm[:, 0, 0].real
        d_BB = d_herm[:, 1, 1].real
        d_ABAB = d_herm[:, 2, 2].real
        Re_d_AB = d_herm[:, 0, 1].real
        Im_d_AB = d_herm[:, 0, 1].imag

        # Verify h_AB matches CSV Jzz
        valid_jzz = ~np.isnan(jzz_csv)
        max_jzz_err = float(np.max(np.abs(h_AB[valid_jzz] - jzz_csv[valid_jzz])))
        assert max_jzz_err < 1e-8, f"{name}: h_AB vs CSV Jzz mismatch {max_jzz_err}"

        # Residuals of chi_dot vs -2*Jzz (and exact chi_dot_exact vs -2*Jzz)
        res_fd_vs_2jzz = chi_dot[valid_jzz] + 2.0 * jzz_csv[valid_jzz]
        res_ex_vs_2jzz = chi_dot_exact[valid_jzz] + 2.0 * jzz_csv[valid_jzz]
        res_fd_vs_ex = chi_dot - chi_dot_exact

        # Save A1_{prep}.csv
        out_arr = np.column_stack(
            [
                times,
                chi,
                chi_alt,
                chi_dot,
                cohA,
                cohB,
                purity,
                S_A,
                S_B,
                S_AB,
                I_AB,
                S_A_given_B,
                corr_norm,
                concurrence,
                C_ideal,
                h_A,
                h_B,
                h_AB,
                d_AA,
                d_BB,
                d_ABAB,
                Re_d_AB,
                Im_d_AB,
            ]
        )
        out_csv = RESULTS_DIR / f"A1_{name}{suffix}.csv"
        with out_csv.open("w", encoding="utf-8", newline="") as f:
            f.write(",".join(a1_cols) + "\n")
            np.savetxt(f, out_arr, delimiter=",", fmt="%.12g")

        # Summary metrics
        gt_pi8 = np.where(np.abs(chi) > (np.pi / 8.0))[0]
        first_t_pi8 = float(times[gt_pi8[0]]) if len(gt_pi8) > 0 else np.nan
        idx_max_conc = int(np.argmax(concurrence))
        max_conc = float(concurrence[idx_max_conc])
        t_max_conc = float(times[idx_max_conc]) if max_conc > 1e-12 else 0.0

        summary_rows.append(
            {
                "Preparation": name,
                "max_abs_chi": f"{float(np.max(np.abs(chi))):.10g}",
                "first_time_abs_chi_gt_pi_8": f"{first_t_pi8:.10g}" if not np.isnan(first_t_pi8) else "never",
                "min_cohA": f"{float(np.min(cohA)):.10g}",
                "min_cohB": f"{float(np.min(cohB)):.10g}",
                "min_purity": f"{float(np.min(purity)):.10g}",
                "max_I_AB": f"{float(np.max(I_AB)):.10g}",
                "min_S_A_given_B": f"{float(np.min(S_A_given_B)):.10g}",
                "max_concurrence": f"{max_conc:.10g}",
                "time_max_concurrence": f"{t_max_conc:.10g}",
                "mean_abs_h_AB": f"{float(np.mean(np.abs(h_AB))):.10g}",
                "mean_d_AA": f"{float(np.mean(d_AA)):.10g}",
                "mean_d_BB": f"{float(np.mean(d_BB)):.10g}",
                "max_abs_chi_minus_chi_alt": f"{float(np.max(np.abs(chi - chi_alt))):.10g}",
                "max_abs_hAB_minus_JzzCSV": f"{max_jzz_err:.6e}",
                "rms_chi_dot_plus_2Jzz": f"{float(np.sqrt(np.mean(res_fd_vs_2jzz**2))):.6e}",
                "max_abs_chi_dot_plus_2Jzz": f"{float(np.max(np.abs(res_fd_vs_2jzz))):.6e}",
                "rms_chi_dot_exact_plus_2Jzz": f"{float(np.sqrt(np.mean(res_ex_vs_2jzz**2))):.6e}",
                "max_abs_fd_minus_exact_chi_dot": f"{float(np.max(np.abs(res_fd_vs_ex))):.6e}",
            }
        )
        print(
            f"A1 {name:14s} ({len(times)} pts, {time.perf_counter()-t_prep:.2f}s): "
            f"max|chi|={summary_rows[-1]['max_abs_chi']}, t(|chi|>pi/8)={summary_rows[-1]['first_time_abs_chi_gt_pi_8']}, "
            f"min_cohA={summary_rows[-1]['min_cohA']}, max_C={summary_rows[-1]['max_concurrence']} @ {summary_rows[-1]['time_max_concurrence']}, "
            f"max|chi-chi_alt|={summary_rows[-1]['max_abs_chi_minus_chi_alt']}, rms(chi_dot+2Jzz)={summary_rows[-1]['rms_chi_dot_plus_2Jzz']}"
        )

    sum_path = RESULTS_DIR / f"A1_summary{suffix}.csv"
    with sum_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        writer.writeheader()
        writer.writerows(summary_rows)
    print(f"A1 total elapsed ({args.stride=}): {time.perf_counter()-t0:.2f}s")


if __name__ == "__main__":
    main()
