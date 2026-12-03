"""A2. Global and tripartite quantities across A|E, B|E, which-path distinguishability, and light-cone signal."""

from __future__ import annotations

import argparse
import csv
import time

import numpy as np

from common import (
    PREPARATIONS,
    RESULTS_DIR,
    conditional_spectra,
    control_kets,
    load_run,
)
from a1_reduced import binary_qubit_entropy, von_neumann_entropy_rho


def neg_probe_bulk_from_4d(f_vecs: np.ndarray, probe: str) -> float:
    """Compute negativity across A|E (probe='A') or B|E (probe='B') using exact 4D QR reduction of E.

    f_vecs has shape (4, 4) where row a in {00,01,10,11} is the coordinate vector of |phi_a>
    in an orthonormal basis of span{|phi_00>,|phi_01>,|phi_10>,|phi_11>}.
    """
    rho_pe = np.zeros((2, 4, 2, 4), dtype=complex)
    if probe == "A":
        # sum over a_B in {0, 1}: |chi_{a_B}> = 1/2 sum_{a_A} |a_A> |f_{a_A, a_B}>
        for a_B in (0, 1):
            chi = np.zeros((2, 4), dtype=complex)
            chi[0] = 0.5 * f_vecs[0 * 2 + a_B]
            chi[1] = 0.5 * f_vecs[1 * 2 + a_B]
            rho_pe += np.einsum("ij,kl->ijkl", chi, chi.conj())
    elif probe == "B":
        # sum over a_A in {0, 1}: |chi_{a_A}> = 1/2 sum_{a_B} |a_B> |f_{a_A, a_B}>
        for a_A in (0, 1):
            chi = np.zeros((2, 4), dtype=complex)
            chi[0] = 0.5 * f_vecs[a_A * 2 + 0]
            chi[1] = 0.5 * f_vecs[a_A * 2 + 1]
            rho_pe += np.einsum("ij,kl->ijkl", chi, chi.conj())
    else:
        raise ValueError(probe)

    # Partial transpose on the 2D probe index: swapaxes(0, 2)
    pt = np.swapaxes(rho_pe, 0, 2).reshape(8, 8)
    pt = 0.5 * (pt + pt.conj().T)
    evals = np.linalg.eigvalsh(pt)
    return float(np.sum(np.maximum(-evals, 0.0)))


def neg_probe_bulk_full_check(branches_t: np.ndarray, probe: str) -> float:
    """Explicit 2048x2048 partial transpose check at a single time point."""
    dim = branches_t.shape[1]
    rho_pe = np.zeros((2, dim, 2, dim), dtype=complex)
    if probe == "A":
        for a_B in (0, 1):
            chi = np.zeros((2, dim), dtype=complex)
            chi[0] = 0.5 * branches_t[0 * 2 + a_B]
            chi[1] = 0.5 * branches_t[1 * 2 + a_B]
            rho_pe += np.einsum("ij,kl->ijkl", chi, chi.conj())
    else:
        for a_A in (0, 1):
            chi = np.zeros((2, dim), dtype=complex)
            chi[0] = 0.5 * branches_t[a_A * 2 + 0]
            chi[1] = 0.5 * branches_t[a_A * 2 + 1]
            rho_pe += np.einsum("ij,kl->ijkl", chi, chi.conj())
    pt = np.swapaxes(rho_pe, 0, 2).reshape(2 * dim, 2 * dim)
    pt = 0.5 * (pt + pt.conj().T)
    evals = np.linalg.eigvalsh(pt)
    return float(np.sum(np.maximum(-evals, 0.0)))


def which_path_distances_from_4d(f_vecs: np.ndarray) -> tuple[float, float]:
    """Trace distances 1/2 ||omega_{A=0} - omega_{A=1}||_1 and same for B."""
    f00, f01, f10, f11 = f_vecs
    om_A0 = 0.5 * (np.outer(f00, f00.conj()) + np.outer(f01, f01.conj()))
    om_A1 = 0.5 * (np.outer(f10, f10.conj()) + np.outer(f11, f11.conj()))
    wp_A = 0.5 * float(np.sum(np.abs(np.linalg.eigvalsh(om_A0 - om_A1))))

    om_B0 = 0.5 * (np.outer(f00, f00.conj()) + np.outer(f10, f10.conj()))
    om_B1 = 0.5 * (np.outer(f01, f01.conj()) + np.outer(f11, f11.conj()))
    wp_B = 0.5 * float(np.sum(np.abs(np.linalg.eigvalsh(om_B0 - om_B1))))
    return wp_A, wp_B


def compute_fine_arrival_times(
    ket: np.ndarray,
    spectra: list[tuple[np.ndarray, np.ndarray]],
    sz1: np.ndarray,
    szN: np.ndarray,
    t_max: float = 30.0,
    dt: float = 0.01,
) -> dict[str, float]:
    times = np.arange(0.0, t_max + 0.5 * dt, dt)
    weights = [vecs.conj().T @ ket for _, vecs in spectra]
    sigN = np.empty(len(times), dtype=float)
    sig1 = np.empty(len(times), dtype=float)
    for start in range(0, len(times), 500):
        stop = min(start + 500, len(times))
        bt = times[start:stop]
        branches = np.stack(
            [(np.exp(-1j * bt[:, None] * evals) * w) @ vecs.T for (evals, vecs), w in zip(spectra, weights)],
            axis=1,
        )
        probs = np.abs(branches) ** 2  # (B, 4, 1024)
        exp_szN = probs @ szN  # (B, 4)
        exp_sz1 = probs @ sz1  # (B, 4)
        sigN[start:stop] = 0.5 * ((exp_szN[:, 0] + exp_szN[:, 1]) - (exp_szN[:, 2] + exp_szN[:, 3]))
        sig1[start:stop] = 0.5 * ((exp_sz1[:, 0] + exp_sz1[:, 2]) - (exp_sz1[:, 1] + exp_sz1[:, 3]))

    def first_cross(arr: np.ndarray, thresh: float) -> float:
        idx = np.where(np.abs(arr) > thresh)[0]
        return float(times[idx[0]]) if len(idx) > 0 else np.nan

    return {
        "t_sigN_1e6_fine": first_cross(sigN, 1e-6),
        "t_sigN_1e3_fine": first_cross(sigN, 1e-3),
        "t_sig1_1e6_fine": first_cross(sig1, 1e-6),
        "t_sig1_1e3_fine": first_cross(sig1, 1e-3),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dt", type=float, default=0.5, help="Grid spacing in Jt (default 0.5 -> 1001 points)")
    args = parser.parse_args()

    t0 = time.perf_counter()
    kets = control_kets()
    spectra, sigma_z = conditional_spectra()
    sz1 = 0.5 * sigma_z[:, 0]
    szN = 0.5 * sigma_z[:, -1]

    stride = int(round(args.dt / 0.01))
    assert abs(stride * 0.01 - args.dt) < 1e-12
    suffix = "" if abs(args.dt - 0.5) < 1e-12 else f"_dt{args.dt:g}"

    cols = [
        "Time",
        "neg_AB",
        "neg_AE",
        "neg_BE",
        "I_AE",
        "I_BE",
        "which_path_A",
        "which_path_B",
        "signal_N",
        "signal_1",
    ]

    summary_rows = []
    verified_2048 = False

    for name in PREPARATIONS:
        t_prep = time.perf_counter()
        ket = kets[name]
        data, overlaps, _ = load_run(name)
        idx = np.arange(0, len(data), stride)
        times = data[idx, 0]
        min_ppt = data[idx, 3]
        neg_AB = np.maximum(-min_ppt, 0.0)

        weights = [vecs.conj().T @ ket for _, vecs in spectra]
        n_pts = len(times)
        neg_AE = np.empty(n_pts, dtype=float)
        neg_BE = np.empty(n_pts, dtype=float)
        I_AE = np.empty(n_pts, dtype=float)
        I_BE = np.empty(n_pts, dtype=float)
        wp_A = np.empty(n_pts, dtype=float)
        wp_B = np.empty(n_pts, dtype=float)
        sig_N = np.empty(n_pts, dtype=float)
        sig_1 = np.empty(n_pts, dtype=float)

        for start in range(0, n_pts, 250):
            stop = min(start + 250, n_pts)
            bt = times[start:stop]
            branches = np.stack(
                [(np.exp(-1j * bt[:, None] * evals) * w) @ vecs.T for (evals, vecs), w in zip(spectra, weights)],
                axis=1,
            )  # (B, 4, 1024)
            gamma = branches @ branches.conj().transpose(0, 2, 1)
            rho = 0.25 * gamma
            cohA = 0.5 * np.abs(gamma[:, 0, 2] + gamma[:, 1, 3])
            cohB = 0.5 * np.abs(gamma[:, 0, 1] + gamma[:, 2, 3])
            S_A = binary_qubit_entropy(cohA)
            S_B = binary_qubit_entropy(cohB)
            S_AB = von_neumann_entropy_rho(rho)
            I_AE[start:stop] = S_A + S_AB - S_B
            I_BE[start:stop] = S_B + S_AB - S_A

            probs = np.abs(branches) ** 2
            exp_szN = probs @ szN
            exp_sz1 = probs @ sz1
            sig_N[start:stop] = 0.5 * ((exp_szN[:, 0] + exp_szN[:, 1]) - (exp_szN[:, 2] + exp_szN[:, 3]))
            sig_1[start:stop] = 0.5 * ((exp_sz1[:, 0] + exp_sz1[:, 2]) - (exp_sz1[:, 1] + exp_sz1[:, 3]))

            for k_local in range(stop - start):
                b_mat = branches[k_local]  # (4, 1024)
                _, r_mat = np.linalg.qr(b_mat.T, mode="reduced")  # r_mat shape (4, 4), cols are f_a
                f_vecs = r_mat.T  # row a is f_a in C^4
                neg_AE[start + k_local] = neg_probe_bulk_from_4d(f_vecs, "A")
                neg_BE[start + k_local] = neg_probe_bulk_from_4d(f_vecs, "B")
                wp_A[start + k_local], wp_B[start + k_local] = which_path_distances_from_4d(f_vecs)

                if not verified_2048 and (start + k_local) == min(100, n_pts - 1):
                    full_ae = neg_probe_bulk_full_check(b_mat, "A")
                    full_be = neg_probe_bulk_full_check(b_mat, "B")
                    assert abs(full_ae - neg_AE[start + k_local]) < 1e-13
                    assert abs(full_be - neg_BE[start + k_local]) < 1e-13
                    verified_2048 = True

        out_arr = np.column_stack([times, neg_AB, neg_AE, neg_BE, I_AE, I_BE, wp_A, wp_B, sig_N, sig_1])
        out_csv = RESULTS_DIR / f"A2_{name}{suffix}.csv"
        with out_csv.open("w", encoding="utf-8", newline="") as f:
            f.write(",".join(cols) + "\n")
            np.savetxt(f, out_arr, delimiter=",", fmt="%.12g")

        fine_arr = compute_fine_arrival_times(ket, spectra, sz1, szN)

        def first_grid(arr: np.ndarray, thresh: float) -> str:
            w = np.where(np.abs(arr) > thresh)[0]
            return f"{float(times[w[0]]):.10g}" if len(w) > 0 else "never"

        summary_rows.append(
            {
                "Preparation": name,
                "Samples": str(n_pts),
                "max_neg_AB": f"{float(np.max(neg_AB)):.10g}",
                "max_neg_AE": f"{float(np.max(neg_AE)):.10g}",
                "mean_neg_AE": f"{float(np.mean(neg_AE)):.10g}",
                "max_neg_BE": f"{float(np.max(neg_BE)):.10g}",
                "mean_neg_BE": f"{float(np.mean(neg_BE)):.10g}",
                "max_I_AE": f"{float(np.max(I_AE)):.10g}",
                "max_I_BE": f"{float(np.max(I_BE)):.10g}",
                "max_which_path_A": f"{float(np.max(wp_A)):.10g}",
                "mean_which_path_A": f"{float(np.mean(wp_A)):.10g}",
                "max_which_path_B": f"{float(np.max(wp_B)):.10g}",
                "max_abs_signal_N": f"{float(np.max(np.abs(sig_N))):.10g}",
                "t_signal_N_gt_1e6_grid": first_grid(sig_N, 1e-6),
                "t_signal_N_gt_1e3_grid": first_grid(sig_N, 1e-3),
                "t_signal_1_gt_1e6_grid": first_grid(sig_1, 1e-6),
                "t_signal_1_gt_1e3_grid": first_grid(sig_1, 1e-3),
                "t_signal_N_gt_1e6_fine": f"{fine_arr['t_sigN_1e6_fine']:.4f}",
                "t_signal_N_gt_1e3_fine": f"{fine_arr['t_sigN_1e3_fine']:.4f}",
                "t_signal_1_gt_1e6_fine": f"{fine_arr['t_sig1_1e6_fine']:.4f}",
                "t_signal_1_gt_1e3_fine": f"{fine_arr['t_sig1_1e3_fine']:.4f}",
            }
        )
        print(
            f"A2 {name:14s} ({n_pts} pts, {time.perf_counter()-t_prep:.2f}s): "
            f"mean_neg_AE={summary_rows[-1]['mean_neg_AE']}, max_wp_A={summary_rows[-1]['max_which_path_A']}, "
            f"t_sigN(1e-6/1e-3 fine)={summary_rows[-1]['t_signal_N_gt_1e6_fine']}/{summary_rows[-1]['t_signal_N_gt_1e3_fine']}"
        )

    sum_path = RESULTS_DIR / f"A2_summary{suffix}.csv"
    with sum_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        writer.writeheader()
        writer.writerows(summary_rows)
    print(f"A2 total elapsed ({args.dt=}): {time.perf_counter()-t0:.2f}s")


if __name__ == "__main__":
    main()
