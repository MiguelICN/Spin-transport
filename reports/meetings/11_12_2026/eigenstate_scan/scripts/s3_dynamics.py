"""Stage S3 (and Section 4 checks): Exact spectral dynamics on the 50,001-point grid."""

from __future__ import annotations

import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["NUMEXPR_MAX_THREADS"] = "1"

import argparse
import csv
import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from scan_common import (
    BRANCHES,
    CONTROL_META,
    DEFAULT_WORKERS,
    FULL_TIMES,
    G_BASIS,
    N,
    PAIR_NAMES,
    PAIRS,
    RESULTS_DIR,
    bond_entanglement_entropies,
    build_bulk_hamiltonian,
    conditional_spectra,
    control_kets,
    load_extra_csv_columns,
    load_run,
    negativity_two_qubit,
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

# Worker-local memory-mapped spectral arrays
_W_EVALS: np.ndarray | None = None
_W_VECS_T: np.ndarray | None = None
_W_O_AB_T: np.ndarray | None = None
_W_D_AB_T: np.ndarray | None = None
_W_SIGMA_Z: np.ndarray | None = None


def _ensure_operator_mmap_cache(
    spectra: list[tuple[np.ndarray, np.ndarray]], sigma_z: np.ndarray
) -> Path:
    """Write shared branch eigensystems & pair operators once so workers attach via OS mmap (zero-copy)."""
    cache_dir = RESULTS_DIR / "_spectral_mmap"
    marker = cache_dir / "ready.txt"
    if marker.exists():
        return cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)
    evals = np.asarray([ev for ev, _ in spectra], dtype=float)  # (4, 1024)
    vecs = [vc for _, vc in spectra]
    vecs_t = np.asarray([np.ascontiguousarray(vc.T) for vc in vecs], dtype=complex)  # (4, 1024, 1024)
    o_ab_t = np.empty((6, 1 << N, 1 << N), dtype=complex)
    d_ab_t = np.empty((6, 1 << N, 1 << N), dtype=complex)
    for k, (a, b) in enumerate(PAIRS):
        o_ab = vecs[b].conj().T @ vecs[a]
        d_ab = 1j * (evals[b][:, None] * o_ab - o_ab * evals[a][None, :])
        o_ab_t[k] = o_ab.T
        d_ab_t[k] = d_ab.T
    np.save(cache_dir / "evals.npy", evals)
    np.save(cache_dir / "vecs_t.npy", vecs_t)
    np.save(cache_dir / "o_ab_t.npy", o_ab_t)
    np.save(cache_dir / "d_ab_t.npy", d_ab_t)
    np.save(cache_dir / "sigma_z.npy", np.ascontiguousarray(sigma_z))
    marker.write_text("ok", encoding="utf-8")
    return cache_dir


def _init_dynamics_worker(cache_dir_str: str) -> None:
    """Attach worker to shared read-only memory-mapped spectral operator arrays."""
    global _W_EVALS, _W_VECS_T, _W_O_AB_T, _W_D_AB_T, _W_SIGMA_Z
    cdir = Path(cache_dir_str)
    _W_EVALS = np.load(cdir / "evals.npy", mmap_mode="r")
    _W_VECS_T = np.load(cdir / "vecs_t.npy", mmap_mode="r")
    _W_O_AB_T = np.load(cdir / "o_ab_t.npy", mmap_mode="r")
    _W_D_AB_T = np.load(cdir / "d_ab_t.npy", mmap_mode="r")
    _W_SIGMA_Z = np.load(cdir / "sigma_z.npy", mmap_mode="r")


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


def _batch_worker(task: tuple[str, int, int, int, np.ndarray, np.ndarray]) -> tuple[str, int, int, int, dict]:
    """Evaluate all Section 5.2 quantities on a contiguous time batch."""
    label, batch_idx, start_idx, stop_idx, batch_t, c_branches = task
    b_len = len(batch_t)

    # X_a(t) = exp(-i E^a t) * c_a, shape (B, 1024) for each a=0..3
    x_list = [np.exp(-1j * batch_t[:, None] * _W_EVALS[a][None, :]) * c_branches[a][None, :] for a in range(4)]

    # Return amplitudes r_a(t) = c_a^dagger x_a(t) = sum_n |c_{a,n}|^2 exp(-i E^a_n t)
    r_amps = np.column_stack([np.sum(np.conj(c_branches[a])[None, :] * x_list[a], axis=1) for a in range(4)])
    bulk_return = 0.25 * np.sum(np.abs(r_amps) ** 2, axis=1)
    full_return = np.abs(0.25 * np.sum(r_amps, axis=1)) ** 2

    # Schur overlaps Gamma_ab and exact time derivatives dGamma_ab via O_ab and D_ab
    overlaps = np.empty((b_len, 6), dtype=complex)
    d_overlaps = np.empty((b_len, 6), dtype=complex)
    for k, (a, b) in enumerate(PAIRS):
        xb_conj = np.conj(x_list[b])
        overlaps[:, k] = np.sum(xb_conj * (x_list[a] @ _W_O_AB_T[k]), axis=1)
        d_overlaps[:, k] = np.sum(xb_conj * (x_list[a] @ _W_D_AB_T[k]), axis=1)

    abs_ov = np.abs(overlaps)
    min_pair_idx = np.argmin(abs_ov, axis=1)
    min_ov = abs_ov[np.arange(b_len), min_pair_idx]

    # Bulk magnetization 2<S^z_j>_t = 1/4 sum_a 2 x_a^dagger M_a^j x_a = 1/4 sum_a |V_a x_a|^2 @ sigma_z
    prob_sum = np.zeros((b_len, 1 << N), dtype=float)
    for a in range(4):
        phi_a = x_list[a] @ _W_VECS_T[a]
        prob_sum += phi_a.real * phi_a.real + phi_a.imag * phi_a.imag
    mz = (0.25 * prob_sum) @ _W_SIGMA_Z  # shape (B, 10)

    # Reduced state rho = Gamma / 4, MinPPT, Negativity, Concurrence
    gamma = overlaps_to_gamma(overlaps)
    rho = 0.25 * gamma
    neg, min_ppt = negativity_two_qubit(rho)
    # Note: two-qubit PPT has at most one negative eigenvalue, so max(0, -min_ppt) == neg up to roundoff;
    # enforce exact plan formula Negativity = max(0, -lambda_min)
    negativity = np.maximum(0.0, -min_ppt)
    concurrence = wootters_concurrence(rho)

    # Full dGamma matrix (B, 4, 4)
    dgamma = np.zeros((b_len, 4, 4), dtype=complex)
    for k, (a, b) in enumerate(PAIRS):
        dgamma[:, a, b] = d_overlaps[:, k]
        dgamma[:, b, a] = np.conj(d_overlaps[:, k])

    # Canonical rates, Jzz, and CanonicalResidual where min_{a<b} |Gamma_ab| >= 1e-8
    valid = min_ov >= 1e-8
    rates = np.full((b_len, 3), np.nan, dtype=float)
    jzz = np.full(b_len, np.nan, dtype=float)
    canon_res = np.full(b_len, np.nan, dtype=float)

    if np.any(valid):
        gv = gamma[valid]
        dgv = dgamma[valid]
        rhov = rho[valid]
        eta = np.zeros_like(gv)
        for a in range(4):
            for b in range(4):
                if a != b:
                    eta[:, a, b] = dgv[:, a, b] / gv[:, a, b]

        h_diag = -0.25 * np.sum(eta.imag, axis=2)  # shape (Bv, 4)
        omega_vec = h_diag @ G_BASIS  # (Omega_A, Omega_B, J_zz)
        jzz[valid] = omega_vec[:, 2]
        h_rec = omega_vec @ G_BASIS.T  # reconstructed H_eff diagonal

        d_raw = np.einsum("ai,tab,bj->tij", G_BASIS, eta, G_BASIS)
        d_herm = 0.5 * (d_raw + d_raw.conj().transpose(0, 2, 1))
        r_vals, v_vecs = np.linalg.eigh(d_herm)  # sorted ascending: Rate1Active..Rate3Active
        rates[valid] = r_vals

        # Reconstruct (-i[H_eff, rho] + D_t(rho)) from (Omega_A, Omega_B, J_zz) and (tilde_gamma_k, L_k)
        # Diagonal entries of L_k = sum_mu V_{mu k} F_mu: shape (Bv, 4, 3)
        l_diag = np.einsum("am,tmk->tak", G_BASIS, v_vecs)
        coh_term = -1j * (h_rec[:, :, None] - h_rec[:, None, :]) * rhov
        # Dissipator factor per (a, b): sum_k tilde_gamma_k * (l_{k,a} l_{k,b}^* - 0.5*(|l_{k,a}|^2 + |l_{k,b}|^2))
        abs_l2 = l_diag.real * l_diag.real + l_diag.imag * l_diag.imag
        diss_factor = np.einsum(
            "tk,tak,tbk->tab", r_vals, l_diag, np.conj(l_diag)
        ) - 0.5 * np.einsum("tk,tabk->tab", r_vals, abs_l2[:, :, None, :] + abs_l2[:, None, :, :])
        rhs = coh_term + diss_factor * rhov
        diff = np.abs(0.25 * dgv - rhs)
        canon_res[valid] = np.max(diff.reshape(diff.shape[0], -1), axis=1)

    out = {
        "times": batch_t,
        "overlaps": overlaps,
        "min_ov": min_ov,
        "min_pair_idx": min_pair_idx,
        "bulk_return": bulk_return,
        "full_return": full_return,
        "mz": mz,
        "min_ppt": min_ppt,
        "negativity": negativity,
        "concurrence": concurrence,
        "rates": rates,
        "jzz": jzz,
        "canon_res": canon_res,
    }
    return label, batch_idx, start_idx, stop_idx, out


def verify_maj_associativity(spectra: list[tuple[np.ndarray, np.ndarray]], sigma_z: np.ndarray, psi: np.ndarray) -> float:
    """Explicitly check 1/4 sum_a 2 x_a^dagger (V_a^dagger S^z_j V_a) x_a vs |V_a x_a|^2 @ sigma_z."""
    test_t = np.array([0.0, 12.34, 222.60, 298.23, 500.0], dtype=float)
    mz_explicit = np.zeros((len(test_t), N), dtype=float)
    mz_fast = np.zeros((len(test_t), N), dtype=float)
    for a, (evals, vecs) in enumerate(spectra):
        ca = vecs.conj().T @ psi
        xa = np.exp(-1j * test_t[:, None] * evals[None, :]) * ca[None, :]
        phi_a = xa @ vecs.T
        mz_fast += 0.25 * ((np.abs(phi_a) ** 2) @ sigma_z)
        for j in range(N):
            m_aj = vecs.conj().T @ (0.5 * sigma_z[:, j : j + 1] * vecs)
            val = 2.0 * np.real(np.sum(np.conj(xa) * (xa @ m_aj.T), axis=1))
            mz_explicit[:, j] += 0.25 * val
    return float(np.max(np.abs(mz_explicit - mz_fast)))


def refine_entangled_windows(
    times: np.ndarray,
    min_ppt: np.ndarray,
    negativity: np.ndarray,
    c_branches: np.ndarray,
    evals_list: list[np.ndarray],
    o_ab_list: list[np.ndarray],
    threshold: float = 1e-8,
) -> tuple[str, str, list[tuple[float, float]]]:
    """Find entanglement births/deaths by linear interpolation + 60-step exact spectral bisection."""
    if float(np.max(negativity)) <= threshold:
        return "none", "[]", []

    def eval_min_ppt_scalar(t_val: float) -> float:
        x_a = [np.exp(-1j * t_val * evals_list[a]) * c_branches[a] for a in range(4)]
        ov = np.empty((1, 6), dtype=complex)
        for k, (a, b) in enumerate(PAIRS):
            ov[0, k] = np.vdot(x_a[b], o_ab_list[k] @ x_a[a])
        rho = 0.25 * overlaps_to_gamma(ov)
        _, lmin = negativity_two_qubit(rho)
        return float(lmin[0])

    def bisect_root(t_lo: float, t_hi: float, f_lo: float, f_hi: float) -> float:
        if f_lo == 0.0:
            return t_lo
        if f_hi == 0.0:
            return t_hi
        # Initial secant check, then 60 bisection steps
        a, b = t_lo, t_hi
        fa, fb = f_lo, f_hi
        for _ in range(60):
            mid = 0.5 * (a + b)
            fm = eval_min_ppt_scalar(mid)
            if fm == 0.0:
                return mid
            if (fa < 0.0) != (fm < 0.0):
                b, fb = mid, fm
            else:
                a, fa = mid, fm
        return 0.5 * (a + b)

    # Identify contiguous grid intervals where min_ppt < 0 with peak -min_ppt > threshold
    neg_mask = min_ppt < 0.0
    windows_refined: list[tuple[float, float]] = []
    n_pts = len(times)
    idx = 0
    while idx < n_pts:
        if not neg_mask[idx]:
            idx += 1
            continue
        start_i = idx
        while idx < n_pts and neg_mask[idx]:
            idx += 1
        end_i = idx - 1  # inclusive grid index where min_ppt < 0

        peak_in_seg = float(np.max(-min_ppt[start_i : end_i + 1]))
        if peak_in_seg <= threshold:
            continue

        if start_i == 0:
            t_birth = float(times[0])
        else:
            t_birth = bisect_root(
                float(times[start_i - 1]),
                float(times[start_i]),
                float(min_ppt[start_i - 1]),
                float(min_ppt[start_i]),
            )

        if end_i == n_pts - 1:
            t_death = float(times[-1])
        else:
            t_death = bisect_root(
                float(times[end_i]),
                float(times[end_i + 1]),
                float(min_ppt[end_i]),
                float(min_ppt[end_i + 1]),
            )
        windows_refined.append((t_birth, t_death))

    if not windows_refined:
        return "none", "[]", []

    first_birth_str = f"{windows_refined[0][0]:.4f}"
    win_str = "[" + "; ".join(f"[{b:.4f}, {d:.4f}]" for b, d in windows_refined) + "]"
    return first_birth_str, win_str, windows_refined


def save_state_outputs(label: str, state_data: dict, suffix: str = "") -> None:
    """Write S3_{label}.csv (with exact Section 5.2 columns) and binary S3_{label}.npz."""
    times = state_data["times"]
    ov = state_data["overlaps"]
    min_ov = state_data["min_ov"]
    min_pair_idx = state_data["min_pair_idx"]
    bulk_ret = state_data["bulk_return"]
    full_ret = state_data["full_return"]
    mz = state_data["mz"]
    min_ppt = state_data["min_ppt"]
    neg = state_data["negativity"]
    conc = state_data["concurrence"]
    rates = state_data["rates"]
    jzz = state_data["jzz"]
    canon_res = state_data["canon_res"]

    # Binary NPZ for fast downstream plotting
    np.savez_compressed(
        RESULTS_DIR / f"S3_{label}{suffix}.npz",
        Time=times,
        overlaps=ov,
        MinOverlap=min_ov,
        MinOverlapPairIdx=min_pair_idx,
        BulkReturn=bulk_ret,
        FullReturn=full_ret,
        Mz=mz,
        MinPPT=min_ppt,
        Negativity=neg,
        Concurrence=conc,
        Rates=rates,
        Jzz=jzz,
        CanonicalResidual=canon_res,
    )

    # CSV with exact Section 5.2 column names
    header = (
        ["Time"]
        + [f"ReGamma_{p}" for p in PAIR_NAMES]
        + [f"ImGamma_{p}" for p in PAIR_NAMES]
        + ["MinOverlap", "MinOverlapPair", "BulkReturn", "FullReturn"]
        + [f"Mz_{j}" for j in range(1, N + 1)]
        + [
            "MinPPT",
            "Negativity",
            "Concurrence",
            "Rate1Active",
            "Rate2Active",
            "Rate3Active",
            "Jzz",
            "CanonicalResidual",
        ]
    )

    csv_path = RESULTS_DIR / f"S3_{label}{suffix}.csv"
    pair_arr = np.asarray(PAIR_NAMES)
    pair_col = pair_arr[min_pair_idx]

    with csv_path.open("w", encoding="utf-8", newline="") as f:
        f.write(",".join(header) + "\n")
        # Write in chunks of 5,000 lines for low memory + high speed
        n_rows = len(times)
        for s in range(0, n_rows, 5000):
            e = min(s + 5000, n_rows)
            lines = []
            for i in range(s, e):
                r_str = (
                    f"{rates[i,0]:.12g},{rates[i,1]:.12g},{rates[i,2]:.12g},{jzz[i]:.12g},{canon_res[i]:.12g}"
                    if not np.isnan(rates[i, 0])
                    else "nan,nan,nan,nan,nan"
                )
                re_str = ",".join(f"{v:.12g}" for v in ov[i].real)
                im_str = ",".join(f"{v:.12g}" for v in ov[i].imag)
                mz_str = ",".join(f"{v:.12g}" for v in mz[i])
                lines.append(
                    f"{times[i]:.6f},{re_str},{im_str},{min_ov[i]:.12g},{pair_col[i]},"
                    f"{bulk_ret[i]:.12g},{full_ret[i]:.12g},{mz_str},"
                    f"{min_ppt[i]:.12g},{neg[i]:.12g},{conc[i]:.12g},{r_str}\n"
                )
            f.writelines(lines)


def check_against_archived_csv(arch_name: str, state_data: dict, stride: int) -> dict:
    """Verify recomputed state_data against bulk_state_comparison/N10_results/{arch_name}.csv."""
    data, arch_ov, _ = load_run(arch_name)
    extra = load_extra_csv_columns(arch_name, ["Negativity", "MinOverlap", "Rate2Active", "Rate3Active", "Jzz"])
    sel = slice(None, None, stride)
    arch_t = data[sel, 0]
    np.testing.assert_allclose(state_data["times"], arch_t, atol=1e-12, rtol=0)

    # Every 100th point of the original grid (as specified in section 4) AND full selected grid
    step100 = slice(None, None, max(1, 100 // stride))
    err_gamma_100 = float(np.max(np.abs(state_data["overlaps"][step100] - arch_ov[sel][step100])))
    err_gamma_all = float(np.max(np.abs(state_data["overlaps"] - arch_ov[sel])))
    err_fe = float(np.max(np.abs(state_data["bulk_return"] - data[sel, 1])))
    err_fabe = float(np.max(np.abs(state_data["full_return"] - data[sel, 2])))
    err_ppt = float(np.max(np.abs(state_data["min_ppt"] - data[sel, 3])))
    err_rate1 = float(np.nanmax(np.abs(state_data["rates"][:, 0] - data[sel, 4])))
    err_jzz = float(np.nanmax(np.abs(state_data["jzz"] - extra["Jzz"][sel])))

    assert err_gamma_100 < 1e-9, f"{arch_name}: Gamma error every 100th pt = {err_gamma_100} >= 1e-9"
    assert err_gamma_all < 1e-9, f"{arch_name}: Gamma error full grid = {err_gamma_all} >= 1e-9"

    return {
        "archived_name": arch_name,
        "checked_points": int(len(arch_t)),
        "max_abs_err_Gamma_every100": err_gamma_100,
        "max_abs_err_Gamma_all": err_gamma_all,
        "max_abs_err_BulkReturn": err_fe,
        "max_abs_err_FullReturn": err_fabe,
        "max_abs_err_MinPPT": err_ppt,
        "max_abs_err_Rate1Active": err_rate1,
        "max_abs_err_Jzz": err_jzz,
    }


def summarize_state(
    label: str,
    state_set: str,
    e_str: str,
    dk_str: str,
    s_max: float,
    ov_helix: float,
    state_data: dict,
    c_branches: np.ndarray,
    evals_list: list[np.ndarray],
    o_ab_list: list[np.ndarray],
) -> dict:
    times = state_data["times"]
    neg = state_data["negativity"]
    conc = state_data["concurrence"]
    min_ppt = state_data["min_ppt"]
    rates = state_data["rates"]
    min_ov = state_data["min_ov"]
    min_pair_idx = state_data["min_pair_idx"]
    bulk_ret = state_data["bulk_return"]
    canon_res = state_data["canon_res"]

    idx_neg = int(np.argmax(neg))
    peak_neg = float(neg[idx_neg])
    t_peak_neg = float(times[idx_neg]) if peak_neg > 1e-8 else 0.0

    peak_conc = float(np.max(conc))
    first_birth, win_str, _ = refine_entangled_windows(
        times, min_ppt, neg, c_branches, evals_list, o_ab_list, threshold=1e-8
    )

    n_undef = int(np.sum(np.isnan(rates[:, 0])))
    if n_undef < len(times):
        idx_g1 = int(np.nanargmin(rates[:, 0]))
        g1_min = float(rates[idx_g1, 0])
        t_g1_min = float(times[idx_g1])
        g3_max = float(np.nanmax(rates[:, 2]))
        max_cres = float(np.nanmax(canon_res))
    else:
        g1_min = float("nan")
        t_g1_min = float("nan")
        g3_max = float("nan")
        max_cres = float("nan")

    idx_ov = int(np.argmin(min_ov))
    min_ov_val = float(min_ov[idx_ov])
    t_min_ov = float(times[idx_ov])
    pair_min_ov = PAIR_NAMES[int(min_pair_idx[idx_ov])]
    min_fe = float(np.min(bulk_ret))

    return {
        "label": label,
        "set": state_set,
        "E": e_str,
        "d_k": dk_str,
        "S_max": f"{s_max:.10g}",
        "overlap_with_helix": f"{ov_helix:.10g}",
        "peak_negativity": f"{peak_neg:.10g}",
        "t_peak_negativity": f"{t_peak_neg:.6g}",
        "peak_concurrence": f"{peak_conc:.10g}",
        "first_birth_time": first_birth,
        "entangled_windows": win_str,
        "gamma1_min": f"{g1_min:.10g}",
        "t_gamma1_min": f"{t_g1_min:.6g}",
        "gamma3_max": f"{g3_max:.10g}",
        "min_overlap": f"{min_ov_val:.10g}",
        "t_min_overlap": f"{t_min_ov:.6g}",
        "pair_min_overlap": pair_min_ov,
        "n_times_rates_undefined": n_undef,
        "min_FE": f"{min_fe:.10g}",
        "max_canonical_residual": f"{max_cres:.6e}",
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--sets",
        default="P0,C,P1",
        help="Comma-separated sets to run: e.g. 'P0,C,P1' or 'P2' or 'P0,C,P1,P2'",
    )
    parser.add_argument("--stride", type=int, default=1)
    parser.add_argument("--batch-size", type=int, default=1000)
    parser.add_argument("--workers", type=int, default=DEFAULT_WORKERS)
    args = parser.parse_args()

    t0 = time.perf_counter()
    requested_sets = {s.strip() for s in args.sets.split(",") if s.strip()}
    suffix = "" if args.stride == 1 else f"_stride{args.stride}"
    times = FULL_TIMES[:: args.stride]

    # Master precomputation (for c_a, bisection root-finding, and M_a^j associativity check)
    spectra, sigma_z = conditional_spectra()
    evals_list = [ev for ev, _ in spectra]
    vecs_list = [vc for _, vc in spectra]
    o_ab_list = [vecs_list[b].conj().T @ vecs_list[a] for a, b in PAIRS]
    h_e, _ = build_bulk_hamiltonian()

    ref_kets = control_kets()
    helix_ket = ref_kets["Helix"]
    maj_err = verify_maj_associativity(spectra, sigma_z, helix_ket)
    assert maj_err < 1e-13, f"M_a^j associativity check failed: {maj_err}"

    # Load S2 product states
    prod_npz = np.load(RESULTS_DIR / "S2_product_states.npz")
    s2_meta_rows = {}
    with (RESULTS_DIR / "S2_product_states.csv").open("r", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            s2_meta_rows[r["label"]] = r

    # Assemble state list to run
    run_specs: list[dict] = []
    for lbl, r in s2_meta_rows.items():
        st_set = r["set"]
        if st_set in requested_sets:
            ket = prod_npz[lbl]
            _, smax = bond_entanglement_entropies(ket)
            run_specs.append(
                {
                    "label": lbl,
                    "set": st_set,
                    "ket": ket,
                    "E": r["E"],
                    "d_k": r["d_k"],
                    "S_max": smax,
                    "ov_helix": float(abs(np.vdot(helix_ket, ket))),
                    "arch_name": "Helix" if lbl == "P0" else None,
                }
            )

    if "C" in requested_sets:
        for c_lbl, arch_name, _ in CONTROL_META:
            ket = ref_kets[arch_name]
            _, smax = bond_entanglement_entropies(ket)
            e_mean = float(np.real(np.vdot(ket, h_e @ ket)))
            run_specs.append(
                {
                    "label": c_lbl,
                    "set": "C",
                    "ket": ket,
                    "E": f"{e_mean:.10g}",
                    "d_k": "N/A",
                    "S_max": smax,
                    "ov_helix": float(abs(np.vdot(helix_ket, ket))),
                    "arch_name": arch_name,
                }
            )

    if not run_specs:
        print(f"No states matched --sets={args.sets}; nothing to run.")
        return

    # Precompute c_branches (4, 1024) per state and create (state, batch) tasks
    c_map: dict[str, np.ndarray] = {}
    tasks = []
    n_times = len(times)
    for sp in run_specs:
        lbl = sp["label"]
        ket = sp["ket"]
        c_br = np.vstack([vc.conj().T @ ket for vc in vecs_list])
        c_map[lbl] = c_br
        b_idx = 0
        for s in range(0, n_times, args.batch_size):
            e = min(s + args.batch_size, n_times)
            tasks.append((lbl, b_idx, s, e, times[s:e], c_br))
            b_idx += 1

    print(
        f"S3 launching {len(tasks)} batches across {len(run_specs)} states "
        f"(n_times={n_times}, stride={args.stride}, workers={args.workers})..."
    )

    mmap_dir = _ensure_operator_mmap_cache(spectra, sigma_z)
    t_pool0 = time.perf_counter()
    collected: dict[str, list[tuple[int, int, int, dict]]] = {sp["label"]: [] for sp in run_specs}
    with ProcessPoolExecutor(
        max_workers=args.workers, initializer=_init_dynamics_worker, initargs=(str(mmap_dir),)
    ) as ex:
        for lbl, b_idx, s, e, out in ex.map(_batch_worker, tasks):
            collected[lbl].append((b_idx, s, e, out))
    t_pool_elapsed = time.perf_counter() - t_pool0

    # Concatenate batches in exact time order, assert time vector, run Section 4 checks, save outputs
    repro_checks = []
    new_summary_rows: dict[str, dict] = {}

    for sp in run_specs:
        lbl = sp["label"]
        parts = sorted(collected[lbl], key=lambda item: item[0])
        cat_times = np.concatenate([p[3]["times"] for p in parts])
        if args.stride == 1:
            assert np.array_equal(cat_times, np.arange(50001) / 100.0), f"{lbl}: time vector mismatch!"
        else:
            assert np.array_equal(cat_times, FULL_TIMES[:: args.stride]), f"{lbl}: strided time mismatch!"

        state_data = {
            "times": cat_times,
            "overlaps": np.vstack([p[3]["overlaps"] for p in parts]),
            "min_ov": np.concatenate([p[3]["min_ov"] for p in parts]),
            "min_pair_idx": np.concatenate([p[3]["min_pair_idx"] for p in parts]),
            "bulk_return": np.concatenate([p[3]["bulk_return"] for p in parts]),
            "full_return": np.concatenate([p[3]["full_return"] for p in parts]),
            "mz": np.vstack([p[3]["mz"] for p in parts]),
            "min_ppt": np.concatenate([p[3]["min_ppt"] for p in parts]),
            "negativity": np.concatenate([p[3]["negativity"] for p in parts]),
            "concurrence": np.concatenate([p[3]["concurrence"] for p in parts]),
            "rates": np.vstack([p[3]["rates"] for p in parts]),
            "jzz": np.concatenate([p[3]["jzz"] for p in parts]),
            "canon_res": np.concatenate([p[3]["canon_res"] for p in parts]),
        }

        if sp["arch_name"] is not None:
            chk = check_against_archived_csv(sp["arch_name"], state_data, args.stride)
            repro_checks.append(chk)

        srow = summarize_state(
            lbl,
            sp["set"],
            sp["E"],
            sp["d_k"],
            sp["S_max"],
            sp["ov_helix"],
            state_data,
            c_map[lbl],
            evals_list,
            o_ab_list,
        )
        new_summary_rows[lbl] = srow

        # Extra Section 4 assertions for P0 on full grid (stride == 1)
        if lbl == "P0" and args.stride == 1:
            assert abs(float(srow["peak_negativity"]) - 0.058688) < 1e-5, f"P0 peak_neg mismatch: {srow}"
            assert abs(float(srow["gamma1_min"]) - (-9.6870)) < 1e-3, f"P0 gamma1_min mismatch: {srow}"
            assert abs(float(srow["t_gamma1_min"]) - 222.60) < 0.05, f"P0 t_gamma1_min mismatch: {srow}"
            assert abs(float(srow["min_overlap"]) - 1.066216e-4) < 5e-6, f"P0 min_overlap mismatch: {srow}"
            assert srow["pair_min_overlap"] == "01_10", f"P0 min_overlap pair mismatch: {srow}"
            assert abs(float(srow["first_birth_time"]) - 278.6396) < 5e-4, f"P0 birth mismatch: {srow}"

        save_state_outputs(lbl, state_data, suffix=suffix)
        print(
            f"  {lbl:16s} [{sp['set']}]: N_max={srow['peak_negativity']}, "
            f"birth={srow['first_birth_time']}, gamma1_min={srow['gamma1_min']} @ {srow['t_gamma1_min']}, "
            f"min|Gamma|={srow['min_overlap']} ({srow['pair_min_overlap']}), res={srow['max_canonical_residual']}"
        )

    # Merge/update S3_summary.csv cleanly so incremental runs (P0,C,P1 then P2) preserve earlier rows
    sum_csv = RESULTS_DIR / f"S3_summary{suffix}.csv"
    existing_rows: dict[str, dict] = {}
    if sum_csv.exists():
        with sum_csv.open("r", encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f):
                existing_rows[r["label"]] = r
    existing_rows.update(new_summary_rows)

    def _sort_key(lbl_key: str) -> tuple[int, str]:
        st = existing_rows[lbl_key]["set"]
        order = {"P0": 0, "P1": 1, "P2": 2, "C": 3}.get(st, 9)
        return (order, lbl_key)

    ordered_labels = sorted(existing_rows.keys(), key=_sort_key)
    sum_fields = list(next(iter(new_summary_rows.values())).keys())
    with sum_csv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=sum_fields)
        writer.writeheader()
        for k_lbl in ordered_labels:
            writer.writerow(existing_rows[k_lbl])

    if repro_checks:
        repro_path = RESULTS_DIR / f"S3_reproduction_checks{suffix}.json"
        repro_path.write_text(
            json.dumps({"maj_associativity_max_err": maj_err, "checks": repro_checks}, indent=2),
            encoding="utf-8",
        )

    meta_path = RESULTS_DIR / f"S3_timing_{'_'.join(sorted(requested_sets))}{suffix}.json"
    meta_path.write_text(
        json.dumps(
            {
                "sets": sorted(requested_sets),
                "stride": args.stride,
                "n_states": len(run_specs),
                "n_batches": len(tasks),
                "workers": args.workers,
                "pool_elapsed_seconds": t_pool_elapsed,
                "total_elapsed_seconds": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"S3 completed in {time.perf_counter()-t0:.2f}s (pool={t_pool_elapsed:.2f}s)")


if __name__ == "__main__":
    main()
