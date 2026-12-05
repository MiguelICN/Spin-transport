"""Steps 1 & 2 of Plan v2:
1. Recompute P0 on all 50,001 points and verify max |Delta Gamma| < 1e-10 vs eigenstate_scan/results/S3_P0.npz.
2. Construct deterministic basis states for Set A (E=7/8, A0..A7), Set A' (E=11/8, B0..B7),
   and Set B (20 eigenstates B_00..B_19 across the full spectrum), run all checks, and save
   results/S1_selected_states.csv and results/S1_selected_states.npz.
"""

from __future__ import annotations

import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["NUMEXPR_MAX_THREADS"] = "1"

import csv
import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from v2_common import (
    DEFAULT_WORKERS,
    FULL_TIMES,
    N,
    PAIRS,
    RESULTS_DIR,
    V1_RESULTS_DIR,
    _batch_worker,
    _init_dynamics_worker,
    apply_s1x_ket_or_mat,
    bond_entanglement_entropies,
    build_bulk_hamiltonian,
    conditional_spectra,
    control_kets,
    fix_global_phase,
)


def ensure_v2_mmap_cache(spectra: list[tuple[np.ndarray, np.ndarray]], sigma_z: np.ndarray) -> Path:
    cache_dir = RESULTS_DIR / "_spectral_mmap"
    marker = cache_dir / "ready.txt"
    if marker.exists():
        return cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)
    evals = np.asarray([ev for ev, _ in spectra], dtype=float)
    vecs = [vc for _, vc in spectra]
    vecs_t = np.asarray([np.ascontiguousarray(vc.T) for vc in vecs], dtype=complex)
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


def verify_p0_against_v1(
    helix_ket: np.ndarray, spectra: list[tuple[np.ndarray, np.ndarray]], mmap_dir: Path, workers: int
) -> dict:
    """Recompute P0 across all 50,001 points in parallel and verify max |Delta Gamma| < 1e-10 vs v1 S3_P0.npz."""
    t0 = time.perf_counter()
    vecs_list = [vc for _, vc in spectra]
    c_br = np.vstack([vc.conj().T @ helix_ket for vc in vecs_list])
    tasks = []
    batch_size = 1000
    b_idx = 0
    for s in range(0, len(FULL_TIMES), batch_size):
        e = min(s + batch_size, len(FULL_TIMES))
        tasks.append(("P0_check", b_idx, s, e, FULL_TIMES[s:e], c_br))
        b_idx += 1

    parts = []
    with ProcessPoolExecutor(
        max_workers=workers, initializer=_init_dynamics_worker, initargs=(str(mmap_dir),)
    ) as ex:
        for _, bi, s, e, out in ex.map(_batch_worker, tasks):
            parts.append((bi, out))
    parts.sort(key=lambda x: x[0])

    recomp_t = np.concatenate([p[1]["times"] for p in parts])
    recomp_ov = np.vstack([p[1]["overlaps"] for p in parts])
    recomp_ppt = np.concatenate([p[1]["min_ppt"] for p in parts])
    recomp_rates = np.vstack([p[1]["rates"] for p in parts])

    v1_p0 = np.load(V1_RESULTS_DIR / "S3_P0.npz")
    assert np.array_equal(recomp_t, v1_p0["Time"]), "Time grid mismatch vs v1 S3_P0.npz"
    max_dgamma = float(np.max(np.abs(recomp_ov - v1_p0["overlaps"])))
    max_dppt = float(np.max(np.abs(recomp_ppt - v1_p0["MinPPT"])))
    max_drate1 = float(np.max(np.abs(recomp_rates[:, 0] - v1_p0["Rates"][:, 0])))
    elapsed = time.perf_counter() - t0

    assert max_dgamma < 1e-10, f"P0 reproduction check FAILED: max |Delta Gamma| = {max_dgamma}"
    return {
        "checked_points": int(len(recomp_t)),
        "max_abs_delta_Gamma": max_dgamma,
        "max_abs_delta_MinPPT": max_dppt,
        "max_abs_delta_Rate1": max_drate1,
        "elapsed_seconds": elapsed,
    }


def diagonalize_s1z_with_s1x_tiebreak(
    basis_q: np.ndarray, s1z_diag: np.ndarray, gap_tol: float = 1e-8
) -> tuple[np.ndarray, np.ndarray, list[tuple[int, int, float]]]:
    """Diagonalize K = Q^dagger S_1^z Q ascending; break any <1e-8 degeneracy using projected S_1^x."""
    k_mat = basis_q.conj().T @ (s1z_diag[:, None] * basis_q)
    k_mat = 0.5 * (k_mat + k_mat.conj().T)
    k_evals, u_mat = np.linalg.eigh(k_mat)

    m = len(k_evals)
    ties: list[tuple[int, int, float]] = []
    start = 0
    while start < m:
        end = start + 1
        while end < m and abs(float(k_evals[end] - k_evals[end - 1])) < gap_tol:
            end += 1
        if end - start >= 2:
            ties.append((start, end, float(np.mean(k_evals[start:end]))))
            q_sub = basis_q @ u_mat[:, start:end]
            s1x_sub = q_sub.conj().T @ apply_s1x_ket_or_mat(q_sub)
            s1x_sub = 0.5 * (s1x_sub + s1x_sub.conj().T)
            _, w_sub = np.linalg.eigh(s1x_sub)
            u_mat[:, start:end] = u_mat[:, start:end] @ w_sub
        start = end

    states = basis_q @ u_mat
    return k_evals, states, ties


def build_product_anchored_level_basis(
    q_level: np.ndarray,
    ref_ket: np.ndarray,
    h_e: np.ndarray,
    e_target: float,
    s1z_diag: np.ndarray,
    label_prefix: str,
) -> tuple[list[np.ndarray], np.ndarray, list[tuple[int, int, float]], float]:
    """Implement Section 1 deterministic basis:
    state 0 = phase-fixed ref_ket; states 1..7 = Q_perp * eigvecs(Q_perp^dagger S_1^z Q_perp).
    """
    proj_norm = float(np.linalg.norm(q_level.conj().T @ ref_ket))
    assert abs(proj_norm - 1.0) < 1e-11, f"{label_prefix}0 not in eigenspace: ||Q^dagger psi||={proj_norm}"

    psi0 = fix_global_phase(ref_ket)
    # Complement C = Q - psi0 (psi0^dagger Q)
    comp = q_level - np.outer(psi0, np.conj(psi0) @ q_level)
    u_svd, sv, _ = np.linalg.svd(comp, full_matrices=False)
    keep = sv > 1e-8
    assert int(np.sum(keep)) == q_level.shape[1] - 1, f"Expected {q_level.shape[1]-1} complement vectors, sv={sv}"
    assert float(sv[-1]) < 1e-12, f"Expected rank-deficient 8th singular value, got {sv[-1]}"
    q_perp = u_svd[:, : q_level.shape[1] - 1]

    k_evals_perp, comp_states, ties = diagonalize_s1z_with_s1x_tiebreak(q_perp, s1z_diag)
    basis_states = [psi0]
    for idx in range(comp_states.shape[1]):
        basis_states.append(fix_global_phase(comp_states[:, idx]))

    # Checks: eigen-residual < 1e-9 and mutual orthonormality < 1e-10
    mat = np.column_stack(basis_states)
    gram = mat.conj().T @ mat
    ortho_err = float(np.max(np.abs(gram - np.eye(len(basis_states)))))
    assert ortho_err < 1e-10, f"{label_prefix} orthonormality failed: {ortho_err}"
    for i, st in enumerate(basis_states):
        res = float(np.linalg.norm(h_e @ st - e_target * st))
        assert res < 1e-9, f"{label_prefix}{i} residual failed: {res}"

    k_all = np.concatenate(([float("nan")], k_evals_perp))
    return basis_states, k_all, ties, ortho_err


def protection_norm_subspace(q_k: np.ndarray, s1z_diag: np.ndarray, s10z_diag: np.ndarray) -> float:
    """Compute ||P_k (S_1^z + S_10^z) P_k||_F = ||Q_k^dagger (S_1^z + S_10^z) Q_k||_F."""
    sum_diag = s1z_diag + s10z_diag
    mat = q_k.conj().T @ (sum_diag[:, None] * q_k)
    return float(np.linalg.norm(mat, ord="fro"))


def main() -> None:
    t0 = time.perf_counter()
    workers = DEFAULT_WORKERS
    spectra, sigma_z = conditional_spectra()
    h_e, _ = build_bulk_hamiltonian()
    s1z_diag = 0.5 * sigma_z[:, 0]
    s10z_diag = 0.5 * sigma_z[:, -1]
    mz_total_diag = 0.5 * np.sum(sigma_z, axis=1)

    mmap_dir = ensure_v2_mmap_cache(spectra, sigma_z)

    # Step 1: First check — recompute P0 and compare against v1 S3_P0.npz
    v1_prod = np.load(V1_RESULTS_DIR / "S2_product_states.npz")
    helix_raw = control_kets()["Helix"]
    partner_raw = v1_prod["P2_01"]

    p0_check = verify_p0_against_v1(helix_raw, spectra, mmap_dir, workers)
    print(
        f"Step 1 [P0 check vs v1 S3_P0.npz] PASSED in {p0_check['elapsed_seconds']:.2f}s: "
        f"max|Delta Gamma| = {p0_check['max_abs_delta_Gamma']:.3e}"
    )

    # Load v1 eigenspace decomposition (exact v1 grouping tolerance)
    s1_v1 = np.load(V1_RESULTS_DIR / "S1_spectrum_cache.npz")
    evals = s1_v1["evals"]
    evecs = s1_v1["evecs"]
    starts = s1_v1["group_starts"]
    ends = s1_v1["group_ends"]
    e_k = s1_v1["E_k"]
    d_k = s1_v1["d_k"]
    gaps = s1_v1["gap_nearest"]
    n_spaces = len(e_k)

    vec_to_space = np.empty(len(evals), dtype=int)
    for k in range(n_spaces):
        vec_to_space[starts[k] : ends[k]] = k

    k_hel = int(np.where(np.abs(e_k - 0.875) < 1e-8)[0][0])
    k_par = int(np.where(np.abs(e_k - 1.375) < 1e-8)[0][0])

    # Precompute protection norm ||P_k(S_1^z + S_10^z)P_k||_F for every eigenspace
    prot_norms = np.array(
        [protection_norm_subspace(evecs[:, starts[k] : ends[k]], s1z_diag, s10z_diag) for k in range(n_spaces)],
        dtype=float,
    )

    # Step 2A: Set A (E = 7/8, A0..A7)
    q_hel = evecs[:, starts[k_hel] : ends[k_hel]]
    states_a, k_evals_a, ties_a, ortho_a = build_product_anchored_level_basis(
        q_hel, helix_raw, h_e, float(e_k[k_hel]), s1z_diag, "A"
    )

    # Step 2A': Set A' (E = 11/8, B0..B7)
    q_par = evecs[:, starts[k_par] : ends[k_par]]
    states_ap, k_evals_ap, ties_ap, ortho_ap = build_product_anchored_level_basis(
        q_par, partner_raw, h_e, float(e_k[k_par]), s1z_diag, "B"
    )

    # Step 2B: Set B (20 eigenstates B_00..B_19 from ground state to highest state)
    excluded_spaces = {k_hel, k_par}
    used_spaces: set[int] = set()
    b_index_records = []
    b_chosen: list[tuple[int, int, int]] = []  # (i, n_final, k_final)

    for i in range(20):
        n_raw = int(round(i * 1023 / 19))
        k_raw = int(vec_to_space[n_raw])
        k_cur = k_raw
        reason_parts = []
        while k_cur in used_spaces or k_cur in excluded_spaces:
            if k_cur in excluded_spaces:
                reason_parts.append(f"excluded_level_k={k_cur}(E={e_k[k_cur]:.3f})")
            else:
                reason_parts.append(f"duplicate_eigenspace_k={k_cur}")
            k_cur += 1
            if k_cur >= n_spaces:
                raise RuntimeError(f"Ran out of eigenspaces advancing from n_raw={n_raw}")
        n_final = n_raw if k_cur == k_raw else int(starts[k_cur])
        used_spaces.add(k_cur)
        b_chosen.append((i, n_final, k_cur))
        b_index_records.append(
            {
                "slot_i": i,
                "n_raw": n_raw,
                "k_raw": k_raw,
                "E_raw": float(evals[n_raw]),
                "n_final": n_final,
                "k_final": k_cur,
                "E_final": float(e_k[k_cur]),
                "shifted": n_final != n_raw,
                "shift_reason": "; ".join(reason_parts) if reason_parts else "none",
            }
        )

    # Sort chosen B states in ascending order of energy and assign B_00..B_19
    b_chosen.sort(key=lambda item: float(e_k[item[2]]))

    selected_rows = []
    npz_kets: dict[str, np.ndarray] = {}
    helix_phase_fixed = states_a[0]

    def append_record(
        label: str,
        st_set: str,
        n_idx: int,
        space_k: int,
        psi: np.ndarray,
        k_eig: float,
        sel_rule: str,
        card_desc: str,
    ) -> None:
        e_val = float(e_k[space_k])
        dk = int(d_k[space_k])
        gap_val = float(gaps[space_k])
        prot = float(prot_norms[space_k])
        s_cuts, s_max = bond_entanglement_entropies(psi)
        s_mean = float(np.mean(s_cuts))
        res = float(np.linalg.norm(h_e @ psi - e_val * psi))
        assert res < 1e-9, f"{label} eigen-residual {res} >= 1e-9"
        prob = np.abs(psi) ** 2
        exp_s1z = float(prob @ s1z_diag)
        exp_s10z = float(prob @ s10z_diag)
        exp_mz = float(prob @ mz_total_diag)
        ov_hel = float(abs(np.vdot(helix_phase_fixed, psi)))

        npz_kets[label] = psi
        row = {
            "label": label,
            "set": st_set,
            "n_index": n_idx,
            "eigenspace_k": space_k,
            "E": f"{e_val:.15g}",
            "d_k": dk,
            "gap": f"{gap_val:.12g}",
            "S_max": f"{s_max:.12g}",
            "S_mean": f"{s_mean:.12g}",
            "S_1": f"{s_cuts[0]:.10g}",
            "S_2": f"{s_cuts[1]:.10g}",
            "S_3": f"{s_cuts[2]:.10g}",
            "S_4": f"{s_cuts[3]:.10g}",
            "S_5": f"{s_cuts[4]:.10g}",
            "S_6": f"{s_cuts[5]:.10g}",
            "S_7": f"{s_cuts[6]:.10g}",
            "S_8": f"{s_cuts[7]:.10g}",
            "S_9": f"{s_cuts[8]:.10g}",
            "exp_S1z": f"{exp_s1z:.12g}",
            "exp_S10z": f"{exp_s10z:.12g}",
            "Mz_expectation": f"{exp_mz:.12g}",
            "K_eigenvalue": f"{k_eig:.12g}" if not np.isnan(k_eig) else f"{exp_s1z:.12g}",
            "K_is_complement_eig": "no (product ref)" if np.isnan(k_eig) else "yes",
            "protection_norm": f"{prot:.12g}",
            "is_protected": "yes" if prot < 1e-8 else "no",
            "overlap_with_helix": f"{ov_hel:.12g}",
            "eigen_residual": f"{res:.6e}",
            "selection_rule": sel_rule,
            "card_description": card_desc,
        }
        selected_rows.append(row)

    # Populate Set A (A0..A7)
    for idx in range(8):
        lbl = f"A{idx}"
        n_idx = int(starts[k_hel] + idx)
        if idx == 0:
            rule = "A0=helix_P0 (Family 1, eta=+1, PMC)"
            desc = "Product helix P0 (Family 1, η=+1, PMC)"
        else:
            tie_note = "_S1x_tiebreak" if any(s <= idx - 1 < e for s, e, _ in ties_a) else ""
            rule = f"Q_perp_eigvec_{idx}_of_S1z{tie_note}"
            desc = f"E=7/8 complement S1z mode #{idx} (K={k_evals_a[idx]:+.4f})"
        append_record(lbl, "A", n_idx, k_hel, states_a[idx], float(k_evals_a[idx]), rule, desc)

    # Populate Set A' (B0..B7)
    for idx in range(8):
        lbl = f"B{idx}"
        n_idx = int(starts[k_par] + idx)
        if idx == 0:
            rule = "B0=partner_P2_01 (Family 2, eta=-1, PMC)"
            desc = "Partner helix P2_01 (Family 2, η=−1, PMC)"
        else:
            tie_note = "_S1x_tiebreak" if any(s <= idx - 1 < e for s, e, _ in ties_ap) else ""
            rule = f"Q_perp_eigvec_{idx}_of_S1z{tie_note}"
            desc = f"E=11/8 complement S1z mode #{idx} (K={k_evals_ap[idx]:+.4f})"
        append_record(lbl, "Aprime", n_idx, k_par, states_ap[idx], float(k_evals_ap[idx]), rule, desc)

    # Populate Set B (B_00..B_19)
    ties_b_report = []
    for b_rank, (orig_i, n_final, k_cur) in enumerate(b_chosen):
        lbl = f"B_{b_rank:02d}"
        dk = int(d_k[k_cur])
        qk = evecs[:, starts[k_cur] : ends[k_cur]]
        if dk == 1:
            psi_b = fix_global_phase(qk[:, 0])
            k_eig_b = float((np.abs(psi_b) ** 2) @ s1z_diag)
            rule = "d=1_unique_eigenvector"
            desc = f"Spectrum sample n={n_final} (d=1 unique)"
        else:
            k_evs, k_sts, ties_k = diagonalize_s1z_with_s1x_tiebreak(qk, s1z_diag)
            psi_b = fix_global_phase(k_sts[:, 0])
            k_eig_b = float(k_evs[0])
            has_tie0 = any(s <= 0 < e for s, e, _ in ties_k)
            if ties_k:
                ties_b_report.append({"label": lbl, "k": k_cur, "d_k": dk, "ties": ties_k})
            rule = "d>=2_lowest_S1z_S1x_tiebreak" if has_tie0 else "d>=2_lowest_S1z"
            desc = f"Spectrum sample n={n_final} (d={dk}, lowest S1z={k_eig_b:+.4f})"
        append_record(lbl, "B", n_final, k_cur, psi_b, k_eig_b, rule, desc)

    # Full 36x36 mutual orthonormality check across all selected eigenstates (distinct levels are orthogonal too!)
    all_mat = np.column_stack([npz_kets[r["label"]] for r in selected_rows])
    full_gram_err = float(np.max(np.abs(all_mat.conj().T @ all_mat - np.eye(len(selected_rows)))))
    assert full_gram_err < 1e-10, f"Full 36-state orthonormality failed: {full_gram_err}"

    # Write S1_selected_states.npz and S1_selected_states.csv
    np.savez(RESULTS_DIR / "S1_selected_states.npz", **npz_kets)
    csv_path = RESULTS_DIR / "S1_selected_states.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(selected_rows[0].keys()))
        writer.writeheader()
        writer.writerows(selected_rows)

    meta = {
        "workers": workers,
        "elapsed_seconds": time.perf_counter() - t0,
        "p0_reproduction_vs_v1": p0_check,
        "set_A": {
            "k": k_hel,
            "E": float(e_k[k_hel]),
            "d_k": int(d_k[k_hel]),
            "protection_norm": float(prot_norms[k_hel]),
            "orthonormality_max_err": ortho_a,
            "K_complement_eigenvalues": [float(x) for x in k_evals_a[1:]],
            "K_ties": ties_a,
        },
        "set_Aprime": {
            "k": k_par,
            "E": float(e_k[k_par]),
            "d_k": int(d_k[k_par]),
            "protection_norm": float(prot_norms[k_par]),
            "orthonormality_max_err": ortho_ap,
            "K_complement_eigenvalues": [float(x) for x in k_evals_ap[1:]],
            "K_ties": ties_ap,
        },
        "set_B_index_selection": b_index_records,
        "set_B_ties": ties_b_report,
        "full_36_orthonormality_max_err": full_gram_err,
        "all_eigenspaces_with_protection_lt_1e6": [
            {"k": int(k), "E": float(e_k[k]), "d_k": int(d_k[k]), "prot": float(prot_norms[k])}
            for k in range(n_spaces)
            if prot_norms[k] < 1e-6
        ],
    }
    (RESULTS_DIR / "S1_selection_metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")

    n_shifts = sum(1 for r in b_index_records if r["shifted"])
    print(f"Step 2 [36 states selected & verified] in {meta['elapsed_seconds']:.2f}s:")
    print(f"  Set A  (E=7/8):  ortho_err={ortho_a:.3e}, K_ties={ties_a}, K_evals={np.round(k_evals_a[1:], 6)}")
    print(f"  Set A' (E=11/8): ortho_err={ortho_ap:.3e}, K_ties={ties_ap}, K_evals={np.round(k_evals_ap[1:], 6)}")
    print(f"  Set B  (20 states): index shifts={n_shifts}, full 36x36 ortho_err={full_gram_err:.3e}")


if __name__ == "__main__":
    main()
