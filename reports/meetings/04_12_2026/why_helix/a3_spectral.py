"""A3. Spectral mechanism, degeneracy analysis, perturbative vs exact ZZ frequencies, and Helix reconciliation."""

from __future__ import annotations

import csv
import time

import numpy as np

from common import (
    DATA,
    G,
    PREPARATIONS,
    RESULTS_DIR,
    build_bulk_hamiltonian,
    conditional_spectra,
    control_kets,
    load_run,
    overlaps_to_gamma,
)


def canonicalize_bulk_eigenbasis(
    evals: np.ndarray, evecs: np.ndarray, sz1: np.ndarray, szN: np.ndarray, deg_tol: float = 1e-8
) -> tuple[np.ndarray, np.ndarray, list[np.ndarray], float]:
    """Group H_E eigenvalues into degenerate clusters (tol=1e-8) and diagonalize the perturbation inside each cluster.

    Returns (evals_canon, evecs_canon, clusters, max_commutator_norm).
    """
    dim = len(evals)
    clusters: list[np.ndarray] = []
    i = 0
    while i < dim:
        j = i + 1
        while j < dim and abs(evals[j] - evals[i]) < deg_tol:
            j += 1
        clusters.append(np.arange(i, j))
        i = j

    evecs_out = evecs.copy()
    evals_out = evals.copy()
    max_comm = 0.0

    for cl in clusters:
        if len(cl) > 1:
            p_vecs = evecs[:, cl]
            m1 = p_vecs.conj().T @ (sz1[:, None] * p_vecs)
            mN = p_vecs.conj().T @ (szN[:, None] * p_vecs)
            m1 = 0.5 * (m1 + m1.conj().T)
            mN = 0.5 * (mN + mN.conj().T)
            comm = float(np.linalg.norm(m1 @ mN - mN @ m1))
            max_comm = max(max_comm, comm)
            # Diagonalize V_{01}/g = 0.5*(S_1^z - S_N^z), breaking any accidental symmetry with pi*S_N^z if commuting
            comb = m1 - (1.0 / np.pi) * mN if comm < 1e-10 else 0.5 * (m1 - mN)
            comb = 0.5 * (comb + comb.conj().T)
            _, u_sub = np.linalg.eigh(comb)
            evecs_out[:, cl] = p_vecs @ u_sub
            evals_out[cl] = float(np.mean(evals[cl]))

    return evals_out, evecs_out, clusters, max_comm


def main() -> None:
    t0 = time.perf_counter()
    kets = control_kets()
    spectra, sigma_z = conditional_spectra()
    bulk, _ = build_bulk_hamiltonian()
    sz1 = 0.5 * sigma_z[:, 0]
    szN = 0.5 * sigma_z[:, -1]

    evals_raw, evecs_raw = np.linalg.eigh(bulk)
    evals_E, evecs_E, clusters, max_comm = canonicalize_bulk_eigenbasis(evals_raw, evecs_raw, sz1, szN, deg_tol=1e-8)

    # Map each index n to its cluster indices
    cluster_of = np.empty(len(evals_E), dtype=object)
    mult_of = np.zeros(len(evals_E), dtype=int)
    gap_of = np.zeros(len(evals_E), dtype=float)
    for cl in clusters:
        e_cl = evals_E[cl[0]]
        other_mask = np.ones(len(evals_E), dtype=bool)
        other_mask[cl] = False
        nearest_gap = float(np.min(np.abs(evals_E[other_mask] - e_cl)))
        for idx in cl:
            cluster_of[idx] = cl
            mult_of[idx] = len(cl)
            gap_of[idx] = nearest_gap

    # Full matrix elements of S_1^z and S_N^z in canonical H_E eigenbasis
    sz1_mat = evecs_E.conj().T @ (sz1[:, None] * evecs_E)
    szN_mat = evecs_E.conj().T @ (szN[:, None] * evecs_E)
    m1_n = np.real(np.diag(sz1_mat))
    mN_n = np.real(np.diag(szN_mat))

    # Perturbative cross-susceptibility K_n = 2 Re sum_{|E_m - E_n| > 1e-8} <n|S_1^z|m><m|S_N^z|n> / (E_n - E_m)
    diff_E = evals_E[:, None] - evals_E[None, :]  # E_n - E_m
    valid_mask = np.abs(diff_E) > 1e-8
    inv_diff = np.where(valid_mask, 1.0 / np.where(valid_mask, diff_E, 1.0), 0.0)
    K_n = 2.0 * np.real(np.sum(sz1_mat * szN_mat.T * inv_diff, axis=1))
    omega_pert_n = (G * G) * K_n

    # Exact eigenstate matching to each H_a
    matched_E = np.zeros((4, len(evals_E)), dtype=float)
    matched_ov = np.zeros((4, len(evals_E)), dtype=float)
    for a_idx, (e_a, v_a) in enumerate(spectra):
        ov_mat = np.abs(evecs_E.conj().T @ v_a)  # (n_E, m_a)
        best_m = np.argmax(ov_mat, axis=1)
        matched_E[a_idx] = e_a[best_m]
        matched_ov[a_idx] = ov_mat[np.arange(len(evals_E)), best_m]

    omega_exact_n = matched_E[0] + matched_E[3] - matched_E[1] - matched_E[2]
    match_overlap_min = np.min(matched_E * 0 + matched_ov, axis=0)
    n_poor_match = int(np.sum(match_overlap_min < 0.9))

    # Helix specific degeneracy & coupled-gap diagnostics
    helix = kets["Helix"]
    deg_mask_helix = np.abs(evals_E - 0.875) < 1e-8
    mult_helix = int(np.sum(deg_mask_helix))
    gap_helix = float(np.min(np.abs(evals_E[~deg_mask_helix] - 0.875)))

    # Direct basis-invariant K_helix on |psi_helix>
    sz1_helix = evecs_E.conj().T @ (sz1 * helix)
    szN_helix = evecs_E.conj().T @ (szN * helix)
    non_deg = ~deg_mask_helix
    K_helix_direct = float(2.0 * np.real(np.sum(np.conj(sz1_helix[non_deg]) * szN_helix[non_deg] / (0.875 - evals_E[non_deg]))))
    omega_helix_pert_direct = (G * G) * K_helix_direct

    coupled_mask = non_deg & ((np.abs(sz1_helix) + np.abs(szN_helix)) > 1e-10)
    gap_helix_coupled = float(np.min(np.abs(evals_E[coupled_mask] - 0.875)))

    # Dressed-manifold conditional energies for the helix (top 8 eigenstates near E=0.875 in each H_a)
    dressed_E = []
    dressed_Z = []
    branch_counts_gt_1e3 = []
    branch_counts_gt_1e4 = []
    for a_idx, (e_a, v_a) in enumerate(spectra):
        pops_a = np.abs(v_a.conj().T @ helix) ** 2
        top8 = np.argsort(pops_a)[-8:]
        z_a = float(np.sum(pops_a[top8]))
        e_bar_a = float(np.sum(pops_a[top8] * e_a[top8]) / z_a)
        dressed_Z.append(z_a)
        dressed_E.append(e_bar_a)
        branch_counts_gt_1e3.append(int(np.sum(pops_a > 1e-3)))
        branch_counts_gt_1e4.append(int(np.sum(pops_a > 1e-4)))
    omega_helix_dressed = dressed_E[0] + dressed_E[3] - dressed_E[1] - dressed_E[2]

    # Measure actual Helix chi(t) slopes on [0, 250] and [0, 500] from CSV overlaps
    h_data, h_overlaps, _ = load_run("Helix")
    h_times = h_data[:, 0]
    h_gamma = overlaps_to_gamma(h_overlaps)
    h_chi = np.unwrap(np.angle(h_gamma[:, 0, 1] * np.conj(h_gamma[:, 2, 3])))
    mask_250 = h_times <= 250.0
    slope_250 = float(np.polyfit(h_times[mask_250], h_chi[mask_250], 1)[0])
    slope_500 = float(np.polyfit(h_times, h_chi, 1)[0])

    # Reconcile Jt = 222.60 dip in |Gamma_{01,10}| using top-k eigenstates per branch
    idx_dip = int(np.argmin(np.abs(h_gamma[:, 1, 2])))
    t_dip = float(h_times[idx_dip])
    exact_dip = complex(h_gamma[idx_dip, 1, 2])
    reconcile_rows = []
    e01, v01 = spectra[1]
    e10, v10 = spectra[2]
    c01 = v01.conj().T @ helix
    c10 = v10.conj().T @ helix
    order01 = np.argsort(np.abs(c01) ** 2)[::-1]
    order10 = np.argsort(np.abs(c10) ** 2)[::-1]

    # Also test pure 1st-order degenerate-PT 8-cosine formula at t_dip
    p_vecs_h = evecs_E[:, deg_mask_helix]
    mu_8 = np.linalg.eigvalsh(p_vecs_h.conj().T @ (sz1[:, None] * p_vecs_h))
    deg_pt_dip = float(np.abs(np.mean(np.exp(-2j * G * mu_8 * t_dip))))

    for k_keep in (8, 10, 12, 16, 24, 32, 64, 1024):
        k01 = order01[:k_keep]
        k10 = order10[:k_keep]
        phi01_k = (c01[k01] * np.exp(-1j * t_dip * e01[k01])) @ v01[:, k01].T
        phi10_k = (c10[k10] * np.exp(-1j * t_dip * e10[k10])) @ v10[:, k10].T
        ov_k = complex(np.vdot(phi10_k, phi01_k))
        reconcile_rows.append(
            {
                "k_eigenstates_per_branch": k_keep,
                "weight_01": f"{float(np.sum(np.abs(c01[k01])**2)):.8f}",
                "weight_10": f"{float(np.sum(np.abs(c10[k10])**2)):.8f}",
                "abs_Gamma_01_10_at_222p60": f"{abs(ov_k):.8e}",
                "abs_error_at_222p60": f"{abs(ov_k - exact_dip):.8e}",
            }
        )
    with (RESULTS_DIR / "A3_helix_reconciliation.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(reconcile_rows[0].keys()))
        writer.writeheader()
        writer.writerows(reconcile_rows)

    spec_cols = [
        "n",
        "E_n",
        "p_n",
        "m1_n",
        "mN_n",
        "K_n",
        "omega_pert_n",
        "omega_exact_n",
        "match_overlap_min",
    ]
    summary_rows = []

    for name in PREPARATIONS:
        ket = kets[name]
        p_n = np.abs(evecs_E.conj().T @ ket) ** 2
        p_n /= np.sum(p_n)

        # Save A3_spectrum_{prep}.csv
        spec_arr = np.column_stack(
            [
                np.arange(1, len(evals_E) + 1),
                evals_E,
                p_n,
                m1_n,
                mN_n,
                K_n,
                omega_pert_n,
                omega_exact_n,
                match_overlap_min,
            ]
        )
        with (RESULTS_DIR / f"A3_spectrum_{name}.csv").open("w", encoding="utf-8", newline="") as f:
            f.write(",".join(spec_cols) + "\n")
            np.savetxt(
                f,
                spec_arr,
                delimiter=",",
                fmt=["%d", "%.12g", "%.12g", "%.12g", "%.12g", "%.12g", "%.12g", "%.12g", "%.12g"],
            )

        pr_basis = float(1.0 / np.sum(p_n**2))
        cluster_pops = np.array([np.sum(p_n[cl]) for cl in clusters])
        pr_eigenspace = float(1.0 / np.sum(cluster_pops**2))

        e_mean = float(np.sum(p_n * evals_E))
        e_spread = float(np.sqrt(max(0.0, float(np.sum(p_n * (evals_E - e_mean) ** 2)))))

        mean_m1 = float(np.sum(p_n * m1_n))
        mean_mN = float(np.sum(p_n * mN_n))
        sigma_1 = float(np.sqrt(max(0.0, float(np.sum(p_n * m1_n**2)) - mean_m1**2)))
        sigma_N = float(np.sqrt(max(0.0, float(np.sum(p_n * mN_n**2)) - mean_mN**2)))

        tau_deph_2 = float(2.0 / (G * sigma_1)) if sigma_1 > 1e-15 else np.inf
        tau_deph_sqrt2 = float(np.sqrt(2.0) / (G * sigma_1)) if sigma_1 > 1e-15 else np.inf

        # Use omega_exact_n for controls/general summary, and record both exact & pert & dressed
        mean_omega_ex = float(np.sum(p_n * omega_exact_n))
        sigma_omega_ex = float(np.sqrt(max(0.0, float(np.sum(p_n * (omega_exact_n - mean_omega_ex) ** 2)))))
        weight_pos = float(np.sum(p_n[omega_exact_n > 1e-12]))
        weight_neg = float(np.sum(p_n[omega_exact_n < -1e-12]))
        mean_omega_pt = float(np.sum(p_n * omega_pert_n))

        # For Helix, note dressed omega vs matched omega
        eff_omega = omega_helix_dressed if name == "Helix" else mean_omega_ex
        t_chi = float((np.pi / 8.0) / abs(mean_omega_ex)) if abs(mean_omega_ex) > 1e-15 else np.inf
        t_chi_dressed = float((np.pi / 8.0) / abs(eff_omega)) if abs(eff_omega) > 1e-15 else np.inf

        pop_mask = p_n > 1e-6
        max_pop_mult = int(np.max(mult_of[pop_mask]))
        n_pop_deg_levels = int(np.sum((p_n > 1e-6) & (mult_of > 1)))

        summary_rows.append(
            {
                "Preparation": name,
                "PR": f"{pr_basis:.10g}",
                "PR_eigenspace": f"{pr_eigenspace:.10g}",
                "E_mean": f"{e_mean:.10g}",
                "E_spread": f"{e_spread:.10g}",
                "sigma_1": f"{sigma_1:.10g}",
                "sigma_N": f"{sigma_N:.10g}",
                "tau_deph": f"{tau_deph_2:.10g}",
                "tau_deph_sqrt2": f"{tau_deph_sqrt2:.10g}",
                "mean_omega": f"{mean_omega_ex:.10g}",
                "mean_omega_pert": f"{mean_omega_pt:.10g}",
                "omega_dressed_helix": f"{omega_helix_dressed:.10g}" if name == "Helix" else "",
                "sigma_omega": f"{sigma_omega_ex:.10g}",
                "weight_pos": f"{weight_pos:.10g}",
                "weight_neg": f"{weight_neg:.10g}",
                "t_chi": f"{t_chi:.10g}",
                "t_chi_dressed": f"{t_chi_dressed:.10g}" if name == "Helix" else "",
                "gap_helix": f"{gap_helix:.10g}" if name == "Helix" else "",
                "gap_helix_coupled": f"{gap_helix_coupled:.10g}" if name == "Helix" else "",
                "multiplicity": str(mult_helix) if name == "Helix" else str(max_pop_mult),
                "populated_deg_states_gt_1e6": str(n_pop_deg_levels),
                "chi_slope_0_250": f"{slope_250:.10g}" if name == "Helix" else "",
                "chi_slope_0_500": f"{slope_500:.10g}" if name == "Helix" else "",
            }
        )
        print(
            f"A3 {name:14s}: PR={pr_basis:.3f} (eigspace {pr_eigenspace:.3f}), sigma_1={sigma_1:.5f}, "
            f"tau_deph={tau_deph_2:.2f} (sqrt2:{tau_deph_sqrt2:.2f}), <omega_ex>={mean_omega_ex:.6e}, "
            f"<omega_pt>={mean_omega_pt:.6e}, w+/w-={weight_pos:.3f}/{weight_neg:.3f}, t_chi={t_chi:.2f}"
        )

    with (RESULTS_DIR / "A3_summary.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        writer.writeheader()
        writer.writerows(summary_rows)

    print("\n--- Helix Specifics ---")
    print(f"  Total clusters in H_E = {len(clusters)}, max cluster size = {max(len(c) for c in clusters)}, max ||[P Sz1 P, P SzN P]|| = {max_comm:.3e}")
    print(f"  States with match_overlap_min < 0.9 across all 1024 levels: {n_poor_match}")
    print(f"  Helix E = 7/8 multiplicity = {mult_helix}, gap_helix = {gap_helix:.10f}, gap_helix_coupled = {gap_helix_coupled:.10f}")
    print(f"  omega_helix_pert (direct on ket) = {omega_helix_pert_direct:.10f}  (-omega = {-omega_helix_pert_direct:.10f})")
    print(f"  omega_helix_pert (sum p_n K_n)   = {float(summary_rows[0]['mean_omega_pert']):.10f}")
    print(f"  omega_helix_exact (matched)      = {float(summary_rows[0]['mean_omega']):.10f}  (-omega = {-float(summary_rows[0]['mean_omega']):.10f})")
    print(f"  omega_helix_dressed (top-8 H_a)  = {omega_helix_dressed:.10f}  (-omega = {-omega_helix_dressed:.10f})")
    print(f"  Dressed weights Z_a (top 8)      = {[round(z, 6) for z in dressed_Z]}")
    print(f"  Dressed energies E_a (top 8)     = {[round(e, 8) for e in dressed_E]}")
    print(f"  Branch states with p > 1e-3      = {branch_counts_gt_1e3}, p > 1e-4 = {branch_counts_gt_1e4}")
    print(f"  Measured chi(t) slope [0, 250]   = {slope_250:.10f}, [0, 500] = {slope_500:.10f}")
    print(f"  Dip at Jt={t_dip}: exact |Gamma_01_10|={abs(exact_dip):.6e}, pure 1st-order 8-cos={deg_pt_dip:.6e}")
    for r in reconcile_rows:
        print(f"    top-{r['k_eigenstates_per_branch']:4d}: |Gamma_01_10| = {r['abs_Gamma_01_10_at_222p60']}, err = {r['abs_error_at_222p60']}")
    print(f"A3 total elapsed: {time.perf_counter()-t0:.2f}s")


if __name__ == "__main__":
    main()
