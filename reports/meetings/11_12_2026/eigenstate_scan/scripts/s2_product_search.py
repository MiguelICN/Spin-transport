"""Stage S2: Entanglement entropy scan and alternating single-site product-eigenstate search."""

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

import numpy as np

from scan_common import (
    DEFAULT_WORKERS,
    N,
    RESULTS_DIR,
    bond_entanglement_entropies,
    build_analytic_phantom_seeds,
    build_bulk_hamiltonian,
    control_kets,
    extract_product_spinors,
    kron_spinors,
    single_site_expectations,
)


def _top_eigvec_2x2(m00: float, m11: float, m01: complex) -> tuple[np.ndarray, float]:
    """Exact top normalized eigenvector and eigenvalue of a 2x2 Hermitian matrix [[m00, m01], [m01*, m11]]."""
    tr = m00 + m11
    delta = 0.5 * (m00 - m11)
    b_abs2 = m01.real * m01.real + m01.imag * m01.imag
    r = float(np.sqrt(delta * delta + b_abs2))
    lam = 0.5 * tr + r
    if b_abs2 > 1e-30:
        if delta >= 0.0:
            v0 = complex(delta + r, 0.0)
            v1 = m01.conjugate()
        else:
            v0 = m01
            v1 = complex(r - delta, 0.0)
        nrm = float(np.sqrt((v0.real * v0.real + v0.imag * v0.imag) + (v1.real * v1.real + v1.imag * v1.imag)))
        return np.array([v0 / nrm, v1 / nrm], dtype=complex), lam
    if m00 >= m11:
        return np.array([1.0 + 0.0j, 0.0 + 0.0j], dtype=complex), m00
    return np.array([0.0 + 0.0j, 1.0 + 0.0j], dtype=complex), m11


def optimize_product_fidelity(
    qc: np.ndarray, init_spinors: np.ndarray, max_sweeps: int = 500, tol_sweep: float = 1e-14
) -> tuple[np.ndarray, float, int]:
    """Maximize f(Pi) = ||Q_k^dagger Pi||^2 by alternating single-site sweeps j=1..N and back.

    qc = Q_k.conj() has shape (2^N, d_k).
    """
    n_sites = init_spinors.shape[0]
    dk = qc.shape[1]
    spinors = init_spinors.astype(complex, copy=True)
    for j in range(n_sites):
        spinors[j] /= np.linalg.norm(spinors[j])

    f_prev = -1.0
    f_curr = 0.0
    sweeps_done = 0

    for sw in range(1, max_sweeps + 1):
        # Forward sweep j = 0 .. n_sites - 1
        suffix = [None] * n_sites
        suffix[n_sites - 1] = np.array([1.0 + 0.0j], dtype=complex)
        for j in range(n_sites - 2, -1, -1):
            a0, a1 = spinors[j + 1, 0], spinors[j + 1, 1]
            prev = suffix[j + 1]
            suffix[j] = np.concatenate((a0 * prev, a1 * prev))

        left_env = qc
        for j in range(n_sites):
            dim_r = 1 << (n_sites - 1 - j)
            l3 = left_env.reshape(2, dim_r, dk)
            suf = suffix[j]
            a0 = suf @ l3[0]
            a1 = suf @ l3[1]
            m00 = float(np.vdot(a0, a0).real)
            m11 = float(np.vdot(a1, a1).real)
            m01 = complex(np.vdot(a0, a1))
            sp_new, f_curr = _top_eigvec_2x2(m00, m11, m01)
            spinors[j] = sp_new
            left_env = l3[0] * sp_new[0] + l3[1] * sp_new[1]

        # Backward sweep j = n_sites - 1 .. 0 (site 0 is MSB, site j-1 is LSB of prefix[j])
        prefix = [None] * n_sites
        prefix[0] = np.array([1.0 + 0.0j], dtype=complex)
        for j in range(1, n_sites):
            s0, s1 = spinors[j - 1, 0], spinors[j - 1, 1]
            prev = prefix[j - 1]
            nxt = np.empty(prev.shape[0] * 2, dtype=complex)
            nxt[0::2] = prev * s0
            nxt[1::2] = prev * s1
            prefix[j] = nxt

        right_env = qc
        for j in range(n_sites - 1, -1, -1):
            dim_l = 1 << j
            r3 = right_env.reshape(dim_l, 2, dk)
            pre = prefix[j]
            a0 = pre @ r3[:, 0, :]
            a1 = pre @ r3[:, 1, :]
            m00 = float(np.vdot(a0, a0).real)
            m11 = float(np.vdot(a1, a1).real)
            m01 = complex(np.vdot(a0, a1))
            sp_new, f_curr = _top_eigvec_2x2(m00, m11, m01)
            spinors[j] = sp_new
            right_env = r3[:, 0, :] * sp_new[0] + r3[:, 1, :] * sp_new[1]

        sweeps_done = sw
        assert f_curr >= f_prev - 1e-12, f"ALS fidelity decreased: {f_prev} -> {f_curr}"
        if f_prev >= 0.0 and abs(f_curr - f_prev) < tol_sweep:
            break
        if 1.0 - f_curr < 1e-15:
            break
        f_prev = f_curr

    return spinors, f_curr, sweeps_done


def _haar_spinors(seed: int, n_sites: int = N) -> np.ndarray:
    rng = np.random.default_rng(seed)
    z = rng.standard_normal((n_sites, 2)) + 1j * rng.standard_normal((n_sites, 2))
    z /= np.linalg.norm(z, axis=1, keepdims=True)
    return z


def _als_worker(task: tuple[int, np.ndarray, list[tuple[str, int, np.ndarray | None]]]) -> tuple[int, list[dict]]:
    """Run a batch of ALS starts for eigenspace k."""
    space_k, q_k, starts = task
    qc = np.ascontiguousarray(q_k.conj())
    solutions = []
    max_fid_seen = 0.0
    for source_tag, seed_val, custom_spinors in starts:
        init_sp = custom_spinors if custom_spinors is not None else _haar_spinors(seed_val)
        opt_sp, f_opt, n_sw = optimize_product_fidelity(qc, init_sp)
        if f_opt > max_fid_seen:
            max_fid_seen = f_opt
        if 1.0 - f_opt < 1e-12:
            pi_ket = kron_spinors(opt_sp)
            proj_coeff = q_k.conj().T @ pi_ket
            f_exact = float(np.vdot(proj_coeff, proj_coeff).real)
            if 1.0 - f_exact < 1e-12:
                psi_pol = q_k @ proj_coeff
                psi_pol /= np.linalg.norm(psi_pol)
                solutions.append(
                    {
                        "space_k": space_k,
                        "source": source_tag,
                        "seed": seed_val,
                        "f_exact": f_exact,
                        "sweeps": n_sw,
                        "psi_pol": psi_pol,
                    }
                )
    return space_k, solutions, max_fid_seen


def deduplicate_solutions(
    sols: list[dict], h_e: np.ndarray, e_target: float, existing_kets: list[np.ndarray] | None = None
) -> list[dict]:
    """Deduplicate polished solutions up to global phase (|<Pi|Pi'>| > 1 - 1e-8) and verify S_max & residual."""
    unique: list[dict] = []
    known: list[np.ndarray] = list(existing_kets) if existing_kets else []
    for sol in sols:
        psi = sol["psi_pol"]
        is_dup = False
        for ref in known:
            if abs(np.vdot(ref, psi)) > 1.0 - 1e-8:
                is_dup = True
                break
        if is_dup:
            continue
        s_cuts, s_max = bond_entanglement_entropies(psi)
        res = float(np.linalg.norm(h_e @ psi - e_target * psi))
        if s_max < 1e-10 and res < 1e-9:
            sol_copy = dict(sol)
            sol_copy["s_max"] = s_max
            sol_copy["s_cuts"] = s_cuts
            sol_copy["residual"] = res
            unique.append(sol_copy)
            known.append(psi)
    return unique


def greedy_gram_subset(
    helix_ket: np.ndarray, candidates: list[dict], d_k: int, rank_tol: float = 1e-8
) -> list[dict]:
    """Order candidates by |<helix|psi>| descending and greedily add states that increase Gram rank."""
    scored = sorted(candidates, key=lambda d: abs(np.vdot(helix_ket, d["psi_pol"])), reverse=True)
    basis_vecs = [helix_ket]
    selected: list[dict] = []
    for cand in scored:
        if len(basis_vecs) >= d_k:
            break
        v = cand["psi_pol"]
        if abs(np.vdot(helix_ket, v)) > 1.0 - 1e-8:
            continue
        trial = np.column_stack(basis_vecs + [v])
        gram = trial.conj().T @ trial
        evals = np.linalg.eigvalsh(gram)
        if float(evals[0]) > rank_tol:
            basis_vecs.append(v)
            selected.append(cand)
    return selected


def identify_phantom_match(psi: np.ndarray, analytic_seeds: list[dict]) -> str:
    """Check whether psi matches any analytic phantom-helix seed up to global phase."""
    best_ov = 0.0
    best_seed = None
    for sd in analytic_seeds:
        ov = abs(np.vdot(sd["ket"], psi))
        if ov > best_ov:
            best_ov = ov
            best_seed = sd
    if best_seed is not None and best_ov > 1.0 - 1e-8:
        g_str = "+pi/3" if best_seed["gamma_sign"] > 0 else "-pi/3"
        return (
            f"yes (family={best_seed['family']}, eta={best_seed['eta']:+d}, "
            f"gamma={g_str}, z_rot={best_seed['rot_label']})"
        )
    return "no"


def format_state_row(
    label: str,
    state_set: str,
    psi: np.ndarray,
    e_val: float,
    space_k: int,
    dk: int,
    q_k: np.ndarray,
    h_e: np.ndarray,
    helix_ket: np.ndarray,
    analytic_seeds: list[dict],
) -> dict:
    s_cuts, s_max = bond_entanglement_entropies(psi)
    res = float(np.linalg.norm(h_e @ psi - e_val * psi))
    fid = float(np.linalg.norm(q_k.conj().T @ psi) ** 2)
    ov_helix = float(abs(np.vdot(helix_ket, psi)))
    spinors, thetas, phis, recon_infid = extract_product_spinors(psi)
    sx, sy, sz = single_site_expectations(spinors)
    mz_total = float(np.sum(sz))
    phantom_id = identify_phantom_match(psi, analytic_seeds)

    sx_str = ";".join(f"{v:+.4f}" for v in sx)
    sy_str = ";".join(f"{v:+.4f}" for v in sy)
    pattern_summary = (
        f"max|Sz|={float(np.max(np.abs(sz))):.4g}; "
        f"<Sx>=[{sx_str}]; <Sy>=[{sy_str}]; recon_infid={recon_infid:.2e}"
    )

    row = {
        "label": label,
        "set": state_set,
        "E": f"{e_val:.15g}",
        "eigenspace_k": space_k,
        "d_k": dk,
        "S_max": f"{s_max:.12g}",
        "residual": f"{res:.12g}",
        "fidelity_with_eigenspace": f"{fid:.15g}",
        "overlap_with_helix": f"{ov_helix:.12g}",
        "phantom_helix_match": phantom_id,
        "Mz_expectation": f"{mz_total:.12g}",
    }
    for j in range(N):
        row[f"theta_{j+1}"] = f"{thetas[j]:.10g}"
        row[f"phi_{j+1}"] = f"{phis[j]:.10g}"
    row["Sx_Sy_pattern_summary"] = pattern_summary
    return row


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=["helix", "all"], default="all")
    parser.add_argument("--workers", type=int, default=DEFAULT_WORKERS)
    args = parser.parse_args()

    t0 = time.perf_counter()
    cache = np.load(RESULTS_DIR / "S1_spectrum_cache.npz")
    evals = cache["evals"]
    evecs = cache["evecs"]
    starts_idx = cache["group_starts"]
    ends_idx = cache["group_ends"]
    e_k = cache["E_k"]
    d_k = cache["d_k"]
    helix_k = int(cache["helix_k"])
    s_max_eigh = cache["s_max_eigh"]

    h_e, _ = build_bulk_hamiltonian()
    helix_ket = control_kets()["Helix"]

    # 1. Analytic phantom-helix seeds (section 3.3)
    analytic_seeds = build_analytic_phantom_seeds()
    kept_analytic_by_space: dict[int, list[tuple[str, int, np.ndarray]]] = {}
    analytic_seed_report = []
    for idx_sd, sd in enumerate(analytic_seeds):
        ket_sd = sd["ket"]
        # Find max fidelity across all eigenspaces
        best_k = -1
        best_fid = 0.0
        for k in range(len(e_k)):
            qk = evecs[:, starts_idx[k] : ends_idx[k]]
            c = qk.conj().T @ ket_sd
            fid = float(np.vdot(c, c).real)
            if fid > best_fid:
                best_fid = fid
                best_k = k
        if best_fid > 0.5:
            sp_sd, _, _, _ = extract_product_spinors(ket_sd)
            tag = f"analytic_f{sd['family']}_g{sd['gamma_sign']:+d}_e{sd['eta']:+d}_m{sd['m']}"
            kept_analytic_by_space.setdefault(best_k, []).append((tag, -1 - idx_sd, sp_sd))
            analytic_seed_report.append(
                {
                    "tag": tag,
                    "best_k": best_k,
                    "E_k": float(e_k[best_k]),
                    "best_fid": best_fid,
                    "ov_helix": float(abs(np.vdot(helix_ket, ket_sd))),
                }
            )

    # 2. Search E = 7/8 eigenspace: Batch 1 (1,000 random starts) + analytic seeds, then Batch 2 (2,000 random starts)
    q_hel = evecs[:, starts_idx[helix_k] : ends_idx[helix_k]]
    hel_analytic = kept_analytic_by_space.get(helix_k, [])

    batch1_seeds = list(range(100000, 101000))  # 1,000 random starts
    batch2_seeds = list(range(200000, 202000))  # 2,000 random starts

    def run_parallel_starts(space_k: int, qk: np.ndarray, start_specs: list[tuple[str, int, np.ndarray | None]]):
        chunks = [start_specs[i :: args.workers] for i in range(args.workers)]
        tasks = [(space_k, qk, ch) for ch in chunks if len(ch) > 0]
        raw_sols = []
        max_fid = 0.0
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for _, sols, mf in ex.map(_als_worker, tasks):
                raw_sols.extend(sols)
                if mf > max_fid:
                    max_fid = mf
        return raw_sols, max_fid

    t_hel0 = time.perf_counter()
    b1_specs = hel_analytic + [("rand_b1", s, None) for s in batch1_seeds]
    raw_b1, max_fid_b1 = run_parallel_starts(helix_k, q_hel, b1_specs)
    uniq_b1 = deduplicate_solutions(raw_b1, h_e, float(e_k[helix_k]))

    b2_specs = [("rand_b2", s, None) for s in batch2_seeds]
    raw_b2, max_fid_b2 = run_parallel_starts(helix_k, q_hel, b2_specs)
    # Check distinct solutions in batch 2 alone AND new solutions added to batch 1
    uniq_b2_only = deduplicate_solutions(raw_b2, h_e, float(e_k[helix_k]))
    uniq_combined = deduplicate_solutions(raw_b1 + raw_b2, h_e, float(e_k[helix_k]))

    n_b1 = len(uniq_b1)
    n_b2_only = len(uniq_b2_only)
    n_new_in_b2 = len(uniq_combined) - n_b1
    growth_frac = (n_new_in_b2 / max(1, n_b1)) if n_b1 > 0 else 0.0
    is_continuous_family = growth_frac > 0.10
    t_hel_elapsed = time.perf_counter() - t_hel0

    # Pairwise overlap statistics among all distinct E=7/8 product states found
    all_hel_kets = [helix_ket]
    for u in uniq_combined:
        if all(abs(np.vdot(k0, u["psi_pol"])) <= 1.0 - 1e-8 for k0 in all_hel_kets):
            all_hel_kets.append(u["psi_pol"])
    pairwise_overlaps = []
    for i in range(len(all_hel_kets)):
        for j in range(i + 1, len(all_hel_kets)):
            pairwise_overlaps.append(float(abs(np.vdot(all_hel_kets[i], all_hel_kets[j]))))

    if is_continuous_family:
        p1_selected = greedy_gram_subset(helix_ket, uniq_combined, int(d_k[helix_k]), rank_tol=1e-8)
        selection_convention = "continuous_family_greedy_gram_basis"
    else:
        # Finite set: keep all distinct product states in E=7/8 other than P0 (the helix itself)
        p1_selected = [
            u for u in uniq_combined if abs(np.vdot(helix_ket, u["psi_pol"])) <= 1.0 - 1e-8
        ]
        p1_selected.sort(key=lambda d: abs(np.vdot(helix_ket, d["psi_pol"])), reverse=True)
        selection_convention = "finite_set_all_distinct"

    print(
        f"S2 [E=7/8] ({t_hel_elapsed:.2f}s): raw_b1={len(raw_b1)} -> distinct_b1={n_b1}; "
        f"raw_b2={len(raw_b2)} -> distinct_b2={n_b2_only}; combined_distinct={len(all_hel_kets)} "
        f"(new_in_b2={n_new_in_b2}, growth={100*growth_frac:.1f}%, continuous={is_continuous_family}); "
        f"selected P1 count={len(p1_selected)}"
    )

    # 3. Search all other eigenspaces (P2) if mode == "all"
    p2_selected: list[tuple[int, dict]] = []
    other_deg_stats = []
    d1_prod_count = 0

    if args.mode == "all":
        t_p2_0 = time.perf_counter()
        # 3a. Non-degenerate eigenspaces (d_k == 1)
        for k in range(len(e_k)):
            if k == helix_k or d_k[k] != 1:
                continue
            idx_vec = int(starts_idx[k])
            if float(s_max_eigh[idx_vec]) < 1e-10:
                psi_d1 = evecs[:, idx_vec]
                s_cuts, s_max = bond_entanglement_entropies(psi_d1)
                res = float(np.linalg.norm(h_e @ psi_d1 - e_k[k] * psi_d1))
                if s_max < 1e-10 and res < 1e-9:
                    d1_prod_count += 1
                    p2_selected.append(
                        (
                            k,
                            {
                                "space_k": k,
                                "source": "eigh_d1",
                                "seed": -1,
                                "f_exact": 1.0,
                                "sweeps": 0,
                                "psi_pol": psi_d1,
                                "s_max": s_max,
                                "residual": res,
                            },
                        )
                    )

        # 3b. Degenerate eigenspaces d_k >= 2 (k != helix_k): 200 random starts + analytic seeds each, in parallel!
        deg_tasks = []
        for k in range(len(e_k)):
            if k == helix_k or d_k[k] < 2:
                continue
            qk = evecs[:, starts_idx[k] : ends_idx[k]]
            specs = list(kept_analytic_by_space.get(k, []))
            base_seed = 300000 + 1000 * k
            specs.extend([("rand_deg", base_seed + r, None) for r in range(200)])
            deg_tasks.append((k, qk, specs))

        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for space_k, raw_sols, max_fid in ex.map(_als_worker, deg_tasks):
                uniq_k = deduplicate_solutions(raw_sols, h_e, float(e_k[space_k]))
                other_deg_stats.append(
                    {
                        "k": int(space_k),
                        "E_k": float(e_k[space_k]),
                        "d_k": int(d_k[space_k]),
                        "raw_solutions": len(raw_sols),
                        "distinct_solutions": len(uniq_k),
                        "max_fidelity_reached": float(max_fid),
                    }
                )
                for u in uniq_k:
                    p2_selected.append((space_k, u))

        # Sort P2 by energy E_k ascending, then overlap with helix descending
        p2_selected.sort(
            key=lambda item: (float(e_k[item[0]]), -abs(np.vdot(helix_ket, item[1]["psi_pol"])))
        )
        print(
            f"S2 [other eigenspaces] ({time.perf_counter()-t_p2_0:.2f}s): "
            f"d=1 product states={d1_prod_count}, d>=2 other eigenspaces scanned={len(deg_tasks)}, "
            f"total P2 product eigenstates={len(p2_selected)}"
        )

    # 4. Save S2_product_states.npz and S2_product_states.csv
    npz_dict: dict[str, np.ndarray] = {"P0": helix_ket}
    csv_rows: list[dict] = [
        format_state_row(
            "P0",
            "P0",
            helix_ket,
            float(e_k[helix_k]),
            helix_k,
            int(d_k[helix_k]),
            q_hel,
            h_e,
            helix_ket,
            analytic_seeds,
        )
    ]

    for idx, sol in enumerate(p1_selected, start=1):
        lbl = f"P1_{idx:02d}"
        npz_dict[lbl] = sol["psi_pol"]
        csv_rows.append(
            format_state_row(
                lbl,
                "P1",
                sol["psi_pol"],
                float(e_k[helix_k]),
                helix_k,
                int(d_k[helix_k]),
                q_hel,
                h_e,
                helix_ket,
                analytic_seeds,
            )
        )

    for idx, (space_k, sol) in enumerate(p2_selected, start=1):
        lbl = f"P2_{idx:02d}"
        qk = evecs[:, starts_idx[space_k] : ends_idx[space_k]]
        npz_dict[lbl] = sol["psi_pol"]
        csv_rows.append(
            format_state_row(
                lbl,
                "P2",
                sol["psi_pol"],
                float(e_k[space_k]),
                space_k,
                int(d_k[space_k]),
                qk,
                h_e,
                helix_ket,
                analytic_seeds,
            )
        )

    np.savez(RESULTS_DIR / "S2_product_states.npz", **npz_dict)

    s2_prod_csv = RESULTS_DIR / "S2_product_states.csv"
    fieldnames = list(csv_rows[0].keys())
    with s2_prod_csv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(csv_rows)

    # Save detailed metadata JSON for RESULTS.md reporting
    meta = {
        "mode": args.mode,
        "workers": args.workers,
        "elapsed_seconds": time.perf_counter() - t0,
        "helix_elapsed_seconds": t_hel_elapsed,
        "batch1_seed_range": [100000, 100999],
        "batch2_seed_range": [200000, 201999],
        "other_deg_seed_formula": "300000 + 1000*k + r (r=0..199)",
        "analytic_seeds_total": len(analytic_seeds),
        "analytic_seeds_fid_gt_0p5": analytic_seed_report,
        "helix_eigenspace": {
            "k": helix_k,
            "E_k": float(e_k[helix_k]),
            "d_k": int(d_k[helix_k]),
            "raw_solutions_b1": len(raw_b1),
            "distinct_solutions_b1": n_b1,
            "raw_solutions_b2": len(raw_b2),
            "distinct_solutions_b2": n_b2_only,
            "distinct_solutions_total_incl_P0": len(all_hel_kets),
            "new_in_b2": n_new_in_b2,
            "growth_fraction": growth_frac,
            "is_continuous_family": is_continuous_family,
            "selection_convention": selection_convention,
            "selected_P1_count": len(p1_selected),
            "pairwise_overlaps": pairwise_overlaps,
            "max_fid_b1": max_fid_b1,
            "max_fid_b2": max_fid_b2,
        },
        "d1_product_count": d1_prod_count,
        "other_deg_stats": other_deg_stats,
        "selected_P2_count": len(p2_selected),
    }
    (RESULTS_DIR / f"S2_search_metadata_{args.mode}.json").write_text(
        json.dumps(meta, indent=2), encoding="utf-8"
    )
    print(f"S2 ({args.mode}) total elapsed: {meta['elapsed_seconds']:.2f}s")


if __name__ == "__main__":
    main()
