"""Stage S1: Spectrum of H_E, eigenspace grouping, sanity checks, and full eigh entropy table."""

from __future__ import annotations

import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["NUMEXPR_MAX_THREADS"] = "1"

import csv
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from scan_common import (
    DEFAULT_WORKERS,
    RESULTS_DIR,
    bond_entanglement_entropies,
    build_bulk_hamiltonian,
    control_kets,
)


def _entropy_batch_worker(args: tuple[np.ndarray, list[int]]) -> list[tuple[int, np.ndarray, float]]:
    vecs, indices = args
    out = []
    for loc_i, glob_n in enumerate(indices):
        s_cuts, s_max = bond_entanglement_entropies(vecs[:, loc_i])
        out.append((glob_n, s_cuts, s_max))
    return out


def main() -> None:
    t0 = time.perf_counter()
    h_e, sigma_z = build_bulk_hamiltonian()
    herm_err = float(np.max(np.abs(h_e - h_e.conj().T)))
    assert herm_err < 1e-14, f"H_E non-Hermitian: {herm_err}"

    evals, evecs = np.linalg.eigh(h_e)
    dim = len(evals)

    # Group consecutive eigenvalues: |E_{i} - E_{i-1}| < 1e-8 * max(1, |E|)
    groups: list[tuple[int, int]] = []
    start = 0
    for i in range(1, dim):
        scale = max(1.0, abs(float(evals[i - 1])), abs(float(evals[i])))
        if abs(float(evals[i] - evals[i - 1])) >= 1e-8 * scale:
            groups.append((start, i))
            start = i
    groups.append((start, dim))

    n_spaces = len(groups)
    e_k = np.array([float(np.mean(evals[s:e])) for s, e in groups], dtype=float)
    d_k = np.array([e - s for s, e in groups], dtype=int)

    # Distance to the nearest other eigenspace level (per section 2.3: 1.99e-3 for E=7/8)
    gap_nearest = np.empty(n_spaces, dtype=float)
    for k in range(n_spaces):
        candidates = []
        if k > 0:
            candidates.append(abs(e_k[k] - e_k[k - 1]))
        if k < n_spaces - 1:
            candidates.append(abs(e_k[k + 1] - e_k[k]))
        gap_nearest[k] = min(candidates)

    # Verify checks on the helix reference ket
    kets = control_kets()
    helix = kets["Helix"]
    helix_res = float(np.linalg.norm(h_e @ helix - 0.875 * helix))
    s_cuts_helix, s_max_helix = bond_entanglement_entropies(helix)

    helix_k_matches = np.where(np.abs(e_k - 0.875) < 1e-8)[0]
    assert len(helix_k_matches) == 1, f"Expected unique E=7/8 eigenspace, found {helix_k_matches}"
    helix_k = int(helix_k_matches[0])
    s_hel, e_hel = groups[helix_k]
    q_hel = evecs[:, s_hel:e_hel]
    proj_norm_hel = float(np.linalg.norm(q_hel.conj().T @ helix))
    gap_hel = float(gap_nearest[helix_k])

    assert helix_res < 1e-9, f"Helix residual check failed: {helix_res}"
    assert int(d_k[helix_k]) == 8, f"Expected d=8 for E=7/8, got {d_k[helix_k]}"
    assert abs(gap_hel - 1.990094479e-3) < 1e-5, f"Unexpected helix gap: {gap_hel}"
    assert abs(proj_norm_hel - 1.0) < 1e-12, f"Helix projection norm != 1: {proj_norm_hel}"
    assert s_max_helix < 1e-10, f"Helix S_max check failed: {s_max_helix}"

    # Save results/S1_eigenspaces.csv
    s1_csv = RESULTS_DIR / "S1_eigenspaces.csv"
    with s1_csv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["k", "E_k", "d_k", "gap_to_next_level"])
        for k in range(n_spaces):
            writer.writerow([k, f"{e_k[k]:.15g}", int(d_k[k]), f"{gap_nearest[k]:.15g}"])

    # Compute S_1..S_9, S_max for all 1,024 eigh eigenvectors in parallel across >= 8 workers
    workers = DEFAULT_WORKERS
    index_chunks = [list(chunk) for chunk in np.array_split(np.arange(dim), workers * 2)]
    tasks = [(evecs[:, ch], ch) for ch in index_chunks]
    entropy_map: dict[int, tuple[np.ndarray, float]] = {}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for batch_res in ex.map(_entropy_batch_worker, tasks):
            for glob_n, s_cuts, s_max in batch_res:
                entropy_map[glob_n] = (s_cuts, s_max)

    # Map eigenvector index n -> eigenspace k
    vec_to_space = np.empty(dim, dtype=int)
    for k, (s, e) in enumerate(groups):
        vec_to_space[s:e] = k

    s2_all_csv = RESULTS_DIR / "S2_entropy_all.csv"
    with s2_all_csv.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            ["n", "E_n", "eigenspace_k", "d_k", "S_1", "S_2", "S_3", "S_4", "S_5", "S_6", "S_7", "S_8", "S_9", "S_max", "basis_flag"]
        )
        for n in range(dim):
            k = int(vec_to_space[n])
            dk = int(d_k[k])
            s_cuts, s_max = entropy_map[n]
            flag = "basis-dependent" if dk >= 2 else "unique"
            writer.writerow(
                [n, f"{evals[n]:.15g}", k, dk]
                + [f"{val:.12g}" for val in s_cuts]
                + [f"{s_max:.12g}", flag]
            )

    # Save binary eigensystem cache for Stage S2
    np.savez(
        RESULTS_DIR / "S1_spectrum_cache.npz",
        evals=evals,
        evecs=evecs,
        group_starts=np.array([s for s, _ in groups], dtype=int),
        group_ends=np.array([e for _, e in groups], dtype=int),
        E_k=e_k,
        d_k=d_k,
        gap_nearest=gap_nearest,
        helix_k=helix_k,
        s_max_eigh=np.array([entropy_map[n][1] for n in range(dim)], dtype=float),
    )

    elapsed = time.perf_counter() - t0
    unique_dims, counts_dims = np.unique(d_k, return_counts=True)
    dim_summary = ", ".join(f"d={int(d)}: {int(c)}" for d, c in zip(unique_dims, counts_dims))
    smax_d1 = [entropy_map[n][1] for n in range(dim) if d_k[vec_to_space[n]] == 1]
    n_prod_d1 = sum(1 for v in smax_d1 if v < 1e-10)

    print(f"S1 completed in {elapsed:.2f}s using {workers} workers (BLAS threads=1)")
    print(f"  Total eigenspaces: {n_spaces} ({dim_summary})")
    print(f"  Helix eigenspace: k={helix_k}, E={e_k[helix_k]:.12f}, d={d_k[helix_k]}, gap={gap_hel:.12e}")
    print(f"  ||H_E psi_helix - 7/8 psi_helix|| = {helix_res:.6e}")
    print(f"  ||Q_hel^dagger psi_helix||        = {proj_norm_hel:.15f}")
    print(f"  Helix S_max                       = {s_max_helix:.6e}")
    print(f"  Non-degenerate (d_k=1) eigenstates: {len(smax_d1)}, min S_max = {min(smax_d1):.6f}, count(S_max<1e-10) = {n_prod_d1}")


if __name__ == "__main__":
    main()
