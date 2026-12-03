"""A0. Sanity checks and initial eigenspace inspection for why_helix."""

from __future__ import annotations

import csv
import time

import numpy as np

from common import (
    PAIRS,
    PREPARATIONS,
    RESULTS_DIR,
    build_bulk_hamiltonian,
    conditional_spectra,
    control_kets,
    load_run,
)


def main() -> None:
    t0 = time.perf_counter()
    kets = control_kets()
    spectra, sigma_z = conditional_spectra()
    bulk, sigma_z_check = build_bulk_hamiltonian()
    np.testing.assert_array_equal(sigma_z, sigma_z_check)

    # Cross-check H_E = 0.5 * (H_00 + H_11)
    e00, v00 = spectra[0]
    e11, v11 = spectra[3]
    h00 = (v00 * e00) @ v00.conj().T
    h11 = (v11 * e11) @ v11.conj().T
    h_avg_err = float(np.linalg.norm(bulk - 0.5 * (h00 + h11)))

    helix = kets["Helix"]
    helix_eig_err = float(np.linalg.norm(bulk @ helix - 0.875 * helix))
    assert helix_eig_err < 1e-9, f"Helix eigenstate check failed: {helix_eig_err}"

    # Inspect H_E spectrum around E = 7/8 = 0.875
    evals_E, evecs_E = np.linalg.eigh(bulk)
    deg_mask = np.abs(evals_E - 0.875) < 1e-8
    multiplicity_7_8 = int(np.sum(deg_mask))
    non_deg_dists = np.abs(evals_E[~deg_mask] - 0.875)
    gap_helix = float(np.min(non_deg_dists))

    rows = []
    a_idx, b_idx = np.array(PAIRS).T
    for name in PREPARATIONS:
        ket = kets[name]
        ket_norm_err = abs(float(np.linalg.norm(ket)) - 1.0)
        data, overlaps_csv, _ = load_run(name)
        idx = np.arange(0, len(data), 100)  # every 100th grid point: Jt = 0, 1, ..., 500
        times = data[idx, 0]
        weights = [vecs.conj().T @ ket for _, vecs in spectra]
        branches = np.stack(
            [
                (np.exp(-1j * times[:, None] * evals) * w) @ vecs.T
                for (evals, vecs), w in zip(spectra, weights)
            ],
            axis=1,
        )
        gamma = branches @ branches.conj().transpose(0, 2, 1)
        overlaps_recomp = gamma[:, a_idx, b_idx]
        max_gamma_err = float(np.max(np.abs(overlaps_recomp - overlaps_csv[idx])))
        returns_recomp = np.mean(np.abs(branches @ ket.conj()) ** 2, axis=1)
        max_ret_err = float(np.max(np.abs(returns_recomp - data[idx, 1])))
        assert max_gamma_err < 1e-9, f"{name} Gamma error too large: {max_gamma_err}"
        rows.append(
            {
                "Preparation": name,
                "CheckedPoints": len(idx),
                "KetNormError": f"{ket_norm_err:.6e}",
                "MaxAbsGammaError": f"{max_gamma_err:.6e}",
                "MaxAbsBulkReturnError": f"{max_ret_err:.6e}",
                "HelixEigenstateResidual": f"{helix_eig_err:.6e}" if name == "Helix" else "",
                "H_E_ReconstructError": f"{h_avg_err:.6e}" if name == "Helix" else "",
                "Multiplicity_E_0p875": str(multiplicity_7_8) if name == "Helix" else "",
                "Gap_Helix": f"{gap_helix:.12f}" if name == "Helix" else "",
            }
        )

    out_path = RESULTS_DIR / "A0_sanity.csv"
    with out_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    elapsed = time.perf_counter() - t0
    print(f"A0 sanity checks PASSED in {elapsed:.2f}s")
    print(f"  ||H_E psi_helix - (7/8) psi_helix|| = {helix_eig_err:.6e}")
    print(f"  ||H_E - 0.5*(H_00 + H_11)||        = {h_avg_err:.6e}")
    print(f"  Multiplicity of E = 7/8 in H_E      = {multiplicity_7_8}")
    print(f"  Nearest distinct level gap_helix    = {gap_helix:.12f}")
    for r in rows:
        print(f"  {r['Preparation']:14s}: max |Gamma - CSV| = {r['MaxAbsGammaError']}, max |Return - CSV| = {r['MaxAbsBulkReturnError']}")

    # Extra diagnostic printout for degenerate perturbation structure in E = 7/8
    if multiplicity_7_8 > 1:
        P_vecs = evecs_E[:, deg_mask]  # (1024, mult)
        sz1_mat = P_vecs.conj().T @ (0.5 * sigma_z[:, 0][:, None] * P_vecs)
        szN_mat = P_vecs.conj().T @ (0.5 * sigma_z[:, -1][:, None] * P_vecs)
        comm = np.linalg.norm(sz1_mat @ szN_mat - szN_mat @ sz1_mat)
        print(f"  Degenerate subspace dim = {multiplicity_7_8}:")
        print(f"    ||[P S_1^z P, P S_N^z P]|| = {comm:.6e}")
        print(f"    eigvals(P S_1^z P) = {np.round(np.linalg.eigvalsh(sz1_mat), 6)}")
        print(f"    eigvals(P S_N^z P) = {np.round(np.linalg.eigvalsh(szN_mat), 6)}")
        for edge_idx, edge in enumerate(("00", "01", "10", "11")):
            sA, sB = (0.5 * (1 - 2 * int(b)) for b in edge)
            V_proj = 0.1 * (sA * sz1_mat + sB * szN_mat)
            ev_p, evec_p = np.linalg.eigh(V_proj)
            psi_in_P = P_vecs.conj().T @ helix
            pops = np.abs(evec_p.conj().T @ psi_in_P) ** 2
            active = [(float(0.875 + ev), float(p)) for ev, p in zip(ev_p, pops) if p > 1e-6]
            print(f"    Branch {edge} degenerate-PT energies & weights (>1e-6): {len(active)} states, total weight={sum(p for _, p in active):.6f}")
            for en, wt in active[:10]:
                print(f"      E_PT1 = {en:.10f}, weight = {wt:.6f}")


if __name__ == "__main__":
    main()
