"""Shared environment setup, imports from validated project modules, and helper utilities.

NOTE: BLAS/OpenMP single-thread environment variables MUST be set before importing numpy
so worker processes do not oversubscribe CPU cores.
"""

from __future__ import annotations

import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["NUMEXPR_MAX_THREADS"] = "1"

import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

SCRIPTS_DIR = Path(__file__).resolve().parent
SCAN_DIR = SCRIPTS_DIR.parent
MEETING_DIR = SCAN_DIR.parent
REPO_ROOT = MEETING_DIR.parents[2]
BULK_DIR = REPO_ROOT / "bulk_state_comparison"
WHY_HELIX_DIR = REPO_ROOT / "reports" / "meetings" / "04_12_2026" / "why_helix"

for _p in (str(BULK_DIR), str(WHY_HELIX_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from plot_control_dynamics import (  # noqa: E402
    BRANCHES,
    DATA,
    DELTA,
    G,
    J,
    N,
    PAIRS,
    PHI,
    conditional_spectra,
    control_kets,
    load_run,
)
from common import (  # noqa: E402
    COLORS,
    G_BASIS,
    apply_plot_style,
    build_bulk_hamiltonian,
    build_field_diagonals,
    load_extra_csv_columns,
    negativity_two_qubit,
    overlaps_to_gamma,
    partial_transpose_b,
)

RESULTS_DIR = SCAN_DIR / "results"
FIGURES_DIR = SCAN_DIR / "figures"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

DEFAULT_WORKERS = max(8, min(12, (os.cpu_count() or 16) - 2))
FULL_TIMES = np.arange(50001, dtype=float) / 100.0
PAIR_NAMES = [f"{BRANCHES[a]}_{BRANCHES[b]}" for a, b in PAIRS]

CONTROL_META = [
    ("C_RandomProduct", "RandomProduct", "Random product (seed 271828)"),
    ("C_PolarizedZ", "PolarizedZ", "Polarized +z"),
    ("C_NeelZ", "NeelZ", "Neel z"),
]


def bond_entanglement_entropies(psi: np.ndarray, n_sites: int = N) -> tuple[np.ndarray, float]:
    """Compute bipartite von Neumann entanglement entropies S_ell (base 2) across cuts ell=1..n_sites-1."""
    vec = np.asarray(psi, dtype=complex)
    nrm = np.linalg.norm(vec)
    if abs(nrm - 1.0) > 1e-12:
        vec = vec / nrm
    entropies = np.empty(n_sites - 1, dtype=float)
    for ell in range(1, n_sites):
        mat = vec.reshape(1 << ell, 1 << (n_sites - ell))
        sv = np.linalg.svd(mat, compute_uv=False)
        p = sv * sv
        mask = p >= 1e-30
        p_keep = p[mask]
        entropies[ell - 1] = float(-np.sum(p_keep * np.log2(p_keep)))
    # Guard tiny IEEE-754 negative zero (-0.0)
    entropies = np.where(np.abs(entropies) < 1e-16, 0.0, entropies)
    return entropies, float(np.max(entropies))


def kron_spinors(spinors: np.ndarray) -> np.ndarray:
    """Build 2^N product ket from (N, 2) array of 2-spinors (site 1 is MSB)."""
    out = spinors[0].astype(complex)
    for j in range(1, spinors.shape[0]):
        out = np.kron(out, spinors[j])
    return out


def extract_product_spinors(psi: np.ndarray, n_sites: int = N) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Extract canonical single-site spinors (theta_j, phi_j) for a product ket psi.

    Returns (spinors (N,2), thetas (N,), phis (N,), reconstruction_infidelity).
    Convention: psi_j = [cos(theta_j/2), exp(i*phi_j)*sin(theta_j/2)] with theta_j in [0, pi], phi_j in (-pi, pi].
    """
    vec = np.asarray(psi, dtype=complex)
    vec = vec / np.linalg.norm(vec)
    tensor = vec.reshape((2,) * n_sites)
    spinors = np.zeros((n_sites, 2), dtype=complex)
    thetas = np.zeros(n_sites, dtype=float)
    phis = np.zeros(n_sites, dtype=float)

    for j in range(n_sites):
        # Move axis j to front, reshape (2, 2^(N-1))
        mat = np.moveaxis(tensor, j, 0).reshape(2, -1)
        rho_j = mat @ mat.conj().T
        evals, evecs = np.linalg.eigh(rho_j)
        sp = evecs[:, -1].astype(complex)
        sp = sp / np.linalg.norm(sp)
        c0 = abs(sp[0])
        c1 = abs(sp[1])
        theta = float(2.0 * np.arctan2(c1, c0))
        if c0 > 1e-12 and c1 > 1e-12:
            phase0 = np.angle(sp[0])
            sp = sp * np.exp(-1j * phase0)
            phi = float(np.angle(sp[1]))
        elif c0 <= 1e-12:
            phi = 0.0
            sp = np.array([0.0 + 0.0j, 1.0 + 0.0j])
        else:
            phi = 0.0
            sp = np.array([1.0 + 0.0j, 0.0 + 0.0j])
        spinors[j] = sp
        thetas[j] = theta
        phis[j] = phi

    recon = kron_spinors(spinors)
    ov = np.vdot(recon, vec)
    recon_infid = float(max(0.0, 1.0 - abs(ov) ** 2))
    return spinors, thetas, phis, recon_infid


def single_site_expectations(spinors: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute (<S^x_j>, <S^y_j>, <S^z_j>) for j=1..N from single-site spinors (N,2)."""
    u = spinors[:, 0]
    v = spinors[:, 1]
    sx = np.real(np.conj(u) * v)
    sy = np.imag(np.conj(u) * v)
    sz = 0.5 * (np.abs(u) ** 2 - np.abs(v) ** 2)
    return sx, sy, sz


def build_analytic_phantom_seeds(n_sites: int = N) -> list[dict]:
    """Construct all phantom-helix analytic product kets per plan section 3.3:
    families 1 and 2, pitch gamma = +-pi/3, handedness eta = +-1, and global z-rotations 2*pi*m/12 (m=0..11).
    """
    seeds = []
    j_idx = np.arange(1, n_sites + 1, dtype=float)
    for family in (1, 2):
        for gamma_sign in (1, -1):
            gamma = gamma_sign * (np.pi / 3.0)
            for eta in (1, -1):
                for m in range(12):
                    rot = 2.0 * np.pi * m / 12.0
                    if family == 1:
                        phases = eta * (j_idx - 2.0) * gamma + rot
                        spinors = np.column_stack(
                            [np.full(n_sites, 1.0 / np.sqrt(2.0)), -np.exp(1j * phases) / np.sqrt(2.0)]
                        )
                    else:
                        phases = eta * j_idx * gamma + rot
                        spinors = np.column_stack(
                            [np.full(n_sites, 1.0 / np.sqrt(2.0)), np.exp(1j * phases) / np.sqrt(2.0)]
                        )
                    ket = kron_spinors(spinors)
                    seeds.append(
                        {
                            "family": family,
                            "gamma_sign": gamma_sign,
                            "gamma": gamma,
                            "eta": eta,
                            "m": m,
                            "rot_rad": rot,
                            "rot_label": f"2pi*{m}/12",
                            "ket": ket,
                        }
                    )
    return seeds
