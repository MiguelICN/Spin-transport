"""Shared constants, path helpers, and Hamiltonian builders for the why_helix study.

Imports validated builders and CSV loaders directly from bulk_state_comparison/plot_control_dynamics.py.
All outputs are written inside reports/meetings/27_11_2026/why_helix/.
"""

from __future__ import annotations

import csv
import os
import sys
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

WHY_DIR = Path(__file__).resolve().parent
MEETING_DIR = WHY_DIR.parent
REPO_ROOT = WHY_DIR.parents[3]
BULK_DIR = REPO_ROOT / "bulk_state_comparison"

if str(BULK_DIR) not in sys.path:
    sys.path.insert(0, str(BULK_DIR))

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

OUT_ROOT = Path(os.environ.get("WHY_HELIX_OUT", str(WHY_DIR)))
RESULTS_DIR = OUT_ROOT / "results"
FIGURES_DIR = OUT_ROOT / "figures"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)
FIGURES_DIR.mkdir(parents=True, exist_ok=True)

PREPARATIONS = ("Helix", "RandomProduct", "PolarizedZ", "NeelZ")
PREP_LABELS = {
    "Helix": "Helix",
    "RandomProduct": "Random product",
    "PolarizedZ": "Polarized $+z$",
    "NeelZ": "Néel $z$",
}

# Colour palette consistent with existing *_dynamics.pdf figures
COLORS = {
    "blue": "#005b85",
    "purple": "#713e88",
    "green": "#176851",
    "orange": "#b05f14",
    "gray": "#5f6e7d",
    "red": "#a63636",
}

HELIX_WINDOWS = [
    (278.63960081309074, 344.72376078993074),
    (477.37463120967146, 490.7473182138801),
    (499.31888509422555, 500.0),
]

G_BASIS = 0.5 * np.array(
    [
        [1.0, 1.0, 1.0],
        [1.0, -1.0, -1.0],
        [-1.0, 1.0, -1.0],
        [-1.0, -1.0, 1.0],
    ],
    dtype=float,
)


def apply_plot_style(font_size: int = 11, title_size: int = 12) -> None:
    plt.rcParams.update(
        {
            "font.size": font_size,
            "axes.titlesize": title_size,
            "axes.labelsize": font_size,
            "xtick.labelsize": font_size - 1,
            "ytick.labelsize": font_size - 1,
            "legend.fontsize": font_size - 1.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def build_bulk_hamiltonian(
    n_sites: int = N, j_coupling: float = J, delta: float = DELTA, phi: float = PHI, include_boundary: bool = True
) -> tuple[np.ndarray, np.ndarray]:
    """Build the N-spin XXZ bulk Hamiltonian H_E and computational-basis sigma_z table."""
    dim = 2**n_sites
    basis = np.arange(dim)
    masks = 1 << np.arange(n_sites - 1, -1, -1)
    sigma_z = 1.0 - 2.0 * ((basis[:, None] & masks) != 0)
    bulk = np.diag(j_coupling * delta / 4.0 * np.sum(sigma_z[:, :-1] * sigma_z[:, 1:], axis=1)).astype(complex)
    for j in range(n_sites - 1):
        flips = basis[sigma_z[:, j] != sigma_z[:, j + 1]]
        bulk[flips ^ (masks[j] | masks[j + 1]), flips] += j_coupling / 2.0
    if include_boundary:
        bulk[basis ^ masks[0], basis] += j_coupling / 4.0
        bulk[basis ^ masks[-1], basis] += (j_coupling / 4.0) * np.exp(1j * phi * sigma_z[:, -1])
    return bulk, sigma_z


def build_field_diagonals(sigma_z: np.ndarray, g_A: float = G, g_B: float = G) -> np.ndarray:
    """Return shape (4, dim) array of V_a diagonals for branches (00, 01, 10, 11)."""
    diags = []
    for edge in BRANCHES:
        sA_twice, sB_twice = (1 - 2 * int(bit) for bit in edge)  # +-1
        diags.append(0.25 * (g_A * sA_twice * sigma_z[:, 0] + g_B * sB_twice * sigma_z[:, -1]))
    return np.asarray(diags, dtype=float)


def overlaps_to_gamma(overlaps: np.ndarray) -> np.ndarray:
    """Expand 6 upper-triangular overlaps (T, 6) into full Hermitian (T, 4, 4) Schur matrix."""
    t_len = overlaps.shape[0]
    gamma = np.zeros((t_len, 4, 4), dtype=complex)
    for idx in range(4):
        gamma[:, idx, idx] = 1.0
    for k, (a, b) in enumerate(PAIRS):
        gamma[:, a, b] = overlaps[:, k]
        gamma[:, b, a] = np.conj(overlaps[:, k])
    return gamma


def load_extra_csv_columns(name: str, extra_cols: list[str]) -> dict[str, np.ndarray]:
    """Load additional columns (which may contain empty Mathematica Missing[] cells) as float arrays with NaN."""
    out = {col: [] for col in extra_cols}
    with (DATA / f"{name}.csv").open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            for col in extra_cols:
                val = row[col].strip()
                if val == "" or "Missing" in val:
                    out[col].append(np.nan)
                else:
                    out[col].append(float(val))
    return {col: np.asarray(vals, dtype=float) for col, vals in out.items()}


def partial_transpose_b(rho: np.ndarray) -> np.ndarray:
    """Partial transpose on qubit B for array of shape (..., 4, 4)."""
    orig_shape = rho.shape
    reshaped = rho.reshape(*orig_shape[:-2], 2, 2, 2, 2)
    pt = np.swapaxes(reshaped, -3, -1)
    return pt.reshape(orig_shape)


def negativity_two_qubit(rho: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return (negativity, lambda_min_PT) for (..., 4, 4) two-qubit density matrices."""
    pt = partial_transpose_b(rho)
    pt = 0.5 * (pt + np.swapaxes(pt.conj(), -1, -2))
    evals = np.linalg.eigvalsh(pt)
    lam_min = evals[..., 0]
    neg = np.sum(np.maximum(-evals, 0.0), axis=-1)
    return neg, lam_min
