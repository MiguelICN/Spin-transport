"""Shared environment and imports for eigenstate_scan_v2.

Sets single-thread BLAS variables before importing numpy, and imports validated v1 code
from reports/meetings/11_12_2026/eigenstate_scan/scripts/ without modifying v1 files.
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

V2_SCRIPTS_DIR = Path(__file__).resolve().parent
V2_DIR = V2_SCRIPTS_DIR.parent
MEETING_DIR = V2_DIR.parent
V1_DIR = MEETING_DIR / "eigenstate_scan"
V1_SCRIPTS_DIR = V1_DIR / "scripts"
V1_RESULTS_DIR = V1_DIR / "results"

if str(V1_SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(V1_SCRIPTS_DIR))

from scan_common import (  # noqa: E402
    BRANCHES,
    COLORS,
    CONTROL_META,
    DEFAULT_WORKERS,
    FULL_TIMES,
    G_BASIS,
    N,
    PAIR_NAMES,
    PAIRS,
    apply_plot_style,
    bond_entanglement_entropies,
    build_bulk_hamiltonian,
    conditional_spectra,
    control_kets,
    negativity_two_qubit,
    overlaps_to_gamma,
)
from s3_dynamics import (  # noqa: E402
    _batch_worker,
    _init_dynamics_worker,
    refine_entangled_windows,
    wootters_concurrence,
)

RESULTS_DIR = V2_DIR / "results"
FIGURES_DIR = V2_DIR / "figures"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)
FIGURES_DIR.mkdir(parents=True, exist_ok=True)


def fix_global_phase(psi: np.ndarray) -> np.ndarray:
    """Fix global phase so the first largest-magnitude component is real and strictly positive."""
    vec = np.asarray(psi, dtype=complex).copy()
    vec /= np.linalg.norm(vec)
    mags = np.abs(vec)
    max_mag = float(np.max(mags))
    # Deterministic tie-break: smallest basis index within 1e-13 of maximum magnitude
    candidates = np.where(mags >= max_mag - 1e-13 * max(1.0, max_mag))[0]
    idx = int(candidates[0])
    phase_factor = vec[idx] / abs(vec[idx])
    vec = vec / phase_factor
    if vec[idx].imag != 0.0:
        vec[idx] = complex(vec[idx].real, 0.0)
    assert vec[idx].real > 0.0
    return vec


def apply_s1x_ket_or_mat(arr: np.ndarray, n_sites: int = N) -> np.ndarray:
    """Apply S_1^x = sigma_1^x / 2 (site 1 is MSB) to a vector (2^N,) or matrix (2^N, M)."""
    dim = 1 << n_sites
    msb_mask = 1 << (n_sites - 1)
    flipped = np.arange(dim) ^ msb_mask
    return 0.5 * arr[flipped]
