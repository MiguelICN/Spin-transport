# Plan: product eigenstates of the N = 10 bulk compared with the helix

**Audience:** the agent who will run these computations. Read the whole plan before writing code.

**Goal:** find every eigenstate of the bulk Hamiltonian H_E that has **zero entanglement entropy** (a product state, like the helix), starting with the 8-fold degenerate helix level E = 7/8. Then run exactly the same edge-probe dynamics for each of them as for the helix, on exactly the same time window, and compare.

**Rules**
- Do not modify anything in `bulk_state_comparison/N10_results/`, `bulk_state_comparison/*.pdf`, or `reports/meetings/04_12_2026/`.
- Put all new work in **`bulk_state_comparison/eigenstate_scan/`**, organised as:
  - `scripts/`
  - `results/` (CSV / NPZ)
  - `figures/` (PDF)
  - `RESULTS.md`
- Do not commit or push.
- Do not edit any slides or reports. Only produce the figures and `RESULTS.md`.
- If a step finds something that contradicts this plan (for example, there are no product states other than the helix), stop that branch. Record the finding in `RESULTS.md` and continue with the remaining steps. Do not tune anything to get a nicer result.

---

## 0. Fixed setup (identical for every run)

| Item | Value |
|---|---|
| Bulk size | N = 10 bulk spins; probes A, B; total 12 spins |
| Spin operators | S = σ/2, ħ = 1 |
| Basis | \|0⟩ = \|↑⟩. Site 1 is the most significant bit. This is the convention of `conditional_spectra()` in `bulk_state_comparison/plot_control_dynamics.py`. |
| Couplings | J = 1, Δ = 1/2, g_A = g_B = g = 0.1 |
| Bulk Hamiltonian | H_E = J Σ_{j=1}^{9} (S^x_j S^x_{j+1} + S^y_j S^y_{j+1} + Δ S^z_j S^z_{j+1}) + (J/2) S^x_1 + (J/2)[cos(π/3) S^x_10 + sin(π/3) S^y_10] |
| Conditional Hamiltonians | H_a = H_E + g s_A^a S^z_1 + g s_B^a S^z_10, for a ∈ {00, 01, 10, 11} and s = ±1/2 (0 → +1/2) |
| Probe initial state | \|+⟩_A\|+⟩_B. Hence ρ_AB(t) = Γ(t)/4. |
| Helix reference | The `UploadedPhantom` N = 10 ket, loaded exactly as in `control_kets()` (family 1, positive handedness, PMC branch, pitch π/3, E = 7/8) |
| Time grid (**mandatory, all quantities**) | Jt = 0, 0.01, 0.02, …, 500: **50,001 points**, identical to the archived run |

**Time-window rule.** In the reference figure (`Screenshot 2026-12-04 184205.png`), the magnetization map and the return-probability panels stop at Jt = 40, while the other panels run to 500. **This must not happen again.**
- Every time-dependent quantity is computed and plotted on **[0, 500]**, on the same 50,001-point grid.
- Plots share identical x-limits (0, 500).
- Downsampling is allowed **for drawing only**, e.g. every 10th point for the heat map. If you downsample, say so in the figure caption and in `RESULTS.md`.

**Removed quantity.** Do **not** compute or plot the projected helical order \|m_hel\|. It is removed from every figure and table.

**Code to reuse, not copy.** Import with `sys.path.insert`:
- `bulk_state_comparison/plot_control_dynamics.py`: `control_kets()` and `conditional_spectra()`, for the Hamiltonian and the four reference kets.
- `reports/meetings/04_12_2026/why_helix/common.py`: `build_bulk_hamiltonian`, `build_field_diagonals`, `partial_transpose_b`, `negativity_two_qubit`, `G_BASIS`, `apply_plot_style`, and the colour constants.

Python with numpy and matplotlib. scipy is **not** installed; use `numpy.linalg`.

## 1. Parallelization (mandatory)

The machine has 16 logical cores. **Use at least 8 worker processes** for every heavy step: the product-state search (§3), the dynamics (§5), and the per-state post-processing.
- Use `concurrent.futures.ProcessPoolExecutor(max_workers=W)` with `W = max(8, min(12, os.cpu_count() - 2))`. Equivalent tools are fine.
- **Before importing numpy** in every worker, set `OMP_NUM_THREADS = MKL_NUM_THREADS = OPENBLAS_NUM_THREADS = 1`. This avoids oversubscription.
- What to parallelize:
  - over independent random starts (§3);
  - over initial states;
  - within a state, over contiguous time batches (§5). Each worker returns arrays for its time indices. The master concatenates them in time order and asserts that the time vector equals `np.arange(50001)/100` exactly.
- Record in `RESULTS.md` the number of workers, the BLAS thread setting, and the wall time of each stage.
- Never store all kets for all times (≈ 3 GB per state). Use the spectral formulas in §5.

---

## 2. Stage S1: spectrum of H_E and its eigenspaces

1. Build H_E (1024 × 1024, complex Hermitian) and diagonalize it with `numpy.linalg.eigh`.
2. Group eigenvalues into **eigenspaces**. Consecutive eigenvalues belong to the same eigenspace when they differ by < 1e-8·max(1, \|E\|). Record each eigenspace's energy E_k, its dimension d_k, and an orthonormal basis Q_k (1024 × d_k).
3. Checks:
   - ‖H_E ψ_helix − (7/8) ψ_helix‖ < 1e-9.
   - The helix eigenspace has d = 8, and the distance to the nearest other level is 1.99e-3 (archived values).
   - ‖Q_k† ψ_helix‖ = 1 for the E = 7/8 eigenspace.
4. Output: `results/S1_eigenspaces.csv` with columns `k, E_k, d_k, gap_to_next_level`.

**Important.** Inside a degenerate eigenspace (d_k ≥ 2), the eigenvectors returned by `eigh` are an **arbitrary** orthonormal basis. Their entanglement entropy is basis-dependent and meaningless on its own. Never select states from a degenerate eigenspace by looking at the `eigh` vectors. Use the product-state search of §3.

---

## 3. Stage S2: entanglement entropy and the search for product eigenstates

### 3.1 Definition of "zero entanglement entropy"

For a normalized bulk state ψ and each bond cut ℓ = 1, …, 9 (sites 1…ℓ | ℓ+1…10):
- reshape ψ into a 2^ℓ × 2^(10−ℓ) matrix;
- take its singular values s_i;
- compute S_ℓ = −Σ s_i² log₂ s_i² (base 2), dropping s_i² < 1e-30.

A state has **zero entanglement entropy** iff **S_max = max_ℓ S_ℓ < 1e-10**. This is equivalent to being a full product state ⊗_j ψ_j. The helix must pass this test. Check it, and report its S_max.

### 3.2 Non-degenerate eigenspaces (d_k = 1)

The eigenvector is unique up to a phase. Compute S_ℓ for all cuts and keep it if S_max < 1e-10.

### 3.3 Degenerate eigenspaces (d_k ≥ 2): product-state search

A product state lies in eigenspace k iff the fidelity
f(Π) = ‖Q_k† Π‖², with Π = ψ_1 ⊗ … ⊗ ψ_10 and each ψ_j a normalized 2-spinor,
reaches its maximum value 1.

Maximize f by **alternating single-site updates**:
- With all other sites fixed, f = ψ_j† M_j ψ_j, where the 2 × 2 Hermitian matrix M_j comes from contracting Q_k with the other nine spinors.
- Set ψ_j to the top eigenvector of M_j. Sweep j = 1…10 and back.
- f is non-decreasing. Stop when the change per sweep is < 1e-14, or after 500 sweeps.

A run is a **solution** if 1 − f < 1e-12. Polish it: project Π onto the eigenspace, renormalize, and check that
- S_max < 1e-10, and
- ‖H_E ψ − E_k ψ‖ < 1e-9.

**Starting points:**
- **Analytic seeds.** Every phantom-helix product ket N = 10 can build with pitch γ = ±π/3 (Δ = cos γ = 1/2), for both families (ψ₁^η, ψ₂^η), both handedness values η = ±1, and global spin rotations about z by angles 2πm/12, m = 0..11. The formulas are in `xxz_helix_states/XXZ_Phantom_edge_dynamics_methodology.md` §2.1. Keep only the seeds whose fidelity with *some* eigenspace exceeds 0.5.
- **Random seeds.** Use random product states with independent Haar-random spinors per site, from `numpy.random.default_rng(seed)`, with seeds listed in `RESULTS.md`.
  - **2,000 starts** for the helix eigenspace E = 7/8.
  - **200 starts** for every other eigenspace with d_k ≥ 2.

Run the starts in parallel (§1).

**Deduplication.** Two solutions are the same state if \|⟨Π\|Π'⟩\| > 1 − 1e-8 (product states are defined up to a global phase).

**Continuous families.** Product states inside a degenerate eigenspace may form a continuous family rather than a finite set. Run the helix eigenspace with 1,000 starts and then again with 2,000.
- If the number of distinct solutions keeps growing (more than 10 % new distinct solutions in the second batch), treat the solutions as a **continuous family**. Report it, along with the pairwise overlap distribution of the solutions.
- Then select a finite, deterministic subset for the dynamics. Order the solutions by their overlap with the helix (largest first), and add them greedily as long as the new state increases the rank of their Gram matrix (tolerance 1e-8). This gives at most d_k linearly independent product states, always including the helix.
- State clearly in `RESULTS.md` that this choice is a convention.

### 3.4 Selection of states for the dynamics

| Set | Content | Priority |
|---|---|---|
| **P0** | the helix (reference) | required |
| **P1** | all distinct product states found in the **helix eigenspace E = 7/8**, other than the helix itself (or the subset from §3.3 if they form a family) | required; this is the main request |
| **P2** | product eigenstates of H_E in **any other eigenspace**, both from §3.2 and from §3.3 | required if the set is non-empty; if it has more than 40 states, run all of them, but plot only the 12 with the largest peak negativity plus the 12 lowest in energy, and say so |
| **C** | the three archived controls (random product, polarized +z, Néel z) | required, recomputed on the same grid with the same code, only as reference curves. They are not eigenstates. |

Entangled eigenstates (S_max ≥ 1e-10) are **not** run.

**Outputs:**
- `results/S2_entropy_all.csv`: one row per `eigh` eigenvector, with columns `n, E_n, eigenspace_k, d_k, S_1, …, S_9, S_max`. Flag the rows with d_k ≥ 2 as "basis-dependent".
- `results/S2_product_states.npz`: the kets, labelled `P0`, `P1_01`, `P1_02`, …, `P2_01`, ….
- `results/S2_product_states.csv`: one row per selected state, with columns:
  `label, set, E, eigenspace_k, d_k, S_max, residual, fidelity_with_eigenspace, overlap_with_helix, spinor angles (θ_j, φ_j) for j = 1..10, ⟨M_z⟩, ⟨S^x_j⟩ and ⟨S^y_j⟩ pattern summary`.

  Also record whether each state is a phantom-helix ket from the analytic seeds; if so, give its family, handedness and rotation.

---

## 4. Checks before the dynamics

- **Helix reproduction.** Recompute Γ for P0 and compare with the archived `bulk_state_comparison/N10_results/Helix.csv`, every 100th point. The max abs error must be < 1e-9. The pipeline must also reproduce:
  - peak negativity 0.058688;
  - lowest canonical rate γ₁ = −9.6870 J near Jt = 222.6;
  - min_{t,a<b} \|Γ_ab\| = 1.07e-4 at Jt = 222.60 on pair (01, 10);
  - first entanglement birth at Jt = 278.6396.

  If any of these fails, **stop** and fix the pipeline before running other states.
- **Controls.** Repeat the same check for the three controls against their archived CSVs.

---

## 5. Stage S3: dynamics for every selected state (same grid, same quantities)

### 5.1 Precomputation per state (master or worker)

1. For each branch a, diagonalize H_a once (shared across states): E^a (energies) and V_a (eigenvectors).
2. Per state ψ₀, compute c_a = V_a† ψ₀.
3. Shared precomputations:
   - O_ab = V_b† V_a for the 6 pairs a < b;
   - M_a^j = V_a† S^z_j V_a for j = 1..10 and each a.

With x_a(t) = e^{−iE^a t} ⊙ c_a, the formulas below are exact. No ODE is integrated and no finite difference is taken.

### 5.2 Quantities: compute every one on all 50,001 times

| Column(s) | Formula | Panel |
|---|---|---|
| `ReGamma_ab, ImGamma_ab` (6 pairs) | Γ_ab = x_b† O_ab x_a | Schur overlaps \|Γ_ab\| |
| `dGamma_ab` (complex, internal) | Γ̇_ab = i x_b† (diag(E^b) O_ab − O_ab diag(E^a)) x_a | needed for the rates |
| `MinOverlap`, `MinOverlapPair` | min_{a<b} \|Γ_ab\| | summary |
| `BulkReturn` F_E | ¼ Σ_a \|r_a\|², with r_a = ⟨ψ₀\|φ_a(t)⟩ = c_a† x_a = Σ_n \|c_{a,n}\|² e^{−iE^a_n t} | return to the initial state |
| `FullReturn` F_ABE | \|¼ Σ_a r_a\|² | return to the initial state |
| `Mz_j`, j = 1..10 | 2⟨S^z_j⟩_t = ¼ Σ_a 2 x_a† M_a^j x_a | bulk magnetization map |
| `MinPPT` λ_min | smallest eigenvalue of (Γ/4)^{T_B} | partial-transpose λ_min |
| `Negativity` | max(0, −λ_min) | summary |
| `Concurrence` | Wootters concurrence of Γ/4 | summary |
| `Rate1Active…Rate3Active` | eigenvalues of d = G_BASISᵀ η G_BASIS, with η = Γ̇/Γ entrywise (η_aa = 0), sorted ascending | smallest canonical rate γ₁ |
| `Jzz` | as defined in `compare.m` / `common.py` | stored, not plotted |
| `CanonicalResidual` | max entrywise \|Γ̇/4 − (reconstructed Hamiltonian + dissipator)(Γ/4)\| | check |

**F_E note.** For a bulk eigenstate, F_E is not trivially 1, because the H_a differ from H_E. Report it as computed.

**Invertibility.** If any \|Γ_ab\| < 1e-8 at some time, store the rates there as NaN. Count those times and report the count.

### 5.3 Batching and parallelism

- Split the 50,001 times into contiguous batches of 500–1,000 times.
- Inside a batch, build the phase matrix exp(−i t ⊗ E^a) (batch × 1024) and form X_a = phases ⊙ c_a.
- Evaluate the bilinear forms with matrix products, e.g. Γ_ab = rowwise-sum( conj(X_b) ⊙ (X_a @ O_abᵀ) ).
- Distribute the batches **and** the states over ≥ 8 worker processes.
- Save each state to `results/S3_{label}.csv`, or `.npz` plus a CSV summary if the files get large. Use a header row and the column names above.

### 5.4 Per-state summary: `results/S3_summary.csv`

Columns: `label, set, E, d_k, S_max, overlap_with_helix, peak_negativity, t_peak_negativity, peak_concurrence, first_birth_time, entangled_windows (list), gamma1_min, t_gamma1_min, gamma3_max, min_overlap, t_min_overlap, pair_min_overlap, n_times_rates_undefined, min_FE, max_canonical_residual`.

- Find births and deaths by root-finding λ_min = 0 between grid points (linear interpolation, then bisection on the spectral formula). Report them to 4 decimals.
- Entanglement is declared above the threshold **1e-8**, the same as the archived run.

---

## 6. Stage S4: figures (`figures/`, PDF, `pdf.fonttype = 42`)

### 6.1 One figure per state, in the reference layout without the helical order

Use a 2 × 3 grid. Every panel spans **Jt ∈ [0, 500]**.

| Position | Panel | Content |
|---|---|---|
| top-left | Bulk magnetization 2⟨S^z_j⟩ | heat map over sites 1–10 × Jt ∈ [0, 500], colour scale ±1 (add a second, expanded scale only if max \|2⟨S^z⟩\| < 0.05, and say so in the caption) |
| top-middle | Return to initial state | F_E and F_ABE |
| top-right | State card (text) | label, E, eigenspace dimension, S_max, overlap with the helix, peak negativity, γ₁ min. This slot replaces the removed helical-order panel. |
| bottom-left | Schur overlaps \|Γ_ab\| | all six pairs, using the same colours and legend as the reference figure |
| bottom-middle | Partial transpose λ_min | with a zero line; shade the entangled windows |
| bottom-right | Smallest canonical rate γ₁/J | |

- File names: `fig_state_{label}.pdf`.
- Also regenerate the helix (P0) and the three controls (C) in exactly this layout, so that all figures are directly comparable.
- For the γ₁ and λ_min panels, use the same y-limits across all P1 states (the helix limits, or wider if needed).
- Use the existing colours: helix blue `#005b85`, rates purple `#713e88`, return orange `#b05f14`. Use font ≥ 11 pt, readable at slide size.

### 6.2 Comparison figures

- `fig_P1_overview.pdf`: P0 and all P1 states, overlaid or as small multiples, with all panels on [0, 500]:
  - λ_min(t);
  - γ₁(t);
  - min_{a<b}\|Γ_ab\|(t) on a log y-axis.
- `fig_P1_table.pdf` (optional): a heat-map table with states as rows and summary metrics as columns.
- If P2 is non-empty: `fig_P2_scatter.pdf`, peak negativity against eigenspace dimension d_k and against energy E. Mark the P0 and P1 states.

---

## 7. Stage S5: hand-back, `bulk_state_comparison/eigenstate_scan/RESULTS.md`

Write it with exactly these sections:

1. **Environment and runs.** Versions; workers and BLAS threads; the command for each script; the wall time per stage; any deviation from this plan.
2. **Checks.**
   - S1 checks.
   - Helix and control reproduction errors (§4).
   - Canonical-form residuals.
   - Whether all quantities share the 50,001-point grid on [0, 500] (state explicitly: yes or no).
3. **Entanglement-entropy scan.**
   - Number of eigenspaces by dimension.
   - Number of product eigenstates found: in E = 7/8, and elsewhere.
   - A histogram of S_max for the d_k = 1 states.
   - Whether the product states in E = 7/8 form a finite set or a continuous family, and the selection convention used.
4. **Product states in the helix eigenspace.** A table of the S2 data for P0 and P1, including spinor angles and the identification as a phantom helix (family, handedness, rotation) when it applies.
5. **Dynamics summary.** `S3_summary.csv` as a markdown table (≥ 6 significant digits).
6. **Comparison with the helix.** Answer each question with numbers:
   - (a) Do the other product states of E = 7/8 also entangle the probes?
   - (b) Do they show a canonical-rate spike like γ₁ ≈ −9.7 at Jt ≈ 222.6? At which times and on which pair?
   - (c) Does the depth of the deepest overlap dip correlate with peak \|γ₁\| across states?
   - (d) Do P2 states (other eigenspaces) behave differently from P1 states?
7. **Surprises and open issues.**
8. **File manifest.** Every file, with one line each.

## 8. Order of execution

S1 → S2 on the helix eigenspace only (P1) → §4 checks → S3 for P0 + C + P1 → figures 6.1 / 6.2 → S2 for all other eigenspaces (P2) → S3 for P2 → P2 figures → RESULTS.md.

Develop each stage with a stride of 50 in time, which covers the same [0, 500] window. The final outputs must use the full 50,001-point grid.
