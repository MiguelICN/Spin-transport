# Plan v2: is being an eigenstate what makes the bulk entangle the probes?

**Audience:** the agent who will run these computations. Read the whole plan before writing code.

**Context.** The first scan (`eigenstate_scan/RESULTS.md`) showed that H_E has exactly two product eigenstates:
- the helix P0, at E = 7/8;
- its opposite-winding partner P2_01, at E = 11/8.

Both entangle the probes. Every other eigenstate is entangled.

The question now is whether **being an eigenstate of H_E** is what drives probe entanglement, whether or not the state is a product state. To answer it, run the full dynamics for:
- (A) all 8 states of the helix level;
- (B) 20 eigenstates spread from the ground state to the highest-energy state.

Then compare them with the helix and with the non-eigenstate controls.

---

## Rules (read first)

1. **ALL files MUST be in the working directory.** That is the folder containing this plan, `reports/meetings/11_12_2026/`.
   - Put every new output under **`reports/meetings/11_12_2026/eigenstate_scan_v2/`**, with the subfolders `scripts/`, `results/`, `figures/`, and a `RESULTS.md`.
   - Write nothing anywhere else in the repo.
   - Reading or importing existing code is allowed, e.g. `eigenstate_scan/scripts/*.py`, `bulk_state_comparison/plot_control_dynamics.py`, and `reports/meetings/04_12_2026/why_helix/common.py`.
2. Do not modify `eigenstate_scan/` (v1 results) or any other existing folder.
3. Do not commit or push. Do not edit slides or reports.
4. Use **parallelization with at least 8 worker processes**.
   - Use `ProcessPoolExecutor(max_workers=max(8, min(12, os.cpu_count() - 2)))`.
   - Set `OMP/MKL/OPENBLAS_NUM_THREADS = 1` before importing numpy in each worker.
   - Parallelize over states and over time batches.
   - Record the worker count and the wall times in `RESULTS.md`.
5. If something contradicts this plan, record it in `RESULTS.md` and continue. Do not tune any choices to get nicer results.

## 0. Fixed setup: identical to v1

Use exactly the setup of `eigenstates_PLAN.md` §0, as implemented in `eigenstate_scan/scripts/scan_common.py`:
- N = 10, J = 1, Δ = 1/2, g_A = g_B = 0.1;
- H_bnd with φ = π/3;
- probes in |+⟩|+⟩;
- the same basis convention.

Time-grid and quantity rules:
- **Use the same time grid for every quantity:** Jt = 0, 0.01, …, 500 (50,001 points). Every panel has x-limits [0, 500].
- No helical order.
- Quantities and formulas follow v1 §5.2: Γ_ab, λ_min, negativity, concurrence, the canonical rates (γ₁…γ₃), min|Γ_ab|, F_E, F_ABE, the magnetization map, Jzz, and the canonical residual.

**Reuse the v1 code.** Import the dynamics code from `eigenstate_scan/scripts/s3_dynamics.py` and the figure code from `s4_figures.py`. If they cannot be imported cleanly, copy them into `eigenstate_scan_v2/scripts/` and note it.

**First check:** recompute P0 and compare with `eigenstate_scan/results/S3_P0.npz`. The max |ΔΓ| must be < 1e-10. Stop if it fails.

---

## 1. Set A: all 8 eigenstates of the helix level E = 7/8

The level is degenerate, so its basis is not unique. Use this **deterministic, physically motivated basis**:

1. Let Q (1024 × 8) be the orthonormal eigenspace basis, using the v1 grouping tolerance. Check that the helix ψ_h lies in it.
2. **A0 = the helix ψ_h.**
3. Build the complement C = Q − ψ_h(ψ_h†Q) and orthonormalize it with SVD, keeping the 7 vectors with singular value > 1e-8. This gives Q_⊥ (1024 × 7).
4. Diagonalize the 7 × 7 matrix K = Q_⊥† S₁ᶻ Q_⊥. This is the first-order effect of probe A inside the level; recall that P(S₁ᶻ + S₁₀ᶻ)P = 0, so S₁₀ᶻ gives −K.
   - Order the eigenvectors by eigenvalue, ascending.
   - **A1…A7** = Q_⊥ × (eigenvectors of K).
   - If two eigenvalues of K coincide (gap < 1e-8), report it, and inside that sub-block also diagonalize Q_⊥† S₁ˣ Q_⊥ to break the tie.
5. Fix the global phase of each state by making its largest-magnitude component real and positive.
6. Checks for each state:
   - ‖H_E ψ − (7/8)ψ‖ < 1e-9;
   - the 8 states are mutually orthonormal (max |⟨i|j⟩ − δ_ij| < 1e-10).

   Record for each state: S_ℓ for all 9 cuts, S_max, ⟨ψ|S₁ᶻ|ψ⟩, ⟨ψ|S₁₀ᶻ|ψ⟩, and its K eigenvalue.

**Set A′ (same procedure for the partner level E = 11/8):** B0 = P2_01, plus B1…B7. This is cheap, so it is required.

---

## 2. Set B: 20 representative eigenstates from the ground state to the top of the spectrum

1. Sort all 1024 eigenvalues of H_E in ascending order: E_0 ≤ … ≤ E_1023.
2. Choose the target indices n_i = round(i · 1023 / 19), for i = 0, …, 19. This gives 20 indices, including n = 0 (the ground state) and n = 1023 (the highest state).
3. Each n_i falls in an eigenspace k(n_i).
   - If two indices fall in the same eigenspace, move the later one up to the first index of the next eigenspace, so that all 20 eigenspaces are distinct. Record any such change.
   - Exclude the levels E = 7/8 and E = 11/8, because Sets A and A′ already cover them. If one of the n_i falls there, move it to the next level up in the same way.
4. **Representative state of each chosen eigenspace:**
   - If d_k = 1, use the eigenvector itself, with the phase fixed as in §1.5.
   - If d_k ≥ 2, apply the §1 recipe without the helix step: diagonalize Q_k† S₁ᶻ Q_k (with the S₁ˣ tie-break) and take the eigenvector with the **lowest** eigenvalue.
   - Record d_k and the selection rule for each.
5. Labels: `B_00 … B_19`, in order of energy. Record for each:
   - n_i, E, d_k, and the gap to the nearest other level;
   - S_ℓ for all cuts and S_max;
   - ⟨M_z⟩;
   - the overlap with the helix;
   - whether the level satisfies P(S₁ᶻ + S₁₀ᶻ)P = 0 (report ‖P(S₁ᶻ + S₁₀ᶻ)P‖_F). This is the protection property found in both d = 8 levels.

**Output:** `results/S1_selected_states.csv` with one row per state of Sets A, A′ and B, and the kets in `results/S1_selected_states.npz`.

---

## 3. Dynamics

Run the v1 dynamics pipeline for all states of A (8), A′ (8) and B (20), 36 states in total, on the full grid. Do not recompute the v1 controls; load them from `eigenstate_scan/results/` as reference curves.

**Outputs**
- `results/S3_{label}.npz`, holding all quantities.
- `results/S3_summary.csv` with the v1 columns, plus `n_index`, `d_k`, `gap`, `S_mean` (the mean of S_ℓ over cuts), `K_eigenvalue`, and `protection_norm`.

Entanglement threshold: 𝒩 > 1e-8, as in v1. Find births and deaths by bisection, as in v1.

---

## 4. Figures (`figures/`, PDF, `pdf.fonttype = 42`, all panels on [0, 500])

1. **One figure per state:** `fig_state_{label}.pdf`, in the v1 2 × 3 layout (map, returns, state card / |Γ_ab|, λ_min, γ₁). The state card must show E, d_k, S_max, overlap with the helix, peak 𝒩 and min γ₁.
   - Use the same y-limits for λ_min and γ₁ within each set: A, A′, B.
   - Check that every state card agrees with `S1_selected_states.csv`. In v1 the card for P2_01 listed the wrong family and handedness, so do not repeat that.
2. **`fig_A_lambda_grid.pdf`:** 8 small multiples of λ_min(t), one per state of Set A, with the helix highlighted and the entangled windows shaded. Make `fig_A_gamma1_grid.pdf` and `fig_A_minGamma_grid.pdf` the same way, with min|Γ| on a log y-axis.
3. **`fig_Aprime_lambda_grid.pdf`:** the same grid for Set A′.
4. **`fig_B_lambda_grid.pdf`:** 20 small multiples of λ_min(t), in a 4 × 5 grid, in order of energy, each titled with E and d. Make `fig_B_gamma1_grid.pdf` the same way.
5. **`fig_B_waterfall.pdf`:** a heat map of λ_min(t), with rows for the 20 B states sorted by E and columns for Jt in [0, 500]. Use a diverging colour map centred at 0, so that negative values (entangled) stand out. Make the same plot for Set A.
6. **`fig_summary_scatter.pdf`:** peak 𝒩 plotted against each of E, S_mean, d_k and protection_norm, as 4 panels.
   - Show all 36 states plus the 3 controls.
   - Use markers to tell apart: product eigenstates (P0, P2_01), entangled eigenstates, and non-eigenstate controls.

---

## 5. `eigenstate_scan_v2/RESULTS.md`

Write it with these sections:

1. **Environment and runs:** workers, wall times, and any deviations from this plan.
2. **Checks:**
   - reproduction of P0;
   - the eigen-residuals and orthonormality of the selected states;
   - confirmation that all quantities use the 50,001-point grid on [0, 500].
3. **State selection:** a table of the 36 states (label, n, E, d, gap, S_max, S_mean, protection norm, selection rule), plus any index changes made in §2.3.
4. **Dynamics summary:** `S3_summary.csv` as a markdown table.
5. **Answers, each with numbers:**
   - (a) How many of the 8 helix-level states entangle the probes? How do their 𝒩_max, birth times and γ₁ compare with the helix?
   - (b) The same question for the 8 states of the E = 11/8 level.
   - (c) How many of the 20 B states entangle the probes? Is there a trend with E, with S_mean, with degeneracy d_k, or with the protection norm?
   - (d) **The main conclusion.** Is being an eigenstate sufficient for entanglement generation? Is it necessary? Do the data point instead to degeneracy with protection, or to low bulk entanglement? Support the answer with the scatter plots. Clearly separate observation from interpretation.
6. **Surprises and open issues.**
7. **File manifest:** every file, all inside `reports/meetings/11_12_2026/eigenstate_scan_v2/`.

## 6. Order of execution

1. P0 reproduction check.
2. Selection of the states (§1, §2) and the checks on them.
3. Dynamics for Set A at a time stride of 50, as a development check.
4. Full-grid dynamics for A, A′ and B, in parallel.
5. Figures.
6. RESULTS.md.
