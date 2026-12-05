# Why only the helix entangles the edge probes: analysis plan

**Audience:** the agent carrying out this analysis.
**Goal:** explain, with checkable quantitative evidence, why the N=10 helix bulk is the only one of the four tested preparations whose edge probes A and B become entangled for 0 ≤ Jt ≤ 500. Hamiltonian, couplings, probe state and time grid are all held fixed. Then build a simplified model where the entanglement birth time and the minimum conditions for entanglement can be derived exactly. Finally, add the results to the Friday slides.

**Scope rules**
- The main question uses **only** the archived parameters and the window **Jt ∈ [0, 500]**. Any run that changes a parameter (g, perturbation of the initial state, other eigenstates, other seeds) is a *diagnostic*. Label it that way in every file, table and figure.
- Do not edit or overwrite anything in `bulk_state_comparison/N10_results/` or the existing PDFs in `bulk_state_comparison/`. Put all new work in `bulk_state_comparison/why_helix/`.
- Do not commit or push. Leave the changes in the working tree for review.
- Report what you find. If a result contradicts the hypothesis below, say so plainly and keep it in the slides. Do not tune anything to make the story fit.

---

## 0. Context you must read first

| What | Where | Why |
|---|---|---|
| Current slides | `reports/meetings/04_12_2026/friday_beamer.tex` (compiled: `friday_beamer.pdf`) | Notation, existing results, slide style. Slides 2–4 define the model and the Schur channel. Slides 10–13 cover the four preparations. Slides 17–20 cover the helix crossings. |
| Archived run, reduced data | `bulk_state_comparison/N10_results/{Helix,RandomProduct,PolarizedZ,NeelZ}.csv` | 50,001 rows, Jt = 0, 0.01, …, 500. Columns: `Time, Negativity, MinPPT, BulkReturn, FullReturn, MinOverlap, Rate1Active, Rate2Active, Rate3Active, Jzz, PPTSlopeH, PPTSlopeD, SlopeResidual, Return_{00,01,10,11}, ReGamma_{ab}, ImGamma_{ab}` for the six pairs `00_01, 00_10, 00_11, 01_10, 01_11, 10_11`. Mathematica may quote numeric fields and leave some empty; see `load_run` in `plot_control_dynamics.py`. |
| Other archived outputs | `N10_results/*_crossings.csv`, `Helix_event_attribution.csv`, `Helix_branch_spectrum.csv`, `*_helix_order.csv`, `comparison_summary.csv`, `inputs.wl` | Crossing times, eigenstate interference, helical order, seeds and spinors. |
| Generator of the archived run | `bulk_state_comparison/compare.m` (Wolfram) | Exact definitions of η, H_eff, the Kossakowski matrix in the basis `gBasis` (columns Z_A, Z_B, Z_A Z_B), and `Jzz`. |
| Python reimplementation (verified against the CSVs) | `bulk_state_comparison/plot_control_dynamics.py`: `control_kets()`, `conditional_spectra()`, `load_run()` | **Reuse these.** They rebuild the four initial kets and the four conditional Hamiltonians H_a, and check Γ against the CSV to 2e-10. |

**Fixed parameters:** N = 10 bulk spins, J = 1, Δ = 1/2, g_A = g_B = g = 0.1, S = σ/2, probes start in |+⟩|+⟩, branch labels a = a_A a_B ∈ {00, 01, 10, 11} with 0 = ↑ and s_i^a = ±1/2.
H_E = J Σ_j (S^x S^x + S^y S^y + Δ S^z S^z) + (J/2)[S_1^x + cos(π/3) S_10^x + sin(π/3) S_10^y].
H_a = H_E + g s_A^a S_1^z + g s_B^a S_N^z.
Archived results: the helix ket satisfies H_E|ψ₀⟩ = (7/8)|ψ₀⟩. Its entanglement windows are [278.6396, 344.7238], [477.3746, 490.7473] and [499.3189, 500]. The three controls have peak negativity < 1e-14.

**Tooling:** Python with numpy and matplotlib (scipy is **not** installed and is not needed: use `numpy.linalg.eigh`). Wolframscript is available at `C:\Program Files\Wolfram Research\WolframScript\wolframscript.exe`; use it for symbolic work in Part C. The bulk dimension is 2¹⁰ = 1024, so full diagonalization is cheap. Do **not** store all branch kets for all 50,001 times (≈3.3 GB). Process times in batches, as the existing scripts do. Use a coarse stride (e.g. every 25th sample) for development, then do the final runs on the full grid.

---

## 1. Working hypothesis (to be tested, not assumed)

Exact fact: with |++⟩ probes, ρ_AB(t) = Γ(t)/4. All populations stay at 1/4 and |Γ_ab| ≤ 1, so entanglement can only come from **phase relations among the overlaps that cannot be factorized into an A part and a B part**. In the pure-phase limit Γ_ab = e^{-i(θ_a−θ_b)} the state is CZ(χ)|++⟩ up to local phases, with concurrence |sin(χ/2)|, where the **entangling phase** is

  χ(t) = arg[Γ_{00,01} · Γ*_{10,11}]  (equivalently arg[Γ_{00,10} · Γ*_{01,11}]; both equal θ₀₀ − θ₀₁ − θ₁₀ + θ₁₁ in that limit).

Hypothesis H:
1. **The helix is a single eigenstate of H_E.** The probes therefore only *dress* it: local dephasing saturates at O(g²/gap²) and does not grow. Meanwhile, a coherent ZZ phase χ ≈ ω t builds up linearly, where ω = E₀₀ + E₁₁ − E₀₁ − E₁₀ is the second-order bulk-mediated coupling ∝ g² K₁N, and K₁N is the static end-to-end cross-susceptibility. Entanglement is born when χ exceeds a threshold set by the residual mixedness.
2. **The controls are superpositions of many eigenstates of H_E.** Each eigenstate n shifts by a different first-order amount g s m_n (with m_n = ⟨n|S^z_{1,N}|n⟩). That spread dephases each probe *irreversibly* at rate ~ g·σ_m, long before the much slower ZZ phase can reach threshold. In addition, the ω_n of the populated eigenstates have mixed signs and average out.
3. Short-time obstruction, common to all states: the cross term in χ cannot appear before a signal crosses the chain (Lieb–Robinson), while local dephasing starts at O(t²).

Each item below either supports or refutes a piece of H. Report a verdict for each piece.

---

## Part A. Observables and how to compute them

Put all scripts in `bulk_state_comparison/why_helix/`. Suggested names: `a1_reduced.py`, `a2_global.py`, `a3_spectral.py`, `a4_counterfactual.py`, `b_toy_models.py` (or `.wl`), `figures.py`. Import from `plot_control_dynamics.py` with `sys.path.insert` rather than copying code. Write CSVs to `why_helix/results/` and figures (PDF, vector, `pdf.fonttype=42`, same rcParams style as `plot_control_dynamics.py`) to `why_helix/figures/`.

### A0. Sanity checks (must pass before anything else)
- Rebuild the four kets and the four H_a spectra. Recompute Γ on every 100th grid point and compare to the CSV (max abs error < 1e-9).
- Check ‖H_E ψ_helix − (7/8) ψ_helix‖ < 1e-9.
- Record these checks in the results file (Section D).

### A1. Probe-level quantities (from the CSV Γ only; all four preparations; full grid)
For each time, build ρ = Γ/4 (Hermitian, diagonal 1/4) and compute:

| Column name | Definition | Purpose |
|---|---|---|
| `chi` | unwrapped arg(Γ_{00,01} Γ*_{10,11}) | entangling phase |
| `chi_alt` | unwrapped arg(Γ_{00,10} Γ*_{01,11}) | consistency; `chi − chi_alt` measures how far the state is from the pure-phase limit |
| `chi_dot` | central finite difference of `chi` | compare with `Jzz` (expectation: chi_dot ≈ −2·Jzz; verify the sign and factor from `compare.m` and report the residual) |
| `cohA`, `cohB` | 2|ρ_A[0,1]| = ½|Γ_{00,10}+Γ_{01,11}|, and ½|Γ_{00,01}+Γ_{10,11}| | local coherence of each probe (1 = no dephasing) |
| `purity` | Tr ρ² | overall mixedness |
| `S_A, S_B, S_AB` | von Neumann entropies (base 2) | S_AB = S_E because the global state is pure |
| `I_AB` | S_A + S_B − S_AB | total A–B correlations |
| `S_A_given_B` | S_AB − S_B | negative ⇒ entangled (sufficient witness) |
| `corr_norm` | trace norm of ρ − ρ_A⊗ρ_B | factorization defect |
| `concurrence` | Wootters concurrence | second entanglement measure alongside negativity |
| `C_ideal` | |sin(chi/2)| | concurrence if only the phase mattered; the gap to `concurrence` is the cost of mixedness |

Also compute the canonical-generator decomposition at every time using the definitions in `compare.m`: η = Γ̇/Γ elementwise, h = −(row means of Im η), d = gBasisᵀ η gBasis. Save `h_A, h_B, h_AB` (projection of h onto Z_A, Z_B, Z_AZ_B) and the Hermitian part of d: `d_AA, d_BB, d_ABAB` (diagonal: local and correlated dephasing) and `Re/Im d_AB` (cross: correlated noise). Γ̇ is obtained exactly as in `compare.m`: Γ̇_ab = −i⟨φ_b|V_a φ_a⟩ + i⟨V_b φ_b|φ_a⟩, with V_a = g s_A^a S^z_1 + g s_B^a S^z_N. H_E cancels. You need the kets for that. Alternatively take the finite difference of Γ, but then state the accuracy.

Output: `results/A1_{prep}.csv`, plus a summary row per preparation in `results/A1_summary.csv` with these fields:
max |chi| reached on [0,500]; first time |chi| > π/8; min cohA; min purity; max I_AB; min S_A_given_B; max concurrence; time of max concurrence; mean |h_AB| on [0,500]; mean d_AA on [0,500].

### A2. Global and tripartite quantities (kets needed; grid every ΔJt = 0.5, i.e. 1,001 times, all four preparations)
Global state |Ψ⟩ = ½ Σ_a |a⟩|φ_a(t)⟩, with φ_a(t) = e^{−iH_a t}ψ₀.
- `neg_AE`: negativity of ρ_AE across the A|E cut. ρ_AE = Σ_{a_B} |χ_{a_B}⟩⟨χ_{a_B}| with |χ_{a_B}⟩ = ½ Σ_{a_A} |a_A⟩|φ_{a_A a_B}⟩ (a 2048×2048 matrix; partial transpose on A). Same for `neg_BE`. If this is too slow, subsample to ΔJt = 2 and say so.
- Note: the global state is pure, so I₃(A:B:E) ≡ 0 and gives no information; do not report it. Report instead `I_AE` = S_A + S_AB − S_B and `I_BE` = S_B + S_AB − S_A, the probe–bulk mutual informations. These are Γ-only, so compute them from A1. Monogamy check: compare N_{A|B} with N_{A|E}.
- `which_path_A`: trace distance between the bulk states conditioned on A, ½‖ω_{A=0} − ω_{A=1}‖₁ with ω_{A=x} = ½ Σ_{a_B} |φ_{x a_B}⟩⟨φ_{x a_B}|. Use the Gram-matrix trick: both are rank ≤ 2, so work in the span of the four φ's, never in 1024×1024. Same for `which_path_B`.
- `signal_N`: ½ Σ_{a_B} [⟨φ_{0a_B}|S^z_N|φ_{0a_B}⟩ − ⟨φ_{1a_B}|S^z_N|φ_{1a_B}⟩]. This is the far-end response to A's state. Record its arrival time, the first time |signal_N| > 1e-6 and > 1e-3 (also with A↔B swapped). This is the light-cone check for hypothesis item 3.

Output: `results/A2_{prep}.csv` and `results/A2_summary.csv`.

### A3. Spectral mechanism: the core test of hypothesis H
Diagonalize H_E (g = 0): energies E_n, eigenvectors |n⟩, n = 1…1024. Also diagonalize the four H_a.

Per preparation:
- `p_n = |⟨n|ψ₀⟩|²`, participation ratio PR = 1/Σ p_n², energy mean and spread.
- **Degeneracy check:** list all levels within 1e-8 of each populated level (p_n > 1e-6). For the helix, report the multiplicity of E = 7/8 and the distance to the nearest distinct level (`gap_helix`). If E = 7/8 is degenerate, switch to degenerate perturbation theory: diagonalize P(S^z_1)P and P(S^z_N)P inside the eigenspace and state what this implies. This may change the conclusion, so flag it prominently.
- First-order shifts: m¹_n = ⟨n|S^z_1|n⟩, m^N_n = ⟨n|S^z_N|n⟩ (inside a degenerate space, use the eigenbasis that diagonalizes the perturbation). Population-weighted spreads σ₁ = sqrt(Σ p_n (m¹_n)² − (Σ p_n m¹_n)²) and σ_N likewise. Predicted local dephasing time τ_deph ≈ 2/(g σ) for the Gaussian onset; derive the exact prefactor from the short-time expansion of |Γ_{0x,1x}|.
- **Entangling frequency per eigenstate**, computed in two independent ways:
  1. perturbative: ω_n^pert = g_A g_B K_n with K_n = 2 Re Σ_{m: |E_m−E_n|>tol} ⟨n|S^z_1|m⟩⟨m|S^z_N|n⟩/(E_n − E_m). **Re-derive the prefactor yourself** from second-order perturbation theory with V_a = g(s_A S^z_1 + s_B S^z_N), and state it. The combination E₀₀ + E₁₁ − E₀₁ − E₁₀ removes both the linear terms and the s² terms.
  2. exact: for each n, match it to the eigenstate of each H_a with the largest overlap (record that overlap; flag cases with matching overlap < 0.9). Then set ω_n^exact = E^{00}_n + E^{11}_n − E^{01}_n − E^{10}_n.
- Population-weighted mean ⟨ω⟩ = Σ p_n ω_n and spread σ_ω. Also report the weights of positive and negative ω_n separately (do the signs cancel?).
- **Helix prediction:** χ_pred(t) = −ω_helix · t, with the sign fixed by your convention. Check it against the measured χ(t) from A1. Report the slope fitted to χ(t) on [0, 250] and on [0, 500], next to ω_helix^exact and ω_helix^pert. Predict C_pred(t) = |sin(χ_pred/2)| and the time at which the *ideal* concurrence would reach the value needed to beat the measured mixedness (link to Part B).
- **Control prediction:** compare τ_deph to the time t_χ ≈ (π/8)/|⟨ω⟩| at which the ZZ phase would become significant. Hypothesis H requires τ_deph ≪ t_χ for all three controls and the reverse (bounded dephasing) for the helix.
- Reconcile this with the existing `N10_results/Helix_branch_spectrum.csv`, which says eight eigenstates per branch dominate the 01,10 overlap. How many H_a eigenstates does the helix populate, and with what weights? Is the near-orthogonality at Jt = 222.60 explained by interference between the dressed helix and a few nearly degenerate levels?

Output: `results/A3_spectrum_{prep}.csv` (columns: n, E_n, p_n, m1_n, mN_n, K_n, omega_pert_n, omega_exact_n, match_overlap_min) and `results/A3_summary.csv` (one row per preparation: PR, sigma_1, sigma_N, tau_deph, mean_omega, sigma_omega, weight_pos, weight_neg, t_chi, gap_helix, multiplicity).

### A4. Counterfactual diagnostics (these change one thing; label every output "diagnostic")
Use the spectral representation Γ_ab(t) = Σ_{m,n} c^a_m c^{b*}_n ⟨n_b|m_a⟩ e^{−i(E^a_m − E^b_n)t}, or batch the kets, on a grid ΔJt = 0.5 over [0, 500]. Detect entanglement with the same 1e-8 threshold as the archived run.
1. **All eigenstates of H_E as initial bulk states** (1024 runs; use ΔJt = 1 if needed). For each record peak negativity, first birth time, ω_n^exact, gap to nearest level, and σ_1 of its own dressed state. Scatter-plot peak negativity against |ω_n| and the birth time against 1/|ω_n|. This decides whether "eigenstate + |ω| large enough" is **sufficient** for entanglement within the window.
2. **Helix + perturbation:** ψ = normalize(ψ_helix + ε ξ) with a fixed complex Gaussian ξ (seed 12345), ε ∈ {0, 0.01, 0.03, 0.1, 0.3, 1}. Record peak negativity, birth time and PR. This tests whether entanglement fades smoothly as the state leaves the eigenspace.
3. **Random-product ensemble:** 20 Park–Miller seeds (271828 plus 19 others; list them). Record the peak negativity of each, to back up or correct the single-realization statement on slide 13.
4. **g-scaling for the helix only:** g ∈ {0.05, 0.1, 0.2}. Under H the birth time should scale ≈ 1/g². For g = 0.05, extend the window to Jt = 2000 and **label it clearly as outside the main window**.
5. (Optional, only if time allows) the helix with H_bnd removed. It is then no longer an eigenstate; report whether the entanglement survives.

Output: `results/A4_{1..5}_*.csv` and `results/A4_summary.md` with a short table per diagnostic.

---

## Part B. Simplified, exactly solvable situations

Goal: closed-form birth times and **minimum conditions** for entanglement. Do the symbolic work in Wolfram (`b_toy_models.wl`) and verify every formula numerically (`b_toy_models.py`) to 1e-10.

### B1. Phenomenological two-qubit model: separability boundary
State: ρ(θ, p, q, r) = locally dephased CZ(θ)|++⟩, i.e. ρ_ab = ¼ e^{iθ(...)} · p^{[a_A≠b_A]} q^{[a_B≠b_B]} · (optional correlated factor r on pairs where both flip). The exact phase assignment comes from CZ(θ) = diag(1,1,1,e^{iθ}).
- Derive λ_min(ρ^{T_B}) in closed form and the exact separability boundary θ_c(p, q[, r]). Plot θ_c against p = q.
- Check: p = q = 1 should give concurrence |sin(θ/2)|.
- Fit (p, q, θ) from the helix Γ(t) at each time (least squares on the six overlaps). Report the fit residual. If the residual is small, this model *is* the explanation in reduced form: entanglement exists exactly when θ(t) > θ_c(p(t), q(t)).

### B2. Minimal microscopic model: two-site bulk (A–1–2–B), exactly solvable
H_E = J(S₁^xS₂^x + S₁^yS₂^y + Δ S₁^zS₂^z) with **no** transverse field, so S^z is conserved. Couplings: g_A s_A S₁^z + g_B s_B S₂^z.
- In the S^z = 0 sector {|↑↓⟩, |↓↑⟩}, each H_a is a 2×2 matrix with detuning δ_a = (g_A s_A − g_B s_B)/2. So δ₀₀ = δ₁₁ = 0 when g_A = g_B, and therefore Γ_{00,11} = 1 exactly. In the S^z = ±1 sectors H_a is diagonal and only *linear* in s.
- Derive Γ_ab(t) analytically for these bulk initial states:
  (i) the singlet |S⟩ and the triplet |T₀⟩ (eigenstates: the analogue of the helix);
  (ii) |↑↓⟩ (not an eigenstate: the analogue of Néel);
  (iii) |↑↑⟩ (eigenstate, but S^z-diagonal: the analogue of the polarized state);
  (iv) a generic product state (the analogue of the random product).
- For each, derive the closed-form λ_min(t), the **first birth time t*** (exact; plus its leading-order small-g/J expansion), and the conditions on (J, Δ, g_A, g_B, initial state) for any entanglement to occur. Expected leading result for (i): ω = sqrt(J² + g²) − J ≈ g²/(2J). Verify this, and get the exact t* including the dressing correction.
- State explicitly which bulk states **cannot** entangle and why (e.g. |↑↑⟩: the conditional energies are additive in s_A, s_B ⇒ χ ≡ 0).
- Check: simulate B2 numerically with the same code path as the N = 10 analysis (build H_a, evolve, compute Γ) and match the analytic Γ.

### B3. General eigenstate-limit theorem (N arbitrary)
From A3 and B1–B2, state and prove (to leading order in g/gap) a result of this form:
> If ψ₀ is a non-degenerate eigenstate of H_E with gap Δ_gap ≫ g, then Γ_ab(t) = Z_ab e^{−i(ε_a − ε_b)t} + O(g/Δ_gap) oscillations, with |1 − Z_ab| = O(g²/Δ_gap²). The probes become entangled at t* = θ_c(Z)/|ω| with ω = g_A g_B K₁N. Necessary conditions: K₁N ≠ 0 and t* < t_window.

Fill in the exact expressions for Z_ab and θ_c(Z). Evaluate t* for the N = 10 helix with numbers from A3 and compare to the measured 278.64. If they disagree by more than ~20 %, find out why: degeneracy, small gap, or the near-orthogonality event at 222.6. Also explain the later windows (death at 344.7, rebirth at 477.4) if possible, e.g. a χ wrap-around or the oscillating O(g/Δ_gap) terms.

### B4. List of minimum conditions (the final deliverable of Part B)
A numbered list of necessary and/or sufficient conditions. Mark each one *necessary*, *sufficient* or *empirical*, and point to the evidence for it (formula, A3/A4 table). At minimum, address:
- non-additive conditional energies (ω ≠ 0 ⇔ end-to-end cross-susceptibility ≠ 0);
- bounded local dephasing (a single eigenspace, or populated eigenstates with equal first-order shifts);
- a time condition (t* within the window; light-cone delay);
- the role of degeneracies.

---

## Part C. Adding the results to the slides

File: `reports/meetings/04_12_2026/friday_beamer.tex`. **Back it up first** as `friday_beamer_before_why_helix.tex` in the same folder.

Style rules (copy the existing frames):
- Frames start with `\small`. Keep text short: at most about 5 lines of prose per frame. Put numbers in a `tabular` with `\toprule/\midrule/\bottomrule`.
- Include figures as `\includegraphics[width=\linewidth,height=.73\textheight,keepaspectratio]{../../../bulk_state_comparison/why_helix/figures/<name>.pdf}`.
- Use the notation already on the slides: Γ_ab, η, H_eff, J_zz (`\Heff` macro exists), N(t), λ.
- Write in a neutral, plain register. Every numerical claim on a slide must appear in `why_helix/RESULTS.md`.

Insert a new block **after the frame "Conditional eigenstate interference explains the recurring overlap dips" and before "References"**:
1. *Entanglement needs a non-local phase.* State ρ = Γ/4, define χ, show that equal populations rule out the X-state route. Formula-only frame.
2. *Entangling phase and local coherence across preparations.* Figure `fig_chi_coherence.pdf`: 4 rows (preparations) × 2 columns (χ(t) with the C_ideal / concurrence overlay; cohA, cohB, purity). Shade the helix windows.
3. *Bulk-mediated ZZ coupling versus local dephasing.* Table from `A3_summary.csv` (PR, σ₁, τ_deph, ⟨ω⟩, t_χ) plus one sentence with the verdict.
4. *Eigenstate spectrum: who can entangle.* Figure `fig_eigenstate_scan.pdf` (A4.1 scatter) and `fig_helix_perturbation.pdf` (A4.2), side by side in `columns`.
5. *Light cone and correlations.* Figure `fig_global.pdf` (signal_N arrival, neg_AE/neg_BE, I_AB, S(A|B)) for the helix vs one control.
6. *An exactly solvable two-site bulk.* B2 closed forms: Γ, ω, t*. Figure `fig_toy_two_site.pdf` (λ_min(t) for states i–iv, analytic lines + numeric markers).
7. *Predicted versus observed birth time.* Table: t*_pred (B3) against 278.64, the slope of χ against ω, and g-scaling (A4.4, marked diagnostic).
8. *Minimum conditions for entanglement.* The B4 list, condensed.

Also, after reviewing, update the closing sentence of the existing slide "Only the helix produces detectable probe entanglement" if A4.3 changes the random-product statement. Do not change any other existing frame.

Compile from `reports/meetings/04_12_2026/` with `latexmk -pdf friday_beamer.tex` (or `pdflatex` twice, plus bibtex if the references change). Then:
- check that the log has no errors, no missing figures and no `Overfull \vbox`;
- open the new pages of the PDF and look at every new slide to confirm nothing overflows or is unreadable;
- report the new page count and the page numbers of the new slides.

---

## Part D. What to hand back (needed for my later analysis)

Create `bulk_state_comparison/why_helix/RESULTS.md` with exactly these sections:

1. **Environment and runs:** versions (python, numpy, Wolfram), the command used for each script, wall time, grids and strides actually used, any deviations from this plan and the reasons.
2. **Sanity checks:** A0 results with numbers. Also the residual of `chi_dot` against −2·Jzz, and the B2 analytic/numeric agreement.
3. **Summary tables:** paste A1_summary, A2_summary, A3_summary and A4_summary as markdown tables, full precision (≥ 6 significant digits).
4. **Hypothesis verdicts:** for items H1, H2 and H3 of Section 1, give *supported / refuted / inconclusive*, each with the 1–3 numbers that decide it.
5. **Helix specifics:** the multiplicity of E = 7/8, gap_helix, ω_helix (pert and exact), the fitted χ slope, predicted vs observed t*, and the explanation (or not) of the later windows and of the Jt = 222.6 dip.
6. **Toy-model results:** the closed-form expressions (LaTeX), conditions, t*, and the B4 list.
7. **Surprises and open issues:** anything that contradicts H, numerical issues (ill-conditioned η, degeneracies, poor eigenstate matching), and what you would run next.
8. **File manifest:** every file created, with a one-line description. Include the slide page numbers.

Keep every CSV referenced in RESULTS.md, with a header row and the column names given in this plan. Make the figures readable at slide size (font ≥ 11 pt) and keep them colour-consistent with the existing `*_dynamics.pdf` figures (helix blue `#005b85`, rates purple `#713e88`, order green `#176851`, return orange `#b05f14`).

## Suggested order of execution
A0 → A1 (cheap, often decisive) → A3 → B1 → B2 → A2 → A4 → B3 → B4 → figures → slides → RESULTS.md. Run each stage at stride 25 first, then on the full grid.
