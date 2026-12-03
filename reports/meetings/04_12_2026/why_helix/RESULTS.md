# Why Only the Helix Entangles the Edge Probes: Quantitative Results

## 1. Environment and runs

- **Operating system:** Windows (64-bit), PowerShell
- **Software versions:**
  - Python `3.12.10`
  - NumPy `2.5.1` (`numpy.linalg.eigh` / `eigvalsh`, `qr`)
  - Matplotlib `3.11.1` (`pdf.fonttype = 42`, vector PDF output)
  - WolframScript `1.14.0` for Microsoft Windows (64-bit) (`C:\Program Files\Wolfram Research\WolframScript\wolframscript.exe`)
  - MiKTeX (`pdflatex`, `bibtex`)
- **Directory placement (user instruction override):**
  - Per the explicit user instruction (*"all the work you do you have to do it in our working directory inside meetings with tomorrows date"*), all scripts, CSVs, vector PDF figures, slide backups, and reports were created inside `reports/meetings/27_11_2026/` (`reports/meetings/27_11_2026/why_helix/` and `reports/meetings/27_11_2026/friday_beamer.tex`). Nothing in `bulk_state_comparison/` or any other directory was modified or overwritten.
  - Only intermediate stride-25 / `dt=2.0` development files were excluded from final copied deliverables where noted; all final runs use the full target grids specified in the plan.
- **Executed scripts, grids, and wall times:**

| Script | Command | Grid / Scope | Wall time |
|---|---|---|---:|
| `a0_sanity.py` | `python reports/meetings/27_11_2026/why_helix/a0_sanity.py` | 4 preps, every 100th sample (`501` pts, $Jt=0,1,\dots,500$) + $H_E$ eigenspace check | `17.94 s` |
| `a1_reduced.py` (dev) | `python reports/meetings/27_11_2026/why_helix/a1_reduced.py --stride 25` | 4 preps, stride 25 (`2,001` pts) | `17.26 s` |
| `a1_reduced.py` (final) | `python reports/meetings/27_11_2026/why_helix/a1_reduced.py` | 4 preps, full archived grid (`50,001` pts, $\Delta Jt = 0.01$, exact $\dot\Gamma$ from kets) | `108.50 s` |
| `a2_global.py` (dev) | `python reports/meetings/27_11_2026/why_helix/a2_global.py --dt 2.0` | 4 preps, $\Delta Jt = 2.0$ (`251` pts) | `21.19 s` |
| `a2_global.py` (final) | `python reports/meetings/27_11_2026/why_helix/a2_global.py --dt 0.5` | 4 preps, full target grid $\Delta Jt = 0.5$ (`1,001` pts) + fine $\Delta Jt = 0.01$ on $[0,30]$ for arrival times | `23.34 s` |
| `a3_spectral.py` | `python reports/meetings/27_11_2026/why_helix/a3_spectral.py` | Full $1024\times 1024$ spectra of $H_E$ and $H_a$, canonical degenerate-PT basis | `10.69 s` |
| `a4_counterfactual.py` | `python reports/meetings/27_11_2026/why_helix/a4_counterfactual.py` | Diagnostic: A4.1 (all `1,024` eigenstates at $\Delta Jt = 0.5$), A4.2 (`6` $\varepsilon$ values), A4.3 (`20` seeds), A4.4 ($g\in\{0.05,0.1,0.2\}$), A4.5 (no $H_{\mathrm{bnd}}$) | `262.01 s` |
| `b_toy_models.wl` | `wolframscript -file reports/meetings/27_11_2026/why_helix/b_toy_models.wl` | Symbolic eigenvalues, Bell-basis block reduction, Taylor series for B1 & B2 | `~18.0 s` |
| `b_toy_models.py` | `python reports/meetings/27_11_2026/why_helix/b_toy_models.py` | Numeric verification of B1/B2 to $<10^{-13}$, Helix B1 least-squares fits, B3 evaluation | `1.34 s` |
| `figures.py` | `python reports/meetings/27_11_2026/why_helix/figures.py` | All 5 vector PDF slide figures | `12.91 s` |

---

## 2. Sanity checks

### A0. Hamiltonian, initial kets, and CSV reproduction
- Helix eigenstate residual: $\|H_E\ket{\psi_{\mathrm{helix}}} - \tfrac{7}{8}\ket{\psi_{\mathrm{helix}}}\|_2 = 3.227589 \times 10^{-16}$ (requirement: $< 10^{-9}$).
- Bulk Hamiltonian reconstruction identity: $\|H_E - \tfrac{1}{2}(H_{00} + H_{11})\|_F = 9.275538 \times 10^{-14}$.
- Overlap $\Gamma_{ab}(t)$ and bulk return $F_E(t)$ recomputed from scratch on every 100th grid point ($501$ samples, $Jt = 0, 1, \dots, 500$) against `bulk_state_comparison/N10_results/{prep}.csv`:

| Preparation | Checked points | $\|\ket{\psi_0}\|-1$ | $\max_{t,a<b}|\Gamma_{ab}^{\mathrm{py}} - \Gamma_{ab}^{\mathrm{CSV}}|$ | $\max_t|F_E^{\mathrm{py}} - F_E^{\mathrm{CSV}}|$ |
|---|---:|---:|---:|---:|
| `Helix` | 501 | `0.000000e+00` | `1.261856e-13` | `4.005130e-14` |
| `RandomProduct` | 501 | `1.110223e-16` | `5.935873e-14` | `1.176836e-14` |
| `PolarizedZ` | 501 | `0.000000e+00` | `6.423966e-14` | `1.931788e-14` |
| `NeelZ` | 501 | `0.000000e+00` | `2.231314e-13` | `3.334832e-14` |

### Exact algebraic relation and residuals between $\dot\chi$ and $-2 J_{zz}$
From `compare.m`, $h_a = -\frac{1}{4}\sum_b \operatorname{Im}\eta_{ab}$ and $J_{zz} = [G^{\mathsf T} h]_3 = \frac{1}{2}(h_{00} - h_{01} - h_{10} + h_{11})$. Expanding $h_a$ in terms of skew-symmetric $\alpha_{ab} = \operatorname{Im}\eta_{ab}$ yields an **exact identity valid for every invertible Schur channel**:
$$J_{zz}(t) = -\frac{1}{4}\bigl[\dot\chi(t) + \dot\chi_{\mathrm{alt}}(t)\bigr] \quad\Longleftrightarrow\quad -2 J_{zz}(t) = \frac{1}{2}\bigl[\dot\chi(t) + \dot\chi_{\mathrm{alt}}(t)\bigr],$$
where $\dot\chi = \operatorname{Im}(\eta_{00,01} - \eta_{10,11})$ and $\dot\chi_{\mathrm{alt}} = \operatorname{Im}(\eta_{00,10} - \eta_{01,11})$. Consequently, $\dot\chi + 2 J_{zz} = \frac{1}{2}(\dot\chi - \dot\chi_{\mathrm{alt}})$:
- For **Helix** and **NeelZ**, symmetry enforces $\Gamma_{01,11} = \Gamma_{00,01}^*$ and $\Gamma_{10,11} = \Gamma_{00,10}^*$, so $\chi(t) \equiv \chi_{\mathrm{alt}}(t)$ (`max |chi - chi_alt| = 9.567902e-13` and `8.865131e-14`). Using exact $\dot\Gamma$ from kets, $\mathrm{RMS}(\dot\chi_{\mathrm{exact}} + 2 J_{zz}^{\mathrm{CSV}}) = 1.196254 \times 10^{-14}$ (Helix) and $4.112246 \times 10^{-15}$ (NeelZ); using central finite differences on $\Delta Jt = 0.01$, $\mathrm{RMS}(\dot\chi_{\mathrm{FD}} + 2 J_{zz}^{\mathrm{CSV}}) = 9.133095 \times 10^{-8}$ (Helix) and $9.477429 \times 10^{-8}$ (NeelZ).
- For **RandomProduct** and **PolarizedZ**, $A \leftrightarrow B$ symmetry is broken (`max |chi - chi_alt| = 6.643857` and `7.062567`), so $\dot\chi + 2 J_{zz} = \frac{1}{2}(\dot\chi - \dot\chi_{\mathrm{alt}})$ has physical RMS `2.936699e-02` and `2.691795e-02`, while exact $h_{AB}$ still matches archived `Jzz` to `7.468054e-13` and `1.816602e-13`.

### Part B analytic versus numerical agreement
- **B1** closed-form $\lambda_{\min}(\rho^{T_B})$ vs `eigvalsh` across 1,000 random physical states: max abs error `3.608225e-16`. Pure-limit ($p=q=r=1$) Wootters concurrence vs $|\sin(\theta/2)|$ across 501 angles: max abs error `9.992007e-16`.
- **B2** closed-form $\Gamma_{ab}(t)$ and $\lambda_{\min}(t)$ vs full numerical conditional-Hamiltonian evolution over $1,401$ points ($Jt \in [0, 700]$) across all states (Singlet, Triplet $T_0$, Néel, Polarized, Generic product): max $|\Gamma^{\mathrm{num}} - \Gamma^{\mathrm{ana}}| = 5.706794 \times 10^{-14}$, max $|\lambda_{\min}^{\mathrm{num}} - \lambda_{\min}^{\mathrm{ana}}| = 1.121325 \times 10^{-14}$ (requirement: $< 10^{-10}$).
- **A2** 4D QR reduction of $\mathcal N_{A|E}, \mathcal N_{B|E}$ vs explicit $2048 \times 2048$ partial transpose: agreement `< 1e-13`.

---

## 3. Summary tables

### A1_summary (`results/A1_summary.csv`, full 50,001-point grid)

| Preparation | `max_abs_chi` | `first_time_abs_chi_gt_pi_8` | `min_cohA` | `min_cohB` | `min_purity` | `max_I_AB` | `min_S_A_given_B` | `max_concurrence` | `time_max_concurrence` | `mean_abs_h_AB` | `mean_d_AA` | `mean_d_BB` | `max_abs_chi_minus_chi_alt` | `rms_chi_dot_plus_2Jzz` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Helix` | `2.466539638` | `89.74` | `0.06689145935` | `0.06689145935` | `0.2997628486` | `0.7057729392` | `1.295598671e-13` | `0.1177306736` | `298.16` | `0.006116315264` | `0.003973447498` | `0.003973447498` | `9.567902026e-13` | `9.133095e-08` |
| `RandomProduct` | `6.84374245` | `183.64` | `0.03918357631` | `0.01629858725` | `0.339466304` | `0.3607435279` | `1.460629878e-13` | `8.378672831e-10` | `0` | `0.008479905549` | `0.001559216167` | `0.001656386955` | `6.64385662` | `2.936699e-02` |
| `PolarizedZ` | `6.153227923` | `187.61` | `0.03892906746` | `0.03935630259` | `0.2980770563` | `0.3339229294` | `-1.986124432e-14` | `3.515576662e-09` | `0.01` | `0.009764561743` | `0.001878205427` | `0.002459644982` | `7.062566728` | `2.691795e-02` |
| `NeelZ` | `0.4354459184` | `261.51` | `0.2839846519` | `0.2839846519` | `0.4232400407` | `0.4432388318` | `-1.008692029e-14` | `2.250616714e-09` | `0.02` | `0.002163608525` | `0.0007049848625` | `0.0007049848625` | `8.865130852e-14` | `9.477429e-08` |

*(Note: at $Jt=0$ the state is separable with zero concurrence; values $\sim 10^{-10}\text{--}10^{-9}$ in `A1_summary.csv` reflect IEEE-754 $\sqrt{\epsilon_{\mathrm{mach}}}$ roundoff at a degenerate zero eigenvalue before threshold clipping.)*

### A2_summary (`results/A2_summary.csv`, $\Delta Jt = 0.5$ grid, 1,001 points + fine arrival times)

| Preparation | `max_neg_AB` | `max_neg_AE` | `mean_neg_AE` | `max_neg_BE` | `mean_neg_BE` | `max_I_AE` | `max_I_BE` | `max_which_path_A` | `mean_which_path_A` | `max_abs_signal_N` | `t_signal_N_gt_1e6_fine` | `t_signal_N_gt_1e3_fine` | `t_signal_1_gt_1e6_fine` | `t_signal_1_gt_1e3_fine` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Helix` | `0.05868062032` | `0.4555737753` | `0.37092534` | `0.4555737753` | `0.37092534` | `1.85360181` | `1.85360181` | `0.9124587229` | `0.7485294395` | `0.1516787308` | `5.8700` | `15.4600` | `5.8700` | `15.4600` |
| `RandomProduct` | `6.050715549e-15` | `0.3919168097` | `0.3423381183` | `0.3932260597` | `0.3492441641` | `1.703837759` | `1.709809981` | `0.783069134` | `0.6833905613` | `0.04406463486` | `4.0200` | `9.4400` | `4.2900` | `9.3300` |
| `PolarizedZ` | `3.445519732e-16` | `0.4492506096` | `0.3895284463` | `0.448867583` | `0.3894756994` | `1.855814875` | `1.854104517` | `0.9008047094` | `0.7787823109` | `0.07937172614` | `3.7900` | `9.1200` | `3.8600` | `7.9200` |
| `NeelZ` | `1.36557432e-15` | `0.3251277966` | `0.2864031151` | `0.3251277966` | `0.2864031151` | `1.465476213` | `1.465476213` | `0.6467135645` | `0.5671344483` | `0.0620629293` | `3.9300` | `8.3400` | `3.9300` | `8.3400` |

### A3_summary (`results/A3_summary.csv`)

| Preparation | `PR` | `PR_eigenspace` | `E_mean` | `E_spread` | `sigma_1` | `sigma_N` | `tau_deph` ($2/g\sigma_1$) | `tau_deph_sqrt2` ($\sqrt2/g\sigma_1$) | `mean_omega` | `mean_omega_pert` | `omega_dressed_helix` | `sigma_omega` | `weight_pos` | `weight_neg` | `t_chi` | `gap_helix` | `multiplicity` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Helix` | `8` | `1` | `0.875` | `3.363409403e-15` | `0.1575833154` | `0.1575833154` | `126.9169896` | `89.74386401` | `0.002183354963` | `-0.001235248828` | `-0.00289965482` | `6.527134328e-05` | `1` | `3.638689167e-26` | `179.860393` | `0.001990094479` | `8` |
| `RandomProduct` | `417.552824` | `254.8899865` | `-0.1532714994` | `1.095571635` | `0.08530619766` | `0.08530619766` | `234.4495541` | `165.7808695` | `-0.0008414634954` | `-0.0001496686528` | — | `0.002809208141` | `0.357298872` | `0.642701128` | `466.6858204` | — | `8` |
| `PolarizedZ` | `86.91179388` | `39.4613984` | `1.125` | `0.3535533906` | `0.1244751615` | `0.1244751615` | `160.6746259` | `113.6141175` | `-0.0003796160813` | `4.683525651e-05` | — | `0.002869654503` | `0.4205147705` | `0.5794852295` | `1034.463768` | — | `8` |
| `NeelZ` | `48.22418906` | `37.5412093` | `-1.125` | `1.541103501` | `0.07319439143` | `0.07319439143` | `273.2449797` | `193.2133781` | `-0.0007719293556` | `0.0004594911222` | — | `0.001730367272` | `0.3609295557` | `0.6390704443` | `508.7241194` | — | `8` |

### A4_summary (`results/A4_summary.md` — all runs strictly **diagnostic**)

#### A4.1 All 1,024 eigenstates of $H_E$ ($\Delta Jt = 0.5$, $Jt \in [0, 500]$, diagnostic)
- **979 / 1,024** (`95.61%`) eigenstates produce probe entanglement ($\mathcal N > 10^{-8}$) within $Jt \in [0, 500]$.
- Maximum peak negativity across all eigenstates: **`0.4906892616`** ($n=15$, $E_{15} = -2.6564108$, birth $Jt = 17.5$).
- Inside the $E = 7/8$ eigenspace: **8 / 8** canonical perturbation-eigenbasis states entangle.

| $n$ | $E_n$ | Mult. | Nearest gap | $\omega_n^{\mathrm{exact}}$ | $\sigma_1^{\mathrm{dressed}}$ | Peak negativity | Birth $Jt$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 15 | `-2.6564108` | 1 | `0.0145724318` | `-0.006274631203` | `0.004474303884` | `0.4906892616` | `17.5` |
| 12 | `-2.810638401` | 1 | `0.07909933985` | `0.006097918523` | `0.004596406148` | `0.4843668182` | `20.5` |
| 39 | `-2.226696044` | 1 | `0.0007238573128` | `0.005285092433` | `0.006200733705` | `0.4683173425` | `28.5` |
| 24 | `-2.5421653` | 1 | `0.006475450138` | `0.00514742644` | `0.006748173698` | `0.4666528181` | `27` |
| 28 | `-2.382155307` | 1 | `0.02372471045` | `-0.005292294835` | `0.0066391554` | `0.4637194412` | `27` |

#### A4.2 Helix + Gaussian perturbation $\psi \propto \psi_{\mathrm{helix}} + \varepsilon \xi$ ($\|\xi\|=1$, seed 12345, diagnostic)

| $\varepsilon$ | Weight in $E=7/8$ | `PR` (canonical) | `PR_eigenspace` | Peak negativity | Refined birth $Jt^*$ |
|---:|---:|---:|---:|---:|---:|
| `0` | `1.00000000` | `8` | `1` | `0.05868062032` | `278.63960081` |
| `0.01` | `0.99990041` | `8.0015858` | `1.0001992` | `0.0585527004` | `278.67538561` |
| `0.03` | `0.99910423` | `8.0142802` | `1.0017939` | `0.05816933627` | `278.76891167` |
| `0.1` | `0.99013127` | `8.1594493` | `1.0200332` | `0.05552680787` | `279.32528029` |
| `0.3` | `0.91758400` | `9.4919476` | `1.1876727` | `0.03900183039` | `282.51798996` |
| `1` | `0.50002478` | `31.184231` | `3.9864685` | `1.388381118e-16` | `none` |

#### A4.3 Random-product ensemble (20 Park–Miller seeds, diagnostic)
- Seeds: `271828, 314159, 161803, 141421, 173205, 223606, 244949, 264575, 100001, 200003, 300007, 400009, 500009, 600011, 700001, 800011, 900001, 123457, 654321, 987653`.
- Entangled realizations ($\mathcal N > 10^{-8}$ on $[0,500]$): **`0 / 20`**.
- Maximum peak negativity across all 20 seeds: **`2.567080e-16`** (seed `500009`); `PR` ranges from `203.17` to `417.55`.

#### A4.4 Coupling $g$-scaling for helix only (diagnostic)

| $g$ | Window | Peak negativity | Peak $Jt$ | Refined birth $Jt^*$ | $g^2 Jt^*$ | $g Jt^*$ |
|---:|---|---:|---:|---:|---:|---:|
| `0.05` | `main_window_[0,500]` | `0.009106803024` | `492.5` | `477.55892063` | `1.19389730` | `23.87794603` |
| `0.05` | `outside_main_window_[0,2000]` | `0.2263058168` | `1215` | `477.55892063` | `1.19389730` | `23.87794603` |
| `0.1` | `main_window_[0,500]_archived` | `0.05868062032` | `298` | `278.63960081` | `2.78639601` | `27.86396008` |
| `0.2` | `main_window_[0,500]` | `0.01135867343` | `491` | `485.54486031` | `19.42179441` | `97.10897206` |

#### A4.5 Helix ket with $H_{\mathrm{bnd}}$ removed (diagnostic)
- $\langle H_E^{\mathrm{no\text{-}bnd}}\rangle = 1.125$, eigenstate residual $\|(H_E^{\mathrm{no\text{-}bnd}} - 1.125)\ket{\psi_{\mathrm{helix}}}\|_2 = 0.3061862178$, `PR = 56.24939317`, peak negativity **`1.345465694e-16`**, birth = `none`.

---

## 4. Hypothesis verdicts

- **H1 (Single eigenstate $\Rightarrow$ $O(g^2/\mathrm{gap}^2)$ bounded local dephasing + linear $O(g^2 K_{1N})$ ZZ phase): PARTIALLY SUPPORTED / QUALIFIED (mechanism revised by 8-fold degeneracy).**
  - *What is supported:* Occupying an $H_E$ eigenspace (`PR_eigenspace = 1.000`) is indeed the decisive reason the helix entangles (`979/1024` eigenstates of $H_E$ entangle, while removing $H_{\mathrm{bnd}}$ turns the exact same helix ket into `PR = 56.25` with peak negativity `1.35e-16`), and a coherent bulk-mediated phase $\chi(t)$ builds nearly linearly to `2.4665 rad` (`chi_slope_0_500 = +0.002839 J` vs dressed $-\omega_{\mathrm{dr}} = +0.002900 J$).
  - *What is refuted:* $E = 7/8$ is **not** a non-degenerate isolated eigenstate—it has **multiplicity `8`** and nearest non-degenerate gap `gap_helix = 0.001990 J << g = 0.1 J` ($g/\Delta_{\mathrm{gap}} = 50.2$). Consequently, local coherence does **not** saturate near $1 - O(g^2/\mathrm{gap}^2)$: `min_cohA = 0.06689` and $|\Gamma_{01,10}(222.60)| = 1.066\times 10^{-4}$ due to first-order $O(g)$ splitting ($\sigma_1 = 0.1576$) inside the 8D manifold, and $Jt^*$ violates $1/g^2$ scaling (`477.56, 278.64, 485.54` for $g = 0.05, 0.10, 0.20$). Entanglement survives because $P(S_1^z + S_N^z)P = 0$ vanishes identically on the 8D eigenspace (protecting $|\Gamma_{00,11}| \in [0.71, 0.89]$) while the 8 modes in $H_{01}, H_{10}$ coherently revive near $Jt \in [278.6, 344.7]$.
- **H2 (Controls populate many eigenstates $\Rightarrow$ irreversible dephasing at rate $\sim g\sigma_m$ before slow, sign-cancelled ZZ phase reaches threshold): SUPPORTED.**
  - All three controls spread across dozens to hundreds of eigenspaces (`PR = 417.55, 86.91, 48.22`; `PR_eigenspace = 254.89, 39.46, 37.54`), suffer strong sign cancellation in $\omega_n$ (`weight_pos / weight_neg = 0.357/0.643, 0.421/0.579, 0.361/0.639`, suppressing $|\langle\omega\rangle|$ to `3.80e-4`–`8.41e-4 J`), and satisfy $\tau_{\mathrm{deph}} \in [160.7, 273.2] \ll t_\chi \in [466.7, 1034.5]$ (`tau_deph_sqrt2` $\in [113.6, 193.2]$), so all six overlaps decay without coordinated double-flip revivals (`peak negativity < 1e-14`; `0/20` random-product seeds entangle).
- **H3 (Short-time Lieb–Robinson light-cone obstruction vs $O(t^2)$ local dephasing): SUPPORTED.**
  - Far-end causal response $|\mathrm{signal}_N(t)|$ remains below `1e-6` until `Jt = 5.87` (Helix) and `Jt = 3.79–4.02` (controls), and reaches `1e-3` only at `Jt = 15.46` (Helix) and `8.34–9.44` (controls), while local dephasing begins immediately at $O(t^2)$, $1 - |\Gamma_{0x,1x}(t)| = \frac{1}{2}g^2\operatorname{Var}(S_1^z)t^2 = 1.25\times 10^{-3}(Jt)^2$ at $Jt \ll 1$.

---

## 5. Helix specifics

1. **Degeneracy and gap of $E = 7/8$:**
   - Multiplicity of $E = 0.875$ in $H_E$ (`|E_n - 0.875| < 1e-8`): **`8`**.
   - Nearest distinct eigenvalue distance: **`gap_helix = 0.001990094479 J`** (which is also coupled by $S_{1,N}^z$: `gap_helix_coupled = 0.001990094479 J`).
   - Inside the 8D projector $P$, $\|[P S_1^z P, P S_N^z P]\|_F = 7.356209 \times 10^{-16}$, and **$P(S_1^z + S_N^z)P = 0$ identically**, with eigenvalues of $P S_1^z P = -P S_N^z P$ equal to $\pm\{0.039987, 0.047322, 0.170449, 0.257758\}$.
   - In branches `00` and `11`, $P V_{00} P = P V_{11} P = 0$ (zero first-order splitting!). In branches `01` and `10`, $P V_{01} P = -P V_{10} P = g P S_1^z P$ splits the helix equally (`weight = 1/8 = 0.125` each) across 8 first-order energies $0.875 \pm 0.1\mu_k$.
2. **Entangling frequency $\omega_{\mathrm{helix}}$ vs fitted $\chi(t)$ slope:**
   - Direct ket 2nd-order perturbation theory ($V_a = g(s_A S_1^z + s_B S_N^z)$ outside $P$): $\omega_{\mathrm{helix}}^{\mathrm{pert,ket}} = -0.0056535752 J$ ($-\omega = +0.0056535752 J$).
   - Sum over canonical basis states $\sum_n p_n \omega_n^{\mathrm{pert}} = -0.0012352488 J$; greedy 1-to-1 eigenstate match $\sum_n p_n \omega_n^{\mathrm{exact}} = +0.0021833550 J$ (unreliable because $H_{00}, H_{11}$ mix the $P S_1^z P$ basis at $O(g^2)$, giving `match_overlap_min < 0.9`).
   - **Dressed 8-state manifold conditional energy** (top 8 eigenstates of each $H_a$, carrying weights $Z_{00}=Z_{11}=0.922947$ and $Z_{01}=Z_{10}=0.984138$): $\omega_{\mathrm{helix}}^{\mathrm{dressed}} = -0.0028996548 J$, predicting slope $-\omega_{\mathrm{helix}}^{\mathrm{dressed}} = +0.0028996548 J$.
   - Measured linear-fit slope of $\chi(t)$: **`+0.0079058207 J`** on $[0, 250]$ and **`+0.0028391323 J`** on $[0, 500]$ (**2.1% agreement** with $-\omega_{\mathrm{helix}}^{\mathrm{dressed}}$ over $[0, 500]$).
3. **Reconciliation of the $Jt = 222.60$ dip and later entanglement windows:**
   - In $H_{01}$ and $H_{10}$, the 8 dressed degenerate-manifold eigenstates carry `98.4138%` of the weight (14 states carry $>10^{-3}$, 18 carry $>10^{-4}$; in $H_{00}, H_{11}$, 19 states carry $>10^{-3}$ and 33 carry $>10^{-4}$).
   - Destructive interference among those 8 first-order split modes drives $|\Gamma_{01,10}|$ down to `2.18e-3` at $Jt = 222.60$, while the remaining `1.59%` tail on nearby off-manifold states sharpens the cancellation down to the exact `1.066216e-4` (`top-64` gives `1.0017e-4`). At $Jt = 222.60$, $\chi = 1.76$ rad is already large, but small $|\Gamma_{01,10}|$ keeps $R = \frac{1}{2}(|\Gamma_{00,11}| + |\Gamma_{01,10}|) = 0.44$ too low ($\lambda_{\min} = +0.04864 > 0$).
   - **First birth ($Jt = 278.6396$) and peak ($Jt = 298.23$):** $|\Gamma_{01,10}|$ revives to `0.6238` while $|\Gamma_{00,11}| = 0.7125$, raising $R$ to `0.668` and pushing $\theta_c(t) = 1.301$ rad below $\chi(t) = 2.329$ rad.
   - **First death ($Jt = 344.7238$) and rebirths ($477.3746$, $499.3189$):** $\chi(t)$ does **not** wrap past $2\pi$ ($\chi(344.72) = 2.13$ rad); rather, the 8-mode beat causes $|\Gamma_{01,10}|$ to drop back to `0.2193` and $|\Gamma_{00,10}|$ to `0.1178`, lifting $\theta_c(t)$ above $\chi(t)$ (matching the archived crossing attribution where changing overlap magnitudes supply `98.8%` of $d\lambda/dt > 0$ at $Jt = 344.72$). Partial overlap revivals at $Jt \in [477.37, 490.75]$ and $[499.32, 500]$ produce the two later windows.

---

## 6. Toy-model results

### B1. Phenomenological dephased $\mathrm{CZ}(\theta)\ket{++}$ model
For $\rho(\theta, p, q, r)$ with single-flip coherences $p, q \in (0,1]$ and double-flip coherence $R = p q r$ (physical positivity domain $\max(0, p+q-1) \le R \le 1 - |p-q|$), the four eigenvalues of $\rho^{T_B}$ are:
$$\lambda_{\pm}^{\mathrm{anti}} = \frac{1}{4}\left(1 - p q r \pm \sqrt{(p - q)^2 + 4 p q \sin^2(\theta/2)}\right), \qquad \lambda_{\pm}^{\mathrm{sym}} = \frac{1}{4}\left(1 + p q r \pm \sqrt{(p - q)^2 + 4 p q \cos^2(\theta/2)}\right).$$
On the physical domain $\rho \ge 0$, $\lambda_{-}^{\mathrm{sym}} \ge 0$ identically, so the exact minimum PT eigenvalue and separability boundary are:
$$\lambda_{\min}(\rho^{T_B}) = \frac{1}{4}\left(1 - p q r - \sqrt{(p - q)^2 + 4 p q \sin^2(\theta/2)}\right), \qquad \theta_c(p, q, r) = 2\arcsin\!\left(\sqrt{\max\!\left(0,\, \frac{(1 - p q r)^2 - (p - q)^2}{4 p q}\right)}\right)$$
(entanglement possible for some $\theta$ iff $p + q + p q r > 1$). For uncorrelated local dephasing ($r = 1$), $(1-pq)^2 - (p-q)^2 = (1-p^2)(1-q^2)$, giving $\sin(\theta_c/2) = \frac{1}{2}\sqrt{(1-p^2)(1-q^2)/(pq)}$, which for $p = q$ simplifies to $\theta_c(p) = 2\arcsin\!\bigl(\frac{1-p^2}{2p}\bigr)$ and requires **$p > \sqrt{2} - 1 \approx 0.41421356$**.
- **Fit to Helix $\Gamma(t)$:** Uncorrelated $r=1$ least-squares fit has large residual (`mean RMS = 0.2834`) and **never crosses $\lambda_{\min} < 0$** (`t_birth = never`, since Helix has $p \approx 0.27 < 0.4142$). Including correlated double-flip $R = p q r$ (`mean R = 0.5238`, $r \approx 9$ at birth) reduces magnitude RMS to `0.1222` (`complex RMS = 0.2344`), tracks $\lambda_{\min}(t)$ to `0.0396` RMS, and predicts first birth at **`Jt^* = 266.5`** (`-4.4%` vs `278.64`).

### B2. Exact two-site XXZ bulk ($A\text{--}1\text{--}2\text{--}B$, $H_{\mathrm{bnd}} = 0$)
With $\delta_a = (g_A s_A - g_B s_B)/2$ and $\Omega = \frac{1}{2}\sqrt{J^2 + g^2}$ (for $g_A = g_B = g$):
- **(i) Singlet $\ket{S}$ and Triplet $\ket{T_0}$ ($\pm = +1$ for $\ket{S}$, $-1$ for $\ket{T_0}$):**
  $$\Gamma_{00,11}(t) = 1,\quad \Gamma_{01,10}(t) = \frac{J^2 + g^2\cos(2\Omega t)}{J^2 + g^2},\quad \Gamma_{00,01}(t) = \Gamma_{00,10}(t) = \Gamma_{01,11}^*(t) = \Gamma_{10,11}^*(t) = e^{\pm i\frac{J}{2}t}\!\left(\cos\Omega t \mp i\frac{J}{2\Omega}\sin\Omega t\right).$$
  The exact entangling frequency (for general $g_A, g_B$) and $\lambda_{\min}(t)$ (for $g_A = g_B = g$) are:
  $$\omega_{\ket{S}}(g_A,g_B) = \sqrt{J^2 + \tfrac{1}{4}(g_A+g_B)^2} - \sqrt{J^2 + \tfrac{1}{4}(g_A-g_B)^2} = \frac{g_A g_B}{2J} + O\!\left(\frac{g^4}{J^3}\right),$$
  $$\lambda_{\min}(t) = \frac{1}{2}\!\left(A_t - \sqrt{A_t^2 + 4 B_t^2}\right) = -\frac{g^2 J^2}{288}t^4 + O(t^6), \quad A_t = \frac{g^2\sin^2(\Omega t)}{2(J^2+g^2)},\quad B_t = \frac{1}{2}|\operatorname{Im}\Gamma_{00,01}(t)|.$$
  Because $\Gamma_{00,11}(t) \equiv 1$, $\lambda_{\min}(t) < 0$ immediately for $t > 0$ ($t^* = 0^+$ mathematically; at threshold $\epsilon_{\mathrm{th}} = 10^{-8}$ and $g/J=0.1$, $Jt^*(\epsilon_{\mathrm{th}}) = (288\epsilon_{\mathrm{th}} J^2/g^2)^{1/4} = 0.130271$ vs exact numerical root `0.130296`), and negativity peaks near $1/2$ (`0.499993`) at $t_{\mathrm{peak}} = \pi/\omega = 629.89/J \simeq 2\pi J/g^2$. Necessary & sufficient condition: $g_A g_B \ne 0$ and $J \ne 0$ ($\Delta$ cancels identically in $S^z=0$).
- **(ii) Néel $\ket{\uparrow\downarrow} = (\ket{S} + \ket{T_0})/\sqrt{2}$:** Equal weights on $\ket{S}$ ($+\omega$) and $\ket{T_0}$ ($-\omega$) yield $\Gamma_{00,01}(t) \equiv \Gamma_{10,11}(t)$, $\chi(t) \equiv 0$, and **$\lambda_{\min}(\rho^{T_B}(t)) \equiv 0$ for all $t \ge 0$** (cannot entangle).
- **(iii) Polarized $\ket{\uparrow\uparrow}$:** Eigenstate of all $H_a$ with additive energies $E_a = \frac{J\Delta}{4} + \frac{1}{2}(g_A s_A + g_B s_B)$, so $\Gamma_{ab}(t)$ factorizes between $A$ and $B$, $\chi(t) \equiv 0$, and **$\lambda_{\min}(t) \equiv 0$ for all $t \ge 0$** (cannot entangle).
- **(iv) Generic two-site product state $\ket{\psi_1}\otimes\ket{\psi_2}$:** Entangles in $N=2$ iff $|c_{T_0}|^2 - |c_S|^2 = \frac{1}{2}\sin\alpha_1\sin\alpha_2\cos(\phi_1-\phi_2) \ne 0$ (for seed `271828`, birth at $Jt = 6.0$, $\min\lambda_{\min} = -0.04175$; for $\phi_1 - \phi_2 = \pi/2$, $\lambda_{\min} \equiv 0$), because $N=2$ has only two frequencies ($g$ and $\Omega$) with exact Poincaré recurrences every $2\pi/g$, unlike $N=10$ (`PR ~ 203–418`).

### B3. General eigenstate-limit theorem ($N$ arbitrary)
**Proposition (Non-degenerate eigenstate limit).** Let $\ket{\psi_0} = \ket{n}$ be a non-degenerate eigenstate of $H_E$ with gap $\Delta_{\mathrm{gap}} = \min_{m\ne n}|E_m - E_n| \gg g = \max(|g_A|,|g_B|)$, and $V_a = g_A s_A S_1^z + g_B s_B S_N^z$. Then:
$$\Gamma_{ab}(t) = Z_{ab}\, e^{-i(\varepsilon_a - \varepsilon_b)t} + \delta\Gamma_{ab}(t), \qquad Z_{ab} = 1 - \sum_{m \ne n} \frac{|\bra{m}V_a\ket{n}|^2 + |\bra{m}V_b\ket{n}|^2 - \bra{n}V_b\ket{m}\bra{m}V_a\ket{n}}{(E_n - E_m)^2} + O\!\left(\frac{g^3}{\Delta_{\mathrm{gap}}^3}\right),$$
with $|\delta\Gamma_{ab}(t)| = O(g^2/\Delta_{\mathrm{gap}}^2)$ and $\varepsilon_{00} + \varepsilon_{11} - \varepsilon_{01} - \varepsilon_{10} = \omega = g_A g_B K_{1N} + O(g^4/\Delta_{\mathrm{gap}}^3)$, where $K_{1N} = 2\operatorname{Re}\sum_{m\ne n}\frac{\bra{n}S_1^z\ket{m}\bra{m}S_N^z\ket{n}}{E_n - E_m}$. Defining $\kappa_{\alpha\beta} = \sum_{m\ne n}\frac{\operatorname{Re}(\bra{n}S_\alpha^z\ket{m}\bra{m}S_\beta^z\ket{n})}{(E_n - E_m)^2}$, the stationary envelope has $p = 1 - \frac{1}{2}g_A^2\kappa_{11}$, $q = 1 - \frac{1}{2}g_B^2\kappa_{NN}$, and $R = \frac{1}{2}(|Z_{00,11}| + |Z_{01,10}|) = 1 - \frac{1}{2}(g_A^2\kappa_{11} + g_B^2\kappa_{NN})$, giving $\theta_c(Z) \simeq \frac{1}{2}\sqrt{\bigl[(g_A^2\kappa_{11} + g_B^2\kappa_{NN})^2 - (g_A^2\kappa_{11} - g_B^2\kappa_{NN})^2\bigr]} = |g_A g_B|\sqrt{\kappa_{11}\kappa_{NN}}$ and secular birth scale $t_{\mathrm{sec}}^* = \theta_c(Z)/|\omega| = \sqrt{\kappa_{11}\kappa_{NN}}/|K_{1N}|$ (modulated at $O(g^2/\Delta_{\mathrm{gap}}^2)$ by $\delta\Gamma_{ab}(t)$).
- **Evaluation on the $N=10$ helix:** Because $E=7/8$ is 8-fold degenerate and $g/\Delta_{\mathrm{gap}} = 50.2 \gg 1$, strict non-degenerate $Z_{ab}$ breaks down; using time-averaged helix coherences ($\bar p = \bar q = 0.2645, \bar R = 0.5238 \Rightarrow \theta_c(\bar Z) = 2.2411$ rad) gives $t^*_{\mathrm{pred}} = \theta_c(\bar Z)/|\omega_{\mathrm{pert}}| = 396.40$ (`+42%` vs `278.64`) and $\theta_c(\bar Z)/|\omega_{\mathrm{dr}}| = 772.88$, whereas using the instantaneous correlated B1 model $\theta(t) > \theta_c(p(t), q(t), r(t))$ captures the 8-mode revival and predicts **`Jt^* = 266.50` (`-4.4%` vs `278.64`)**.

### B4. Minimum conditions for probe entanglement

1. **Non-additive conditional spectrum / nonzero cross-susceptibility ($\omega \ne 0$, $K_{1N} \ne 0$)** — *Necessary* (Evidence: B2 Polarized $\ket{\uparrow\uparrow}$ has $\omega \equiv 0 \Rightarrow \lambda_{\min} \equiv 0$; B2 Singlet requires $g_A g_B \ne 0, J \ne 0$; A3/B1 phase formula).
2. **No exact $\pm\omega$ cancellation across populated eigenstates ($\chi(t) \not\equiv 0$)** — *Necessary* (Evidence: B2 Néel $\ket{\uparrow\downarrow} = (\ket{S}+\ket{T_0})/\sqrt{2}$ has $\omega_{\ket{S}} = -\omega_{\ket{T_0}} \ne 0$ yet $\chi(t) \equiv 0$ and $\lambda_{\min}(t) \equiv 0$; A3 controls have `weight_pos / weight_neg ≈ 0.36 / 0.64`).
3. **Entangling phase exceeds correlated mixedness threshold: $\sqrt{(p-q)^2 + 4pq\sin^2(\theta/2)} > 1 - pqr$** — *Necessary and sufficient within the B1 Schur family* (Evidence: B1 exact closed form; for uncorrelated $r=1, p=q$, requires $p > \sqrt{2}-1 \approx 0.4142$; Helix at birth has $p=0.274 < 0.4142$ and entangles **only** because correlated noise yields $R = pqr = 0.668$, $r \approx 9$).
4. **Causal Lieb–Robinson arrival and finite window ($t_{\mathrm{LR}} < t^* \le t_{\mathrm{window}}$)** — *Necessary* (Evidence: A2 `signal_N` arrives at $Jt = 3.79\text{--}5.87$; A4.4 $g=0.05$ main peak at $Jt = 1215$ lies outside $[0,500]$).
5. **Single non-degenerate $H_E$ eigenstate with $\Delta_{\mathrm{gap}} \gg g$ and $\theta_c(Z)/|\omega| < t_{\mathrm{window}}$** — *Sufficient* (Evidence: B3 theorem; A4.1 diagnostic where `979 / 1,024` eigenstates of $H_E$ entangle on $[0, 500]$ up to $\mathcal N_{\max} = 0.4907$).
6. **Low effective participation ratio (`PR`) and protected double-flip coherence inside degenerate eigenspaces** — *Empirical / structural* (Evidence: A3/A4.2/A4.5: Helix has `PR = 8` (`PR_eig = 1`) with $P(S_1^z + S_N^z)P = 0$ protecting $\Gamma_{00,11}$; perturbing to $\varepsilon = 1$ (`PR = 31.2`) or removing $H_{\mathrm{bnd}}$ (`PR = 56.25`) or using controls (`PR = 48–418`) completely eliminates entanglement).

---

## 7. Surprises and open issues

1. **8-fold phantom degeneracy of $E = 7/8$ and vanishing $P(S_1^z + S_N^z)P$:** Contrary to the naive assumption that the helix is a non-degenerate isolated eigenstate, $E = 7/8$ is 8-fold degenerate in $H_E$ with `gap_helix = 0.001990 J << g = 0.1 J`. Inside this 8D manifold, $P S_1^z P = -P S_N^z P$ commutes and vanishes in branches `00, 11` while splitting `01, 10` at $O(g)$, explaining **both** why $|\Gamma_{00,11}|$ stays large (`0.71–0.89`) and why 8-mode interference creates the `Jt = 222.60` dip and subsequent revivals.
2. **Helical spin texture is not sufficient without $H_{\mathrm{bnd}}$; generic $H_E$ eigenstates entangle even more strongly:** `979/1024` (`95.6%`) of $H_E$ eigenstates entangle the probes (up to $\mathcal N_{\max} = 0.4907$, $8\times$ larger than the helix!), whereas evolving the exact same helix ket under open XXZ without $H_{\mathrm{bnd}}$ (`PR = 56.25`) yields zero negativity (`1.35e-16`). Among the four archived preparations, only the helix entangled simply because it was the **only eigenstate of $H_E$** tested.
3. **Failure of $1/g^2$ birth-time scaling (`A4.4`):** Because $g/\Delta_{\mathrm{gap}} \gg 1$ and $E=7/8$ splits at $O(g)$, $Jt^*(g) = \{477.56, 278.64, 485.54\}$ for $g = \{0.05, 0.10, 0.20\}$ is non-monotonic; for $g \le 0.10$, $g Jt^* \approx 24\text{--}28$ tracks the $O(1/g)$ 8-mode revival rather than $1/g^2$, and weaker coupling $g = 0.05$ achieves nearly $4\times$ higher negativity (`0.2263` at $Jt = 1215$).
4. **Numerical conditioning notes:** `700 / 1,024` eigenstates of $H_E$ have greedy 1-to-1 branch matching overlap `< 0.9` at $g = 0.1$ because mean level spacing ($\sim 5\times 10^{-3}J$) is much smaller than $g = 0.1J$; dressed-manifold averages resolve this cleanly. Conditional entropy $S(A|B) = S_{AB} - S_B$ stays nonnegative (`min = 1.30e-13`) even when the helix entangles because mixed states with $\mathcal N = 0.0587$ lie below the coherent-information threshold.
5. **Recommended next runs:** (a) Test $g \in \{0.005, 0.01, 0.02\}$ on the helix (`g \ll gap_helix` vs `g \gg gap_helix` crossover around $g \approx 0.002$) to observe whether $1/g$ revival scaling transitions at ultra-small $g$; (b) test one isolated non-degenerate low-lying eigenstate (e.g. $n=12$, gap `0.0791 J`) across $g$ to verify clean B3 behavior when $\Delta_{\mathrm{gap}} > 0.5 g$; (c) prepare a single $P S_1^z P$ eigenstate inside $E = 7/8$ (`PR = 1` in $01, 10$) to remove the 8-mode dip.

---

## 8. File manifest

All created/updated files reside inside `reports/meetings/27_11_2026/`:

| Path (relative to `reports/meetings/27_11_2026/`) | Description |
|---|---|
| `friday_beamer_before_why_helix.tex` | Exact backup of `friday_beamer.tex` prior to adding the `why_helix` slides. |
| `friday_beamer.tex` | Updated Friday Beamer presentation (explicit $\Omega, V_{\mu k}$ slide added as Slide 7; Slide 14 random-product note updated; 8 `why_helix` frames on pages 24–31; analytical $\omega_E$ frames on pages 32–36; total 37 pages). |
| `friday_beamer.pdf` | Compiled 37-page Beamer PDF verified free of errors, missing figures, and overfull boxes. |
| `why_helix/common.py` | Shared model constants, imports from `plot_control_dynamics.py`, Hamiltonian/overlap helpers, and plot styling. |
| `why_helix/a0_sanity.py` | A0 sanity checks against archived CSVs and $E = 7/8$ degenerate-eigenspace commutator/weight inspection. |
| `why_helix/a1_reduced.py` | A1 full-grid (`50,001` pts) probe-level observables and exact canonical-generator decomposition (`h`, `d`). |
| `why_helix/a2_global.py` | A2 global/tripartite negativities ($\mathcal N_{A|E}, \mathcal N_{B|E}$), which-path distances, and light-cone arrival times. |
| `why_helix/a3_spectral.py` | A3 spectral decomposition, canonical degenerate-PT basis, $\omega_n^{\mathrm{pert}} / \omega_n^{\mathrm{exact}} / \omega^{\mathrm{dressed}}$, and $Jt=222.60$ reconciliation. |
| `why_helix/a4_counterfactual.py` | A4 counterfactual diagnostic suite (1,024 eigenstates, perturbed helix, 20-seed random product, $g$-scaling, no-$H_{\mathrm{bnd}}$). |
| `why_helix/b_toy_models.wl` | WolframScript symbolic derivations of B1 eigenvalues/boundaries and B2 two-site exact propagators and series. |
| `why_helix/b_toy_models.py` | Numerical verification ($<10^{-13}$) of B1/B2 formulas, Helix B1 least-squares fits, and B3 birth-time evaluations. |
| `why_helix/figures.py` | Vector PDF figure generator (`pdf.fonttype = 42`) for all five slide figures. |
| `why_helix/RESULTS.md` | This comprehensive quantitative report. |
| `why_helix/results/A0_sanity.csv` | A0 verification metrics across all four preparations. |
| `why_helix/results/A1_{Helix,RandomProduct,PolarizedZ,NeelZ}.csv` | Full 50,001-row probe-level and canonical-generator time series. |
| `why_helix/results/A1_summary.csv` | Summary table of A1 observables and $\dot\chi + 2J_{zz}$ residuals. |
| `why_helix/results/A2_{Helix,RandomProduct,PolarizedZ,NeelZ}.csv` | 1,001-row ($\Delta Jt=0.5$) tripartite entanglement, which-path, and signal time series. |
| `why_helix/results/A2_summary.csv` | Summary table of A2 observables and fine ($\Delta Jt=0.01$) light-cone arrival times. |
| `why_helix/results/A3_spectrum_{Helix,RandomProduct,PolarizedZ,NeelZ}.csv` | 1,024-level spectral tables ($E_n, p_n, m_n^1, m_n^N, K_n, \omega_n^{\mathrm{pert}}, \omega_n^{\mathrm{exact}}, \text{match\_overlap\_min}$). |
| `why_helix/results/A3_summary.csv` | Spectral mechanism summary across preparations. |
| `why_helix/results/A3_helix_reconciliation.csv` | Convergence of $|\Gamma_{01,10}(222.60)|$ with number of retained branch eigenstates. |
| `why_helix/results/A4_1_eigenstates_diagnostic.csv` | Diagnostic scan of all 1,024 $H_E$ eigenstates on $Jt \in [0, 500]$. |
| `why_helix/results/A4_2_helix_perturbation_diagnostic.csv` | Diagnostic perturbation scan $\psi \propto \psi_{\mathrm{helix}} + \varepsilon\xi$. |
| `why_helix/results/A4_3_random_product_seeds_diagnostic.csv` | Diagnostic 20-seed Park–Miller random-product ensemble results. |
| `why_helix/results/A4_4_g_scaling_diagnostic.csv` | Diagnostic $g \in \{0.05, 0.1, 0.2\}$ scaling for the helix. |
| `why_helix/results/A4_5_no_boundary_diagnostic.csv` | Diagnostic evolution of the helix ket with $H_{\mathrm{bnd}} = 0$. |
| `why_helix/results/A4_summary.md` | Markdown tables summarizing all five A4 diagnostics. |
| `why_helix/results/B1_separability_boundary.csv` | Exact $\theta_c(p)$ curves for uncorrelated ($r=1$) and correlated ($R=0.70, 0.85$) dephasing. |
| `why_helix/results/B1_helix_fit.csv` | Time-resolved B1 least-squares fits ($r=1$ vs correlated $r$) to Helix $\Gamma(t)$. |
| `why_helix/results/B2_two_site_trajectories.csv` | Analytic and numerical $\lambda_{\min}(t)$ trajectories for the two-site XXZ bulk. |
| `why_helix/results/B2_verification.csv` | Analytic vs numerical error table ($< 5.8\times 10^{-14}$) for B2 states. |
| `why_helix/results/B3_predictions.csv` | Evaluated B3/B1 birth-time predictions vs measured $Jt^* = 278.64$. |
| `why_helix/figures/fig_chi_coherence.pdf` | 4×2 panel figure of $\chi(t), C_{\mathrm{ideal}}, C(t)$, coherences, and purity (Slide 24). |
| `why_helix/figures/fig_eigenstate_scan.pdf` | Scatter plots of $\mathcal N_{\max}$ vs $|\omega_n|$ and $Jt^*$ vs $1/|\omega_n|$ for 1,024 eigenstates (Slide 26). |
| `why_helix/figures/fig_helix_perturbation.pdf` | Peak negativity, PR, birth time, and $E=7/8$ weight vs perturbation $\varepsilon$ (Slide 26). |
| `why_helix/figures/fig_global.pdf` | Light-cone arrival, $\mathcal N_{A|E}$ monogamy, $I(A:B)$, and $S(A|B)$ (Slide 27). |
| `why_helix/figures/fig_toy_two_site.pdf` | Two-site closed-form vs numerical $\lambda_{\min}(t)$ and B1 $\theta_c(p,q,r)$ boundary (Slide 28). |
