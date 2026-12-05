# Plan v2 Results: Is Being an Eigenstate What Makes the Bulk Entangle the Probes?

## 1. Environment and runs

- **Operating system:** Windows 64-bit, PowerShell 5.1 (`16` logical CPU cores)
- **Software versions:** Python `3.12.10`, NumPy `2.5.5`, Matplotlib `3.11.2` (`pdf.fonttype = 42`; `scipy` not used)
- **Parallelization and BLAS settings:**
  - `concurrent.futures.ProcessPoolExecutor(max_workers=12)` (`W = max(8, min(12, 16 - 2)) = 12` worker processes).
  - Single-thread BLAS enforced **before importing `numpy`** in every process: `OMP_NUM_THREADS = MKL_NUM_THREADS = OPENBLAS_NUM_THREADS = NUMEXPR_MAX_THREADS = 1`.
  - Shared spectral matrices ($E^a, V_a^{\mathsf T}, O_{ab}^{\mathsf T}, D_{ab}^{\mathsf T}, \sigma_z$) memory-mapped read-only (`mmap_mode="r"`) across workers; parallelized simultaneously across states and `1,000`-point time batches (`36 × 51 = 1,836` batches).
- **Commands and wall times:**

| Step / Stage | Command | Scope | Workers | Wall time |
|---|---|---|---:|---:|
| **Steps 1 & 2** (`s1_select_states_v2.py`) | `python reports/meetings/11_12_2026/eigenstate_scan_v2/scripts/s1_select_states_v2.py` | Step 1 `P0` full-grid reproduction check (`32.18 s`) + Step 2 deterministic selection & checks on `36` eigenstates (`A`, `A′`, `B`) | `12` | `40.93 s` |
| **Step 3** (`s3_dynamics_v2.py`, dev) | `python reports/meetings/11_12_2026/eigenstate_scan_v2/scripts/s3_dynamics_v2.py --sets A --stride 50` | Development check on Set A (`8` states, `1,001` pts on $[0,500]$) | `12` | `18.82 s` (`6.67 s` pool) |
| **Step 4** (`s3_dynamics_v2.py`, full) | `python reports/meetings/11_12_2026/eigenstate_scan_v2/scripts/s3_dynamics_v2.py --sets A,Aprime,B --stride 1` | Full `50,001`-point dynamics across all `36` states (`1,836` batches on $[0,500]$) | `12` | `1,024.70 s` (`969.26 s` pool) |
| **Step 5** (`s4_figures_v2.py`) | `python reports/meetings/11_12_2026/eigenstate_scan_v2/scripts/s4_figures_v2.py` | `36` per-state $2\times 3$ PDFs + `11` grid/waterfall PDFs + `1` 4-panel summary scatter PDF (`48` PDFs total) | `1` | `43.37 s` |

- **Deviations from `eigenstates_PLAN_v2.md`:**
  - **None** in model, state selection, grid, or directory structure: all outputs live strictly inside `reports/meetings/11_12_2026/eigenstate_scan_v2/`, v1 code (`scan_common.py`, `s3_dynamics.py`) was imported cleanly without modifying `eigenstate_scan/` or any slides/reports, and v1 controls were loaded directly from `eigenstate_scan/results/S3_summary.csv`.
  - In addition to the required `fig_Aprime_lambda_grid.pdf` and `fig_A_waterfall.pdf`, we also generated the matching companion grids `fig_Aprime_gamma1_grid.pdf`, `fig_Aprime_minGamma_grid.pdf`, and `fig_Aprime_waterfall.pdf` so Set A′ has complete visual parity with Set A.
  - As permitted in v1 §0, the $2\langle S_j^z\rangle$ heatmaps are drawn at every 10th grid sample (`5,001` columns across $[0, 500]$; `5` columns stride for waterfall heatmaps), while all underlying arrays and metrics use all `50,001` points.

---

## 2. Checks

1. **Reproduction of `P0` against `eigenstate_scan/results/S3_P0.npz` (Step 1):**
   - Checked all `50,001` time points ($Jt = 0, 0.01, \dots, 500.00$):
   - $\max_{t,a<b}|\Delta\Gamma_{ab}(t)| = \mathbf{0.000000 \times 10^{0}} < 10^{-10}$ (exact bit-for-bit agreement; $\max|\Delta\lambda_{\min}| = 0.0$, $\max|\Delta\gamma_1| = 0.0$).
   - Note that fixing the global phase of `A0` in Step 2 (making component `0` real and positive) leaves $\Gamma_{ab}(t) = \bra{\psi_0}U_b^\dagger(t)U_a(t)\ket{\psi_0}$ invariant; `A0` reproduces `peak_negativity = 0.05868802193`, `first_birth_time = 278.6396`, `gamma1_min = -9.687038574` at `Jt = 222.63`, and `min_overlap = 1.066215973e-4` on `01_10` at `Jt = 222.60`.
2. **Eigen-residuals and mutual orthonormality of the 36 selected states (Step 2):**
   - Maximum eigenstate residual $\max_m \|H_E\psi_m - E_m\psi_m\|_2$ across all 36 states: **`5.391724e-15`** (`B3`; requirement: `< 1e-9`).
   - Set A ($8\times 8$ Gram matrix on $E = 7/8$): $\max_{i,j}|\langle A_i|A_j\rangle - \delta_{ij}| = \mathbf{8.881788 \times 10^{-16}} < 10^{-10}$.
   - Set A′ ($8\times 8$ Gram matrix on $E = 11/8$): $\max_{i,j}|\langle B_i|B_j\rangle - \delta_{ij}| = \mathbf{9.437151 \times 10^{-16}} < 10^{-10}$.
   - Full $36\times 36$ Gram matrix across all selected states (`A ∪ A′ ∪ B`): $\max_{p,q}|\langle\psi_p|\psi_q\rangle - \delta_{pq}| = \mathbf{1.555312 \times 10^{-15}} < 10^{-10}$.
   - Inside both 7D complements $Q_\perp$, all 7 eigenvalues of $K = Q_\perp^\dagger S_1^z Q_\perp$ are **strictly non-degenerate** (`K_ties = []` in both Set A and Set A′; minimum eigenvalue spacing `0.043778` in Set A and `0.056885` in Set A′), so no $S_1^x$ tie-breaking was needed. Likewise, `set_B_ties = []` across all degenerate levels in Set B.
   - Maximum canonical master-equation reconstruction residual across all `36 × 50,001 = 1,800,036` state-time samples: **`9.936217e-16`** (`A0`), with **`0` undefined-rate times** (`min|Γ_ab| >= 1.066e-4 > 1e-8` everywhere).
   - State-card verification: `s4_figures_v2.py` programmatically asserted consistency between every state card and `S1_selected_states.csv` (`A0` = Family 1, $\eta = +1$, PMC; `B0` = Family 2, $\eta = -1$, PMC).
3. **Confirmation of shared 50,001-point grid:**
   - **Yes.** Every quantity (`Time`, `overlaps`, `MinOverlap`, `MinOverlapPairIdx`, `BulkReturn`, `FullReturn`, `Mz`, `MinPPT`, `Negativity`, `Concurrence`, `Rates`, `Jzz`, `CanonicalResidual`) for all 36 states was computed and asserted equal to `np.arange(50001) / 100.0` on $Jt \in [0, 500]$, and every figure panel uses `xlim = (0, 500)`.

---

## 3. State selection (`results/S1_selected_states.csv`)

- **Index shifts in §2.3 for Set B:** **`0` changes required.** All 20 target indices $n_i = \operatorname{round}(i \cdot 1023 / 19)$ ($i = 0, \dots, 19$) landed in 20 distinct eigenspaces, and none fell in $k = 475$ ($E = 7/8$, indices `763..770`, bracketed by $n_{14} = 754$ and $n_{15} = 808$) or $k = 540$ ($E = 11/8$, indices `895..902`, bracketed by $n_{16} = 861$ and $n_{17} = 915$).

| `label` | `set` | `n` | `k` | `E` ($J$) | `d_k` | `gap` ($J$) | `S_max` (bits) | `S_mean` (bits) | `⟨S₁ᶻ⟩` / `K_eig` | `⟨S₁₀ᶻ⟩` | `protection_norm` | `selection_rule` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `A0` | `A` | `763` | `475` | `0.875` | `8` | `0.0019900945` | `9.6103e-16` | `0` | `2.1684e-18` (ref) | `0` | `5.4369e-15` | `A0=helix_P0 (Family 1, eta=+1, PMC)` |
| `A1` | `A` | `764` | `475` | `0.875` | `8` | `0.0019900945` | `1.700886` | `1.346765` | `-0.23190812` | `+0.23190812` | `5.4369e-15` | `Q_perp_eigvec_1_of_S1z` |
| `A2` | `A` | `765` | `475` | `0.875` | `8` | `0.0019900945` | `2.088638` | `1.562844` | `-0.13711181` | `+0.13711181` | `5.4369e-15` | `Q_perp_eigvec_2_of_S1z` |
| `A3` | `A` | `766` | `475` | `0.875` | `8` | `0.0019900945` | `2.281965` | `1.738844` | `-0.04377761` | `+0.04377761` | `5.4369e-15` | `Q_perp_eigvec_3_of_S1z` |
| `A4` | `A` | `767` | `475` | `0.875` | `8` | `0.0019900945` | `2.404142` | `1.778030` | `+3.0554e-16` | `+4.4409e-16` | `5.4369e-15` | `Q_perp_eigvec_4_of_S1z` |
| `A5` | `A` | `768` | `475` | `0.875` | `8` | `0.0019900945` | `2.281965` | `1.738844` | `+0.04377761` | `-0.04377761` | `5.4369e-15` | `Q_perp_eigvec_5_of_S1z` |
| `A6` | `A` | `769` | `475` | `0.875` | `8` | `0.0019900945` | `2.088638` | `1.562844` | `+0.13711181` | `-0.13711181` | `5.4369e-15` | `Q_perp_eigvec_6_of_S1z` |
| `A7` | `A` | `770` | `475` | `0.875` | `8` | `0.0019900945` | `1.700886` | `1.346765` | `+0.23190812` | `-0.23190812` | `5.4369e-15` | `Q_perp_eigvec_7_of_S1z` |
| `B0` | `Aprime` | `895` | `540` | `1.375` | `8` | `0.0022619550` | `1.0098e-15` | `2.4585e-16` | `7.7260e-16` (ref) | `5.5511e-17` | `6.9303e-15` | `B0=partner_P2_01 (Family 2, eta=-1, PMC)` |
| `B1` | `Aprime` | `896` | `540` | `1.375` | `8` | `0.0022619550` | `1.733696` | `1.372637` | `-0.22613313` | `+0.22613313` | `6.9303e-15` | `Q_perp_eigvec_1_of_S1z` |
| `B2` | `Aprime` | `897` | `540` | `1.375` | `8` | `0.0022619550` | `2.141611` | `1.598251` | `-0.11918353` | `+0.11918353` | `6.9303e-15` | `Q_perp_eigvec_2_of_S1z` |
| `B3` | `Aprime` | `898` | `540` | `1.375` | `8` | `0.0022619550` | `2.521414` | `1.788223` | `-0.05688503` | `+0.05688503` | `6.9303e-15` | `Q_perp_eigvec_3_of_S1z` |
| `B4` | `Aprime` | `899` | `540` | `1.375` | `8` | `0.0022619550` | `2.789745` | `1.960631` | `-1.4549e-16` | `+4.9960e-16` | `6.9303e-15` | `Q_perp_eigvec_4_of_S1z` |
| `B5` | `Aprime` | `900` | `540` | `1.375` | `8` | `0.0022619550` | `2.521414` | `1.788223` | `+0.05688503` | `-0.05688503` | `6.9303e-15` | `Q_perp_eigvec_5_of_S1z` |
| `B6` | `Aprime` | `901` | `540` | `1.375` | `8` | `0.0022619550` | `2.141611` | `1.598251` | `+0.11918353` | `-0.11918353` | `6.9303e-15` | `Q_perp_eigvec_6_of_S1z` |
| `B7` | `Aprime` | `902` | `540` | `1.375` | `8` | `0.0022619550` | `1.733696` | `1.372637` | `+0.22613313` | `-0.22613313` | `6.9303e-15` | `Q_perp_eigvec_7_of_S1z` |
| `B_00` | `B` | `0` | `0` | `-3.7868258` | `1` | `0.17756074` | `0.725121` | `0.597042` | `-1.8215e-16` | `-2.7756e-16` | `3.4694e-16` | `d=1_unique_eigenvector` |
| `B_01` | `B` | `54` | `45` | `-2.0082544` | `2` | `0.01165593` | `2.063070` | `1.669085` | `-0.12118518` | `+0.12118518` | `7.7071e-16` | `d>=2_lowest_S1z` |
| `B_02` | `B` | `108` | `86` | `-1.5279376` | `1` | `0.00683353` | `3.025447` | `1.998755` | `-1.9082e-16` | `-1.9429e-16` | `3.1919e-16` | `d=1_unique_eigenvector` |
| `B_03` | `B` | `162` | `122` | `-1.2397425` | `4` | `0.00761603` | `2.853413` | `1.877046` | `-0.19682507` | `+0.19682507` | `1.6305e-15` | `d>=2_lowest_S1z` |
| `B_04` | `B` | `215` | `156` | `-0.9896412` | `1` | `0.00947655` | `2.827612` | `2.000376` | `-4.1286e-16` | `-3.3307e-16` | `6.8001e-16` | `d=1_unique_eigenvector` |
| `B_05` | `B` | `269` | `193` | `-0.7428058` | `1` | `0.00013037` | `2.019616` | `1.439655` | `-3.2613e-16` | `0` | `4.1633e-16` | `d=1_unique_eigenvector` |
| `B_06` | `B` | `323` | `225` | `-0.5453168` | `1` | `0.00102137` | `3.284118` | `2.244393` | `-1.7868e-16` | `-5.5511e-17` | `2.7756e-16` | `d=1_unique_eigenvector` |
| `B_07` | `B` | `377` | `257` | `-0.3730309` | `1` | `0.00252380` | `2.048251` | `1.586515` | `+2.9490e-16` | `+2.7756e-16` | `4.9960e-16` | `d=1_unique_eigenvector` |
| `B_08` | `B` | `431` | `289` | `-0.1979284` | `4` | `0.00174180` | `2.242535` | `1.676732` | `-0.12307337` | `+0.12307337` | `2.3272e-15` | `d>=2_lowest_S1z` |
| `B_09` | `B` | `485` | `322` | `-0.0069504` | `2` | `0.00506047` | `2.328667` | `1.731850` | `-0.07361986` | `+0.07361986` | `1.1221e-15` | `d>=2_lowest_S1z` |
| `B_10` | `B` | `538` | `351` | `+0.1271566` | `2` | `0.00316851` | `2.626897` | `1.825607` | `-0.08872854` | `+0.08872854` | `5.0218e-16` | `d>=2_lowest_S1z` |
| `B_11` | `B` | `592` | `384` | `+0.3150015` | `2` | `0.00025024` | `2.880555` | `2.098227` | `-0.09760873` | `+0.09760873` | `1.9481e-15` | `d>=2_lowest_S1z` |
| `B_12` | `B` | `646` | `409` | `+0.4664563` | `4` | `0.00154724` | `2.191209` | `1.684361` | `-0.13682459` | `+0.13682459` | `2.1298e-15` | `d>=2_lowest_S1z` |
| `B_13` | `B` | `700` | `439` | `+0.6215794` | `4` | `0.00784721` | `2.199925` | `1.700671` | `-0.13188479` | `+0.13188479` | `1.7017e-15` | `d>=2_lowest_S1z` |
| `B_14` | `B` | `754` | `471` | `+0.8228667` | `2` | `0.00060025` | `2.184729` | `1.649484` | `-0.09914371` | `+0.09914371` | `1.6099e-15` | `d>=2_lowest_S1z` |
| `B_15` | `B` | `808` | `497` | `+1.0089748` | `4` | `0.00340663` | `2.144359` | `1.620721` | `-0.14318226` | `+0.14318226` | `3.5700e-15` | `d>=2_lowest_S1z` |
| `B_16` | `B` | `861` | `524` | `+1.2223192` | `4` | `0.00181927` | `2.630020` | `1.911481` | `-0.11756858` | `+0.11756858` | `2.9828e-15` | `d>=2_lowest_S1z` |
| `B_17` | `B` | `915` | `548` | `+1.4679816` | `4` | `0.00625599` | `2.593739` | `1.833889` | `-0.12610333` | `+0.12610333` | `4.4193e-15` | `d>=2_lowest_S1z` |
| `B_18` | `B` | `969` | `575` | `+1.7879149` | `1` | `0.00995627` | `1.517921` | `1.272026` | `+2.3072e-16` | `+2.7756e-17` | `2.3592e-16` | `d=1_unique_eigenvector` |
| `B_19` | `B` | `1023` | `604` | `+2.9309756` | `1` | `0.17561398` | `0.369572` | `0.300679` | `+5.4806e-17` | `+2.7756e-17` | `1.3878e-16` | `d=1_unique_eigenvector` |

*(In addition, total longitudinal magnetization $\langle M_z\rangle = \sum_{j=1}^{10}\langle S_j^z\rangle$ vanishes to $\le 1.03\times 10^{-14}$ for every single state; full `S_1..S_9` cut entropies are stored in `results/S1_selected_states.csv`.)*

---

## 4. Dynamics summary (`results/S3_summary.csv`, `50,001` points on $Jt \in [0, 500]$)

| `label` | `set` | `n` | `E` | `d_k` | `S_mean` | `K_eig` | `peak_negativity` | `t_peak` | `peak_concurrence` | `first_birth_time` | `entangled_windows` | `gamma1_min` | `t_gamma1_min` | `min_overlap` | `pair` | `min_FE` | `max_res` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|---:|---:|---:|---|---:|---:|
| `A0` | `A` | `763` | `0.875` | `8` | `0` | `0` | `0.05868802193` | `298.23` | `0.1177306736` | `278.6396` | `[[278.6396, 344.7238]; [477.3746, 490.7473]; [499.3189, 500.0000]]` | `-9.687038574` | `222.63` | `0.0001066216` | `01_10` | `0.108682` | `9.94e-16` |
| `A1` | `A` | `764` | `0.875` | `8` | `1.346765` | `-0.231908` | `0.01903140389` | `303.72` | `0.03809718614` | `144.3355` | `[[144.3355, 173.8326]; [273.5026, 343.8218]]` | `-0.01611337179` | `496.1` | `0.1288475462` | `10_11` | `0.232296` | `6.77e-18` |
| `A2` | `A` | `765` | `0.875` | `8` | `1.562844` | `-0.137112` | `0.01664417414` | `294.05` | `0.03336876133` | `166.5624` | `[[166.5624, 168.9134]; [264.7291, 339.7444]]` | `-0.01818007328` | `391.38` | `0.1152273969` | `10_11` | `0.272099` | `6.25e-18` |
| `A3` | `A` | `766` | `0.875` | `8` | `1.738844` | `-0.043778` | **`0.08244867291`** | `485.21` | `0.1668073427` | `90.0014` | `[[90.0014, 500.0000]]` | `-0.009621151969` | `439.81` | `0.6485476098` | `00_10` | `0.740022` | `3.93e-18` |
| `A4` | `A` | `767` | `0.875` | `8` | `1.778030` | `0` | `2.392343158e-16` | `0` | `0` | `none` | `[]` | `-0.1969501926` | `185.54` | `0.02984900058` | `01_10` | `0.005302` | `4.39e-17` |
| `A5` | `A` | `768` | `0.875` | `8` | `1.738844` | `+0.043778` | **`0.08164375537`** | `485.59` | `0.1636000486` | `90.0915` | `[[90.0915, 500.0000]]` | `-0.009524233292` | `99.23` | `0.6328419409` | `00_10` | `0.740022` | `3.93e-18` |
| `A6` | `A` | `769` | `0.875` | `8` | `1.562844` | `+0.137112` | `0.02328927859` | `500` | `0.046582642` | `480.1215` | `[[480.1215, 500.0000]]` | `-0.4133875393` | `437.56` | `0.007563162357` | `10_11` | `0.272099` | `7.47e-17` |
| `A7` | `A` | `770` | `0.875` | `8` | `1.346765` | `+0.231908` | `0.05650828769` | `340.44` | `0.1160730217` | `265.1787` | `[[265.1787, 393.6955]; [450.4647, 500.0000]]` | `-0.465756686` | `411.06` | `0.007665468429` | `00_10` | `0.232296` | `1.13e-16` |
| `B0` | `Aprime` | `895` | `1.375` | `8` | `0` | `0` | `0.06420936004` | `382.09` | `0.1290627744` | `304.0701` | `[[304.0701, 411.1397]]` | `-0.3330948019` | `84.62` | `0.006444018501` | `01_10` | `0.091200` | `3.63e-17` |
| `B1` | `Aprime` | `896` | `1.375` | `8` | `1.372637` | `-0.226133` | **`0.07328996466`** | `335.95` | `0.1466354798` | `198.5149` | `[[198.5149, 416.9174]; [472.3764, 500.0000]]` | `-0.04035148756` | `457.56` | `0.08627992976` | `01_11` | `0.356883` | `1.11e-17` |
| `B2` | `Aprime` | `897` | `1.375` | `8` | `1.598251` | `-0.119184` | `0.01847891686` | `401.28` | `0.03739137986` | `194.6249` | `[[194.6249, 203.3117]; [327.2876, 351.2117]; [376.6056, 478.7043]]` | `-0.04725520898` | `413.22` | `0.0401278542` | `00_01` | `0.175379` | `1.29e-17` |
| `B3` | `Aprime` | `898` | `1.375` | `8` | `1.788223` | `-0.056885` | `0.04182902695` | `353` | `0.08497158176` | `137.7047` | `[[137.7047, 211.5256]; [291.2140, 416.1506]]` | `-0.008450190469` | `321.9` | `0.3367640483` | `00_10` | `0.528524` | `3.31e-18` |
| `B4` | `Aprime` | `899` | `1.375` | `8` | `1.960631` | `0` | `6.294785215e-17` | `0` | `0` | `none` | `[]` | `-0.6532080851` | `483.59` | `0.005449484007` | `01_10` | `0.005378` | `7.88e-17` |
| `B5` | `Aprime` | `900` | `1.375` | `8` | `1.788223` | `+0.056885` | `0.03891699034` | `353.07` | `0.08307803872` | `134.1499` | `[[134.1499, 219.5219]; [280.0794, 414.7522]]` | `-0.008273387853` | `126.68` | `0.3625422263` | `01_10` | `0.528524` | `3.47e-18` |
| `B6` | `Aprime` | `901` | `1.375` | `8` | `1.598251` | `+0.119184` | `0.02282690398` | `332.39` | `0.04631453916` | `314.1909` | `[[314.1909, 356.0084]; [372.9650, 390.7566]]` | `-0.01189506057` | `499.86` | `0.2250416025` | `10_11` | `0.175379` | `6.38e-18` |
| `B7` | `Aprime` | `902` | `1.375` | `8` | `1.372637` | `+0.226133` | `0.02552420125` | `328.04` | `0.05107447312` | `169.1729` | `[[169.1729, 201.1315]; [284.5676, 349.5774]]` | `-0.01285707482` | `497.55` | `0.1373888628` | `10_11` | `0.356883` | `5.68e-18` |
| `B_00` | `B` | `0` | `-3.78683` | `1` | `0.597042` | `0` | `0.06457364538` | `493.55` | `0.1291850404` | `19.2504` | `[[19.2504, 500.0000]]` | `-0.004147000855` | `58.8` | `0.9764312088` | `01_10` | `0.992020` | `1.95e-18` |
| `B_01` | `B` | `54` | `-2.00825` | `2` | `1.669085` | `-0.121185` | `0.1448655082` | `375.31` | `0.289736688` | `32.8518` | `[[32.8518, 500.0000]]` | `-0.01031524627` | `286.59` | `0.395197281` | `10_11` | `0.573346` | `3.91e-18` |
| `B_02` | `B` | `108` | `-1.52794` | `1` | `1.998755` | `0` | `0.009513386737` | `477.37` | `0.01903165737` | `138.6673` | `9 windows (see CSV)` | `-0.004954048578` | `293.55` | `0.9357313026` | `00_11` | `0.975158` | `1.95e-18` |
| `B_03` | `B` | `162` | `-1.23974` | `4` | `1.877046` | `-0.196825` | `0.08112515348` | `273.13` | `0.1624763064` | `44.8343` | `[[44.8343, 500.0000]]` | `-0.01108724177` | `436.44` | `0.1481892484` | `10_11` | `0.503009` | `6.25e-18` |
| `B_04` | `B` | `215` | `-0.98964` | `1` | `2.000376` | `0` | **`0.2792480005`** | `500` | `0.5584968866` | `59.9158` | `[[59.9158, 500.0000]]` | `-0.01762934949` | `92.54` | `0.5688840075` | `00_11` | `0.876323` | `6.07e-18` |
| `B_05` | `B` | `269` | `-0.74281` | `1` | `1.439655` | `0` | **`0.2190499003`** | `475.26` | `0.438100248` | `24.6837` | `[[24.6837, 41.3006]; [52.7173, 500.0000]]` | `-0.01569520197` | `138.34` | `0.8310330674` | `00_11` | `0.937484` | `5.64e-18` |
| `B_06` | `B` | `323` | `-0.54532` | `1` | `2.244393` | `0` | `0.1183114755` | `484.55` | `0.2366229703` | `90.5674` | `[[90.5674, 193.6732]; [209.0762, 500.0000]]` | `-0.01465983073` | `464.2` | `0.5271700945` | `00_11` | `0.869458` | `4.77e-18` |
| `B_07` | `B` | `377` | `-0.37303` | `1` | `1.586515` | `0` | **`0.2112117591`** | `490.14` | `0.4224235627` | `30.4918` | `[[30.4918, 52.8126]; [64.0884, 500.0000]]` | `-0.01390301076` | `124.59` | `0.8232105241` | `00_11` | `0.933625` | `4.77e-18` |
| `B_08` | `B` | `431` | `-0.19793` | `4` | `1.676732` | `-0.123073` | `0.04975639146` | `392.06` | `0.09971175129` | `100.0374` | `[[100.0374, 500.0000]]` | `-0.007043254594` | `373.94` | `0.5796302098` | `00_01` | `0.661626` | `3.13e-18` |
| `B_09` | `B` | `485` | `-0.00695` | `2` | `1.731850` | `-0.073620` | `0.01155149416` | `419.48` | `0.02310345969` | `39.6621` | `4 windows (see CSV)` | `-0.009141214432` | `389.8` | `0.6238395638` | `10_11` | `0.681830` | `3.47e-18` |
| `B_10` | `B` | `538` | `+0.12716` | `2` | `1.825607` | `-0.088729` | `0.08645778154` | `406.21` | `0.1729637608` | `34.1227` | `[[34.1227, 56.6633]; [69.0280, 500.0000]]` | `-0.01007199541` | `193.7` | `0.6864272779` | `10_11` | `0.718686` | `5.21e-18` |
| `B_11` | `B` | `592` | `+0.31500` | `2` | `2.098227` | `-0.097609` | `0.0946026031` | `465.21` | `0.1902397621` | `34.6101` | `[[34.6101, 48.1565]; [83.5721, 500.0000]]` | `-0.01789389304` | `97.08` | `0.5273755774` | `00_11` | `0.676556` | `6.08e-18` |
| `B_12` | `B` | `646` | `+0.46646` | `4` | `1.684361` | `-0.136825` | `0.07483043992` | `430.4` | `0.1513887718` | `35.1739` | `[[35.1739, 74.0115]; [76.2786, 500.0000]]` | `-0.008200150678` | `259.47` | `0.5561049193` | `00_01` | `0.654680` | `3.69e-18` |
| `B_13` | `B` | `700` | `+0.62158` | `4` | `1.700671` | `-0.131885` | `0.07236694467` | `408.09` | `0.1454857491` | `39.1345` | `[[39.1345, 76.9022]; [83.6004, 500.0000]]` | `-0.007563616176` | `218.86` | `0.5821316818` | `10_11` | `0.662189` | `3.47e-18` |
| `B_14` | `B` | `754` | `+0.82287` | `2` | `1.649484` | `-0.099144` | `0.06359008281` | `423.86` | `0.1278789698` | `39.8262` | `[[39.8262, 67.4540]; [85.7421, 500.0000]]` | `-0.009202224488` | `235.83` | `0.5918187467` | `10_11` | `0.674716` | `3.54e-18` |
| `B_15` | `B` | `808` | `+1.00897` | `4` | `1.620721` | `-0.143182` | `0.08401757739` | `350.91` | `0.1681504607` | `45.9204` | `[[45.9204, 51.7273]; [86.6775, 442.3062]; [446.0340, 500.0000]]` | `-0.01414569626` | `452.67` | `0.1548251139` | `10_11` | `0.484987` | `5.55e-18` |
| `B_16` | `B` | `861` | `+1.22232` | `4` | `1.911481` | `-0.117569` | `0.004841083135` | `57.55` | `0.01006454879` | `48.2234` | `4 windows (see CSV)` | `-0.01153678787` | `356.81` | `0.3823068724` | `10_11` | `0.546475` | `3.58e-18` |
| `B_17` | `B` | `915` | `+1.46798` | `4` | `1.833889` | `-0.126103` | `0.005629043542` | `58.48` | `0.01165908593` | `49.5917` | `[[49.5917, 68.8809]; [158.9177, 185.7407]]` | `-0.01313966553` | `133.46` | `0.3070486098` | `00_10` | `0.520797` | `4.34e-18` |
| `B_18` | `B` | `969` | `+1.78791` | `1` | `1.272026` | `0` | `0.0002011848926` | `372.66` | `0.0004023833069` | `371.8566` | `[[371.8566, 373.6162]]` | `-0.005093359184` | `406.8` | `0.9598694005` | `00_11` | `0.983631` | `2.82e-18` |
| `B_19` | `B` | `1023` | `+2.93098` | `1` | `0.300679` | `0` | `2.783149293e-16` | `0` | `0` | `none` | `[]` | `-0.004565449972` | `447.4` | `0.9850093695` | `00_11` | `0.993421` | `1.95e-18` |

*(Full untruncated `entangled_windows`, `gamma3_max`, `protection_norm`, `overlap_with_helix`, `S_max`, and `n_times_rates_undefined` (= `0` for all 36 states) are in `results/S3_summary.csv`.)*

---

## 5. Answers to the scientific questions

### (a) Set A: the 8 states of the helix level $E = 7/8$
- **How many entangle:** **`7 / 8` states** (`A0, A1, A2, A3, A5, A6, A7`) entangle the probes ($\mathcal N_{\max} > 10^{-8}$); only the central $K = 0$ complement state **`A4` (`S_mean = 1.778 bits`) stays separable** (`N_max = 2.39e-16`, `birth = none`).
- **Comparison of $\mathcal N_{\max}$ and birth times with the helix `A0` (`N_max = 0.058688`, birth `278.6396`):**
  - Two highly entangled complement states—**`A3` ($K = -0.04378$, `S_mean = 1.739 bits`) and `A5` ($K = +0.04378$, `S_mean = 1.739 bits`)—beat the product helix in both strength and speed**, reaching **`N_max = 0.082449` and `0.081644`** (`+40.5%` and `+39.1%` above `A0`) with continuous entanglement from **`Jt = 90.0014` and `90.0915` all the way to `500.0000`** (`3.1x` earlier birth than `A0`, because small $|K| = 0.0438$ keeps `min|Γ| >= 0.633` and `min F_E = 0.740`).
  - `A1, A2, A7` also give earlier births than `A0` (`144.3355`, `166.5624`, `265.1787`) with $\mathcal N_{\max} \in \{0.01903, 0.01664, 0.05651\}$, while `A6` turns on late (`480.1215`, `N_max = 0.02329`).
- **Comparison of $\gamma_1$:** **None** of `A1..A7` exhibits the helix's `-9.6870 J` spike! Their minimum canonical rates span **`-0.4658 J` (`A7`) to `-0.00952 J` (`A5`)**—in fact, the two strongest entanglers `A3` and `A5` have the *smallest* negative rates in the entire level (`|\gamma_{1,\min}| < 0.0097 J`).

### (b) Set A′: the 8 states of the partner level $E = 11/8$
- **How many entangle:** **`7 / 8` states** (`B0, B1, B2, B3, B5, B6, B7`) entangle the probes, mirroring Set A; again, **only the $K = 0$ complement state `B4` (`S_mean = 1.961 bits`) fails to entangle** (`N_max = 6.29e-17`, `birth = none`).
- **Comparison with `B0 = P2_01` (`N_max = 0.064209`, birth `304.0701`, `gamma1_min = -0.3331 J`):**
  - Entangled complement state **`B1` ($K = -0.22613$, `S_mean = 1.373 bits`) exceeds `B0`**, reaching **`N_max = 0.073290`** (`+14.1%` above `B0`, `+24.9%` above `A0`) with earlier birth at **`Jt = 198.5149`**.
  - Five of the six entangling complement states (`B1, B2, B3, B5, B7`) have **earlier** births (`134.15` to `198.51`) than `B0` (`304.07`), while `B6` starts at `314.19`.
  - Ironically, **the single non-entangling state `B4` has the most negative canonical rate in Set A′ (`gamma1_min = -0.6532 J` at `Jt = 483.59`)**, whereas all six entangling complement states have tiny negative rates (`-0.0473 J` to `-0.00827 J`).

### (c) Set B: the 20 eigenstates across the full spectrum (`B_00` to `B_19`)
- **How many entangle:** **`19 / 20` states (`95.0%`)** entangle the probes on $Jt \in [0, 500]$, from the ground state `B_00` ($E = -3.7868\,J$, birth `Jt = 19.2504`, `N_max = 0.06457`) up through `B_18` ($E = +1.7879\,J$, birth `371.8566`, `N_max = 2.01e-4`). Only the highest-energy state `B_19` ($n = 1023, E = +2.9310\,J$) stays separable (`N_max = 2.78e-16`).
- **Quantitative trends (`fig_summary_scatter.pdf`, `fig_B_waterfall.pdf`):**
  - **With energy $E$:** Peak negativity is highest in the lower-middle bulk band $E \in [-1.0, -0.3]\,J$ (`B_04`: **`0.27925`**—`4.76x` larger than the helix!; `B_05`: **`0.21905`**; `B_07`: **`0.21121`**) and tapers off near the upper spectral edge $E > 1.2\,J$ (overall linear Pearson $r(E, \mathcal N_{\max}) = -0.4129$).
  - **With bulk entanglement $S_{\mathrm{mean}}$:** Weakly *positive* rather than negative ($r(S_{\mathrm{mean}}, \mathcal N_{\max}) = +0.2229$ in Set B): the strongest probe entanglers in the entire study (`B_04`, `B_05`, `B_07`, `B_01`, `B_06`) are **heavily volume-law entangled bulk states** with $S_{\mathrm{mean}} \in [1.44, 2.24]\text{ bits}$, whereas `B_19` has the *smallest* bulk entropy in Set B (`0.301 bits`) and does not entangle on $[0, 500]$.
  - **With degeneracy $d_k$:** Peak probe negativity **decreases** with degeneracy ($r(d_k, \mathcal N_{\max}) = -0.3298$ in Set B):
    - $d_k = 1$ (`8` states in Set B): **mean $\mathcal N_{\max} = 0.1128$**, median `0.0914`, max **`0.2792`** (`B_04`).
    - $d_k = 2$ (`5` states in Set B): **mean $\mathcal N_{\max} = 0.0802$**, median `0.0865`, max `0.1449` (`B_01`).
    - $d_k = 4$ (`7` states in Set B): **mean $\mathcal N_{\max} = 0.0532$**, median `0.0724`, max `0.0840` (`B_15`).
    - $d_k = 8$ (`16` states in Sets A + A′): **mean $\mathcal N_{\max} = 0.0390$**, median `0.0322`, max `0.0824` (`A3`).
  - **With `protection_norm` $\|P_k(S_1^z + S_{10}^z)P_k\|_F$:** **Zero variation across the entire spectrum**—every single one of the `605` eigenspaces of $H_E$ satisfies $\|P_k(S_1^z + S_{10}^z)P_k\|_F \le 7.156\times 10^{-15}$ (`0` to machine precision!).

### (d) Main conclusion (separating observation from interpretation)

- **Direct empirical observations (`fig_summary_scatter.pdf`):**
  1. **Eigenstates vs non-eigenstate controls:** **`33 / 36` (`91.7%`)** tested bulk eigenstates (`7/8` in Set A, `7/8` in Set A′, `19/20` in Set B) entangle the edge probes on $Jt \in [0, 500]$, whereas **`0 / 3`** non-eigenstate product controls (`RandomProduct`, `PolarizedZ`, `NeelZ`) entangle (`N_max <= 2.51e-16`).
  2. **Not strictly sufficient on a finite window:** Three exact eigenstates (`A4`, `B4`, `B_19`) yield zero negativity on $[0, 500]$.
  3. **Bulk product structure ($S = 0$) is neither necessary nor special:** All three controls have $S_{\mathrm{mean}} = 0$ and fail (`panel b`), while `31` entangled eigenstates ($S_{\mathrm{mean}}$ up to `2.244 bits`) entangle the probes—and non-product eigenstates such as `B_04` (`0.2792`, $d=1, S_{\mathrm{mean}}=2.000$) and `A3` (`0.0824`, $d=8, S_{\mathrm{mean}}=1.739$) outperform both product helices `A0` (`0.0587`) and `B0` (`0.0642`).
  4. **Degeneracy is not required—non-degenerate ($d=1$) eigenstates entangle best (`panel c`):** $d=1$ eigenstates achieve the highest average and peak negativity (`mean 0.1128`, `max 0.2792`) with almost reversible overlaps (`min F_E` up to `0.992`) and tiny canonical rates (`|\gamma_{1,\min}| <= 0.018 J`).
  5. **Subspace protection $P_k(S_1^z + S_{10}^z)P_k = 0$ is universal across all eigenstates of $H_E$ (`panel d`):** Every eigenspace $k \in \{0,\dots,604\}$ has `protection_norm <= 7.16e-15`.

- **Physical interpretation:**
  - **Why being an eigenstate is the primary mechanism:** Preparing $\ket{\psi_0}$ in a single eigenspace of $H_E$ eliminates multi-eigenspace phase cancellation and cross-level dephasing. Non-eigenstate controls populate dozens to hundreds of $H_E$ levels whose opposite-sign mediated Ising couplings cancel while single-flip overlaps $\Gamma_{00,01}, \Gamma_{00,10}$ decay irreversibly before an entangling phase can accumulate. (By continuity of $\lambda_{\min}(t)$, exact eigenstate purity is not mathematically necessary—sufficiently small perturbations around an entangling eigenstate still entangle—but **spectral concentration in a single eigenspace** is the decisive physical divide.)
  - **Why $d = 1$ outperforms $d > 1$, and why `A4, B4, B_19` are exceptions:**
    - On a $d = 1$ eigenstate, $P_k S_1^z P_k = P_k S_{10}^z P_k = 0$ individually (verified in §3: $|\langle S_{1,10}^z\rangle| < 5\times 10^{-16}$ for every $d=1$ row!), so **all four** branches $H_a$ have **zero first-order $O(g)$ energy shift**; overlaps stay near `1` (`min|Γ| ~ 0.53–0.99`) while second-order virtual ZZ coupling builds entanglement cleanly. Only at the extreme spectral edge (`B_19`, $n=1023$) is the virtual ZZ phase too slow (`max|χ| = 0.00596 rad` on $[0,500]$) to clear the tiny $O(g^2/\Delta_{\mathrm{gap}}^2)$ leakage floor before $Jt = 500$.
    - On a $d \ge 2$ eigenspace, $P_k(S_1^z + S_{10}^z)P_k = 0$ still protects branches `00, 11`, **but** $P_k S_1^z P_k = -P_k S_{10}^z P_k \ne 0$ splits branches `01, 10` at $O(g)$. Modes localized on a single small $|K|$ eigenvalue (`A3, A5` with $|K|=0.0438$) experience minimal `01, 10` dephasing and entangle strongly; the unique $K = 0$ complement states (`A4`, `B4`) spread across opposite-sign $\pm\mu$ eigenvalues of $P_k S_1^z P_k$ (`min F_E = 0.0053`), dephasing single-flip coherences without the constructive revival enjoyed by `A0` and `B0`.

---

## 6. Surprises and open issues

1. **Exact universal symmetry behind $P_k(S_1^z + S_{10}^z)P_k = 0$ across all `605` eigenspaces:** Combining spatial reflection $\mathcal R: j \leftrightarrow 11 - j$, global bit-flip $\mathcal X = \prod_{j=1}^{10}\sigma_j^x$, and global $z$-rotation $U_z(\pi/3) = e^{-i\frac{\pi}{3}\sum_j S_j^z}$ defines a unitary involution $\mathcal S = U_z(\pi/3)\mathcal X\mathcal R$ that **commutes exactly with $H_E$** (interchanging $\frac{J}{2}S_1^x \leftrightarrow \frac{J}{2}(\cos\frac{\pi}{3}S_{10}^x + \sin\frac{\pi}{3}S_{10}^y)$) while **anticommuting** with $S_1^z + S_{10}^z$: $\mathcal S(S_1^z + S_{10}^z)\mathcal S^{-1} = -(S_1^z + S_{10}^z)$ (and similarly with $S_1^z$ and $S_{10}^z$ swapped up to sign on $d=1$ states!). Because every degenerate multiplet of $H_E$ carries definite $\mathcal S$-parity, $P_k(S_1^z + S_{10}^z)P_k = 0$ holds identically across the **entire spectrum**, not merely on the two $d = 8$ phantom levels!
2. **Entangled bulk eigenstates beat the product helix by nearly $5\times$ (`B_04`: $\mathcal N_{\max} = 0.2792$ vs `A0`: $0.0587$):** Even inside the $E = 7/8$ helix manifold itself, entangled states `A3` and `A5` ($S_{\mathrm{mean}} = 1.739\text{ bits}$) produce `40%` more probe negativity and entangle $3\times$ earlier than `A0`. Thus the helix entangled in the original comparison **only because it was the sole eigenstate tested**, not because its zero bulk entropy ($S = 0$) or helical texture gave it an advantage.
3. **Symmetric $K = 0$ dark states (`A4` and `B4`) inside both $d = 8$ levels:** Both $E = 7/8$ and $E = 11/8$ possess a unique orthogonal complement mode with $K = 0$ (`A4` and `B4`) that completely suppresses probe entanglement on $[0, 500]$ while generating substantial negative canonical rates (`-0.197 J` and `-0.653 J`).
4. **Open question — breaking $\mathcal S$ symmetry:** If asymmetric boundary field magnitudes ($h_1 \ne h_{10}$) or unequal couplings ($g_A \ne g_B$) break $[\mathcal S, H_E] = 0$, $P_k(S_1^z + S_{10}^z)P_k$ becomes nonzero on $d \ge 2$ levels and $\langle S_1^z\rangle, \langle S_{10}^z\rangle \ne 0$ on $d = 1$ levels; testing how robust $d = 1$ vs $d = 8$ entanglement is to $h_1 \ne h_{10}$ is a natural next step.

---

## 7. File manifest

Every file below resides inside `reports/meetings/11_12_2026/eigenstate_scan_v2/` (`95` files total):

- `RESULTS.md` — This full Plan v2 report.
- `scripts/v2_common.py` — Single-thread BLAS setup, clean imports from `eigenstate_scan/scripts/`, phase-fixing and $S_1^x$ helpers.
- `scripts/s1_select_states_v2.py` — Step 1 `P0` reproduction check (`max|ΔΓ| = 0.0`) and Step 2 selection/verification of all 36 states.
- `scripts/s3_dynamics_v2.py` — Step 3/4 parallel spectral dynamics across all 36 states (`12` workers, `50,001` points).
- `scripts/s4_figures_v2.py` — Step 5 vector PDF generator (`pdf.fonttype = 42`) with programmatic state-card consistency checks.
- `results/S1_selected_states.csv` — Complete metadata, `S_1..S_9`, `S_max`, `S_mean`, `K_eigenvalue`, `protection_norm`, and selection rules for all 36 states.
- `results/S1_selected_states.npz` — Phase-fixed normalized $1024$-component state vectors for `A0..A7`, `B0..B7`, `B_00..B_19`.
- `results/S1_selection_metadata.json` — `P0` check metrics, Gram-matrix errors, $K$ spectra, Set B index-selection log, and all-eigenspace protection check.
- `results/S3_summary.csv` — Full 36-state dynamics summary with all v1 + v2 columns (`n_index, d_k, gap, S_mean, K_eigenvalue, protection_norm`).
- `results/S3_timing_A_Aprime_B.json` — Wall-time and worker record for the 36-state `50,001`-point run.
- `results/S4_v2_figure_metadata.json` — Figure generation record and per-state magnetization maxima.
- `results/S3_A0.npz` … `results/S3_A7.npz` (`8` files: `S3_A0.npz`, `S3_A1.npz`, `S3_A2.npz`, `S3_A3.npz`, `S3_A4.npz`, `S3_A5.npz`, `S3_A6.npz`, `S3_A7.npz`) — Full `50,001`-point archives for Set A ($E=7/8$).
- `results/S3_B0.npz` … `results/S3_B7.npz` (`8` files: `S3_B0.npz`, `S3_B1.npz`, `S3_B2.npz`, `S3_B3.npz`, `S3_B4.npz`, `S3_B5.npz`, `S3_B6.npz`, `S3_B7.npz`) — Full `50,001`-point archives for Set A′ ($E=11/8$).
- `results/S3_B_00.npz` … `results/S3_B_19.npz` (`20` files: `S3_B_00.npz` through `S3_B_19.npz`) — Full `50,001`-point archives for Set B across the spectrum.
- `figures/fig_state_A0.pdf` … `figures/fig_state_A7.pdf` (`8` files: `fig_state_A0.pdf` through `fig_state_A7.pdf`) — $2\times 3$ state dynamics PDFs for Set A on $[0,500]$.
- `figures/fig_state_B0.pdf` … `figures/fig_state_B7.pdf` (`8` files: `fig_state_B0.pdf` through `fig_state_B7.pdf`) — $2\times 3$ state dynamics PDFs for Set A′ on $[0,500]$.
- `figures/fig_state_B_00.pdf` … `figures/fig_state_B_19.pdf` (`20` files: `fig_state_B_00.pdf` through `fig_state_B_19.pdf`) — $2\times 3$ state dynamics PDFs for Set B on $[0,500]$.
- `figures/fig_A_lambda_grid.pdf` — $2\times 4$ small-multiples grid of $\lambda_{\min}(t)$ for Set A (`A0` highlighted).
- `figures/fig_A_gamma1_grid.pdf` — $2\times 4$ small-multiples grid of $\gamma_1(t)/J$ for Set A.
- `figures/fig_A_minGamma_grid.pdf` — $2\times 4$ small-multiples grid of $\min_{a<b}|\Gamma_{ab}(t)|$ (log scale) for Set A.
- `figures/fig_A_waterfall.pdf` — Diverging (`0`-centred) waterfall heat map of $\lambda_{\min}(t)$ for Set A.
- `figures/fig_Aprime_lambda_grid.pdf` — $2\times 4$ small-multiples grid of $\lambda_{\min}(t)$ for Set A′ (`B0` highlighted).
- `figures/fig_Aprime_gamma1_grid.pdf` — $2\times 4$ small-multiples grid of $\gamma_1(t)/J$ for Set A′.
- `figures/fig_Aprime_minGamma_grid.pdf` — $2\times 4$ small-multiples grid of $\min_{a<b}|\Gamma_{ab}(t)|$ (log scale) for Set A′.
- `figures/fig_Aprime_waterfall.pdf` — Diverging (`0`-centred) waterfall heat map of $\lambda_{\min}(t)$ for Set A′.
- `figures/fig_B_lambda_grid.pdf` — $4\times 5$ small-multiples grid of $\lambda_{\min}(t)$ for Set B sorted by energy $E$.
- `figures/fig_B_gamma1_grid.pdf` — $4\times 5$ small-multiples grid of $\gamma_1(t)/J$ for Set B sorted by energy $E$.
- `figures/fig_B_waterfall.pdf` — Diverging (`0`-centred) waterfall heat map of $\lambda_{\min}(t)$ across all 20 Set B states.
- `figures/fig_summary_scatter.pdf` — 4-panel summary scatter of $\mathcal N_{\max}$ vs $E/J$, $S_{\mathrm{mean}}$, $d_k$, and `protection_norm` across all 36 eigenstates + 3 controls.
