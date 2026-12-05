# Product Eigenstates of the $N = 10$ XXZ Bulk Compared with the Helix: Results

## 1. Environment and runs

- **Operating system:** Windows 64-bit, PowerShell 5.1 (`16` logical CPU cores)
- **Software versions:**
  - Python `3.12.10`
  - NumPy `2.5.5` (`numpy.linalg.eigh`, `svd`; `scipy` not used)
  - Matplotlib `3.11.2` (`pdf.fonttype = 42`, vector PDF text)
- **Parallelization and BLAS configuration:**
  - Worker pool: `concurrent.futures.ProcessPoolExecutor(max_workers=12)` (`W = max(8, min(12, 16 - 2)) = 12` worker processes).
  - BLAS / OpenMP threads per worker set **before importing `numpy`**: `OMP_NUM_THREADS = MKL_NUM_THREADS = OPENBLAS_NUM_THREADS = NUMEXPR_MAX_THREADS = 1`.
  - Shared spectral matrices ($E^a, V_a^{\mathsf T}, O_{ab}^{\mathsf T}, D_{ab}^{\mathsf T}, \sigma_z$) are memory-mapped read-only across workers (`mmap_mode="r"`) so no full time-evolved kets are stored in RAM.
- **Commands and wall times per stage:**

| Stage | Command | Scope / Grid | Workers | Wall time |
|---|---|---|---:|---:|
| **S1** (`s1_eigenspaces.py`) | `python reports/meetings/11_12_2026/eigenstate_scan/scripts/s1_eigenspaces.py` | Full $1024\times 1024$ $H_E$ diagonalization (`605` eigenspaces) + parallel $S_1\dots S_9$ entropy scan | `12` | `4.51 s` |
| **S2 — $E=7/8$ (`P1`)** (`s2_product_search.py`) | `python reports/meetings/11_12_2026/eigenstate_scan/scripts/s2_product_search.py --mode helix` | `96` analytic seeds + `1,000` random starts (Batch 1) + `2,000` random starts (Batch 2) on $E=7/8$ ($k=475, d=8$) | `12` | `12.52 s` (`9.24 s` ALS) |
| **S3 dev check** (`s3_dynamics.py`) | `python reports/meetings/11_12_2026/eigenstate_scan/scripts/s3_dynamics.py --sets P0,C,P1 --stride 50` | Development verification on `[0, 500]` (`1,001` pts, $\Delta Jt = 0.5$) | `12` | `73.10 s` (pre-mmap) |
| **S3 — `P0 + C + P1`** (`s3_dynamics.py`) | `python reports/meetings/11_12_2026/eigenstate_scan/scripts/s3_dynamics.py --sets P0,C,P1 --stride 1` | `4` states (`P0` + `3` controls; `P1` empty), `204` batches, full `50,001`-pt grid $[0,500]$ | `12` | `141.42 s` (`112.51 s` pool) |
| **S2 — All eigenspaces (`P2`)** (`s2_product_search.py`) | `python reports/meetings/11_12_2026/eigenstate_scan/scripts/s2_product_search.py --mode all` | All `324` $d_k=1$ eigenstates + `280` other $d_k\ge 2$ eigenspaces (`200` random starts each = `56,000` starts + analytic seeds) | `12` | `225.70 s` (`214.09 s` other spaces) |
| **S3 — `P2`** (`s3_dynamics.py`) | `python reports/meetings/11_12_2026/eigenstate_scan/scripts/s3_dynamics.py --sets P2 --stride 1` | `P2_01` ($E = 11/8$), `51` batches, full `50,001`-pt grid $[0,500]$ | `12` | `50.07 s` (`33.95 s` pool) |
| **S4 — Figures** (`s4_figures.py`) | `python reports/meetings/11_12_2026/eigenstate_scan/scripts/s4_figures.py` | `5` per-state $2\times 3$ PDFs + `4` comparison/histogram PDFs | `1` | `6.33 s` |

- **Deviations / notes relative to `eigenstates_PLAN.md`:**
  1. **Output folder placement (explicit user instruction override):** Per the user's explicit instruction (*"remember all the working files must be placed in the same folder as the instructions .md file"*), all scripts, CSV/NPZ results, PDF figures, and `RESULTS.md` were placed in `reports/meetings/11_12_2026/eigenstate_scan/` instead of `bulk_state_comparison/eigenstate_scan/`. Nothing in `bulk_state_comparison/` or `reports/meetings/04_12_2026/` was modified.
  2. **Empty `P1` branch (handled per Rule line 16):** The $E = 7/8$ eigenspace ($k = 475, d = 8$) contains **no** zero-entropy product eigenstates other than `P0` itself (`P1` is empty). Per Rule line 16 (*"for example, there are no product states other than the helix... Record the finding in RESULTS.md and continue with the remaining steps"*), no tuning or threshold relaxation was applied, and the full scan continued across all remaining `604` eigenspaces, discovering the unique second product eigenstate `P2_01` at $E = 11/8$.
  3. **Magnetization heatmap drawing downsample (§0 rule):** All `Mz_1..Mz_10` values were computed and saved on the full `50,001`-point grid ($Jt \in [0, 500]$); for PDF rendering only, the $2\langle S_j^z\rangle$ heatmap draws every 10th time sample (`5,001` columns, $\Delta Jt = 0.10$) across the full $Jt \in [0, 500]$ window, as noted in every figure caption. On $[0, 500]$ every evaluated state exceeds $\max_{j,t}|2\langle S_j^z\rangle| = 0.05$ (`0.1811` for `P0`, `0.1782` for `P2_01`, `0.9176–1.0000` for controls), so the single $\pm 1$ colour scale suffices without an expanded sub-scale.

---

## 2. Checks

### 2.1 Stage S1 checks
- Hermiticity of $H_E$: $\max_{i,j}|(H_E - H_E^\dagger)_{ij}| = 0.0$.
- Helix eigenstate residual: $\|H_E\psi_{\mathrm{helix}} - \tfrac{7}{8}\psi_{\mathrm{helix}}\|_2 = 3.227589 \times 10^{-16} < 10^{-9}$.
- Helix eigenspace ($k = 475$, $E_{475} = 0.875000000000\,J$): dimension **$d_{475} = 8$**, distance to nearest other level **`gap_to_next_level = 1.990094479019e-03 J`** (matches archived `1.99e-3`).
- Subspace projection norm: $\|Q_{475}^\dagger \psi_{\mathrm{helix}}\|_2 = 1.000000000000000$.
- Helix maximum bond-cut entanglement entropy: **$S_{\max}(\psi_{\mathrm{helix}}) = 9.610280 \times 10^{-16}\text{ bits} < 10^{-10}$**.
- Exact associative check on magnetization bilinear form $\frac{1}{4}\sum_a 2 x_a^\dagger (V_a^\dagger S_j^z V_a) x_a$ vs $\frac{1}{4}\sum_a |V_a x_a|^2 \sigma_z$: max abs difference $1.700029 \times 10^{-16}$.

### 2.2 Helix and control reproduction against archived CSVs (`bulk_state_comparison/N10_results/*.csv`)

| State (`archived_name`) | Checked pts | $\max|\Delta\Gamma|$ (every 100th) | $\max|\Delta\Gamma|$ (all `50,001`) | $\max|\Delta F_E|$ | $\max|\Delta F_{ABE}|$ | $\max|\Delta\lambda_{\min}|$ | $\max|\Delta\gamma_1|$ | $\max|\Delta J_{zz}|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `P0` (`Helix`) | `50,001` | `1.010559e-13` | `1.198411e-13` | `4.665712e-14` | `4.930778e-14` | `2.519859e-14` | `2.045148e-09` | `5.498380e-14` |
| `C_RandomProduct` (`RandomProduct`) | `50,001` | `5.923258e-14` | `6.271402e-14` | `1.243450e-14` | `1.232348e-14` | `7.532169e-15` | `2.625344e-12` | `9.766077e-13` |
| `C_PolarizedZ` (`PolarizedZ`) | `50,001` | `9.972815e-14` | `1.064128e-13` | `1.931788e-14` | `1.953993e-14` | `9.242607e-15` | `2.305822e-12` | `1.488532e-13` |
| `C_NeelZ` (`NeelZ`) | `50,001` | `1.133044e-13` | `1.324829e-13` | `3.656103e-14` | `3.138462e-14` | `1.326890e-14` | `2.512227e-14` | `7.186959e-15` |

All four archived benchmarks for `P0` are reproduced cleanly:
- Peak negativity: **`0.05868802193`** at $Jt = 298.23$ (archived: `0.058688`).
- Lowest canonical rate: **`-9.687038574 J`** at $Jt = 222.63$ (archived: `-9.6870 J` near `222.6`).
- Minimum Schur overlap: **`1.066215973e-04`** on pair **`01_10`** at $Jt = 222.60$ (archived: `1.07e-4` at `222.60` on `(01, 10)`).
- First entanglement birth (spectral bisection): **`Jt = 278.6396`** (archived: `278.6396`).

### 2.3 Canonical-form residuals
Maximum entrywise difference $\max_{t,a,b}\bigl|\frac{1}{4}\dot\Gamma_{ab}(t) - \bigl(-i[H_{\mathrm{eff}}(t),\rho(t)] + \mathcal D_t[\rho(t)]\bigr)_{ab}\bigr|$ across all `50,001` points (`0` undefined-rate points for every state):
- `P0`: `9.936217e-16`
- `P2_01`: `3.542708e-17`
- `C_NeelZ`: `9.102134e-18`
- `C_PolarizedZ`: `8.093380e-17`
- `C_RandomProduct`: `4.237622e-17`

### 2.4 Shared 50,001-point grid verification
**Yes.** Every time-dependent quantity (`ReGamma_ab`, `ImGamma_ab`, `MinOverlap`, `MinOverlapPair`, `BulkReturn`, `FullReturn`, `Mz_1..Mz_10`, `MinPPT`, `Negativity`, `Concurrence`, `Rate1Active..Rate3Active`, `Jzz`, `CanonicalResidual`) for every evaluated state is computed and stored on the identical `50,001`-point grid $Jt = 0, 0.01, 0.02, \dots, 500.00$, and every figure panel spans $Jt \in [0, 500]$.

---

## 3. Entanglement-entropy scan

### 3.1 Number of eigenspaces by dimension
Grouping consecutive eigenvalues of $H_E$ within $10^{-8}\max(1, |E|)$ yields **`605` eigenspaces** across the $2^{10} = 1,024$ bulk levels:

| Eigenspace dimension $d_k$ | Number of eigenspaces | Total eigenstates ($d_k \times \text{count}$) | Product eigenstates found ($S_{\max} < 10^{-10}$) |
|---:|---:|---:|---:|
| `1` | `324` | `324` | `0` |
| `2` | `216` | `432` | `0` |
| `4` | `63` | `252` | `0` |
| `8` | `2` (`k=475` at $E=7/8$; `k=540` at $E=11/8$) | `16` | **`2`** (`1` in $E=7/8$, `1` in $E=11/8$) |
| **Total** | **`605`** | **`1,024`** | **`2`** |

### 3.2 Number of product eigenstates found
- **In the helix eigenspace $E = 7/8$ ($k = 475, d = 8$):** **`1` total** — `P0` (the reference helix itself). Thus **`0` additional product states exist in `P1`**.
- **In all other eigenspaces (`P2`):** **`1` total** — `P2_01`, located in the only other $d = 8$ eigenspace ($k = 540$, $E = 11/8 = 1.375\,J$, nearest-level gap `2.261955e-03 J`).
  - Across all `279` remaining degenerate eigenspaces ($k \notin \{475, 540\}$), `200` Haar-random ALS starts per eigenspace (`55,800` starts total) reached a maximum subspace fidelity of only `0.740740` (second highest: `0.720317`; third: `0.475786`), confirming no other degenerate eigenspace contains a product state.
  - Physically, $H_{\mathrm{bnd}} = \frac{J}{2}S_1^x + \frac{J}{2}[\cos(\pi/3)S_{10}^x + \sin(\pi/3)S_{10}^y]$ fixes the right boundary field angle at $\varphi = +\pi/3$. At $N = 10$ and $\gamma = \pi/3$, the chiral phantom boundary conditions are satisfied simultaneously by **two** branches: Family-1 PMC with $\eta = +1$ ($\varphi = +7\pi/3 \equiv +\pi/3 \pmod{2\pi}$, $E = (N-3)/8 = 7/8 \to$ `P0`) and Family-2 PMC with $\eta = -1$ ($\varphi = -11\pi/3 \equiv +\pi/3 \pmod{2\pi}$, $E = (N+1)/8 = 11/8 \to$ `P2_01`), while the remaining phantom branches require $\varphi = -\pi/3$ or $\varphi = 0$.

### 3.3 Histogram of $S_{\max}$ for the $324$ non-degenerate ($d_k = 1$) eigenstates
Across all `324` unique ($d_k = 1$) eigenstates, $S_{\max} = \max_{1\le\ell\le 9} S_\ell$ satisfies:
- **Minimum:** `0.369572 bits` (zero product states; `0 / 324` have $S_{\max} < 10^{-10}$)
- **Median:** `2.394192 bits` | **Mean:** `2.434805 bits` | **Maximum:** `3.532808 bits` (see `figures/fig_d1_entropy_hist.pdf`)

| $S_{\max}$ bin (bits) | Count | Fraction | ASCII bar |
|---|---:|---:|---|
| `[0.0, 0.5)` | `1` | `0.31%` | `#` (min = `0.3696`) |
| `[0.5, 1.0)` | `3` | `0.93%` | `#` |
| `[1.0, 1.5)` | `20` | `6.17%` | `######` |
| `[1.5, 2.0)` | `33` | `10.19%` | `##########` |
| `[2.0, 2.5)` | `122` | `37.65%` | `#####################################` |
| `[2.5, 3.0)` | `97` | `29.94%` | `##############################` |
| `[3.0, 3.5)` | `47` | `14.51%` | `##############` |
| `[3.5, 4.0)` | `1` | `0.31%` | `#` (max = `3.5328`) |

### 3.4 Finite set vs continuous family in $E = 7/8$ and selection convention
- **Random seeds used:** Batch 1 used `numpy.random.default_rng(seed)` for `seed in 100000..100999` (`1,000` Haar-random starts) plus `12` analytic seeds with $f > 0.5$; Batch 2 used `seed in 200000..201999` (`2,000` Haar-random starts); other $d_k \ge 2$ spaces used `seed = 300000 + 1000*k + r` (`r = 0..199`).
- **Convergence and deduplication:** In Batch 1, `855 / 1,012` starts converged to $1 - f < 10^{-12}$ (all in $\le 12$ sweeps) and deduplicated (`|<Π|Π'>| > 1 - 1e-8`) to **`1` state (`P0`)**. In Batch 2, `1,683 / 2,000` starts converged to $1 - f < 10^{-12}$ and likewise deduplicated to **`1` state (`P0`, `0` new solutions, `0.0%` growth)**. A `2,000`-sweep diagnostic confirmed the remaining `~15%` of starts converge in `~30–40` sweeps to a genuine non-eigenstate secondary local maximum at $f = 0.291258$.
- **Conclusion & convention:** The product states in $E = 7/8$ form a **finite singleton set `{P0}`** (not a continuous family), because the fixed boundary fields at sites 1 and 10 explicitly break continuous $U(1)$ spin-rotation symmetry about $z$. Selection convention: `finite_set_all_distinct` (`P0` kept; `P1` empty, no arbitrary continuous-family basis convention required). Similarly, in $E = 11/8$ ($k = 540$), `211 / 212` starts converged to $1 - f < 10^{-12}$ and deduplicated to the unique state `P2_01`.

---

## 4. Product states in the helix eigenspace (and `P2_01`)

- **`P1` is empty:** `P0` is the sole product eigenstate in $E = 7/8$. Below we report the complete Stage S2 table for `P0` alongside the sole other bulk product eigenstate `P2_01` ($E = 11/8$):

| Field | `P0` (Helix reference) | `P2_01` (Orthogonal partner in $E = 11/8$) |
|---|---|---|
| `set` | `P0` | `P2` |
| `E` ($J$) | `0.875` ($7/8$) | `1.375` ($11/8$) |
| `eigenspace_k`, `d_k` | `k = 475`, `d_k = 8` | `k = 540`, `d_k = 8` |
| `S_max` (bits) | `9.61027951144e-16` | `0.0` |
| `residual` $\|H_E\psi - E\psi\|_2$ | `3.22758850486e-16` | `4.74306133145e-15` |
| `fidelity_with_eigenspace` | `1.0` | `1.0` |
| `overlap_with_helix` $\|\langle\psi_{\mathrm{helix}}\|\psi\rangle\|$ | `1.0` | `2.81003785953e-16` (orthogonal) |
| `⟨M_z⟩` | `-3.88578058619e-16` | `4.57966997658e-15` |
| **Phantom-helix identification** | **Yes:** Family `1` (`PMC`), $\eta = +1$, $\gamma = +\pi/3$, $z$-rotation $0$ (equivalently Family `2`, $\eta = +1$, $z$-rot $2\pi\cdot 2/12 = +\pi/3$) | **Yes:** Family `2` (`PMC`), $\eta = -1$, $\gamma = +\pi/3$, $z$-rotation $0$ (equivalently Family `1`, $\eta = -1$, $\gamma = +\pi/3$, $z$-rot $2\pi\cdot 2/12 = +\pi/3$) |
| Transverse spin pattern | $2\langle S_j^x\rangle = -\cos[(j-2)\pi/3]$, $2\langle S_j^y\rangle = -\sin[(j-2)\pi/3]$ | $2\langle S_j^x\rangle = +\cos(j\pi/3)$, $2\langle S_j^y\rangle = -\sin(j\pi/3)$ |

### Single-site spinor angles $(\theta_j, \phi_j)$ in $\psi_j = (\cos\tfrac{\theta_j}{2},\, e^{i\phi_j}\sin\tfrac{\theta_j}{2})$

Every site of both `P0` and `P2_01` lies strictly on the Bloch equator with **$\theta_j = \pi/2 = 1.570796327\text{ rad}$** for all $j = 1,\dots,10$:

| Site $j$ | `P0` $\theta_j$ (rad) | `P0` $\phi_j$ (rad) | `P0` $\phi_j / \pi$ | `P2_01` $\theta_j$ (rad) | `P2_01` $\phi_j$ (rad) | `P2_01` $\phi_j / \pi$ |
|---:|---:|---:|---:|---:|---:|---:|
| `1` | `1.570796327` | `+2.094395102` | `+2/3` | `1.570796327` | `-1.047197553` | `-1/3` |
| `2` | `1.570796327` | `-3.141592654` | `-1` | `1.570796327` | `-2.094395104` | `-2/3` |
| `3` | `1.570796327` | `-2.094395102` | `-2/3` | `1.570796327` | `+3.141592651` | `+1` |
| `4` | `1.570796327` | `-1.047197551` | `-1/3` | `1.570796327` | `+2.094395101` | `+2/3` |
| `5` | `1.570796327` | `-2.043316642e-17` | `0` | `1.570796327` | `+1.047197551` | `+1/3` |
| `6` | `1.570796327` | `+1.047197551` | `+1/3` | `1.570796327` | `+5.978135200e-10` | `0` |
| `7` | `1.570796327` | `+2.094395102` | `+2/3` | `1.570796327` | `-1.047197550` | `-1/3` |
| `8` | `1.570796327` | `+3.141592654` | `+1` | `1.570796327` | `-2.094395100` | `-2/3` |
| `9` | `1.570796327` | `-2.094395102` | `-2/3` | `1.570796327` | `-3.141592652` | `-1` |
| `10` | `1.570796327` | `-1.047197551` | `-1/3` | `1.570796327` | `+2.094395104` | `+2/3` |

---

## 5. Dynamics summary (`results/S3_summary.csv`, `50,001`-point grid on $Jt \in [0, 500]$)

| `label` | `set` | `E` | `d_k` | `S_max` | `overlap_with_helix` | `peak_negativity` | `t_peak_negativity` | `peak_concurrence` | `first_birth_time` | `entangled_windows` | `gamma1_min` | `t_gamma1_min` | `gamma3_max` | `min_overlap` | `t_min_overlap` | `pair_min_overlap` | `n_times_rates_undefined` | `min_FE` | `max_canonical_residual` |
|---|---|---:|---|---:|---:|---:|---:|---:|---|---|---:|---:|---:|---:|---:|---|---:|---:|---:|
| `P0` | `P0` | `0.875` | `8` | `9.610279511e-16` | `1` | `0.05868802193` | `298.23` | `0.1177306736` | `278.6396` | `[[278.6396, 344.7238]; [477.3746, 490.7473]; [499.3189, 500.0000]]` | `-9.687038574` | `222.63` | `9.573085501` | `0.0001066215973` | `222.6` | `01_10` | `0` | `0.1086817495` | `9.936217e-16` |
| `P2_01` | `P2` | `1.375` | `8` | `0` | `2.81003786e-16` | `0.06420936004` | `382.09` | `0.1290627744` | `304.0701` | `[[304.0701, 411.1397]]` | `-0.3330948019` | `84.62` | `0.3259728234` | `0.006444018501` | `83.32` | `01_10` | `0` | `0.09119977339` | `3.542708e-17` |
| `C_NeelZ` | `C` | `-1.125` | `N/A` | `0` | `0.03125` | `2.255661047e-16` | `0` | `0` | `none` | `[]` | `-0.0436849836` | `180.63` | `0.06442439593` | `0.2237633149` | `147.52` | `01_10` | `0` | `9.934898546e-06` | `9.102134e-18` |
| `C_PolarizedZ` | `C` | `1.125` | `N/A` | `0` | `0.03125` | `2.508539769e-16` | `0` | `0` | `none` | `[]` | `-0.6005607346` | `436.69` | `0.4697426071` | `0.007054817435` | `435.98` | `01_10` | `0` | `8.604191244e-05` | `8.093380e-17` |
| `C_RandomProduct` | `C` | `-0.1532714994` | `N/A` | `6.406853008e-16` | `0.00583048338` | `1.674176214e-16` | `0` | `0` | `none` | `[]` | `-0.351577476` | `436.15` | `0.4051055239` | `0.005033440499` | `430.67` | `00_01` | `0` | `2.433543907e-05` | `4.237622e-17` |

*(Note: for controls `C_*`, column `E` lists the expectation value $\langle H_E\rangle$ since controls are not eigenstates of $H_E$.)*

---

## 6. Comparison with the helix

- **(a) Do the other product states of $E = 7/8$ also entangle the probes?**
  - **There are no other product states in $E = 7/8$ (`P1` is empty):** across `3,000` independent Haar-random starts and all `96` analytic phantom-helix seeds, `2,538` runs converged to unit fidelity ($1 - f < 10^{-12}$) and **every single one converged to `P0` (`|\langle\psi_{\mathrm{helix}}|\psi\rangle| = 1.00000000`)**. Meanwhile, the sole other zero-entropy product eigenstate in the entire spectrum—`P2_01` at $E = 11/8$ (`|\langle\psi_{\mathrm{helix}}|P_{2,01}\rangle| = 2.81\times 10^{-16}$)—**does** entangle the probes, reaching **$\mathcal N_{\max} = 0.0642094$** (`C_{\max} = 0.129063`), which is **`+9.41%` higher** than `P0` (`0.0586880`).
- **(b) Do they show a canonical-rate spike like $\gamma_1 \approx -9.7$ at $Jt \approx 222.6$? At which times and on which pair?**
  - **`P1` is empty**, and for the twin product eigenstate **`P2_01` ($E = 11/8$), NO large canonical-rate spike occurs:** `P2_01`'s most negative rate on $[0, 500]$ is only **$\gamma_{1,\min} = -0.333095\,J$ at $Jt = 84.62$** (`29.1x` smaller in magnitude than `P0`'s `-9.687039 J` at $Jt = 222.63$), near its deepest overlap dip $\min|\Gamma_{ab}| = 6.444019\times 10^{-3}$ at $Jt = 83.32$ on pair **`01_10`** (with a secondary excursion to $-0.299\,J$ near $Jt \approx 255$). Strikingly, `P2_01` has a **weaker** negative canonical rate than two of the three non-entangling controls (`C_PolarizedZ`: `-0.600561 J` at $Jt = 436.69$ on `01_10`; `C_RandomProduct`: `-0.351577 J` at $Jt = 436.15$ on `00_01`), yet achieves the **highest** probe entanglement of all evaluated preparations.
- **(c) Does the depth of the deepest overlap dip correlate with peak $|\gamma_1|$ across states?**
  - **Yes, strongly — via the inverse-overlap $1/\min|\Gamma_{ab}|$ amplification in $\eta_{ab} = \dot\Gamma_{ab}/\Gamma_{ab}$:** across all `5` evaluated states (`P0`, `P2_01`, `C_NeelZ`, `C_PolarizedZ`, `C_RandomProduct`), the Pearson correlation between $|\gamma_{1,\min}|$ and $1/\min_{t,a<b}|\Gamma_{ab}(t)|$ is **$r = 0.999323$**, the log–log Pearson correlation between $\log_{10}|\gamma_{1,\min}|$ and $-\log_{10}(\min|\Gamma_{ab}|)$ is **$r = 0.984872$**, and the Spearman rank correlation is **$\rho_s = 0.700000$** (the product $|\gamma_{1,\min}|\cdot\min|\Gamma_{ab}|$ stays within a narrow factor `1.03e-3` to `9.78e-3`, set by $|\dot\Gamma_{ab}|$ near the dip). Conversely, $|\gamma_{1,\min}|$ does **not** predict probe negativity (`P2_01` entangles with $|\gamma_{1,\min}| = 0.333 J$, whereas `C_PolarizedZ` has $|\gamma_{1,\min}| = 0.601 J$ and zero entanglement).
- **(d) Do `P2` states (other eigenspaces) behave differently from `P1` states?**
  - Relative to `P0` (the sole product eigenstate in $E = 7/8$), `P2_01` ($E = 11/8$, $d_k = 8$) shares the **exact same bulk protection mechanism** while differing in its 8-mode branch interference and boundary alignment:
    1. *Shared degenerate-subspace protection:* Just like $E = 7/8$ (`\|P_{475}(S_1^z + S_{10}^z)P_{475}\|_F = 5.43\times 10^{-15}`), the $E = 11/8$ projector satisfies **`\|P_{540}(S_1^z + S_{10}^z)P_{540}\|_F = 6.88\times 10^{-15}`** and **`\|[P_{540}S_1^z P_{540}, P_{540}S_{10}^z P_{540}]\|_F = 1.62\times 10^{-15}`**. Hence first-order $O(g)$ splitting vanishes identically in branches `00, 11` (keeping $|\Gamma_{00,11}(t)| \in [0.48, 0.93]$ and bulk memory $F_E(t) \ge 0.0912$ alive over $[0,500]$), while $P_{540}S_1^z P_{540}$ splits `01, 10` into 8 eigenvalues $\pm\{0.042878, 0.069265, 0.142059, 0.254202\}$ (compared with $\pm\{0.039987, 0.047322, 0.170449, 0.257758\}$ in $E = 7/8$).
    2. *Different interference profile and entanglement window:* Because `P2_01`'s 8 split frequencies in `01, 10` avoid accidental near-zero destructive cancellation (`min|Γ_01,10| = 6.44e-3` vs `1.07e-4` in `P0`), `P2_01` exhibits **no `-9.7 J` canonical-rate spike**, enters a **single wider entangled window `[304.0701, 411.1397]`** (duration `107.07 / J` vs `66.08 / J` for `P0`'s main window `[278.6396, 344.7238]`), and reaches a higher peak negativity (`0.064209` at $Jt = 382.09$). Additionally, opposite boundary alignment flips the sign of the induced edge $2\langle S_{1,10}^z(t)\rangle$ polarization (`fig_state_P2_01.pdf` vs `fig_state_P0.pdf`).

---

## 7. Surprises and open issues

1. **Uniqueness of the product state inside the 8-dimensional $E = 7/8$ phantom subspace (`P1 = ∅`):** Despite $d_{475} = 8$, the remaining 7 orthogonal directions in $E = 7/8$ are multi-magnon phantom excitations that cannot be factorized into site-product states; the fixed boundary fields at sites 1 and 10 lift continuous $z$-rotation degeneracy and pin `P0` uniquely.
2. **Existence of an exact second chiral product eigenstate `P2_01` at $E = 11/8$ in the *same* $H_E$:** Because $-11\pi/3 \equiv +7\pi/3 \equiv +\pi/3 \pmod{2\pi}$ at $N = 10, \gamma = \pi/3$, the Family-2 negative-handedness (`η = -1`) PMC phantom helix satisfies the *exact same* boundary Hamiltonian $H_{\mathrm{bnd}}$ as the Family-1 positive-handedness (`η = +1`) helix, with boundary spins aligned rather than anti-aligned with the transverse boundary fields ($\Delta E = +4/8 = +1/2$).
3. **Decisive decoupling between canonical-rate spikes and probe entanglement:** `P2_01` provides the cleanest possible controlled counterexample to the hypothesis that large negative canonical rates drive or herald probe entanglement: it is an exact zero-entropy product eigenstate of the same $H_E$, entangles the probes *more strongly* and over a *longer* interval than `P0`, yet its canonical rate never drops below `-0.333 J`—milder than both `RandomProduct` (`-0.352 J`) and `PolarizedZ` (`-0.601 J`).
4. **Full `[0, 500]` longitudinal magnetization buildup:** Extending the $2\langle S_j^z(t)\rangle$ heatmap from $Jt = 40$ to $Jt = 500$ reveals slow, opposite-sign longitudinal polarization accumulating near the two chain ends (`max |2<S_j^z>| = 0.1811` in `P0`, `0.1782` in `P2_01`, reversed in sign between sites 1 and 10 between `P0` and `P2_01`).
5. **Open question for general $N$:** The coincidence $(N - 3)\gamma \equiv -(N + 1)\gamma \pmod{2\pi}$ holds whenever $2(N - 1)\gamma \in 2\pi\mathbb Z$; for $\gamma = \pi/3$, this occurs iff $N \equiv 1 \pmod 3$ ($N = 4, 7, 10, \dots$). Testing $N = 8$ or $N = 9$ should leave `P0` as the *sole* product eigenstate in the entire spectrum of $H_E$.

---

## 8. File manifest

All paths below are relative to `reports/meetings/11_12_2026/eigenstate_scan/`:

| File | Description |
|---|---|
| `RESULTS.md` | This comprehensive report covering Sections 1–8 of `eigenstates_PLAN.md`. |
| `scripts/scan_common.py` | Single-thread BLAS guard, imports from `plot_control_dynamics.py` & `common.py`, entropy/spinor/seed helpers. |
| `scripts/s1_eigenspaces.py` | Stage S1 exact diagonalization of $H_E$, eigenspace clustering, sanity assertions, and parallel `eigh` entropy scan. |
| `scripts/s2_product_search.py` | Stage S2 parallel alternating single-site product-state optimizer, deduplication, and `P0/P1/P2` selection. |
| `scripts/s3_dynamics.py` | Stage S3 parallel exact spectral dynamics on the `50,001`-point grid, §4 CSV reproduction checks, and bisection root-finding. |
| `scripts/s4_figures.py` | Stage S4 vector PDF generator (`pdf.fonttype = 42`) for all per-state $2\times 3$ figures and comparison plots. |
| `results/S1_eigenspaces.csv` | All `605` eigenspaces of $H_E$ (`k, E_k, d_k, gap_to_next_level`). |
| `results/S1_spectrum_cache.npz` | Binary cache of $H_E$ eigenvalues, eigenvectors, eigenspace bounds, and `eigh` entropies. |
| `results/S2_entropy_all.csv` | Entropies `S_1..S_9, S_max` for all `1,024` `eigh` eigenvectors, flagging $d_k\ge 2$ rows as `basis-dependent`. |
| `results/S2_product_states.npz` | Normalized state vectors for all zero-entropy product eigenstates found (`P0`, `P2_01`). |
| `results/S2_product_states.csv` | Metadata, residuals, spinor angles $(\theta_j,\phi_j)$, $\langle M_z\rangle$, spin patterns, and phantom-seed matches for `P0` and `P2_01`. |
| `results/S2_search_metadata_helix.json` | Detailed Stage S2 Batch-1 (`1,000`) and Batch-2 (`2,000`) convergence and deduplication record for $E = 7/8$. |
| `results/S2_search_metadata_all.json` | Full Stage S2 search metadata across all `605` eigenspaces (`56,000+` random starts on other $d_k\ge 2$ spaces). |
| `results/S3_P0.csv` | Full `50,001`-row dynamics table for `P0` (Helix, $E=7/8$) with all §5.2 columns on $Jt\in[0,500]$. |
| `results/S3_P0.npz` | Compressed binary dynamics archive for `P0` on $Jt\in[0,500]$. |
| `results/S3_P2_01.csv` | Full `50,001`-row dynamics table for `P2_01` (Family-2 $\eta=-1$ helix, $E=11/8$) on $Jt\in[0,500]$. |
| `results/S3_P2_01.npz` | Compressed binary dynamics archive for `P2_01` on $Jt\in[0,500]$. |
| `results/S3_C_RandomProduct.csv` | Full `50,001`-row dynamics table for control `C_RandomProduct` (seed `271828`) on $Jt\in[0,500]$. |
| `results/S3_C_RandomProduct.npz` | Compressed binary dynamics archive for `C_RandomProduct`. |
| `results/S3_C_PolarizedZ.csv` | Full `50,001`-row dynamics table for control `C_PolarizedZ` on $Jt\in[0,500]$. |
| `results/S3_C_PolarizedZ.npz` | Compressed binary dynamics archive for `C_PolarizedZ`. |
| `results/S3_C_NeelZ.csv` | Full `50,001`-row dynamics table for control `C_NeelZ` on $Jt\in[0,500]$. |
| `results/S3_C_NeelZ.npz` | Compressed binary dynamics archive for `C_NeelZ`. |
| `results/S3_summary.csv` | Per-state summary metrics across `P0`, `P2_01`, and the three controls (`20` required §5.4 columns). |
| `results/S3_reproduction_checks.json` | Quantitative comparison of recomputed `P0` and controls against `bulk_state_comparison/N10_results/*.csv`. |
| `results/S3_timing_C_P0_P1.json` | Stage S3 timing record for `P0, C, P1` (`12` workers, `50,001` points). |
| `results/S3_timing_P2.json` | Stage S3 timing record for `P2` (`12` workers, `50,001` points). |
| `results/S4_figure_metadata.json` | Stage S4 plotting record, heatmap stride metadata, and $\max|2\langle S_j^z\rangle|$ values. |
| `figures/fig_state_P0.pdf` | $2\times 3$ full-window $[0,500]$ dynamics figure for `P0` (Helix, $E=7/8$), with state card replacing $|m_{\mathrm{hel}}|$. |
| `figures/fig_state_P2_01.pdf` | $2\times 3$ full-window $[0,500]$ dynamics figure for `P2_01` ($E=11/8$ product eigenstate). |
| `figures/fig_state_C_RandomProduct.pdf` | $2\times 3$ full-window $[0,500]$ dynamics figure for control `C_RandomProduct`. |
| `figures/fig_state_C_PolarizedZ.pdf` | $2\times 3$ full-window $[0,500]$ dynamics figure for control `C_PolarizedZ`. |
| `figures/fig_state_C_NeelZ.pdf` | $2\times 3$ full-window $[0,500]$ dynamics figure for control `C_NeelZ`. |
| `figures/fig_P1_overview.pdf` | $E=7/8$ overview of $\lambda_{\min}(t)$, $\gamma_1(t)/J$, and $\min_{a<b}|\Gamma_{ab}(t)|$ (log scale) on $[0,500]$. |
| `figures/fig_P0_vs_P2_overview.pdf` | Direct overlay of both bulk product eigenstates (`P0` vs `P2_01`) on $\lambda_{\min}(t)$, $\gamma_1(t)/J$, and $\min_{a<b}|\Gamma_{ab}(t)|$. |
| `figures/fig_P1_table.pdf` | Summary heat-map table across all evaluated product eigenstates and controls on $[0,500]$. |
| `figures/fig_P2_scatter.pdf` | Peak probe negativity vs eigenspace dimension $d_k$ and bulk eigenenergy $E/J$ (`P0` and `P2_01`). |
| `figures/fig_d1_entropy_hist.pdf` | Histogram of maximum bond-cut entanglement entropy $S_{\max}$ across all `324` non-degenerate ($d_k=1$) eigenstates. |
