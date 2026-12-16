# Verification of `reports/new_info`

**Scope.** Every analytical claim in `XXZ_fixed_points_and_entanglement.md` and `README.md`, every number in `onsets.csv`, `curves.csv`, `N10_comparison.csv` and `run.log`, the linear fits, and the four figures.

**Method.** The numerics were recomputed with an independent NumPy-only script, `verification/verify_new_info.py`. It shares no code with `xxz_onsets.py`:
- It works in the full $2^N$ bulk space, built from Kronecker products, instead of their sector code.
- It applies the spin flip $F=\prod_jX_j$ and the reflection as explicit permutations, instead of the complement-index shortcut.
- It uses bisection instead of Brent's method.
- It computes partial transposes with its own index convention.

Its outputs are `verification/verify_results.json` and `verification/verify_log.txt` (runtime about 4 min). The proofs were checked by hand and stress-tested on 20 000 random Schur channels.

Parameters throughout: $J=1$, $\Delta=1/2$, $g=0.1$, $H_{\rm bnd}=0$, probes in $|{+}{+}\rangle$, times $\tau=Jt\in[0,20]$.

---

## Summary

| # | Claim (section of `XXZ_fixed_points_and_entanglement.md`) | Verdict |
|---|---|---|
| 1 | Channels that fix all four $P_a$ are exactly the Schur channels $\Gamma\circ\rho$, with $\Gamma\succeq0$ and $\Gamma_{aa}=1$ (§1) | ✅ correct |
| 2 | Diagonal unitaries preserve all moments $\langle a\vert\rho^k\vert a\rangle$; the Ising gate takes concurrence from 0 to 1 (§1) | ✅ correct |
| 3 | $D_{B\to A}=\tfrac12\vert\Gamma_{13}-\Gamma_{24}\vert$ and $D_{A\to B}=\tfrac12\vert\Gamma_{12}-\Gamma_{34}\vert$ (§2) | ✅ correct |
| 4 | **Proposition** $\mathcal N(\Gamma/4)\le\tfrac12\min(D_{B\to A},D_{A\to B})$, saturated by the Ising gate (§2) | ✅ correct and sharp |
| 5 | Second-moment identity for $D_{B\to A}^2$ (§2) | ✅ correct |
| 6 | Local-filter identity; $C_{\alpha\beta}=4\vert\alpha_0\alpha_1\beta_0\beta_1\vert C_{++}$; a separable $\vert{+}{+}\rangle$ output implies no entanglement from any separable input (§3) | ✅ correct |
| 7 | $2D_{B\to A}=\max_{O_A}\vert\langle O_A(t)-X_BO_A(t)X_B\rangle\vert\le\max\Vert[O_A(t),X_B]\Vert$, and $\mathcal N_{++}=O(g_Ag_BJ^{N-1}t^{N+1})$ (§4) | ✅ correct; for real states it can be sharpened (see O2) |
| 8 | Symmetric form of $\Gamma$; $r,s$ real; $D_{B\to A}=D_{A\to B}=\vert{\rm Im}\,z\vert$; $r=1-2\ell_{00}$, $s=1-2\ell_{01}$ (§5) | ✅ correct |
| 9 | Odd and even blocks of $\rho^{T_B}$; exact formula for $\mathcal N$; $\mathcal N>0\iff D>\sqrt{\ell_{00}\ell_{01}}$ (§5) | ✅ correct |
| 10 | The same threshold holds for a mixed, reflection-invariant bulk state in one flip sector (§5) | ✅ correct |
| 11 | Odd-$N$ parity preparation = equal mixture of the two fixed-$M$ channels; partner and other parity give the same result (§6) | ✅ correct |
| 12 | Lieb–Robinson (LR) cut/Duhamel recursion and the bound $D\le B_N=\min\bigl(1,\tfrac{g^2}{4}\tfrac{\tau^{N+1}}{(N+1)!}\bigr)$ (§7) | ✅ correct, and checked at operator level |
| 13 | $B_N\le Q\Rightarrow\mathcal N=0$ for the parity preparation; $\mathcal N_{++}\le B_N/2$ for any preparation (§7) | ✅ correct |
| 14 | All onsets, LR crossing times and slide-23 times (table in §8, `onsets.csv`) | ✅ reproduced to $\le2\times10^{-9}$ |
| 15 | `curves.csv` and `N10_comparison.csv` | ✅ reproduced to $\le7\times10^{-14}$ |
| 16 | Linear fits (§8, README, `run.log`) | ✅ all reproduced; one documentation mismatch (see I2) |
| 17 | Figures | ✅ consistent with the data |

**No errors were found in the physics or the numbers.** The problems are in packaging and documentation (I1–I3 below). The observations in O1–O4 add to the results.

---

## 1. Channel-level algebra (§1–§3)

**§1, fixed points.**
- *Forward direction.* If $\sum_jK_jP_aK_j^\dagger=P_a$, each positive term $K_jP_aK_j^\dagger$ lies below a rank-one projector, so $K_j\vert a\rangle\propto\vert a\rangle$. Every $K_j$ is therefore diagonal, $\Gamma_{ab}=\sum_jk_{ja}k_{jb}^*$ is a Gram matrix, and $\Gamma_{aa}=\sum_j\vert k_{ja}\vert^2=1$ by trace preservation. ✅
- *Converse.* Gram-factorise $\Gamma=\sum_i\lambda_iu_iu_i^\dagger$ and set $K_i={\rm diag}(\sqrt{\lambda_i}u_i)$. Numerically these Kraus operators reproduce $\Gamma\circ\rho$ to $2\times10^{-16}$, and $\sum_iK_i^\dagger K_i=\mathbb 1$ to $7\times10^{-16}$. ✅
- *Literature.* This is the characterisation of genuinely incoherent operations (de Vicente and Streltsov, J. Phys. A 50, 045301 (2017)). The citation was checked from memory, not fetched.
- *Moments.* $\langle a\vert(D\rho D^\dagger)^k\vert a\rangle=\langle a\vert\rho^k\vert a\rangle$ for diagonal unitary $D$. The numerical error for $k\le5$ is $6\times10^{-17}$. ✅
- *Ising gate.* The concurrence of $e^{-i\Phi S_A^zS_B^z}\vert{+}{+}\rangle$ equals $\vert\sin\tfrac\Phi2\vert$ over 721 values of $\Phi\in[0,2\pi]$, with error $2\times10^{-8}$. That error comes from square roots of near-zero eigenvalues in the Wootters formula. At $\Phi=\pi$ the concurrence is 1. ✅

**§2, distinguishability.**
- With $B$ pinned to $\vert b\rangle$, $\sigma_b=\tfrac12\bigl(\begin{smallmatrix}1&u_b\\u_b^*&1\end{smallmatrix}\bigr)$ with $u_0=\Gamma_{00,10}=\Gamma_{13}$ and $u_1=\Gamma_{01,11}=\Gamma_{24}$.
- Then $\sigma_0-\sigma_1$ has eigenvalues $\pm\vert u_0-u_1\vert/2$, so $D=\tfrac12\vert u_0-u_1\vert$. ✅

**§2, Proposition.**
- The key identity $(I\otimes X)\,\Gamma^{T_B}(I\otimes X)-\Gamma=\bigl(\begin{smallmatrix}0&dZ\\d^*Z&0\end{smallmatrix}\bigr)$ with $d=\Gamma_{24}-\Gamma_{13}$ holds for every random $\Gamma$, to $1\times10^{-15}$. It uses $\Gamma_{aa}=1$.
- Weyl's inequality then gives $\lambda_{\min}(\Gamma^{T_B})\ge\lambda_{\min}(\Gamma)-\vert d\vert\ge-\vert d\vert$. ✅
- In 20 000 random Schur channels, Kraus rank 1 to 5, there were **0 violations**. The largest ratio $\mathcal N/\text{bound}$ was $1.0000000000$, so the bound is attained.
- The Ising gate saturates it: $\mathcal N=D/2=\tfrac12\vert\sin\tfrac\Phi2\vert$. ✅
- On the model data the largest $\mathcal N-D/2$ is $\le5\times10^{-16}$ for every $N$. ✅

**§2, second moment.**
- With $m_2(\sigma)=\tfrac14(1+\vert u\vert^2)$, one gets $\tfrac12(m_2(\sigma_0)+m_2(\sigma_1))-m_2(\bar\sigma)=\vert u_0-u_1\vert^2/16$. Hence $D^2=4[\dots]$ (numerical error $7\times10^{-16}$). ✅
- $\bar\sigma$ is indeed the reduced state of the $\vert{+}{+}\rangle$ run: $(\rho_A)_{01}=\tfrac14(\Gamma_{13}+\Gamma_{24})$. ✅

**§3, separable inputs.**
- *Filter identity.* $\Gamma\circ vv^\dagger=(F_\alpha\otimes F_\beta)(\Gamma/4)(F_\alpha\otimes F_\beta)^\dagger$ holds to $8\times10^{-16}$. ✅
- *Concurrence law.* $C_{\alpha\beta}=4\vert\alpha_0\alpha_1\beta_0\beta_1\vert C_{++}$ holds to $5\times10^{-7}$ (Wootters square-root noise). This follows from $\vert\det F_\alpha\vert\vert\det F_\beta\vert=4\vert\alpha_0\alpha_1\beta_0\beta_1\vert$ and the output trace being one (Verstraete, Dehaene and De Moor, Phys. Rev. A 64, 010101(R) (2001); checked from memory). ✅
- *Pinned probe.* A pinned probe always gives a separable output: 0 of 20 000 cases were entangled. `N10_comparison.csv` agrees, with $\vert{+}0\rangle,\vert{+}1\rangle,\vert0{+}\rangle,\vert1{+}\rangle$ all below $1.2\times10^{-16}$. ✅

## 2. Locality (§4 and §7)

**§4 equality.**
- On the full probe+bulk system ($N=4$, ground state, input $\vert{+}0\rangle$), $\max_{O_A}\vert\langle O_A(t)-X_BO_A(t)X_B\rangle\vert=2D_{B\to A}$ holds to relative error $\le3\times10^{-12}$ at $\tau=2,5,9,14$. ✅
- The inequality with $\Vert[O_A(t),X_B]\Vert$ is Cauchy–Schwarz, since $X_B$ is unitary. ✅

**§7 recursion.**
- *Duhamel step.* Cutting bond $h_k$ decouples sites $0..k$ from $k{+}1..N{+}1$, so the cut evolution of $O$ commutes with $X_B$.
- *Norm bound.* The Duhamel integrand $[h_k,\tau^{\rm cut}(O)]$ is supported on $0..k{+}1$, and its norm is at most $2\Vert h_k-c_k\Vert$, because $c_k\mathbb 1$ commutes. Together these give $C_k(t)\le2\Vert h_k-c_k\Vert\int_0^tC_{k+1}$. ✅
- *Bond spectra.*
  - Bulk bond eigenvalues are $\{1/8,1/8,3/8,-5/8\}$, both analytically and numerically, so the norm about the midpoint is $1/2$. Each bulk bond contributes a factor $1$. ✅
  - The probe bond norm is $g/4=0.025$, so each probe bond contributes $g/2$. ✅
- *Iterated bound.* $C_0\le\tfrac{g^2}{4}\tfrac{\tau^{N+1}}{(N+1)!}$, and $D\le C_0$. ✅

**Operator-level test of the bound.**
- I computed $C_0(t)=\max_\theta\Vert[O_\theta(t),X_B]\Vert/2$ exactly in the full probe+bulk space for $N=3..6$. The bound used the general midpoint norm, for $(g,\Delta)=(0.1,\tfrac12)$, $(1,\tfrac12)$ and $(1,-1.7)$.
- **The bound is never violated.** The largest excess, $2.6\times10^{-15}$, is at $N=6$, $t=0.05$, where both sides are about $10^{-18}$.
- At short times $C_0/\text{bound}\to0.50,\,0.40,\,0.23,\,0.17$ for $N=3,4,5,6$. So the bound has the correct power of $t$, and its constant is within a factor 2–6.

**Data-level test.** $D(t)\le\min(B_N,1)$ at every grid time for every $N$, with largest excess $1.7\times10^{-15}$ (round-off). ✅

**Slide-23 scale.** $(N+1)/(3.75e)$ with $v=6\cdot\tfrac{2+\vert\Delta\vert}{4}=3.75$ matches `onsets.csv` exactly. It is correctly described as a scale, not a bound on the onset time.

## 3. Symmetry reduction and exact threshold (§5, §6)

The following were checked for every $N=3..10$ at all 4001 grid times (step 0.005):

| Check | Worst case over $N$ |
|---|---|
| Ground state: unique for even $N$; for odd $N$ exactly 2-fold ($M=\pm\tfrac12$), and the $M=\tfrac12$ sector minimum equals the global $E_0$ | ✅ (gaps 0.23–0.84) |
| Preparations are $F$ and $R$ eigenstates; $\vert g_+\rangle$ has $\langle F\rangle=0$ | ✅ (even $N=6,10$ have $x=-1$; the formulas handle it) |
| Pattern of $\Gamma$ ($z$, $z^*$, $r$, $s$), with $r,s$ real | $1.4\times10^{-13}$ |
| $D_{B\to A}=D_{A\to B}=\vert{\rm Im}\,z\vert$ | $5\times10^{-14}$ |
| $r=1-2\ell_{00}$, $s=1-2\ell_{01}$, with $\ell_a$ from **explicit** $F$ (not the complement trick) | $2\times10^{-14}$ |
| Odd block $\tfrac12\bigl(\begin{smallmatrix}\ell_{01}&-i\,{\rm Im}z\\ i\,{\rm Im}z&\ell_{00}\end{smallmatrix}\bigr)$; zero coupling between odd and even blocks | $2\times10^{-14}$ |
| Even block of $4\rho^{T_B}$: diagonal $(1+s,1+r)$, off-diagonal $2{\rm Re}\,z$ | $2\times10^{-14}$ |
| $(1+r)(1+s)-4\vert z\vert^2\ge0$ | min $-2\times10^{-14}$ (round-off) |
| Closed-form $\mathcal N$ vs direct partial transpose | $2\times10^{-15}$ |
| Odd $N$: $\Gamma[g_-]$ is the complement of $\Gamma[g_+]$; same negativity; $\Gamma_{\rm parity}=\tfrac12(\Gamma[g_+]+\Gamma[g_-])$; other parity identical | $\le10^{-13}$ |

**Mixed bulk state (§5 remark).** I tested $\omega=0.97\,\vert g\rangle\langle g\vert+0.03\,W$ for $N=6$. Here $W$ is a random positive operator of rank 24, symmetrised under $R$ and projected onto the ground state's flip sector, so $\omega$ has rank 25. It becomes entangled ($\mathcal N_{\max}=7.3\times10^{-3}$). The closed-form $\mathcal N$ matches the partial transpose to $9\times10^{-16}$, and $r=1-2\ell_{00}$ holds to $4\times10^{-15}$. ✅

## 4. Onsets, tables and files (§6–§8)

Independent onsets (bisection to $10^{-12}$ on a 0.005 grid):

| $N$ | Parity onset | Fixed-$M$ onset | $B_N$ meets $Q$ | Slide-23 scale | Max \|Δ\| vs `onsets.csv` |
|---:|---:|---:|---:|---:|---:|
| 3 | 6.399615667 | 2.099028543 | 2.761709991 | 0.392405 | $2.1\times10^{-9}$ |
| 4 | 3.916419793 | 3.916419793 | 2.943101045 | 0.490506 | $9\times10^{-13}$ |
| 5 | 8.783681498 | 4.859516843 | 3.612090881 | 0.588607 | $4\times10^{-12}$ |
| 6 | 5.514072139 | 5.514072139 | 3.854152376 | 0.686708 | $8\times10^{-13}$ |
| 7 | 13.464808717 | 6.467993259 | 4.387646944 | 0.784809 | $2\times10^{-12}$ |
| 8 | 7.199085815 | 7.199085815 | 4.656428344 | 0.882911 | $3\times10^{-12}$ |
| 9 | 16.324900661 | 8.130211681 | 5.149797749 | 0.981012 | $1\times10^{-11}$ |
| 10 | 8.868714968 | 8.868714968 | 5.434484167 | 1.079113 | $1\times10^{-12}$ |

**Rounded table and N=10 numbers.** The rounded table in §8 of the write-up matches in every entry. The $N=10$ onset $8.868715$ also matches the 11 Dec deck ("ground-state birth at $Jt=8.9$").

**No hidden earlier lobes.** Their onset finder ignores positive lobes below $10^{-12}$. I also searched with no floor:
- Before each reported onset, the signed signal ($D-Q$, or $-\lambda_{\min}$) never exceeds $1.7\times10^{-15}$, which is round-off at $t\approx0$.
- So no lobe above machine precision is skipped on the 0.005 grid. Their caveat that a finite grid cannot exclude arbitrarily narrow features still applies.

**Data files.**
- `curves.csv` (16 008 rows): spot checks at every $\tau\in\{0,1,\dots,20\}$ for all $N$ agree to $\le7\times10^{-14}$ in $D$, $Q$, both negativities, $\ell_{00}$ and $\ell_{01}$. The capped LR column matches to $2\times10^{-15}$.
- `N10_comparison.csv`: 1001 rows; $\max\mathcal N_{++}=0.0062164$, matching `run.log`. The pinned inputs are zero.

**Fits** (reproduced to all printed digits):

| Fit | Their value | Where it appears |
|---|---|---|
| Even $N$, parity = fixed-$M$ | $0.827095N+0.584908$ | README, md, `run.log` |
| Odd $N$, parity | $1.722849N+0.906157$ | README, md, `run.log` |
| Fixed $M$, $5\le N\le10$ | $0.817871N+0.705896$ | README, md only |
| Odd $N$, fixed $M$ ($N=3,5,7,9$) | $0.985101N-0.521420$ | `run.log` only |

**Figures.**
- `XXZ_onsets_N3-10`: the onset markers sit at the crossings of $D$ and $Q$, the dotted lines match the table, and the negativity scales ($10^5$ for odd, $10^3$ for even) are labelled correctly.
- `XXZ_onset_scaling`: the curves match the table.
- `XXZ_entanglement_onset` and `XXZ_probe_comparison`: these match `N10_comparison.csv`.

## 5. Issues found (documentation and packaging, not physics)

- **I1. Broken links.** Three links in `XXZ_fixed_points_and_entanglement.md` point to `chatgpt.com/library?...`. Those are private, will not resolve for anyone else, and should not be in the repo. They should point to the local files `XXZ_onsets_N3-10.png` and `XXZ_onset_scaling.png`. The archive `XXZ_onset_analysis.zip` they mention is not in the folder; its contents (code, CSVs, figures) are already present unzipped.
- **I2. Fit printed vs fit quoted.** `run.log` prints the odd-only fixed-$M$ fit ($0.985N-0.521$). README and md quote a different fit (fixed $M$, $5\le N\le10$, $0.818N+0.706$), which no script prints. Both are correct, but the quoted number cannot be traced to the log. Either print it in `scaling()` or state the window in the log.
- **I3. Environment and references.**
  - The scripts need SciPy (`eigh` and `brentq`), which is not installed in this environment. That is why the verification is NumPy-only.
  - The three literature references in the md (de Vicente and Streltsov; Verstraete, Dehaene and De Moor; Bravyi, Hastings and Verstraete, Phys. Rev. Lett. 97, 050401) were checked against memory, not fetched.
  - The md's slide numbers (2–6, 22–25, 30, 72) match the current 73-page `friday_beamer.pdf`. They will shift if slides are added.

## 6. Observations beyond the claims

- **O1. The deck's toy threshold is exact here.**
  - In every run, $r$ and $s$ stay positive: min $r=0.385$ at $N=3$, otherwise $\ge0.67$; min $s\ge0.96$.
  - So $q_2=\vert r\vert=r$ and $q_3=s$. Since ${\rm Im}\,z=-q_1\sin2\varphi$, the deck's toy threshold $2q_1\vert\sin2\varphi\vert>\sqrt{(1-q_2)(1-q_3)}$ (slide 72) is *identical* to the exact $D>\sqrt{\ell_{00}\ell_{01}}$ for all these preparations.
  - This explains the earlier finding that the generalized toy was exact ($10^{-15}$) for the non-degenerate $M=0$ eigenstates, but off by up to 0.07 for degenerate ones (B05, B10, B16, B17): those lack the $R$ and $F$ symmetry that §5 needs.
- **O2. Short-time power of $D$ and time reversal.**
  - Measured log–log slopes of $D$ on $\tau\in[0.2,0.6]$: $N=3$: 4.98; $N=4$: 4.99; $N=5$: 6.99; $N=6$: 6.99. For $N\ge7$, $D$ at these times is below double precision, so the slope cannot be resolved.
  - So $D\propto t^{N+1}$ for even $N$ but $t^{N+2}$ for odd $N$ (parity preparation).
  - Reason: $H_a$ and the preparations are real in the $z$ basis, so $\Gamma_{ab}(-t)=\Gamma_{ab}(t)^*$. Hence ${\rm Im}\,z$, and so $D$, is odd in $t$ and contains only odd powers.
  - This is consistent with, and sharper than, the $O(t^{N+1})$ of §4 for real bulk states.
- **O3. The LR constant in the 11 Dec deck can be improved.** The cut/Duhamel argument of §7 gives a factor $2\Vert h_b-c_b\Vert=1\cdot J$ per bulk bond at $\Delta=\tfrac12$. The deck's slides 22–23 use $v=6h=3.75J$. So the deck's $\Phi$-bound is loose by about $3.75^{N-1}$ (about $1.5\times10^5$ at $N=10$). The power $t^{N+1}$ is unaffected.
- **O4. The preparation strongly changes the size of the entanglement, not only its timing.**
  - Within $\tau\le20$, the odd-$N$ parity preparation reaches $\mathcal N_{\max}\approx3\times10^{-4}$ ($N=3,5,9$) and $5\times10^{-5}$ ($N=7$).
  - The fixed-$M$ preparation reaches $4$–$7\times10^{-3}$, and even $N$ reaches $6$–$13\times10^{-3}$.
  - The parity runs also show sudden death and rebirth, i.e. separate lobes. For example, $N=3$ has lobes at about 6.4–8.1 and 14–15.8. This matches §6 ("mixing outputs can reduce negativity").

## 7. Cross-check with `reports/ising_channel_cumulant.tex` (16 Dec 2026)

The notes reuse these results, so I checked them against this verification and against `curves.csv` and the figures. The wrong numbers below were only in the `.tex`. They are not in the `new_info` files, so §1–§6 above still stand.

- **Agrees.** The table of onsets, $\tau_{\rm LR}$ and the tail scale; the three fits; the parity-threshold formulas; the $B_N$ bound; the $N=11$ and $N=12$ extrapolations (9.70, about 19.9, 10.51–10.52). The notes' analytical sections (the cumulant expansion, CP via Robertson–Schrödinger, symmetry, stationary states, the closed criterion, the $N=2$ dimer) are also correct.
- **Fixed in the `.tex`:**
  - $\dot C_{jk}=\int_0^t[S_{jk}(t,\tau)+S_{kj}(t,\tau)]\,d\tau$. The notes had $2\int S_{jk}(t,\tau)\,d\tau$, which is valid only for $j=k$.
  - **$N=10$ description.** The negativity rises to a shoulder of $2.8\times10^{-3}$ at $\tau\approx12.2$ and dips shallowly to $2.6\times10^{-3}$ at 13.9, staying entangled throughout. It then peaks at $6.2\times10^{-3}$ at 19.0. The notes claimed a $1.3\times10^{-3}$ lobe at 11.4 and a separability dip at 14.3, and wrongly said the panel was "scaled by $10^3$". The pre-onset plateau of $Q$ is $7$–$8\times10^{-3}$, not $4.5\times10^{-3}$.
  - **Odd-$N$ parity peaks.** These are $O(10^{-4})$, as in O4, not $O(10^{-5})$. That is a suppression by 15–70×, not "two orders of magnitude". This was corrected in three places, including the summary table.
  - **Which coherences sector averaging lowers.** It lowers $r=\Gamma_{00,11}$ and the single-flip coherences, but leaves $s=\Gamma_{01,10}$ untouched, because the end rotations cancel there.
  - **Residual alternation.** The fixed-$M$ onsets keep a weak even–odd alternation (steps of about 0.94 vs 0.66–0.74, residuals ≤0.1). "Completely eliminates" was softened.
  - **Short-time power.** Added O2 to the short-time section: $t^{N+2}$ for odd $N$ with a real $H_E$ and a real $\omega_E$.
- **Not confirmable.** The notes' claim of a cross-check on two grids ($\Delta\tau=0.01$ and $0.002$) is not in `xxz_onsets.py`, which uses only $0.002$. My independent bisection still agrees with the onsets to $2\times10^{-9}$.

## Reproduce

```bash
cd reports/new_info/verification
python verify_new_info.py      # numpy only, about 4 min; writes verify_results.json
```

`kubo.pdf` in the folder is R. Kubo, *Generalized Cumulant Expansion Method*, J. Phys. Soc. Jpn. 17, 1100 (1962). It is a reference with no claims to verify. It is the standard source for the cumulant step (Step 2) of the deck.
