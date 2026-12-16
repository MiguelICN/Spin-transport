# What the four fixed probe states imply for XXZ edge entanglement

The model and numbering follow slides 2–6 of *Two edge spins with Ising coupling to an XXZ bulk* (11 December 2026). The probes start uncorrelated with the bulk. All results concern the map from 0 to a given time $t$. No divisibility assumption or weak-coupling expansion is used.

## 1. The common fixed points and the limits of a population argument

Let $P_a=|a\rangle\langle a|$ in the order $00,01,10,11$ and let $\mathcal F_a$ consist of all channels fixing $P_a$. If $\Lambda$ belongs to $\bigcap_a\mathcal F_a$, every Kraus vector $K_j|a\rangle$ lies in the span of $|a\rangle$, since their outer products sum to the rank-one projector $P_a$. Thus $K_j$ is diagonal, with elements $k_{ja}$. It follows that

$$
\Lambda(\rho)=\Gamma\circ\rho,\qquad
\Gamma_{ab}=\sum_j k_{ja}k_{jb}^*,\qquad \Gamma\succeq0,\quad \Gamma_{aa}=1.
$$

The converse follows by a Gram factorization. This is the known characterization of genuinely incoherent operations [1]. The identification concerns the entire channel class. The XXZ chain realizes a particular family inside it.

For $|++\rangle$, $\rho(t)=\Gamma/4$ and every $T_a=1-\mathrm{Tr}(P_a\rho)$ is $3/4$. Even the entire set of moments $\langle a|\rho^k|a\rangle$ is invariant under any diagonal unitary. Such a unitary and its inverse are free for every $P_a$. The diagonal Ising gate of slide 25 can therefore change concurrence from zero to one while preserving every one of these moments and every monotone of each of the four single-reference theories.

## 2. Pinning one probe gives an exact bound for every bulk preparation

Initialize $A$ in $|+\rangle$ and pin $B$ to $|b\rangle$. The two possible final states of $A$ are

$$
\sigma_b=\tfrac12\begin{pmatrix}1&u_b\\u_b^*&1\end{pmatrix},
\qquad (u_0,u_1)=(\Gamma_{13},\Gamma_{24}).
$$

Define the trace distances

$$
D_{B\to A}=\tfrac12\|\sigma_0-\sigma_1\|_1
=\tfrac12|\Gamma_{13}-\Gamma_{24}|,\qquad
D_{A\to B}=\tfrac12|\Gamma_{12}-\Gamma_{34}|.
$$

These are properties of the channel at time $t$. The two preparations used to define each distance are separate from the $|++\rangle$ run. They can all be inferred from the same four conditional propagators.

**Proposition.** For the $|++\rangle$ run,

$$
\mathcal N(\Gamma/4)\le \tfrac12\min(D_{B\to A},D_{A\to B}).
$$

**Proof.** Conjugating $\Gamma^{T_B}$ by $I\otimes X$ swaps the two diagonal entries within each $2\times2$ block of $\Gamma$ and leaves the off-diagonal entries within each block unchanged. The two diagonal blocks already have equal diagonal entries. Thus the difference from $\Gamma$ is

$$
\begin{pmatrix}0&d Z\\d^* Z&0\end{pmatrix},\qquad d=\Gamma_{24}-\Gamma_{13},
$$

with operator norm $|d|$. Since $\Gamma$ is positive, the smallest eigenvalue of $\Gamma^{T_B}/4$ is at least $-|d|/4$. For two qubits there is at most one negative eigenvalue. Exchanging $A,B$ proves the other bound. The noiseless Ising gate on $|++\rangle$ saturates both. A nonzero distance in both directions is necessary, and may still be too small to produce entanglement.

**Connection to the second moment.** Let $m_2(\sigma)=\langle0|\sigma^2|0\rangle$ for the receiving probe. The local output of the $|++\rangle$ run is $\bar\sigma=(\sigma_0+\sigma_1)/2$, since tracing out the sender removes its off-diagonals. Direct substitution gives

$$
D_{B\to A}^2=4\left[\tfrac12(m_2(\sigma_0)+m_2(\sigma_1))-m_2(\bar\sigma)\right].
$$

The comparison between preparations carries the information. The first moments are all $1/2$. This identity does not assume that $m_2$ is a monotone for general fixed-point channels.

## 3. Consequence for all separable inputs

For normalized $|\alpha\rangle,|\beta\rangle$, put $F_\alpha=\sqrt2\,\mathrm{diag}(\alpha_0,\alpha_1)$ and similarly for $\beta$. Entrywise multiplication gives

$$
\Lambda(|\alpha\beta\rangle\langle\alpha\beta|)
=(F_\alpha\otimes F_\beta)(\Gamma/4)(F_\alpha\otimes F_\beta)^\dagger.
$$

The trace is already one. Local filters preserve separability. When all four local amplitudes are nonzero the filters have local inverses, so the two outputs are entangled at exactly the same times. If one amplitude vanishes, the corresponding probe is pinned and the output is separable. Convexity then shows that separability for $|++\rangle$ rules out entanglement generation from **any** separable input at that time.

The two-qubit concurrence transformation law [2] gives the stronger quantitative identity

$$
C_{\alpha\beta}(t)=4|\alpha_0\alpha_1\beta_0\beta_1|\,C_{++}(t).
$$

Thus equatorial product states maximize concurrence over separable inputs. No analogous scaling of the magnitude of negativity is assumed.

## 4. An exact short-time implication of locality

Let $O_A$ range over transverse Pauli observables of norm one. The difference of the two conditional output states has only transverse components. Since $X_B$ exchanges the two initializations of $B$,

$$
2D_{B\to A}=\max_{O_A}|\langle O_A(t)-X_B O_A(t)X_B\rangle_{+0,\omega_E}|
\le\max_{O_A}\|[O_A(t),X_B]\|.
$$

Here $O_A(t)$ evolves under the full Hamiltonian, including both probe bonds. The nested commutator expansion must traverse $N+1$ bonds before it can reach $B$. The first possible term contains both probe couplings and all $N-1$ bulk bonds. For fixed finite $N$ and fixed couplings the exact negativity therefore obeys

$$
\mathcal N_{++}(t)=O\!\left(|g_Ag_B|\,|J|^{N-1}|t|^{N+1}\right)
\quad (t\to0),
$$

with the constant allowed to depend on $N$ and $\Delta$. This applies to an initially entangled bulk as well. It gives an upper bound and cannot establish a finite interval of exact separability. It extends the short-time reasoning on slides 22–24 from a second-order phase to an observable of the full state.

## 5. Exact threshold from the bulk symmetries

Take equal probe couplings, no boundary fields, and an initial pure bulk state $|n\rangle$ with definite reflection and global spin-flip parities. Write $F=\prod_j X_j$, $F|n\rangle=x|n\rangle$, $x=\pm1$. Reflection exchanges $01,10$ and spin flip exchanges both $00,11$ and $01,10$ in the conditional Hamiltonians. Hence

$$
\Gamma=\begin{pmatrix}
1&z&z&r\\
z^*&1&s&z^*\\
z^*&s&1&z^*\\
r&z&z&1
\end{pmatrix},\qquad r,s\in\mathbb R,\quad D_{B\to A}=D_{A\to B}=|\mathrm{Im}\,z|\equiv D.
$$

Let $|\phi_a\rangle=U_a|n\rangle$. Define the probabilities of finding the bulk in the opposite spin-flip sector,

$$
\ell_a=\langle\phi_a|(I-xF)/2|\phi_a\rangle,\qquad a=00,01.
$$

Since $|\phi_{11}\rangle=xF|\phi_{00}\rangle$ and $|\phi_{10}\rangle=xF|\phi_{01}\rangle$, one has $r=1-2\ell_{00}$ and $s=1-2\ell_{01}$. These are probabilities for the **bulk**. They are distinct from the conserved populations of the probes. This argument also works for a mixed bulk state supported in one spin-flip sector and invariant under reflection.

In the basis $(|00\rangle-|11\rangle)/\sqrt2,(|01\rangle-|10\rangle)/\sqrt2$, the odd block of $\rho^{T_B}$ is

$$
\tfrac12\begin{pmatrix}
\ell_{01}&-i\,\mathrm{Im}\,z\\ i\,\mathrm{Im}\,z&\ell_{00}
\end{pmatrix}.
$$

The even block of $4\rho^{T_B}$ has diagonal $1+s,1+r$ and off-diagonal $2\mathrm{Re}\,z$. Its determinant is nonnegative because positivity of $\Gamma$ gives $(1+r)(1+s)\ge4|z|^2$. Diagonalizing the odd block yields

$$
\mathcal N=\tfrac14\left[\sqrt{(\ell_{00}-\ell_{01})^2+4D^2}-(\ell_{00}+\ell_{01})\right]_+,
\qquad
\mathcal N>0\iff D>\sqrt{\ell_{00}\ell_{01}}.
$$

This gives a physical interpretation of slide 72, with the signed overlaps $r,s$ retained. Replacing them by magnitudes requires nonnegative overlaps in this symmetry convention. For the two-site singlet on slide 30, $\ell_{00}=0$, so any nonzero $D$ suffices. A generic state in a degenerate subspace need not obey both symmetry conditions.

### Numerical check

For $N=10$, $J=1$, $\Delta=1/2$, $g=0.1$, $H_{\rm bnd}=0$, I diagonalized the four conditional Hamiltonians in the 252-dimensional zero-magnetization sector, using the bare ground state. I evaluated $\ell_a$ by applying $F$ to each conditional state and compared the formula with direct partial transposition on 1,001 times from 0 to 20 in steps of 0.02. The maximum absolute discrepancy was below $5\times10^{-16}$. Solving $D-\sqrt{\ell_{00}\ell_{01}}=0$ between 8 and 10 gives $Jt_*\simeq8.868715$. This is the first resolved onset in this scan.

## 6. Ground-state preparation and onset for 3 to 10 bulk spins

All runs use the parameters of Section 5. Write $\tau=Jt$ and $Q=\sqrt{\ell_{00}\ell_{01}}$. The upper panels of [XXZ_onsets_N3-10.png](https://chatgpt.com/library?file_id=libfile_786cb0180bec8191aa1d98b91a2aefd8&account_id=personal) show $D$ and $Q$ for each size. The lower panels show negativity, with different vertical scales for even and odd chains.

For even $N$ the ground state is unique with $M=0$. For odd $N$, let $|g_+\rangle$ have $M=1/2$, $F=\prod_j X_j$ and $|g_-\rangle=F|g_+\rangle$. The parity panels use $(|g_+\rangle+|g_-\rangle)/\sqrt2$. The other spin-flip parity gives the same result. Each $H_a$ preserves $M$, so tracing the bulk eliminates all cross terms between the sectors. The resulting channel is the equal mixture of the two definite-magnetization channels. The extra series in the scaling plot uses just $|g_+\rangle$ for odd sizes. Its partner yields the same negativity, since the two outputs differ by local spin flips. Mixing their outputs can reduce negativity.

For the odd fixed-$M$ preparation, use direct partial transposition. The parity threshold does not apply. For both preparations, the code finds the first positive lobe with a value over $10^{-12}$, then refines the zero of the signed function with Brent's method. The 0.01 and 0.002 grids agree within $10^{-8}$ in the refined roots. This finite scan cannot exclude arbitrarily narrow features. Direct partial transpose and the parity expression agreed to within $7\times10^{-16}$ in absolute negativity over all sampled sizes and times. The onset means the infimum of entangled times, with zero negativity at a continuous crossing.

## 7. A Lieb–Robinson bound for the exact response

The scaling figure [XXZ_onset_scaling.png](https://chatgpt.com/library?file_id=libfile_d708c2bff8c081918453c891745b4a75&account_id=personal) compares the measured onset with two locality estimates.

The dotted curve is the scale $\tau=(N+1)/(3.75e)$ from slides 22–23, where $v=6J(2+|\Delta|)/4=3.75J$. This estimates when the small-tail argument for the second-order phase ceases to be useful. It is not a strict time of first entanglement. For general background see Bravyi, Hastings and Verstraete, [Phys. Rev. Lett. 97, 050401 (2006)](https://doi.org/10.1103/PhysRevLett.97.050401).

The dashed curve uses an independent Lieb–Robinson estimate for the **full** one-dimensional Hamiltonian. Comparing the two preparations $|+0\rangle$ and $|+1\rangle$ related by $X_B$ gives

$$
2D_{B\to A}\le \max_{O_A}\|[O_A(t),X_B]\|,
$$

where $O_A$ ranges over unit-norm transverse Pauli observables. This follows by taking the optimal equatorial spin direction for the difference of the receiving probe states. Their populations coincide.

Number the sites $0,\ldots,N+1$. Define $C_k(t)$ as the supremum of $\|[O(t),X_B]\|/2$ over norm-one operators supported on $0,\ldots,k$. For $k<N+1$, remove the bond $h_k$ crossing from $k$ to $k+1$. The cut evolution of $O$ commutes with $X_B$. In the Duhamel formula for the difference between full and cut evolution, the integrand is full evolution for time $s$ of a commutator between $h_k$ and the cut-evolved $O$. That commutator has support through $k+1$ and norm bounded by $2\|h_k-c_k I\|$ for any scalar $c_k$. Consequently

$$
C_k(t)\le 2\|h_k-c_k I\|\int_0^t C_{k+1}(s)\,ds,\qquad C_{N+1}\le1 .
$$

Each probe bond has norm $g/4$. At $\Delta=1/2$ the bulk bond eigenvalues in units of $J$ are $1/8,1/8,3/8,-5/8$. Subtracting their spectral midpoint $-1/8$ gives norm $1/2$. Integrating over the $N+1$ bonds gives the all-orders estimate

$$
D\le B_N(\tau)=\min\left(1,\frac{(g/J)^2}{4}\frac{\tau^{N+1}}{(N+1)!}\right).
$$

For the parity preparation, $B_N\le Q$ guarantees separability. The dashed curve is the first resolved positive-time crossing of $B_N$ above the numerically evaluated $Q$. The inequality is analytical, and the crossing times are numerical. The comparison uses information about the initial state through $Q$. The dashed curve cannot be used to bound the odd fixed-magnetization series.

Combining this with Section 2 gives $\mathcal N_{++}\le B_N/2$ for arbitrary bulk preparations. For the parity preparation the stronger implication is

$$
B_N(\tau)\le Q(\tau)\quad\Longrightarrow\quad\mathcal N_{++}(\tau)=0.
$$

For $N=10$, the slide estimate gives $1.079$, the bound first reaches the threshold at $5.434$, and the actual onset occurs at $8.869$. The interval between the last two times shows how much earlier the bound allows entanglement than the bulk dynamics produces it.

## 8. Finite-size dependence

All entries are in units of $Jt$. The third column uses only the parity preparation.

| Bulk spins | Slide 23 scale | Bound meets threshold | Parity onset | Fixed magnetization onset |
|---:|---:|---:|---:|---:|
| 3 | 0.392 | 2.762 | 6.400 | 2.099 |
| 4 | 0.491 | 2.943 | 3.916 | 3.916 |
| 5 | 0.589 | 3.612 | 8.784 | 4.860 |
| 6 | 0.687 | 3.854 | 5.514 | 5.514 |
| 7 | 0.785 | 4.388 | 13.465 | 6.468 |
| 8 | 0.883 | 4.656 | 7.199 | 7.199 |
| 9 | 0.981 | 5.150 | 16.325 | 8.130 |
| 10 | 1.079 | 5.434 | 8.869 | 8.869 |

The even sizes have a least-squares fit $\tau_*=0.827095 N+0.584908$. The odd parity fit is $\tau_*=1.722849 N+0.906157$, with larger residuals. For a definite magnetization at each size, fitting only $5\le N\le10$ gives $\tau_*=0.817871 N+0.705896$. These are descriptive fits over short sequences. No asymptotic exponent or Lieb–Robinson velocity has been extracted.

The most revealing comparison is at $N=9$. Changing the ground-state preparation shifts the onset from $8.130$ to $16.325$ at the same energy and with identical couplings. The locality bound on the signal is unchanged. Averaging the two magnetization sectors delays the appearance of probe entanglement.

### Reproducibility

[XXZ_onset_analysis.zip](https://chatgpt.com/library?file_id=libfile_6accda3f83b48191813515a6f4b89e93&account_id=personal) contains the Python calculation, onset and time-series CSV tables, both figures in PNG and vector PDF formats, and instructions for reproducing the scan.

## References

1. J. I. de Vicente and A. Streltsov, [Genuine quantum coherence](https://arxiv.org/abs/1511.08346), J. Phys. A 50, 045301 (2017).
2. F. Verstraete, J. Dehaene and B. De Moor, [Local filtering operations on two qubits](https://arxiv.org/abs/quant-ph/0011111), Phys. Rev. A 64, 010101(R) (2001).
3. For related work on mutual causal influence in a different mediator model, see Y. Hidaka, S. Iso and K. Shimada, [Entanglement generation and decoherence in a two-qubit system mediated by a relativistic quantum field](https://doi.org/10.1103/PhysRevD.107.085003), Phys. Rev. D 107, 085003 (2023).

The bounds and symmetry reduction above are derived here for this setup. No priority claim is made.
