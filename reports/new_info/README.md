Run python reproduce.py for all four figures. The N=10 comparison uses direct partial transposes at 1001 times. The original single-size plot is regenerated with refreshed formatting. Run python xxz_onsets.py for only the size scan.

# XXZ probe entanglement and locality for 3 to 10 bulk spins

Run `python xxz_onsets.py` with NumPy, SciPy and Matplotlib installed. It creates two figures (PNG and vector PDF), onsets.csv and curves.csv in the current directory. All times in the CSV files are $\tau=Jt$. The 0.01 plotting grid is a subset of the 0.002 search grid. Roots are refined using the conditional propagators.

## Model and initial state

The bulk Hamiltonian is the open XXZ chain of slide 2 in friday_beamer.pdf, with $S^\mu=\sigma^\mu/2$, $\Delta=1/2$, $J=1$ and no boundary fields. Two additional probes in $|++\rangle$ couple via $g S_A^z S_1^z+g S_N^zS_B^z$ with $g=0.1$. For $a=(a_A,a_B)$ in the order $00,01,10,11$, evolve under

$$
H_a=H_E+\tfrac{g}{2}\left[(-1)^{a_A} S_1^z+(-1)^{a_B} S_N^z\right].
$$

For even $N$ the ground state is unique with $M=0$. For odd $N$, let $|g_+\rangle$ have $M=1/2$, $F=\prod_j X_j$ and $|g_-\rangle=F|g_+\rangle$. The parity panels use $(|g_+\rangle+|g_-\rangle)/\sqrt2$. The other spin-flip parity gives the same result. Each $H_a$ preserves $M$, so tracing the bulk eliminates all cross terms between the sectors. The resulting channel is the equal mixture of the two definite-magnetization channels. The extra series in the scaling plot uses just $|g_+\rangle$ for odd sizes. Its partner yields the same negativity, since the two outputs differ by local spin flips. Mixing their outputs can reduce negativity.

## Threshold and numerics

Write $\phi_a=e^{-iH_at}|n\rangle$, $\Gamma_{ab}=\langle\phi_b|\phi_a\rangle$ and $\rho_{AB}=\Gamma/4$. For the parity preparation, reflection and spin flip give the same conditional distinguishability in both directions,

$$
D=|\Gamma_{13}-\Gamma_{24}|/2=|\Gamma_{12}-\Gamma_{34}|/2.
$$

If $F|n\rangle=x|n\rangle$, the conditional probability of opposite bulk spin-flip parity is $\ell_a=\langle\phi_a|(1-xF)/2|\phi_a\rangle=\|\phi_a-\phi_{\bar a}\|^2/4$, with $\bar a$ the bitwise complement. The odd block of the probe partial transpose has diagonal entries $\ell_{01}/2,\ell_{00}/2$ and off-diagonal magnitude $D/2$. The even block is positive by positivity of $\Gamma$. Thus

$$
\mathcal N=\frac14\left[\sqrt{(\ell_{00}-\ell_{01})^2+4D^2}-\ell_{00}-\ell_{01}\right]_+,\qquad
\mathcal N>0\iff D>Q=\sqrt{\ell_{00}\ell_{01}} .
$$

For the odd fixed-$M$ preparation, use direct partial transposition. The parity threshold does not apply. For both preparations, the code finds the first positive lobe with a value over $10^{-12}$, then refines the zero of the signed function with Brent's method. The 0.01 and 0.002 grids agree within $10^{-8}$ in the refined roots. This finite scan cannot exclude arbitrarily narrow features. Direct partial transpose and the parity expression agreed to within $7\times10^{-16}$ in absolute negativity over all sampled sizes and times. The onset means the infimum of entangled times, with zero negativity at a continuous crossing.

## What the locality curves mean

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

## Finite-size interpretation

The even sizes have a least-squares fit $\tau_*=0.827095 N+0.584908$. The odd parity fit is $\tau_*=1.722849 N+0.906157$, with larger residuals. For a definite magnetization at each size, fitting only $5\le N\le10$ gives $\tau_*=0.817871 N+0.705896$. These are descriptive fits over short sequences. No asymptotic exponent or Lieb–Robinson velocity has been extracted.
