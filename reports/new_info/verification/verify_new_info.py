"""Independent verification of reports/new_info (numpy only, no scipy).

Everything is rebuilt from scratch in the FULL 2^N bulk space (Kronecker products,
explicit spin-flip and reflection permutations), not from the sector code of
xxz_onsets.py. Run from this folder:  python verify_new_info.py
Writes verify_results.json next to this script.
"""
import json, math, os, sys, time
import numpy as np

rng = np.random.default_rng(12345)
OUT = {}
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.dirname(HERE)          # reports/new_info
g, Delta, J = 0.1, 0.5, 1.0

sx = np.array([[0, 1], [1, 0]], complex) / 2
sy = np.array([[0, -1j], [1j, 0]]) / 2
sz = np.diag([0.5, -0.5]).astype(complex)
I2 = np.eye(2)
X2 = 2 * sx


def op(o, j, n):
    m = np.array([[1.0 + 0j]])
    for k in range(n):
        m = np.kron(m, o if k == j else I2)
    return m


def zdiag(j, n):  # diagonal of S^z_j, site 0 = most significant bit
    idx = np.arange(2 ** n)
    return 0.5 - ((idx >> (n - 1 - j)) & 1)


def bulk_H(N, D=Delta):
    H = np.zeros((2 ** N, 2 ** N), complex)
    for j in range(N - 1):
        H += J * (op(sx, j, N) @ op(sx, j + 1, N) + op(sy, j, N) @ op(sy, j + 1, N)
                  + D * op(sz, j, N) @ op(sz, j + 1, N))
    return H


def perm_F(N):
    return np.arange(2 ** N) ^ (2 ** N - 1)


def perm_R(N):
    idx = np.arange(2 ** N)
    out = np.zeros_like(idx)
    for j in range(N):
        out |= ((idx >> j) & 1) << (N - 1 - j)
    return out


def ptB(rho):  # rho (...,4,4), index a = 2*aA + aB
    r = rho.reshape(rho.shape[:-2] + (2, 2, 2, 2))
    return np.swapaxes(r, -1, -3).reshape(rho.shape)


def lam_min(G):
    return np.linalg.eigvalsh(ptB(G / 4))[..., 0]


def neg(G):
    return np.maximum(0.0, -lam_min(G))


def concurrence(rho):
    yy = np.kron(2 * sy, 2 * sy)
    R = rho @ yy @ rho.conj() @ yy
    ev = np.sqrt(np.abs(np.sort(np.linalg.eigvals(R).real)[::-1]))
    return max(0.0, ev[0] - ev[1] - ev[2] - ev[3])


def rand_schur(k=None):
    """random 4x4 PSD matrix with unit diagonal = Gram matrix of unit vectors"""
    k = k or rng.integers(1, 6)
    V = rng.normal(size=(4, k)) + 1j * rng.normal(size=(4, k))
    V /= np.linalg.norm(V, axis=1, keepdims=True)
    return V @ V.conj().T


def record(key, val):
    OUT[key] = val
    print(f"[{key}] {val}")
    sys.stdout.flush()


# --------------------------------------------------------------------------
# A. channel-level algebra (Sections 1-3 of XXZ_fixed_points_and_entanglement.md)
# --------------------------------------------------------------------------
def section_algebra(ns=20000):
    Z = np.diag([1, -1])
    worst_id = worst_prop = 0.0
    viol = 0
    ratio_max = 0.0
    m2_err = 0.0
    filt_err = conc_err = 0.0
    sep_viol = 0
    for _ in range(ns):
        G = rand_schur()
        # (I x X) G^{T_B} (I x X) - G = [[0, dZ],[d* Z, 0]],  d = G24 - G13
        IX = np.kron(I2, X2.real)
        Dm = IX @ ptB(G) @ IX - G
        d = G[1, 3] - G[0, 2]
        pred = np.block([[np.zeros((2, 2)), d * Z], [np.conj(d) * Z, np.zeros((2, 2))]])
        worst_id = max(worst_id, np.abs(Dm - pred).max())
        # proposition N <= min(D_BA, D_AB)/2
        N_ = neg(G)
        DBA = abs(G[0, 2] - G[1, 3]) / 2
        DAB = abs(G[0, 1] - G[2, 3]) / 2
        bound = min(DBA, DAB) / 2
        if N_ > bound + 1e-13:
            viol += 1
        if bound > 1e-6:
            ratio_max = max(ratio_max, N_ / bound)
        # second moment identity
        u0, u1 = G[0, 2], G[1, 3]
        m2 = lambda u: (1 + abs(u) ** 2) / 4
        ub = (u0 + u1) / 2
        lhs = DBA ** 2
        rhs = 4 * ((m2(u0) + m2(u1)) / 2 - m2(ub))
        m2_err = max(m2_err, abs(lhs - rhs))
        # local output of |++> run is sigma_bar
        rhoA = np.einsum('ijkj->ik', (G / 4).reshape(2, 2, 2, 2))
        m2_err = max(m2_err, abs(rhoA[0, 1] - ub / 2))
        # Section 3: filters and concurrence law
        a = rng.normal(size=2) + 1j * rng.normal(size=2); a /= np.linalg.norm(a)
        b = rng.normal(size=2) + 1j * rng.normal(size=2); b /= np.linalg.norm(b)
        v = np.kron(a, b)
        out = G * np.outer(v, v.conj())
        F = np.kron(np.sqrt(2) * np.diag(a), np.sqrt(2) * np.diag(b))
        filt_err = max(filt_err, np.abs(out - F @ (G / 4) @ F.conj().T).max())
        c1 = concurrence(out)
        c0 = concurrence(G / 4)
        conc_err = max(conc_err, abs(c1 - 4 * abs(a[0] * a[1] * b[0] * b[1]) * c0))
        # pinned probe -> separable
        p = np.kron(np.array([1, 0]), b)
        if neg(G * np.outer(p, p.conj())) > 1e-13:
            sep_viol += 1
    # Ising gate saturation
    sat = 0.0
    for Phi in np.linspace(0, 2 * np.pi, 721):
        s = np.array([.5, .5, -.5, -.5]), np.array([.5, -.5, .5, -.5])
        th = Phi * s[0] * s[1]
        G = np.exp(-1j * (th[:, None] - th[None, :]))
        DBA = abs(G[0, 2] - G[1, 3]) / 2
        sat = max(sat, abs(neg(G) - DBA / 2))
        # concurrence of Ising state = |sin(Phi/2)|
        sat = max(sat, abs(concurrence(G / 4) - abs(np.sin(Phi / 2))))
    # moments <a|rho^k|a> invariant under diagonal unitaries
    G = rand_schur(4)
    Dg = np.diag(np.exp(1j * rng.normal(size=4)))
    mom = max(abs(np.diag(np.linalg.matrix_power(G / 4, k)) -
                  np.diag(np.linalg.matrix_power(Dg @ (G / 4) @ Dg.conj().T, k))).max()
              for k in range(1, 6))
    # Sec 1: Gram factorisation gives diagonal Kraus that reproduce the Schur map
    G = rand_schur(3)
    w, U = np.linalg.eigh(G)
    K = [np.diag(np.sqrt(max(x, 0)) * U[:, i]) for i, x in enumerate(w)]
    rho = rand_schur(4) / 4
    kraus_err = np.abs(sum(k @ rho @ k.conj().T for k in K) - G * rho).max()
    tp_err = np.abs(sum(k.conj().T @ k for k in K) - np.eye(4)).max()
    record('A_identity_IX_partial_transpose_max_err', float(worst_id))
    record('A_prop_N_le_minD_over2_violations', int(viol))
    record('A_prop_max_ratio_N_over_bound_random', float(ratio_max))
    record('A_ising_saturation_and_concurrence_max_err', float(sat))
    record('A_second_moment_identity_max_err', float(m2_err))
    record('A_filter_identity_max_err', float(filt_err))
    record('A_concurrence_law_max_err', float(conc_err))
    record('A_pinned_input_entangled_count', int(sep_viol))
    record('A_diag_unitary_moment_invariance_err', float(mom))
    record('A_gram_kraus_err', [float(kraus_err), float(tp_err)])
    record('A_random_samples', ns)


# --------------------------------------------------------------------------
# B. XXZ bulk: ground states, symmetries, Gamma(t), onsets
# --------------------------------------------------------------------------
class Bulk:
    def __init__(self, N):
        self.N = N
        n = N
        HE = bulk_H(N)
        self.HE = HE
        self.Fp, self.Rp = perm_F(N), perm_R(N)
        Mdiag = sum(zdiag(j, n) for j in range(n))
        self.Mdiag = Mdiag
        E, V = np.linalg.eigh(HE)
        self.E0 = E[0]
        self.deg = int(np.sum(E < E[0] + 1e-9))
        self.gap = float(E[self.deg] - E[0])
        Mtarget = 0.0 if N % 2 == 0 else 0.5
        mask = np.abs(Mdiag - Mtarget) < 1e-9
        Hs = HE[np.ix_(mask, mask)]
        e, v = np.linalg.eigh(Hs)
        self.sector_gap = float(e[1] - e[0])
        gp = np.zeros(2 ** n, complex); gp[mask] = v[:, 0]
        self.gp = gp
        self.E_sector = e[0]
        z1, zN = zdiag(0, n), zdiag(n - 1, n)
        self.spec = []
        for sA, sB in [(.5, .5), (.5, -.5), (-.5, .5), (-.5, -.5)]:
            Ha = HE + np.diag(g * (sA * z1 + sB * zN))
            self.spec.append(np.linalg.eigh(Ha))

    def prep(self, kind):
        gp = self.gp
        if kind == 'fixed':
            return gp
        if kind == 'minus':          # spin-flip partner
            return gp[self.Fp]
        if self.N % 2 == 0:
            return gp                # even: unique M=0 ground state
        gm = gp[self.Fp]
        return (gp + gm) / np.sqrt(2) if kind == 'parity' else (gp - gm) / np.sqrt(2)

    def phis(self, psi, t):
        t = np.atleast_1d(t)
        out = []
        for e, U in self.spec:
            c = U.conj().T @ psi
            keep = np.abs(c) > 1e-14
            ph = np.exp(-1j * np.outer(t, e[keep])) * c[keep]
            out.append(ph @ U[:, keep].T)      # (T, d) amplitudes
        return np.array(out)                   # (4, T, d)

    def quantities(self, psi, t):
        P = self.phis(psi, t)
        G = np.einsum('atd,btd->tab', P, P.conj())   # G[t,a,b] = <phi_b|phi_a>
        Fpsi = psi[self.Fp]
        x = np.vdot(psi, Fpsi).real                  # F eigenvalue if eigenstate
        Fexp = np.einsum('atd,atd->ta', P.conj(), P[:, :, self.Fp]).real
        ell = (1 - x * Fexp) / 2
        return G, ell, x


def onset_bisect(fun, t_lo, t_hi, tol=1e-12):
    flo = fun(t_lo)
    for _ in range(200):
        tm = 0.5 * (t_lo + t_hi)
        fm = fun(tm)
        if (fm > 0) == (flo > 0):
            t_lo, flo = tm, fm
        else:
            t_hi = tm
        if t_hi - t_lo < tol:
            break
    return 0.5 * (t_lo + t_hi)


def first_lobe(tg, f, floor=0.0):
    pos = np.where(f > floor)[0]
    if len(pos) == 0:
        return None
    i = pos[0]
    while i > 0 and f[i - 1] > 0:
        i -= 1
    return i


def section_bulk(tmax=20.0, dt=0.005):
    tg = np.linspace(0, tmax, int(round(tmax / dt)) + 1)
    res = {}
    t_start = time.time()
    for N in range(3, 11):
        B = Bulk(N)
        info = {'E0': float(B.E0), 'full_degeneracy': B.deg, 'gap_full': B.gap,
                'gap_in_sector': B.sector_gap,
                'sector_E_equals_E0': bool(abs(B.E_sector - B.E0) < 1e-9)}
        # symmetry eigenvalues of preparations
        prepkinds = ['parity', 'fixed'] + (['other_parity', 'minus'] if N % 2 else [])
        data = {}
        for kind in prepkinds:
            psi = B.prep(kind)
            Fx = np.vdot(psi, psi[B.Fp]); Rx = np.vdot(psi, psi[B.Rp])
            G, ell, x = B.quantities(psi, tg)
            data[kind] = (G, ell, x)
            info[f'{kind}_F_expect'] = float(Fx.real)
            info[f'{kind}_R_expect'] = float(Rx.real)
        # -------- parity preparation: structure, threshold, formula
        G, ell, x = data['parity']
        z = G[:, 0, 1]
        struct = max(np.abs(G[:, 0, 2] - z).max(), np.abs(G[:, 1, 0] - z.conj()).max(),
                     np.abs(G[:, 1, 3] - z.conj()).max(), np.abs(G[:, 2, 3] - z.conj()).max(),
                     np.abs(G[:, 3, 1] - z).max(), np.abs(G[:, 3, 0] - G[:, 0, 3]).max(),
                     np.abs(G[:, 0, 3].imag).max(), np.abs(G[:, 1, 2].imag).max())
        r, s = G[:, 0, 3].real, G[:, 1, 2].real
        DBA = np.abs(G[:, 0, 2] - G[:, 1, 3]) / 2
        DAB = np.abs(G[:, 0, 1] - G[:, 2, 3]) / 2
        Dim = np.abs(z.imag)
        l00, l01 = ell[:, 0], ell[:, 1]
        rs_err = max(np.abs(r - (1 - 2 * l00)).max(), np.abs(s - (1 - 2 * l01)).max())
        Q = np.sqrt(np.clip(l00 * l01, 0, None))
        Nform = np.maximum(0, (np.sqrt((l00 - l01) ** 2 + 4 * DBA ** 2) - l00 - l01) / 4)
        Npt = neg(G)
        # odd / even block of rho^{T_B}
        e1 = np.array([1, 0, 0, -1]) / np.sqrt(2); e2 = np.array([0, 1, -1, 0]) / np.sqrt(2)
        f1 = np.array([1, 0, 0, 1]) / np.sqrt(2); f2 = np.array([0, 1, 1, 0]) / np.sqrt(2)
        RT = ptB(G / 4)
        ob = np.einsum('i,tij,j->t', e1, RT, e1), np.einsum('i,tij,j->t', e2, RT, e2), \
            np.einsum('i,tij,j->t', e1, RT, e2)
        odd_err = max(np.abs(ob[0] - l01 / 2).max(), np.abs(ob[1] - l00 / 2).max(),
                      np.abs(ob[2] - (-1j * z.imag / 2)).max())
        mix = max(np.abs(np.einsum('i,tij,j->t', a, RT, b)).max()
                  for a in (e1, e2) for b in (f1, f2))
        evb = np.array([[np.einsum('i,tij,j->t', a, 4 * RT, b) for b in (f1, f2)] for a in (f1, f2)])
        # basis (f1, f2): <00|rho^TB|11> = Gamma_{01,10}/4 = s/4, so diag = (1+s, 1+r)
        even_err = max(np.abs(evb[0, 0] - (1 + s)).max(), np.abs(evb[1, 1] - (1 + r)).max(),
                       np.abs(evb[0, 1] - 2 * z.real).max())
        even_min_det = float(((1 + r) * (1 + s) - 4 * np.abs(z) ** 2).min())
        info.update({
            'parity_x': float(x),
            'struct_err': float(struct),
            'D_BA_eq_D_AB_eq_ImZ_err': float(max(np.abs(DBA - DAB).max(), np.abs(DBA - Dim).max())),
            'r_s_from_ell_err': float(rs_err),
            'odd_block_err': float(odd_err), 'even_block_err': float(even_err),
            'odd_even_mixing_max': float(mix), 'min_(1+r)(1+s)-4|z|^2': even_min_det,
            'formula_vs_PT_max_err': float(np.abs(Nform - Npt).max()),
            'min_r': float(r.min()), 'min_s': float(s.min()),
            'max_negativity_parity': float(Npt.max()),
        })
        # LR bound D <= B_N
        BN = g ** 2 / 4 * tg ** (N + 1) / math.factorial(N + 1)
        info['max_D_minus_BN'] = float((DBA - np.minimum(BN, 1)).max())
        pos = tg > 0.3
        info['min_BN_over_D(t>0.3)'] = float((BN[pos] / np.maximum(DBA[pos], 1e-300)).min())
        info['prop_violation_parity'] = float((Npt - DBA / 2).max())
        # short-time power of D
        sel = (tg >= 0.2) & (tg <= 0.6)
        slope = np.polyfit(np.log(tg[sel]), np.log(DBA[sel]), 1)[0]
        info['D_loglog_slope_0.2_0.6'] = float(slope)
        info['D_over_BN_at_t0.2'] = float(DBA[np.argmin(abs(tg - .2))] / BN[np.argmin(abs(tg - .2))])

        # ---- onsets
        def f_par(t):
            Gt, et, _ = B.quantities(B.prep('parity'), t)
            DD = abs(Gt[0, 0, 2] - Gt[0, 1, 3]) / 2
            return DD - math.sqrt(max(et[0, 0] * et[0, 1], 0))

        def f_fix(t):
            Gt, _, _ = B.quantities(B.prep('fixed'), t)
            return -lam_min(Gt)[0]

        def f_lr(t):
            Gt, et, _ = B.quantities(B.prep('parity'), t)
            return min(1, g ** 2 / 4 * t ** (N + 1) / math.factorial(N + 1)) - \
                math.sqrt(max(et[0, 0] * et[0, 1], 0))

        sig_par = DBA - Q
        Gf = data['fixed'][0]
        sig_fix = -lam_min(Gf)
        sig_lr = np.minimum(BN, 1) - Q
        on = {}
        for name, sig, fun, floor in [('parity', sig_par, f_par, 1e-12), ('fixed_M', sig_fix, f_fix, 1e-12),
                                      ('LR_crossing', sig_lr, f_lr, 1e-12)]:
            i = first_lobe(tg, sig, floor)
            on[name] = onset_bisect(fun, tg[i - 1], tg[i])
            # anything positive at all before that lobe (no floor)?
            i0 = first_lobe(tg, sig, 0.0)
            on[name + '_earliest_positive_grid_time'] = float(tg[i0]) if i0 is not None else None
            on[name + '_max_signal_before_onset'] = float(sig[tg < on[name] - dt].max()) if np.any(tg < on[name] - dt) else None
        # zero time: everything identically 0 at t=0; skip t=0 for "earliest positive"
        info['onsets'] = on
        # odd N: partner and other parity give the same negativity
        if N % 2:
            Gm = data['minus'][0]
            info['partner_same_negativity_err'] = float(np.abs(neg(Gm) - neg(Gf)).max())
            info['partner_is_complement_err'] = float(np.abs(Gm - Gf[:, ::-1, ::-1]).max())
            info['other_parity_same_G_err'] = float(np.abs(data['other_parity'][0] - G).max())
            info['parity_G_is_average_err'] = float(np.abs(G - (Gf + Gm) / 2).max())
            info['max_negativity_fixed'] = float(neg(Gf).max())
        res[N] = info
        print(f"N={N} done ({time.time() - t_start:.0f}s): onsets {on['parity']:.9f} {on['fixed_M']:.9f} {on['LR_crossing']:.9f}")
        sys.stdout.flush()
        # keep a few time points for csv comparison
        res[N]['_samples'] = {'t': tg[::200].tolist(), 'D': DBA[::200].tolist(), 'Q': Q[::200].tolist(),
                              'Npar': Npt[::200].tolist(), 'Nfix': neg(Gf)[::200].tolist(),
                              'l00': l00[::200].tolist(), 'l01': l01[::200].tolist()}
    return res


# --------------------------------------------------------------------------
# C. Lieb-Robinson operator bound in the full probe+bulk space
# --------------------------------------------------------------------------
def bond_norm_mid(D):
    ev = np.array([D / 4, D / 4, .5 - D / 4, -.5 - D / 4]) * J
    return (ev.max() - ev.min()) / 2, ev


def section_LR():
    out = {}
    _, ev = bond_norm_mid(0.5)
    out['bulk_bond_eigs_Delta_half'] = sorted(ev.tolist())
    h = op(sx, 0, 2) @ op(sx, 1, 2) + op(sy, 0, 2) @ op(sy, 1, 2) + 0.5 * op(sz, 0, 2) @ op(sz, 1, 2)
    out['bulk_bond_eigs_numeric'] = sorted(np.linalg.eigvalsh(h).round(12).tolist())
    out['bulk_bond_midpoint_norm'] = bond_norm_mid(0.5)[0]
    out['probe_bond_norm_g_over_4'] = float(np.abs(np.linalg.eigvalsh(g * op(sz, 0, 2) @ op(sz, 1, 2))).max())
    out['slide_v_6h'] = 6 * (2 + abs(0.5)) / 4
    rows = []
    for gg, DD in [(0.1, 0.5), (1.0, 0.5), (1.0, -1.7)]:
        hb, _ = bond_norm_mid(DD)
        for N in range(3, 7):
            n = N + 2                       # sites A,1..N,B
            H = np.zeros((2 ** n, 2 ** n), complex)
            for j in range(1, N):
                H += J * (op(sx, j, n) @ op(sx, j + 1, n) + op(sy, j, n) @ op(sy, j + 1, n)
                          + DD * op(sz, j, n) @ op(sz, j + 1, n))
            H += gg * (op(sz, 0, n) @ op(sz, 1, n) + op(sz, N, n) @ op(sz, N + 1, n))
            E, V = np.linalg.eigh(H)
            OX, OY = op(X2, 0, n), op(2 * sy, 0, n)
            XB = op(X2, N + 1, n)
            worst = 0.0
            ratios = []
            for t in [0.05, 0.1, 0.2, 0.4, 0.8, 1.5, 3.0]:
                U = (V * np.exp(-1j * E * t)) @ V.conj().T
                KX = U.conj().T @ OX @ U; KY = U.conj().T @ OY @ U
                CX = KX @ XB - XB @ KX; CY = KY @ XB - XB @ KY
                best = max(np.linalg.norm(np.cos(th) * CX + np.sin(th) * CY, 2)
                           for th in np.linspace(0, np.pi, 91))
                C0 = best / 2
                bound = min(1.0, (gg / 2) ** 2 * (2 * hb) ** (N - 1) * t ** (N + 1) / math.factorial(N + 1))
                worst = max(worst, C0 - bound)
                ratios.append(C0 / bound)
            rows.append({'g': gg, 'Delta': DD, 'N': N, 'max(C0-bound)': float(worst),
                         'C0/bound at t=0.05..3': [float(x) for x in ratios]})
    out['commutator_vs_bound'] = rows
    # Section 4 equality 2 D_BA = max_O |<O(t) - X O(t) X>| on |+0> x n, N=4 ground state
    N = 4; n = N + 2
    B = Bulk(N)
    psiE = B.prep('parity')
    plus = np.array([1, 1]) / np.sqrt(2); zero = np.array([1, 0])
    H = np.zeros((2 ** n, 2 ** n), complex)
    for j in range(1, N):
        H += J * (op(sx, j, n) @ op(sx, j + 1, n) + op(sy, j, n) @ op(sy, j + 1, n)
                  + Delta * op(sz, j, n) @ op(sz, j + 1, n))
    H += g * (op(sz, 0, n) @ op(sz, 1, n) + op(sz, N, n) @ op(sz, N + 1, n))
    E, V = np.linalg.eigh(H)
    psi0 = np.kron(np.kron(plus, psiE), zero)
    OX, OY, XB = op(X2, 0, n), op(2 * sy, 0, n), op(X2, N + 1, n)
    errs = []
    for t in [2.0, 5.0, 9.0, 14.0]:
        U = (V * np.exp(-1j * E * t)) @ V.conj().T
        best = 0
        for th in np.linspace(0, np.pi, 721):
            O = np.cos(th) * OX + np.sin(th) * OY
            Ot = U.conj().T @ O @ U
            best = max(best, abs(np.vdot(psi0, (Ot - XB @ Ot @ XB) @ psi0)))
        G, _, _ = B.quantities(psiE, t)
        DBA = abs(G[0, 0, 2] - G[0, 1, 3]) / 2
        errs.append(abs(best - 2 * DBA) / max(2 * DBA, 1e-30))
    out['sec4_equality_rel_err_N4 (theta grid 721)'] = [float(e) for e in errs]
    for k, v in out.items():
        print(f"[C:{k}] {v}")
    return out


# --------------------------------------------------------------------------
# D. mixed reflection-symmetric state in one flip sector (Sec 5 remark)
# --------------------------------------------------------------------------
def section_mixed():
    N = 6
    B = Bulk(N)
    d = 2 ** N
    W = rng.normal(size=(d, 12)) + 1j * rng.normal(size=(d, 12))
    W = W @ W.conj().T
    Fm = np.eye(d)[B.Fp]; Rm = np.eye(d)[B.Rp]
    W = W + Rm @ W @ Rm.T
    gs = B.prep('fixed')                      # N=6 ground state: F = R = -1
    x = np.vdot(gs, gs[B.Fp]).real
    P = (np.eye(d) + x * Fm) / 2               # project onto the ground state's flip sector
    om = P @ W @ P
    om /= np.trace(om).real
    om = 0.97 * np.outer(gs, gs.conj()) + 0.03 * om   # mostly ground state, still mixed
    assert np.abs(Rm @ om @ Rm.T - om).max() < 1e-12 and np.abs(Fm @ om @ Fm.T - om).max() < 1e-12
    t = np.linspace(0, 20, 401)
    w, V = np.linalg.eigh(om)
    G = 0; ell = 0
    for p, v in zip(w, V.T):
        if p < 1e-12:
            continue
        Gi, li, x = B.quantities(v, t)
        G = G + p * Gi; ell = ell + p * li
    DBA = np.abs(G[:, 0, 2] - G[:, 1, 3]) / 2
    l00, l01 = ell[:, 0], ell[:, 1]
    Nform = np.maximum(0, (np.sqrt((l00 - l01) ** 2 + 4 * DBA ** 2) - l00 - l01) / 4)
    res = {'formula_vs_PT_err': float(np.abs(Nform - neg(G)).max()),
           'r_from_ell_err': float(np.abs(G[:, 0, 3].real - (1 - 2 * l00)).max()),
           'max_negativity': float(neg(G).max()),
           'rank_of_state': int(np.sum(w > 1e-12))}
    print('[D]', res)
    return res


# --------------------------------------------------------------------------
# E. files: csv / log / md table / fits
# --------------------------------------------------------------------------
def section_files(bulk):
    import csv
    out = {}
    rows = list(csv.DictReader(open(os.path.join(SRC, 'onsets.csv'))))
    diffs = []
    for r in rows:
        N = int(r['N'])
        on = bulk[N]['onsets']
        diffs.append({'N': N,
                      'parity': abs(float(r['Jt_onset_spin_flip_parity']) - on['parity']),
                      'fixed_M': abs(float(r['Jt_onset_fixed_M']) - on['fixed_M']),
                      'LR_crossing': abs(float(r['Jt_LR_threshold_crossing_parity']) - on['LR_crossing']),
                      'slide23_scale': abs(float(r['Jt_slide23_scale']) - (N + 1) / (3.75 * math.e))})
    out['onsets_csv_vs_independent'] = diffs
    # curves.csv sample comparison
    cur = {}
    for r in csv.DictReader(open(os.path.join(SRC, 'curves.csv'))):
        cur[(int(r['N']), round(float(r['Jt']), 3))] = r
    mx = {'D': 0, 'Q': 0, 'Npar': 0, 'Nfix': 0, 'l00': 0, 'l01': 0}
    keys = {'D': 'D_parity', 'Q': 'threshold_parity', 'Npar': 'negativity_parity',
            'Nfix': 'negativity_fixed_M', 'l00': 'ell_00', 'l01': 'ell_01'}
    for N in range(3, 11):
        S = bulk[N]['_samples']
        for i, t in enumerate(S['t']):
            r = cur[(N, round(t, 3))]
            for k in mx:
                mx[k] = max(mx[k], abs(float(r[keys[k]]) - S[k][i]))
    out['curves_csv_max_abs_diff'] = mx
    out['curves_csv_rows'] = len(cur)
    # LR column of curves.csv
    lrerr = 0
    for (N, t), r in cur.items():
        lrerr = max(lrerr, abs(float(r['LR_upper_bound_D_capped']) -
                               min(1, g ** 2 / 4 * t ** (N + 1) / math.factorial(N + 1))))
    out['curves_csv_LR_column_err'] = lrerr
    # N10 comparison
    A = np.loadtxt(os.path.join(SRC, 'N10_comparison.csv'), delimiter=',', skiprows=1)
    out['N10_max_N_pp'] = float(A[:, 3].max())
    out['N10_max_pinned_inputs'] = float(np.abs(A[:, 4:]).max())
    out['N10_rows'] = int(A.shape[0])
    # fits
    on = np.array([[N, bulk[N]['onsets']['parity'], bulk[N]['onsets']['fixed_M']] for N in range(3, 11)])
    Nn = on[:, 0]
    out['fit_even_parity'] = np.polyfit(Nn[Nn % 2 == 0], on[Nn % 2 == 0, 1], 1).tolist()
    out['fit_odd_parity'] = np.polyfit(Nn[Nn % 2 == 1], on[Nn % 2 == 1, 1], 1).tolist()
    out['fit_odd_fixedM_only'] = np.polyfit(Nn[Nn % 2 == 1], on[Nn % 2 == 1, 2], 1).tolist()
    m = Nn >= 5
    out['fit_fixedM_N5_to_10'] = np.polyfit(Nn[m], on[m, 2], 1).tolist()
    for k, v in out.items():
        print(f"[E:{k}] {v}")
    return out


if __name__ == '__main__':
    t0 = time.time()
    section_algebra()
    OUT['B_bulk'] = section_bulk()
    OUT['C_LR'] = section_LR()
    OUT['D_mixed'] = section_mixed()
    OUT['E_files'] = section_files(OUT['B_bulk'])
    for N in OUT['B_bulk']:
        OUT['B_bulk'][N].pop('_samples', None)
    OUT['runtime_s'] = time.time() - t0
    json.dump(OUT, open(os.path.join(HERE, 'verify_results.json'), 'w'), indent=1, default=str)
    print('done', OUT['runtime_s'])
