"""First excited state of the M=0 sector, Delta=-1/2: is a negative rate needed for the entanglement of two edge probes?

Bulk H_E = sum_j [Sx Sx + Sy Sy + Delta Sz Sz] (open chain, J=1); probes in |++>, coupled by g S_A^z S_1^z + g S_B^z S_N^z.
Exact evolution (Lanczos with full reorthogonalization) of the two conditional states phi_00, phi_01; the others follow by flip F and reflection R.
  r=<phi_11|phi_00>, s=<phi_10|phi_01>, z=<phi_01|phi_00>, Phi=-2 arg z
  exact canonical rates: gamma_+=-r'/r, gamma_-=-s'/s, gamma_3=(r'/r+s'/s)/2-2 Re(z'/z)
Models compared with the exact negativity:
  cum    two cumulants
  best   largest negativity of any non-negative-rate model with the exact Phi that reproduces the minima of r and s
  clip   exact rates with the negative parts set to zero, exact Phi
  free   exact Phi, no noise at all
  jeff   constant J_eff S_A S_B, no noise
  bound  largest negativity of any non-negative-rate model with the exact Phi and no entanglement before the exact birth
Usage: python memory_window.py N [Delta=-0.5] [level=1] [Tmax=70] [Krylov=240]   -> data/win_N<N>_g<100g>.dat, data/summary_N<N>.csv
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); DT = .05
GS = (.05, .1, .15, .2)


class Chain:
    """M=0 sector of the open XXZ chain; matrix-free product, flip F and reflection R as index maps."""
    def __init__(self, N, D):
        idx = np.array([i for i in range(2**N) if bin(i).count('1') == N // 2]); loc = np.full(2**N, -1); loc[idx] = np.arange(len(idx))
        bits = (idx[:, None] >> np.arange(N)) & 1; self.z = z = .5 - bits; self.dim = len(idx); self.N = N
        self.diag = D * (z[:, :-1] * z[:, 1:]).sum(1)
        self.F = loc[idx ^ (2**N - 1)]; self.R = loc[(bits << np.arange(N)[::-1]).sum(1)]
        self.hop = [(k, loc[idx[k] ^ (3 << j)]) for j in range(N - 1) for k in [np.where(bits[:, j] != bits[:, j + 1])[0]]]

    def dot(self, v, x=0, y=0):
        """(H_E + x S_1^z + y S_N^z) v"""
        w = (self.diag + x * self.z[:, 0] + y * self.z[:, -1]) * v
        for a, b in self.hop: w[a] += .5 * v[b]
        return w

    def lanczos(self, v, m, x=0, y=0):
        """Krylov basis Q (rows, fully reorthogonalized), Ritz values e and vectors U of H_E + x S_1 + y S_N; |v| = norm."""
        m = min(m, self.dim); Q = np.zeros((m, self.dim)); al, be = [], []; nv = np.linalg.norm(v); Q[0] = v / nv
        for k in range(m):
            w = self.dot(Q[k], x, y); al.append(Q[k] @ w)
            for _ in range(2): w = w - (Q[:k + 1] @ w) @ Q[:k + 1]
            b = np.linalg.norm(w)
            if b < 1e-10 or k == m - 1: break
            be.append(b); Q[k + 1] = w / b
        k = len(al); e, U = np.linalg.eigh(np.diag(al) + np.diag(be[:k - 1], 1) + np.diag(be[:k - 1], -1)); return Q[:k], e, U, nv

    def level(self, k):
        """k-th eigenstate of the sector (dense up to N=12; otherwise Lanczos in each symmetry class F,R)."""
        if self.dim < 1000:
            E, V = np.linalg.eigh(np.array([self.dot(q) for q in np.eye(self.dim)])); return E[:k + 4], V[:, k]
        rng, got = np.random.default_rng(1), []
        for f in (1, -1):
            for p in (1, -1):
                v = rng.normal(size=self.dim); v = v + f * v[self.F]; v = v + p * v[self.R]; Q, e, U, _ = self.lanczos(v, 160)
                for n in range(3):                    # rounding can let another class leak in: keep only the right symmetry
                    q = U[:, n] @ Q; q /= np.linalg.norm(q)
                    if abs(q @ q[self.F] - f) + abs(q @ q[self.R] - p) < 1e-6: got.append((e[n], q))
        got.sort(key=lambda q: q[0]); psi = got[k][1] / np.linalg.norm(got[k][1])
        print(f'# residual of the level {np.linalg.norm(self.dot(psi) - got[k][0] * psi):.1e}'); return np.array([q[0] for q in got[:k + 4]]), psi


def branch(ch, psi, x, y, m):
    Q, e, U, _ = ch.lanczos(psi, m, x, y); return Q, e, U


def coef(t, e, U): return (np.exp(-1j * np.outer(t, e)) * U[0]) @ U.T          # coefficients of phi(t) in the Krylov basis


def overlaps(ch, psi, g, t, m):
    eF, eR = round(psi @ psi[ch.F]), round(psi @ psi[ch.R])
    Q0, e0, U0 = branch(ch, psi, g / 2, g / 2, m); Q1, e1, U1 = branch(ch, psi, g / 2, -g / 2, m); f0, f1 = coef(t, e0, U0), coef(t, e1, U1)
    q = lambda f, M, h: np.einsum('ti,ti->t', f.conj() @ M, h)
    return eF * q(f0, Q0[:, ch.F] @ Q0.T, f0).real, eR * q(f1, Q1[:, ch.R] @ Q1.T, f1).real, q(f1, Q1 @ Q0.T, f0)


def neg(r, s, D):
    a, b = (1 - r) / 2, (1 - s) / 2
    return np.maximum(0, (np.hypot(a - b, 2 * D) - a - b) / 4)


def edge_levels(ch, E, psi, m):
    """Transition energies w, and weights v_1^2, v_1 v_N of the levels reached by S_1^z from psi (Lanczos quadrature; exact for these sums)."""
    a, b = ch.z[:, 0] * psi, ch.z[:, -1] * psi; Q, e, U, nv = ch.lanczos(a, m); v1, vN = nv * U[0], (Q @ b) @ U
    k = abs(v1) > 1e-9; return e[k] - E, v1[k]**2, v1[k] * vN[k]


def cumulants(w, p, q, t):
    x = np.outer(t, w); c = 4 * np.sin(x / 2)**2 / w**2
    return c @ p, c @ q, (2 * t[:, None] / w - 2 * np.sin(x) / w**2) @ q     # C_11, C_1N, I_1N


def main(N, D, lev, Tmax, m):
    ch = Chain(N, D); E, psi = ch.level(lev); eF, eR = round(psi @ psi[ch.F]), round(psi @ psi[ch.R]); n = int(round(Tmax / DT)); t = DT * np.arange(n + 1)
    w, p, q = edge_levels(ch, E[lev], psi, m); C11, C1N, I = cumulants(w, p, q, t); run = np.maximum.accumulate; clip = lambda y: np.maximum(0, y)
    J = -2 * np.sum(q / w); o = np.argsort(-p / w**2)[:5]
    print(f'# N={N} dim={ch.dim} F={eF} R={eR} E={E} J_eff/g^2={J:.6f}\n# main levels w {w[o].round(4)} v1^2 {p[o].round(4)} sign {np.sign(q[o])} noise share {(p[o]/w[o]**2/np.sum(p/w**2)).round(3)} response -2v1vN/w {(-2*q[o]/w[o]).round(3)}')
    # window of interest, common to all g: first deep dip of s (first maximum of C_11-C_1N above 80% of its largest value) and its first return
    y = C11 - C1N; loc = np.where((y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:]) & (y[1:-1] > .8 * y.max()))[0] + 1; i0 = loc[0]; i1 = i0 + np.argmax(np.diff(y[i0:]) > 0)
    rows = []
    for g in GS:
        r, s, zz = overlaps(ch, psi, g, t, m)
        r[0] = s[0] = 1; zz[0] = 1
        ph = -2 * np.unwrap(np.angle(zz)); sn = abs(np.sin(ph / 2)); d = lambda y: np.gradient(y, DT, edge_order=2)
        gp, gm, g3 = -d(np.log(r)), -d(np.log(s)), .5 * d(np.log(r)) + .5 * d(np.log(s)) - 2 * d(np.log(abs(zz)))
        cr, cs, cz = np.exp(-g*g*(C11 + C1N)), np.exp(-g*g*(C11 - C1N)), np.exp(-g*g*C11/2 + .5j*g*g*I)
        ne, nc = neg(r, s, abs(zz.imag)), neg(cr, cs, abs(cz.imag))
        rm, sm = np.minimum.accumulate(r), np.minimum.accumulate(s)
        nb = neg(rm, sm, (rm * sm)**.25 * sn)
        ig = lambda y: np.r_[0, np.cumsum(DT * (y[1:] + y[:-1]) / 2)]
        rk, sk = np.exp(-ig(clip(gp))), np.exp(-ig(clip(gm))); nk = neg(rk, sk, (rk * sk)**.25 * np.exp(-ig(clip(g3)) / 2) * sn)
        need = np.zeros(n + 1)                                        # slack eps in r,s that a gamma>=0 model with the exact Phi needs to reach the exact negativity
        lo, hi = np.zeros(n + 1), np.ones(n + 1)
        for _ in range(40):
            x = (lo + hi) / 2; a_, b_ = np.minimum(1, rm + x), np.minimum(1, sm + x); good = neg(a_, b_, (a_ * b_)**.25 * sn) >= ne
            hi = np.where(good, x, hi); lo = np.where(good, lo, x)
        need = np.where(ne > 1e-9, hi, 0); nj = abs(np.sin(g * g * J * t / 2)) / 2
        birth = lambda y: t[np.argmax(y > 1e-6)] if (y > 1e-6).any() else np.inf
        tb = birth(ne); bd = np.where(t >= tb, np.maximum(0, sn - (sn[t <= tb].max() if tb < np.inf else 1)) / 2, 0)
        err = run(np.max([abs(r - cr), abs(s - cs), abs(zz - cz)], 0)); up = run(np.max([y - np.minimum.accumulate(y) for y in (r, s, abs(zz))], 0)) / 2
        i = i1
        rows.append(dict(N=N, g=g, J_over_g2=J, gap_below=E[lev]-E[lev-1] if lev else np.nan, gap_above=E[lev+1]-E[lev], F=eF, R=eR, t_dip=t[i0], s_dip=s[i0], t_back=t[i1], s_back=s[i1],
                         birth=tb, birth_cum=birth(nc), birth_best=birth(nb), birth_clip=birth(nk), N_ex=ne[i], N_cum=nc[i], N_best=nb[:i+1].max(), N_clip=nk[:i+1].max(),
                         N_free=sn[i]/2, N_bound=bd[i], err=err[i], floor=up[i], errN=abs(ne-nc)[:i+1].max(), min_gm=gm[:i+1].min(), int_gm=-np.log(s[i1]/s[i0]),
                         min_gp=gp[:i+1].min(), max_g3=abs(g3[:i+1]).max(), err70=err[-1], Phi=ph[i], cap_ratio=ne[i]/bd[i] if bd[i] > 0 else np.inf, eps_need=need[i], N_jeff=nj[i], absz_min=abs(zz[:i+1]).min()))
        k = np.arange(0, n + 1, 4)
        np.savetxt(os.path.join(HERE, 'data', f'win_N{N}_g{round(100*g):02d}.dat'),
                   np.c_[t, ne, nc, nb, nk, sn/2, bd, r, s, cs, cr, gm, gp, g3, -d(np.log(cs)), ph, abs(zz), abs(ne-nc), err, nj, need][k], fmt='%.6g',
                   header='t exact cum best clip free bound r s scum rcum gm gp g3 gmcum phi absz errN errG jeff need', comments='')
        print(' '.join(f'{a}={b:.5g}' for a, b in rows[-1].items()), flush=True)
    with open(os.path.join(HERE, 'data', f'summary_N{N}.csv'), 'w') as f:
        f.write(','.join(rows[0]) + '\n' + ''.join(','.join(repr(float(v)) for v in q.values()) + '\n' for q in rows))


if __name__ == '__main__':
    a = sys.argv; main(int(a[1]), float(a[2]) if len(a) > 2 else -.5, int(a[3]) if len(a) > 3 else 1, float(a[4]) if len(a) > 4 else 70, int(a[5]) if len(a) > 5 else 240)
