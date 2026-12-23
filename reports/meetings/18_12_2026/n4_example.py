"""Worked example N=4 (appendix): ground state (M=0) and spin-flip parity state built from the lowest M=+1 level.
Every block below is written by hand and compared with the full bulk Hamiltonian of xxz_common.
Writes long_time/n4_<state>_d<Delta>.dat: t, exact, corrected two-cumulant negativity, |error|, rigorous bound.
Usage: python n4_example.py"""
import os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
from long_time_entanglement import bulk_H, Channel, pt_min, two_cumulants, g, SA, SB

up = lambda M: np.maximum(0, -pt_min(M))


def closed(r, s, z):
    a, b, D = (1 - r) / 2, (1 - s) / 2, abs(z.imag)
    return np.maximum(0, (np.hypot(a - b, 2 * D) - a - b) / 4)


def blocks0(D, x):
    """M=0. H00 on (a+,b+,c+,c-); H01 on the chain (a,b,c+,bbar,abar). x=g."""
    h = np.sqrt(.5)
    H00 = np.array([[D/4, .5, 0, 0], [.5, -3*D/4, 1, 0], [0, 1, -D/4, x/2], [0, 0, x/2, -D/4]])
    H01 = np.diag([D/4 + x/2, -3*D/4 + x/2, -D/4, -3*D/4 - x/2, D/4 - x/2]) + sum(
        q * (np.eye(5, k=1) * (np.arange(5) == i)[:, None] + np.eye(5, k=-1) * (np.arange(5) == i)[None, :]) for i, q in enumerate((.5, h, h, .5)))
    return H00, H01


def blocks1(D, x):
    """M=1, one down spin at j. H00 on (|1>-|4>, |2>-|3>)/sqrt2; H01 on |1>..|4>."""
    H00 = np.array([[D/4, .5], [.5, -D/4 - .5 + x/2]])
    H01 = np.diag([D/4 - x/2, -D/4, -D/4, D/4 + x/2]) + .5 * (np.eye(4, k=1) + np.eye(4, k=-1))
    return H00, H01


def ev(H, psi, t):
    e, U = np.linalg.eigh(H); return (np.exp(-1j * np.outer(t, e)) * (U.T @ psi)) @ U.T


def run(D, parity):
    H, z = bulk_H(4, 1 if parity else 2, D)          # one or two down spins
    E, V = np.linalg.eigh(H); psi = V[:, 0]
    out = {}
    v1, v4 = V.T @ (z[:, 0] * psi), V.T @ (z[:, 3] * psi)
    w = E[1:] - E[0]; on = abs(v1[1:]) > 1e-10
    print(f'\n=== Delta={D} parity={parity}  E={E}\n m={v1[0]:.6f} w={w[on]} v1={v1[1:][on]} v4={v4[1:][on]}')
    J = -2 * np.sum(v1[1:] * v4[1:] / w); tpi = np.pi / (g*g*abs(J))
    t = np.arange(0, 4 * tpi + .25, .25)
    ch = Channel(H, z, psi, g, mix_flip=parity); G = ch.gamma(t)
    K = two_cumulants(t, E, V, z, False)[0]
    if parity: Km = K; K = (K + K[:, ::-1, ::-1]) / 2
    # closed forms
    same = on & (v1[1:] * v4[1:] > 0); opp = on & ~same
    s2 = lambda q: (v1[1:][q]**2 * 4 * np.sin(np.outer(t, w[q]) / 2)**2 / w[q]**2).sum(1)
    I14 = (v1[1:] * v4[1:] * (2*t[:, None]/w - 2*np.sin(np.outer(t, w))/w**2))[:, on].sum(1)
    th = g * v1[0] * t
    r2, S2 = np.exp(-2*g*g*s2(same)) * np.cos(2*th), np.exp(-2*g*g*s2(opp))
    z2 = np.exp(-g*g*s2(on)/2 + .5j*g*g*I14) * np.cos(th)
    P = np.array([[0*t+1, z2, z2, r2], [z2.conj(), 0*t+1, S2, z2.conj()], [z2.conj(), S2, 0*t+1, z2.conj()], [r2, z2, z2, 0*t+1]]).transpose(2, 0, 1)
    print(' closed-form cumulant matrix check', abs(P - K).max())
    # hand blocks
    h = np.sqrt(.5)
    if not parity:
        A, B = blocks0(D, g); e0, U = np.linalg.eigh(A[:3, :3]); G0 = U[:, 0] * np.sign(U[0, 0])
        print(' ground amplitudes a+,b+,c+', G0, 'E', e0[0])
        f = ev(A, np.r_[G0, 0], t); u = ev(B, np.array([h*G0[0], h*G0[1], G0[2], h*G0[1], h*G0[0]]), t)
        r = 1 - 2 * abs(f[:, 3])**2; s = 1 - abs(u[:, 0]-u[:, 4])**2 - abs(u[:, 1]-u[:, 3])**2
        zz = f[:, 0]*(u[:, 0]+u[:, 4]).conj()*h + f[:, 1]*(u[:, 1]+u[:, 3]).conj()*h + f[:, 2]*u[:, 2].conj()
    else:
        A, B = blocks1(D, g); Am, _ = blocks1(D, -g); e0, U = np.linalg.eigh(blocks1(D, 0)[0]); G0 = U[:, 0] * np.sign(U[0, 0])
        print(' member amplitudes u1,u2', G0, 'E', e0[0], 'closed', -.25-.25*np.sqrt((D+1)**2+4))
        f, fm = ev(A, G0, t), ev(Am, G0, t); u = ev(B, h*np.array([G0[0], G0[1], -G0[1], -G0[0]]), t)
        full = lambda q: h*np.c_[q[:, 0], q[:, 1], -q[:, 1], -q[:, 0]]
        r = (f * fm.conj()).sum(1).real; s = -(u * u[:, ::-1].conj()).sum(1).real
        z1 = (full(f) * u.conj()).sum(1); q = (u * full(fm).conj()).sum(1); zz = (z1 + q.conj()) / 2
    P = np.array([[0*t+1, zz, zz, r], [zz.conj(), 0*t+1, s, zz.conj()], [zz.conj(), s, 0*t+1, zz.conj()], [r, zz, zz, 0*t+1]]).transpose(2, 0, 1)
    print(' hand blocks vs full code', abs(P - G).max())
    ne, nc = up(G), up(K); print(' closed negativity', abs(closed(r, s, zz) - ne).max())
    # rigorous bound, entry by entry
    e, W = [], []
    for sa, sb in zip(SA, SB):
        x, U = np.linalg.eigh(H + np.diag(g*(sa*z[:, 0] + sb*z[:, 3]))); e.append(x); W.append(U)
    c = [U.T @ psi for U in W]; k = [np.argmax(abs(q)) for q in c]
    E2 = [E[0] + g*v1[0]*(sa+sb) - g*g*np.sum((sa*v1[1:]+sb*v4[1:])**2/w) for sa, sb in zip(SA, SB)]
    dE = [e[i][k[i]] - E2[i] for i in range(4)]
    def entry(a, b):
        co = c[a][:, None] * c[b][None, :] * (W[a].T @ W[b]); w0 = co[k[a], k[b]]
        rest = abs(co).sum() - abs(w0)
        xi = np.array([SA[a]-SA[b], SB[a]-SB[b]]); xb = np.array([SA[a]+SA[b], SB[a]+SB[b]])
        n1 = xi[0]*v1[1:] + xi[1]*v4[1:]; n2 = xb[0]*v1[1:] + xb[1]*v4[1:]
        cum = g*g*np.sum(2*n1**2/w**2) + g*g*np.sum(abs(n1*n2)/w**2)
        return (1 - w0) + rest + cum, abs(dE[a] - dE[b]), 1 - w0, rest, cum
    z1, zq, rr, ss = entry(0, 1), entry(1, 3), entry(0, 3), entry(1, 2)
    print(' weight kept in the level per branch', [round(c[i][k[i]]**2, 6) for i in range(4)])
    print(' E exact', [e[i][k[i]] for i in range(4)], '\n dE', dE)
    loc = (e[0][k[0]] - e[3][k[3]])/2; JJ = e[0][k[0]] + e[3][k[3]] - e[1][k[1]] - e[2][k[2]]
    print(f' J2/g2={J:.6f} t_pi={tpi:.1f} Jexact={JJ:.7f} rel={(JJ/(g*g*J)-1):.3e} local={loc:.7f} local rel={(loc/(g*v1[0])-1) if parity else 0:.3e} period={np.pi/(g*abs(v1[0])) if parity else 0:.2f}')
    print(' entry (const, drift): z1', z1, '\n q', zq, '\n r', rr, '\n s', ss)
    line = lambda q: q[0] + q[1]*t
    bz = (line(z1) + line(zq)) / 2; bd = np.sqrt(8*bz**2 + 2*line(rr)**2 + 2*line(ss)**2) / 4
    if parity: assert (abs(K-G)[:, 0, 1] <= bz+1e-12).all()
    er = abs(ne - nc); fro = np.sqrt((abs(G-K)**2).sum((1, 2)))/4
    print(' bound respected', (er <= bd).all(), (er <= fro + 1e-12).all())
    for lab, a, b in (('hump 1', 0, 2*tpi), ('hump 2', 2*tpi, 4*tpi)):
        q = (t >= a) & (t <= b); i = np.where(q, ne, -1).argmax(); j = np.where(q, nc, -1).argmax()
        print(f' {lab}: exact {ne[i]:.5f} at {t[i]}, cum {nc[j]:.5f} at {t[j]}, max err {er[q].max():.4f}, fro {fro[q].max():.4f}, bound at end {bd[q].max():.4f}')
    print(' start bound', bd[0], 'max 1-r exact/cum', (1-r).max(), (1-r2).max(), 'max 1-s', (1-s).max(), (1-S2).max())
    if parity:                       # first two revivals in full, then one point per revival (its maximum) for the slow envelope
        T = np.pi / (g*abs(v1[0])); q = t <= 2.5*T
        print(f' first two revivals: exact', [round(ne[(t > (k-.5)*T) & (t < (k+.5)*T)].max(), 5) for k in (1, 2)], 'cum', [round(nc[(t > (k-.5)*T) & (t < (k+.5)*T)].max(), 5) for k in (1, 2)],
              f'max err {er[q].max():.2e}, bound at end {bd[q].max():.2e}')
        np.savetxt(os.path.join(HERE, 'long_time', f"n4_revivals_d{round(10*D):02d}.dat"), np.c_[t, ne, nc, er, bd][q], fmt='%.6g', header='t exact cum err bound', comments='')
        rows = []
        for k in range(1, int(4*tpi/T)):
            q = (t > (k-.5)*T) & (t < (k+.5)*T); rows.append((k*T, ne[q].max(), nc[q].max(), er[q].max(), bd[q].max()))
        np.savetxt(os.path.join(HERE, 'long_time', f"n4_parity_d{round(10*D):02d}.dat"), rows, fmt='%.6g', header='t exact cum err bound', comments=''); return
    q = np.unique(np.linspace(0, len(t)-1, 2401).astype(int))
    np.savetxt(os.path.join(HERE, 'long_time', f"n4_ground_d{round(10*D):02d}.dat"),
               np.c_[t, ne, nc, er, bd][q], fmt='%.6g', header='t exact cum err bound', comments='')


if __name__ == '__main__':
    np.set_printoptions(precision=6, suppress=True, linewidth=160)
    for D in (1., 1.5):
        for par in (False, True): run(D, par)
