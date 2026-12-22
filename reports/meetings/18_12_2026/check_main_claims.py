"""Checks for the main slides of friday_beamer.tex (NumPy only).

Open XXZ chain, probes in |++>. For several bulk states, compare the
exact overlaps Gamma_ab(t) = Tr[w U_b^dag U_a] with exp(kappa_1 + kappa_2), and
test the separability condition |Phi| <= g^2 sqrt(det C).

Run:  python check_main_claims.py [N=10] [Jt window=60]
"""
import itertools
import numpy as np

SIGNS = [(.5, .5), (.5, -.5), (-.5, .5), (-.5, -.5)]          # 00, 01, 10, 11


def sectors(n, delta, J=1.0):
    """{n_up: (basis, H_E, diag S_1^z, diag S_N^z)}"""
    out = {}
    for up in range(n + 1):
        basis = [sum(1 << i for i in c) for c in itertools.combinations(range(n), up)]
        idx = {s: i for i, s in enumerate(basis)}
        H = np.zeros((len(basis),) * 2)
        for s, i in idx.items():
            for j in range(n - 1):
                if (s >> j & 1) == (s >> (j + 1) & 1):
                    H[i, i] += J * delta / 4
                else:
                    H[i, i] -= J * delta / 4
                    H[idx[s ^ (3 << j)], i] += J / 2
        sz = [np.array([(s >> j & 1) - .5 for s in basis]) for j in (0, n - 1)]
        out[up] = (basis, H, *sz)
    return out


def exact(secs, state, g, ts):
    """state: {n_up: density matrix block}. Returns Gamma[t, a, b]."""
    G = np.zeros((len(ts), 4, 4), complex)
    for up, rho in state.items():
        _, H, s1, sN = secs[up]
        eig = [np.linalg.eigh(H + np.diag(g * (x * s1 + y * sN))) for x, y in SIGNS]
        G[:, range(4), range(4)] += np.trace(rho)
        for a in range(4):
            for b in range(a + 1, 4):
                (Ea, Va), (Eb, Vb) = eig[a], eig[b]
                W = (Vb.T @ Va).T * (Va.T @ rho @ Vb)
                pa, pb = np.exp(-1j * np.outer(ts, Ea)), np.exp(1j * np.outer(ts, Eb))
                G[:, a, b] += ((pa @ W) * pb).sum(1)
    low = np.tril_indices(4, -1)
    G[:, low[0], low[1]] = G[:, low[1], low[0]].conj()
    return G


def cumulant_data_stationary(secs, state, ts):
    """Closed form in the eigenbasis of H_E for [w, H_E] = 0 (no quadrature)."""
    mu, C, I = np.zeros(2), np.zeros((2, 2, len(ts))), np.zeros((2, 2, len(ts)))
    raw = np.zeros((2, 2, len(ts)))
    for up, rho in state.items():
        _, H, *sz = secs[up]
        E, V = np.linalg.eigh(H)
        R = V.T @ rho @ V
        S = [V.T @ (d[:, None] * V) for d in sz]
        w = (E[None, :] - E[:, None]).ravel()                  # E_n - E_m
        zero = np.abs(w) < 1e-9
        ws, inv = np.unique(np.round(w[~zero], 9), return_inverse=True)
        c, s = np.cos(np.outer(ts, ws)), np.sin(np.outer(ts, ws))
        for j in range(2):
            mu[j] += np.sum(R * S[j].T)
            for k in range(2):
                A = ((R @ S[j]) * S[k].T).ravel()              # w_mm' <m'|S_j|n><n|S_k|m>
                a = np.bincount(inv, A[~zero], len(ws))
                raw[j, k] += (2 * (1 - c) / ws**2) @ a + ts**2 * A[zero].sum()
                I[j, k] += 2 * ((ts[:, None] / ws - s / ws**2) @ a)
    for j in range(2):
        for k in range(2):
            C[j, k] = (raw[j, k] + raw[k, j]) / 2 - mu[j] * mu[k] * ts**2
    return mu[:, None] * ts, C, I


def cumulant_data(secs, state, ts, sub):
    """m_j, C_jk, I_jk on ts by quadrature (step (ts[1]-ts[0])/sub), any state."""
    fine = np.linspace(ts[0], ts[-1], (len(ts) - 1) * sub + 1)
    h, nt = fine[1] - fine[0], len(fine)
    mu, M = np.zeros((2, nt)), np.zeros((2, 2, nt, nt), complex)
    for up, rho in state.items():
        _, H, *sz = secs[up]
        E, V = np.linalg.eigh(H)
        p, R = np.linalg.eigh(rho)
        R, p = R[:, p > 1e-14], p[p > 1e-14]
        S = [V.T @ (d[:, None] * V) for d in sz]
        ph = np.exp(1j * np.outer(E, fine))
        for r, w in zip((V.T @ R).T, p):
            v = [ph * (Sj @ (ph.conj() * r[:, None])) for Sj in S]
            for j in range(2):
                mu[j] += w * np.real(r.conj() @ v[j])
                for k in range(2):
                    M[j, k] += w * (v[j].conj().T @ v[k])
    def cum(y):                                                # cumulative trapezoid
        return np.concatenate([[0], np.cumsum((y[1:] + y[:-1]) * h / 2)])
    m = np.array([cum(mu[j]) for j in range(2)])[:, ::sub]
    C, I = np.zeros((2, 2, len(ts))), np.zeros((2, 2, len(ts)))
    for j in range(2):
        for k in range(2):
            G = M[j, k] - np.outer(mu[j], mu[k])
            Sy, chi = G.real, -2 * G.imag
            row = np.concatenate([np.zeros((nt, 1)), np.cumsum((Sy[:, 1:] + Sy[:, :-1]) * h / 2, 1)], 1)
            sq = np.concatenate([np.zeros((1, nt)), np.cumsum((row[1:] + row[:-1]) * h / 2, 0)], 0)
            C[j, k] = np.diag(sq)[::sub]
            row = np.concatenate([np.zeros((nt, 1)), np.cumsum((chi[:, 1:] + chi[:, :-1]) * h / 2, 1)], 1)
            I[j, k] = cum(np.diag(row))[::sub]
    return m, C, I


def two_cumulants(m, C, I, g):
    G = np.zeros((m.shape[1], 4, 4), complex)
    for a, sa in enumerate(SIGNS):
        for b, sb in enumerate(SIGNS):
            xi, xb = g * np.subtract(sa, sb), g * np.add(sa, sb)
            G[:, a, b] = np.exp(-1j * xi @ m - .5 * np.einsum('j,k,jkt->t', xi, xi, C)
                                + .5j * np.einsum('j,k,jkt->t', xi, xb, I))
    return G


def lam(G):
    T = G.reshape(-1, 2, 2, 2, 2).transpose(0, 1, 4, 3, 2).reshape(-1, 4, 4) / 4
    return np.linalg.eigvalsh(T)[:, 0]


def first(ts, cond):
    i = np.flatnonzero(cond)
    return ts[i[0]] if len(i) else None


def pure(secs, up, v):
    return {up: np.outer(v, v)}


def thermal(secs, beta, only=None):
    out, Z = {}, 0
    for up, (_, H, *_r) in secs.items():
        if only is None or up == only:
            E, V = np.linalg.eigh(H)
            out[up] = (V * np.exp(-beta * E)) @ V.T
            Z += np.exp(-beta * E).sum()
    return {u: r / Z for u, r in out.items()}


def states(secs, n):
    half = n // 2
    basis, H, *_ = secs[half]
    E, V = np.linalg.eigh(H)
    e = np.zeros(len(basis)); e[basis.index(sum(1 << i for i in range(0, n, 2)))] = 1
    a = np.zeros(len(basis)); a[basis.index(sum(1 << i for i in [0, 1, 3, 4, 7][:half]))] = 1
    return {                                                   # (state, stationary?)
        'ground state M=0': (pure(secs, half, V[:, 0]), True),
        'first excited M=0': (pure(secs, half, V[:, 1]), True),
        'Neel': (pure(secs, half, e), False),
        'asymmetric product': (pure(secs, half, a), False),
        'polarized': ({n: np.ones((1, 1))}, True),
        'thermal bJ=5': (thermal(secs, 5.), True),
        'thermal bJ=1': (thermal(secs, 1.), True),
        'infinite T': (thermal(secs, 0.), True),
        'infinite T, M=0': (thermal(secs, 0., half), True),
    }


def onset(ts, l):
    """First sign change of the smallest partial-transpose eigenvalue, interpolated."""
    i = np.flatnonzero(l < -1e-9)
    if not len(i) or i[0] == 0:
        return '--'
    i = i[0]
    return f'{ts[i-1] + (ts[i] - ts[i-1]) * l[i-1] / (l[i-1] - l[i]):.2f}'


def report(job):
    n, T, name = job
    delta, g = .5, .1
    ts = np.linspace(0, T, int(round(T / .05)) + 1)
    secs = sectors(n, delta)
    st, stat = states(secs, n)[name]
    m, C, I = cumulant_data_stationary(secs, st, ts) if stat else cumulant_data(secs, st, ts, 1)
    Ge, Gc = exact(secs, st, g, ts), two_cumulants(m, C, I, g)
    le, lc = lam(Ge), lam(Gc)
    Phi = np.abs(I[0, 1] + I[1, 0]) / 2                        # |Phi| / g^2
    root = np.sqrt(np.clip(C[0, 0] * C[1, 1] - C[0, 1] * C[1, 0], 0, None))
    s = ts >= 1                                                # ratio is 0/0 at t = 0
    ratio = '--' if root.max() < 1e-9 else f'{(Phi[s] / root[s]).max():.2f}'
    x = g * ts
    ok = (x > .1) & (x < .65)                                  # below, quadrature error dominates
    bound = -np.log(2 - np.exp(x[ok])) - x[ok] - x[ok]**2
    rem = np.abs(np.log(Ge[ok]) - np.log(Gc[ok])).max((1, 2))
    cond = np.flatnonzero(Phi > root + 1e-9)
    return (f'{name:19s} peak ratio={ratio:>6s}  onset exact={onset(ts, le):>6s}  2c={onset(ts, lc):>6s}  '
            f'condition from Jt={ts[cond[0]] if len(cond) else "--"!s:.6}  '
            f'entangled without condition={np.any((Phi <= root) & (lc < -1e-10))}  '
            f'log error/bound={np.max(rem / bound):.3f}  max|dGamma|={np.abs(Ge - Gc).max():.4f}')


if __name__ == '__main__':
    import sys
    from multiprocessing import Pool
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    T = float(sys.argv[2]) if len(sys.argv) > 2 else 60.
    print(f'N={n} Delta=0.5 g=0.1 Jt<={T}')
    with Pool(3) as pool:
        for line in pool.imap(report, [(n, T, k) for k in states(sectors(n, .5), n)]):
            print(line, flush=True)
