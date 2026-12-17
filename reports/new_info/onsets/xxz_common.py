"""Shared helpers (NumPy only). Spin matrices are Pauli/2, J=1, H_bnd=0.
Bulk H_E = sum_j [Sx Sx + Sy Sy + Delta Sz Sz]; probes couple by g S_A^z S_1^z + g S_B^z S_N^z.
Basis: one magnetization sector (H_a conserves M)."""
import numpy as np
from math import factorial

def sector(N, nup):
    idx = [i for i in range(2**N) if bin(i).count('1') == nup]
    loc = {i: j for j, i in enumerate(idx)}
    z = np.array([[.5 - ((i >> j) & 1) for j in range(N)] for i in idx])
    return idx, loc, z

def bulk_H(N, nup, Delta):
    idx, loc, z = sector(N, nup)
    H = np.zeros((len(idx), len(idx)))
    for m, i in enumerate(idx):
        for j in range(N - 1):
            H[m, m] += Delta * z[m, j] * z[m, j + 1]
            if z[m, j] != z[m, j + 1]:
                H[m, loc[i ^ (3 << j)]] += .5
    return H, z

def isolation(E, V, z, g):
    """r_k = min_{m!=k} |E_m-E_k| / (g max_j |<m|S_j^z|k>|), j in {1,N}."""
    S1 = V.T @ (z[:, 0][:, None] * V); SN = V.T @ (z[:, -1][:, None] * V)
    M = np.maximum(abs(S1), abs(SN)); r = np.empty(len(E))
    for k in range(len(E)):
        with np.errstate(divide='ignore'):
            q = abs(E - E[k]) / (g * M[:, k])
        q[k] = np.inf; r[k] = q.min()
    return r

class Channel:
    """Gamma(t) for a pure bulk state psi in one sector; optional spin-flip partner mix
    (equal mixture of psi and F psi; F maps the sector to its mirror, so Gamma_- = Gamma_+ with a->abar)."""
    def __init__(self, H, z, psi, g, mix_flip=False):
        self.mix = mix_flip; self.g = g
        self.spec = []
        for sa in (.5, -.5):
            for sb in (.5, -.5):
                e, U = np.linalg.eigh(H + np.diag(g * (sa * z[:, 0] + sb * z[:, -1])))
                self.spec.append((e, U, U.T @ psi))
    def phis(self, t):
        t = np.atleast_1d(t)
        return np.array([(c * np.exp(-1j * np.outer(t, e))) @ U.T for e, U, c in self.spec]).transpose(1, 0, 2)
    def gamma(self, t):
        v = self.phis(t)                       # (T, a, dim): |phi_a(t)>
        G = np.einsum('tbi,tai->tab', v.conj(), v)  # Gamma_ab = <phi_b|phi_a>
        if self.mix: G = (G + G[:, ::-1, ::-1]) / 2
        return G

def pt_min(G):
    rho = G / 4
    rT = rho.reshape(-1, 2, 2, 2, 2).transpose(0, 1, 4, 3, 2).reshape(-1, 4, 4)
    return np.linalg.eigvalsh(rT)[:, 0]

def observables(G):
    D_BA = abs(G[:, 0, 2] - G[:, 1, 3]) / 2
    D_AB = abs(G[:, 0, 1] - G[:, 2, 3]) / 2
    l00 = np.maximum(0, (1 - G[:, 0, 3].real) / 2)
    l01 = np.maximum(0, (1 - G[:, 1, 2].real) / 2)
    neg = np.maximum(0, -pt_min(G))
    closed = np.maximum(0, (np.hypot(l00 - l01, 2 * D_BA) - l00 - l01) / 4)
    return D_BA, D_AB, l00, l01, neg, closed

def det_pt(G):
    """det of (I x X) Gamma^{T_B} (I x X) = Gamma + Delta (= 4^4 det rho^{T_B}); negative iff entangled."""
    rT = G.reshape(-1, 2, 2, 2, 2).transpose(0, 1, 4, 3, 2).reshape(-1, 4, 4)
    return np.linalg.det(rT).real

def identity_check(G):
    """max | (I x X) Gamma^{T_B} (I x X) - (Gamma + Delta) |, Delta = [[0, dZ],[d* Z, 0]], d = Gamma_24 - Gamma_13."""
    X = np.array([[0, 1], [1, 0]]); IX = np.kron(np.eye(2), X); Z = np.diag([1., -1.]); err = 0
    for g in G:
        gT = g.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
        d = g[1, 3] - g[0, 2]
        Dl = np.block([[np.zeros((2, 2)), d * Z], [np.conj(d) * Z, np.zeros((2, 2))]])
        err = max(err, np.max(abs(IX @ gT @ IX - (g + Dl))))
    return err

def D_crit(G, cap=1.0, it=60):
    """Critical distinguishability: D_c = y_c/2, y_c = sup{y >= 0 : Gamma + y*Dhat >= 0}, with
    Dhat = Delta/|d| (unit-norm signal of the same phase). lambda_min(Gamma + y Dhat) is concave in y
    and >= 0 at y = 0, so the PPT set is [0, y_c] and  entangled  <=>  D > D_c  exactly."""
    out = np.full(len(G), np.nan); Z = np.diag([1., -1.])
    for n, g in enumerate(G):
        d = g[1, 3] - g[0, 2]
        if abs(d) < 1e-300: continue
        u = d / abs(d)
        Dh = np.block([[np.zeros((2, 2)), u * Z], [np.conj(u) * Z, np.zeros((2, 2))]])
        f = lambda y: np.linalg.eigvalsh(g + y * Dh)[0]
        lo, hi = 0.0, 2 * cap
        if f(hi) >= 0: out[n] = cap; continue
        for _ in range(it):
            m = (lo + hi) / 2
            if f(m) >= 0: lo = m
            else: hi = m
        out[n] = min(cap, (lo + hi) / 4)
    return out

def LR_bound(t, N, g, Delta):
    """D <= prod over bonds of 2||h-c|| * t^(N+1)/(N+1)!; probe bonds g/4, bulk bond:
    half spread of eigenvalues of Sx Sx+Sy Sy+Delta Sz Sz = {Delta/4 (x3: 1/2+..)}."""
    ev = np.array([Delta / 4, Delta / 4, -Delta / 4 + .5, -Delta / 4 - .5])
    hb = (ev.max() - ev.min()) / 2
    return np.minimum(1, (2 * g / 4) ** 2 * (2 * hb) ** (N - 1) * t ** (N + 1) / factorial(N + 1))

def first_onset(f, t, y, tol=1e-12):
    """f(t)->scalar whose positivity means entangled; y sampled on t. First resolved lobe, bisection."""
    i = np.where(y > tol)[0]
    if len(i) == 0: return np.nan
    i = i[0]
    while i > 0 and y[i - 1] > 0: i -= 1
    a, b = t[i - 1], t[i]
    for _ in range(80):
        m = (a + b) / 2
        if f(m) > 0: b = m
        else: a = m
    return (a + b) / 2
