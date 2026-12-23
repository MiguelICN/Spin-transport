"""Independent checks of memory_window.py: full diagonalization of all four branches, partial transpose, canonical rates from the full Gamma,
positivity of the generator, and the bounds. Usage: python check_results.py"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'new_info', 'onsets')); sys.dont_write_bytecode = True
from xxz_common import bulk_H, Channel, pt_min
import memory_window as M
V3 = np.array([[1, 0, 0, -1], [0, 1, -1, 0], [2**-.5, -2**-.5, -2**-.5, 2**-.5]]).T / 2**.5
for N in (4, 6, 8, 10):
    H, z = bulk_H(N, N // 2, -.5); E, V = np.linalg.eigh(H); t = np.arange(0, 70.01, .05); g = .1; psi = V[:, 1]
    G = Channel(H, z, psi, g).gamma(t); ch = M.Chain(N, -.5); Ek, p = ch.level(1); r, s, zz = M.overlaps(ch, p, g, t, 240)
    A = np.array([[0*t+1, zz, zz, r], [zz.conj(), 0*t+1, s, zz.conj()], [zz.conj(), s, 0*t+1, zz.conj()], [r, zz, zz, 0*t+1]]).transpose(2, 0, 1)
    ne = M.neg(r, s, abs(zz.imag)); d = lambda f: np.gradient(f, t, axis=0, edge_order=2)
    L = d(G) / G; K = np.einsum('ai,tab,bj->tij', V3, L, V3); off = max(abs(K[:, i, j]).max() for i in range(3) for j in range(3) if i != j)
    gm, gp, g3 = -d(np.log(s)), -d(np.log(r)), .5*d(np.log(r*s)) - 2*d(np.log(abs(zz)))
    # spectral sums: cumulants against direct double sum over exact levels
    a, b = [(V.T @ (z[:, j] * psi)) for j in (0, -1)]; w = E - E[1]; k = np.arange(len(E)) != 1
    c = M.cumulants(w[k], a[k]**2, a[k]*b[k], t); c2 = M.cumulants(*M.edge_levels(ch, Ek[1], p, 240), t)
    print(f'N={N}: Gamma vs Lanczos {abs(G-A).max():.1e} | negativity formula vs partial transpose {abs(ne-np.maximum(0,-pt_min(G))).max():.1e} | rate matrix off-diagonal {off:.1e}, '
          f'diagonal vs formulas {max(abs(K[:,0,0]-gp).max(),abs(K[:,1,1]-gm).max(),abs(K[:,2,2]-g3).max()):.1e} | cumulant sums {max(abs(x-y).max() for x,y in zip(c,c2)):.1e} | min|Gamma| {abs(G).min():.3f}', flush=True)
# random non-negative-rate models: do they ever beat the bound?
rng = np.random.default_rng(3); worst = -1; t = np.linspace(0, 1, 201); viol = 0
for _ in range(40000):
    x = lambda sc: np.cumsum(rng.random(201) * (rng.random(201) < rng.random()) ) * sc
    a, b, c = [np.exp(-x(10**rng.uniform(-5, -1))) for _ in range(3)]; ph = np.interp(t, np.linspace(0, 1, 8), np.r_[0, rng.normal(size=7) * 10**rng.uniform(-2, .3)])
    sn = abs(np.sin(ph / 2)); n = M.neg(a, b, (a*b)**.25 * c * sn); on = n > 1e-9
    if not on.any() or on[0]: continue
    i = np.argmax(on); cap = np.maximum(0, sn - sn[:i].max()) / 2; worst = max(worst, (n - np.maximum(cap, 0))[i:].max()); viol += 1
print(f'{viol} random gamma>=0 models with a birth: largest (negativity - bound) = {worst:.2e}')
