"""Checks behind the Choi-state slides, from the exact N=8, g=0.1 data. NumPy only."""
import numpy as np
f = 'data/win_N8_g10.dat'; h = open(f).readline().split(); d = np.loadtxt(f, skiprows=1); c = {k: d[:, i] for i, k in enumerate(h)}
def G(i):
    r, s, z = c['r'][i], c['s'][i], c['absz'][i]*np.exp(-.5j*c['phi'][i]); y = z.conjugate()
    return np.array([[1, z, z, r], [y, 1, s, y], [y, s, 1, y], [r, z, z, 1]])
def neg(R, a, b):
    X = R.reshape(a, b, a, b).transpose(0, 3, 2, 1).reshape(a*b, a*b); e = np.linalg.eigvalsh(X); return -e[e < 0].sum()
iso = np.zeros((16, 4))                       # |a_A a_B> -> |a_A a_A'>|a_B a_B'>
for a in (0, 1):
    for b in (0, 1): iso[(3*a)*4+3*b, 2*a+b] = 1
rng = np.random.default_rng(1); e1 = e2 = e3 = 0; pre = 0; sign = True
for i in range(0, len(c['t']), 3):
    J = iso@(G(i)/4)@iso.T; e1 = max(e1, abs(neg(J, 4, 4)-c['exact'][i]))
    o = np.array([[1, 0, 0, -1], [0, 1, -1, 0]])/2**.5; M = o@(G(i)/4)@o.T
    e2 = max(e2, abs(M[0, 0]-(1-c['r'][i])/4)+abs(M[1, 1]-(1-c['s'][i])/4))
    if c['t'][i] < 14.3:
        for _ in range(200):
            v = rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2)); v /= np.linalg.norm(v, axis=1)[:, None]
            p = np.kron(v[0], v[1]); pre = max(pre, neg(G(i)*np.outer(p, p.conj()), 2, 2))
for i in range(1, len(c['t'])-1):
    if abs(c['gm'][i]) > 1e-3 or abs(c['gp'][i]) > 1e-3:
        m = np.linalg.eigvalsh(G(i+1)/G(i-1)).min(); sign &= (m < -1e-9) == (min(c['gm'][i], c['gp'][i], c['g3'][i]) < 0) or abs(min(c['gm'][i], c['gp'][i], c['g3'][i])) < 1e-3
print('Choi negativity AA|BB vs N: %.1e | weights vs records: %.1e | max negativity of random product states before birth: %.1e | negative step eigenvalue <=> negative rate: %s' % (e1, e2, pre, sign))
