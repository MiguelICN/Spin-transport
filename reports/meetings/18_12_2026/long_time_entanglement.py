"""Long-time entanglement for the bulk states of slides 38-45: exact evolution against two cumulants.

Same states and parameters as new_info/onsets (g=0.1, J=1, probes in |++>), but up to Jt=1e4=J^3/g^4.
Two cumulants use the closed-form time integrals of C_jk and I_jk for an eigenstate; for the odd-N
spin-flip parity state the opposite edge magnetizations of the two members add (<S_j><S_k>) t^2 to C_jk.
For that state the column 'sector' instead applies two cumulants to each member M=+-1/2 and averages the two.
Writes long_time/<tag>.dat (t, exact and two-cumulant negativity, D/2) and long_time/summary_<tag>.csv.
Usage: python long_time_entanglement.py DELTA N {sym|fixed} [TMAX=10000]
"""
import sys, os
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', '..', 'new_info', 'onsets'))
import numpy as np
from xxz_common import bulk_H, Channel, pt_min

g = .1
SA, SB = np.array([.5, .5, -.5, -.5]), np.array([.5, -.5, .5, -.5])


def two_cumulants(t, E, V, z, mix):
    a = np.array([V.T @ (z[:, 0] * V[:, 0]), V.T @ (z[:, -1] * V[:, 0])])
    d, a, mean = E[1:] - E[0], a[:, 1:], a[:, 0]
    s2 = 4 * np.sin(np.outer(t, d) / 2) ** 2 / d ** 2
    C = np.einsum('tm,jm,km->tjk', s2, a, a)
    I = np.einsum('tm,jm,km->tjk', 2 * t[:, None] / d - 2 * np.sin(np.outer(t, d)) / d ** 2, a, a)
    m = np.outer(t, mean)
    if mix:
        C = C + np.einsum('tj,tk->tjk', m, m); m = 0 * m
    x = g * np.array([SA, SB])                      # x[j,a]
    xi, xb = x[:, :, None] - x[:, None, :], x[:, :, None] + x[:, None, :]
    ln = (-1j * np.einsum('jab,tj->tab', xi, m) - .5 * np.einsum('jab,kab,tjk->tab', xi, xi, C)
          + .5j * np.einsum('jab,kab,tjk->tab', xi, xb, I))
    return np.exp(ln), mean, -2 * np.sum(a[0] * a[1] / d), d.min()


def main(Delta, N, kind, tmax):
    mix = kind == 'sym' and N % 2 == 1
    H, z = bulk_H(N, N // 2, Delta)
    E, V = np.linalg.eigh(H)
    ch = Channel(H, z, V[:, 0], g, mix_flip=mix)
    t = np.arange(0, tmax + .25, .5)
    ne, nc, ns, D, eg = [], [], [], [], []
    for s in np.array_split(t, max(1, len(t) // 500)):
        G = ch.gamma(s); K, mean, c, gap = two_cumulants(s, E, V, z, mix)
        ne.append(np.maximum(0, -pt_min(G))); nc.append(np.maximum(0, -pt_min(K)))
        if mix:
            K1 = two_cumulants(s, E, V, z, False)[0]          # member M=+1/2; its spin flip swaps a -> abar
            ns.append(np.maximum(0, -pt_min((K1 + K1[:, ::-1, ::-1]) / 2)))
        D.append(abs(G[:, 0, 2] - G[:, 1, 3]) / 4); eg.append(abs(G - K).max((1, 2)))
    ne, nc, D, eg = map(np.concatenate, (ne, nc, D, eg))
    tpi = np.pi / (g * g * abs(c)); w = t <= min(tmax, 1.5 * tpi)
    i, k = np.where(w, ne, -1).argmax(), np.where(w, nc, -1).argmax()
    err = abs(ne - nc)
    first = lambda q: t[q.argmax()] if q.any() else np.inf
    tag = f"d{int(round(10*Delta)):02d}_N{N}_{kind}"
    os.makedirs(os.path.join(HERE, 'long_time'), exist_ok=True)
    row = dict(Delta=Delta, N=N, state=kind, gap=gap, Jeff_over_g2=c, edge_mean=mean[0], t_pi=tpi,
               peak_exact=ne[i], t_peak_exact=t[i], peak_2c=nc[k], t_peak_2c=t[k],
               max_err_to_peak=err[t <= t[i]].max(), max_err_Gamma_to_peak=eg[t <= t[i]].max(),
               t_err_001=first(err > .01), t_err_005=first(err > .05), max_exact_all=ne.max(), max_2c_all=nc.max(),
               max_err_all=err.max())
    row['max_exact_t20'] = ne[t <= 20].max()
    if mix:
        ns = np.concatenate(ns); es = abs(ne - ns); j = np.where(w, ns, -1).argmax()
        row.update(peak_sector=ns[j], t_peak_sector=t[j], max_err_sector_to_peak=es[t <= t[i]].max(), max_err_sector_all=es.max())
    with open(os.path.join(HERE, 'long_time', f'summary_{tag}.csv'), 'w') as f:
        f.write(','.join(row) + '\n' + ','.join(str(v) for v in row.values()) + '\n')
    # plot table: odd N only up to 1.2 t_pi, to resolve the beats of the parity state
    last = np.searchsorted(t, min(tmax, 1.2 * tpi)) if N % 2 else len(t) - 1
    q = np.unique(np.linspace(0, last, 1001).astype(int))
    np.savetxt(os.path.join(HERE, 'long_time', tag + '.dat'), np.c_[(t, ne, nc, D) + ((ns,) if mix else ())][q], fmt='%.6g',
               header='t exact cum halfD' + ' sector' * mix, comments='')
    print(' '.join(f"{k}={v:.4g}" if isinstance(v, (float, np.floating)) else f"{k}={v}" for k, v in row.items()), flush=True)


if __name__ == '__main__':
    main(float(sys.argv[1]), int(sys.argv[2]), sys.argv[3], float(sys.argv[4]) if len(sys.argv) > 4 else 1e4)
