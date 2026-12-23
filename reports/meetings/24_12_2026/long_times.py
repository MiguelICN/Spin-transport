"""Long times: exact negativity against the constant, noiseless master equation d rho/dt = -i [J_eff S_A S_B, rho], N(t)=|sin(J_eff t/2)|/2.
J_eff from second order (levels reached by the edge spins) and from the exact shifted levels. g=0.1, J=1.
Usage: python long_times.py DELTA N LEVEL  -> data/long_d<Delta>_N<N>_k<level>.dat, data/longsum_...csv"""
import sys
from memory_window import *
D, N, lev = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); g = .1; m = 300
ch = Chain(N, D); E, psi = ch.level(lev); w, p, q = edge_levels(ch, E[lev], psi, m); J2 = -2 * g * g * np.sum(q / w)
e = []
for x, y in ((g/2, g/2), (g/2, -g/2)):
    _, a, U = branch(ch, psi, x, y, m); i = np.argmax(U[0]**2); e.append((a[i], U[0, i]**2))
Je = 2 * (e[0][0] - e[1][0]); T = min(1e4, 4 * np.pi / abs(Je)); t = np.linspace(0, T, 24001); o = [overlaps(ch, psi, g, s, m) for s in np.array_split(t, 24)]
r, s, z = [np.concatenate(k) for k in zip(*o)]; ne = neg(r, s, abs(z.imag)); C, C1, I = [np.concatenate(k) for k in zip(*[cumulants(w, p, q, s_) for s_ in np.array_split(t, 24)])]
nc = neg(np.exp(-g*g*(C + C1)), np.exp(-g*g*(C - C1)), abs((np.exp(-g*g*C/2 + .5j*g*g*I)).imag)); f = lambda J: abs(np.sin(J * t / 2)) / 2
tag = f'd{round(10*D):+03d}_N{N}_k{lev}'; row = dict(Delta=D, N=N, level=lev, T=T, J2=J2, Jex=Je, t_pi=np.pi/abs(Je), peak=ne.max(), t_peak=t[ne.argmax()], err_J2=abs(ne-f(J2)).max(), err_Jex=abs(ne-f(Je)).max(),
      err_cum=abs(ne-nc).max(), smin=s.min(), rmin=r.min(), weight=min(e[0][1], e[1][1]))
print(' '.join(f'{a}={b:.5g}' for a, b in row.items()), flush=True)
open(os.path.join(HERE, 'data', f'longsum_{tag}.csv'), 'w').write(','.join(row) + '\n' + ','.join(repr(float(v)) for v in row.values()) + '\n')
np.savetxt(os.path.join(HERE, 'data', f'long_{tag}.dat'), np.c_[t, ne, f(J2), f(Je), nc][::16], fmt='%.6g', header='t exact jtwo jex cum', comments='')
