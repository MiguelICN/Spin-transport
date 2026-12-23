"""Collects data/summary_N*.csv and data/longsum_*.csv into data/scaling_N*.dat (error and floor against g) and prints the numbers used in the slides."""
import csv, glob, os
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); R = {N: list(csv.DictReader(open(f'{H}/data/summary_N{N}.csv'))) for N in (4, 6, 8, 10, 12, 14, 16)}
for N, q in R.items():
    np.savetxt(f'{H}/data/scaling_N{N}.dat', [[float(x['g']), float(x['err']), float(x['floor']), float(x['N_ex'])] for x in q], fmt='%.6g', header='g err floor neg', comments='')
keys = 't_dip s_dip t_back s_back birth birth_cum birth_best birth_clip N_ex N_cum N_best N_clip N_bound N_free N_jeff err floor errN eps_need min_gm int_gm Phi'.split()
print('g=0.1\nN   ' + ' '.join(f'{k:>9}' for k in keys))
for N, q in R.items(): print(f'{N:<3} ' + ' '.join(f'{float(q[1][k]):9.5f}' for k in keys))
print('\ng scan'); keys = 't_back s_dip s_back birth birth_cum N_ex N_cum N_best N_bound err floor errN'.split(); print('N  g    ' + ' '.join(f'{k:>9}' for k in keys))
for N in (6, 8, 12, 16):
    for x in R[N]: print(f'{N:<2} {x["g"]:<4} ' + ' '.join(f'{float(x[k]):9.5f}' for k in keys) + f"  floor/err {float(x['floor'])/float(x['err']):.1f}")
    e = [float(x['err']) for x in R[N]]; f = [float(x['floor']) for x in R[N]]; print('   slopes 0.05->0.1: err %.2f floor %.2f' % (np.log2(e[1]/e[0]), np.log2(f[1]/f[0])))
print('\nlong times')
for f in sorted(glob.glob(f'{H}/data/longsum_*.csv')):
    x = next(csv.DictReader(open(f))); print(os.path.basename(f)[8:-4], ' '.join(f'{k}={float(x[k]):.4g}' for k in 'T J2 Jex t_pi peak t_peak err_J2 err_Jex err_cum smin rmin'.split()))
