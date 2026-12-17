"""Onsets of probe entanglement from the exact channel (NumPy only).
Writes d05_N*.dat, d15_N*.dat (plot tables) and onsets.csv.
Delta=1/2: ground state; odd N uses the spin-flip-parity preparation (equal mixture of the two
fixed-M ground channels), as in reports/new_info. Delta=3/2: same preparations.
Odd N is also run with the fixed-M (M=+1/2) ground state, which has no spin-flip symmetry
(general det criterion only); those rows go to onsets.csv but not to the plot tables."""
import numpy as np, csv
from xxz_common import *
g = .1
rows = []
for Delta, tag, tmax in ((.5, 'd05', 20.), (1.5, 'd15', 20.)):
    for N, mixpref in [(n, m) for n in range(3, 11) for m in ((True, False) if n % 2 else (True,))]:
        nup = N // 2
        H, z = bulk_H(N, nup, Delta); E, V = np.linalg.eigh(H)
        r = isolation(E, V, z, g)
        mix = (N % 2 == 1) and mixpref
        prep = 'parity' if mix else ('fixed M=1/2' if N % 2 else 'M=0')
        ch = Channel(H, z, V[:, 0], g, mix_flip=mix)
        t = np.linspace(0, tmax, int(round(tmax / .01)) + 1)
        G = np.concatenate([ch.gamma(c) for c in np.array_split(t, 40)])
        D_BA, D_AB, l00, l01, neg, closed = observables(G)
        sym = (N % 2 == 0) or mix
        symerr = np.max(abs(G[:, 0, 1] - G[:, 0, 2])) if sym else np.nan
        lamG = np.linalg.eigvalsh(G)[:, 0]
        Dc = D_crit(G[::4])
        dcmis = np.sum(((D_BA[::4] > Dc + 1e-13) != (neg[::4] > 1e-12)) & (abs(D_BA[::4] - Dc) > 1e-9))
        dcsym = np.nanmax(abs(Dc - np.sqrt(l00 * l01)[::4])[D_BA[::4] > 0]) if sym else np.nan
        det = det_pt(G)
        idchk = identity_check(G[::50])
        sharp = np.max(neg - np.maximum(0, 2 * np.minimum(D_BA, D_AB) - lamG) / 4)
        lam = lambda s: -pt_min(ch.gamma(s))[0]
        t_dir = first_onset(lam, t, neg)
        t_cls = first_onset(lambda s: (lambda o: o[0][0] - np.sqrt(o[2][0] * o[3][0]))(observables(ch.gamma(s))), t,
                            D_BA - np.sqrt(l00 * l01)) if sym else np.nan
        t_R = first_onset(lambda s: -det_pt(ch.gamma(s))[0], t, -det * (neg > 0) + 1e-300 * (neg > 0))
        detmis = np.sum((det < -1e-14) != (neg > 1e-10))
        LR = LR_bound(t, N, g, Delta)
        thr = np.sqrt(l00 * l01)
        t_LR = first_onset(lambda s: LR_bound(s, N, g, Delta) - np.sqrt(np.prod(observables(ch.gamma(s))[2:4])), t, LR - thr) if sym else np.nan
        err = np.max(abs(closed - neg)) if sym else np.nan
        bound_ok = np.max(neg - .5 * np.minimum(D_BA, D_AB))
        lrv = np.max(D_BA - LR)
        rows.append([Delta, N, prep, r[0], t_dir, t_cls, t_R, t_LR, err, symerr, bound_ok, sharp, idchk, int(detmis), int(dcmis), dcsym, lrv, neg.max()])
        print(f"Delta={Delta} N={N} {prep:12s} r={r[0]:5.1f} onset direct={t_dir:.6f} closed={t_cls:.6f} "
              f"det<0 at {t_R:.6f} LR={t_LR:.3f} |cl-dir|={err:.1e} N-D/2={bound_ok:.1e} sharp={sharp:.1e} id={idchk:.1e} detmis={detmis} Dcmis={dcmis} |Dc-thr|={dcsym:.1e} D-LR={lrv:.1e} Nmax={neg.max():.2e}")
        if not mixpref and Delta == .5: continue
        if (N % 2 == 1) and Delta == 1.5 and mixpref: continue
        with open(f'{tag}_N{N}.dat', 'w') as f:
            f.write('t D thr neg Dc LR\n')
            for k in range(0, len(t), 4):
                f.write(f"{t[k]:.2f} {D_BA[k]:.6e} {thr[k]:.6e} {neg[k]:.6e} {Dc[k//4]:.6e} {LR[k]:.6e}\n")
with open('onsets.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['Delta', 'N', 'preparation', 'r_k', 'onset_direct_PT', 'onset_closed_form', 'onset_det_sign',
                'LR_meets_threshold', 'max_abs_closed_minus_direct', 'symmetry_violation', 'max_N_minus_halfD', 'max_N_minus_sharp_bound', 'identity_error', 'det_sign_mismatches', 'Dcrit_mismatches', 'max_abs_Dcrit_minus_sqrt_l00l01', 'max_D_minus_LR', 'max_negativity'])
    w.writerows(rows)
