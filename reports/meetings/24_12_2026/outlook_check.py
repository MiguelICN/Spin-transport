"""Checks behind the outlook slide. NumPy only. Exact = full diagonalization of the M=0 sector.
1) Reading the bulk from the probes: Re<S1(t)S1>=-(ln rs)''/(4g^2), Re<S1(t)SN>=-(ln r/s)''/(4g^2), Im<S1(t)SN>=Phi''/(2g^2).
2) Echo: flip both probes at T/2, exact s and r against two cumulants."""
import itertools
import numpy as np
D, g = -.5, .1
for N in (6, 8, 10):
    B = [b for b in itertools.product((.5, -.5), repeat=N) if sum(b) == 0]; ix = {b: i for i, b in enumerate(B)}
    H = np.zeros((len(B),)*2)
    for b, i in ix.items():
        for j in range(N-1):
            H[i, i] += D*b[j]*b[j+1]
            if b[j] != b[j+1]:
                c = list(b); c[j], c[j+1] = c[j+1], c[j]; H[ix[tuple(c)], i] += .5
    A = np.array(B); E, V = np.linalg.eigh(H); k = V[:, 1]; w = E-E[1]
    v1, vN = V.T@(A[:, 0]*k), V.T@(A[:, -1]*k)
    eig = {}
    for a in ((.5, .5), (.5, -.5), (-.5, .5), (-.5, -.5)):
        eig[a] = np.linalg.eigh(H+g*np.diag(a[0]*A[:, 0]+a[1]*A[:, -1]))
    def U(a, t, x):
        e, W = eig[a]; return W@(np.exp(-1j*e*t)*(W.T@x))
    neg = lambda a: (-a[0], -a[1])
    uu, ud, du, dd = (.5, .5), (.5, -.5), (-.5, .5), (-.5, -.5)
    ov = lambda t, a, b: np.vdot(U(b, t, k), U(a, t, k))
    def L(t):
        r, s, z = ov(t, uu, dd).real, ov(t, ud, du).real, ov(t, uu, ud); return np.array([np.log(r), np.log(s), -2*np.angle(z)])
    h = .02; T = np.arange(.5, 40.01, .5); err = np.zeros(3); size = np.zeros(3)
    for t in T:
        d2 = (L(t+h)-2*L(t)+L(t-h))/h**2
        got = np.array([-(d2[0]+d2[1])/(4*g*g), -(d2[0]-d2[1])/(4*g*g), d2[2]/(2*g*g)])
        ph = np.exp(-1j*w*t); ref = np.array([(v1*v1*ph).sum().real, (v1*vN*ph).sum().real, (v1*vN*ph).sum().imag])
        err = np.maximum(err, abs(got-ref)); size = np.maximum(size, abs(ref))
    print(f'N={N} correlators read from probes: max error {err.round(4)} (signal size {size.round(3)})')
    # echo
    def F2(T, echo):
        x = np.where(abs(w) < 1e-9, 1., w); return 16*np.sin(x*T/4)**4/x**2 if echo else 4*np.sin(x*T/2)**2/x**2
    m = abs(w) > 1e-9; worst = 0
    for T in np.arange(1, 40.1, 1.):
        ech = lambda a: U(neg(a), T/2, U(a, T/2, k))
        ex = [np.vdot(ech(du), ech(ud)).real, np.vdot(ech(dd), ech(uu)).real]
        cu = [np.exp(-.5*g*g*((v1-q*vN)**2*F2(T, True))[m].sum()) for q in (1, -1)]
        worst = max(worst, abs(np.array(ex)-cu).max())
        if N == 8 and T in (4, 6, 8, 10, 12, 14, 20, 27): print(f'   T={T:.0f} s free {ov(T, ud, du).real:.4f} echo exact {ex[0]:.4f} cumulants {cu[0]:.4f}')
    print(f'   echo: max |exact-cumulants| for r,s up to T=40: {worst:.4f}')
