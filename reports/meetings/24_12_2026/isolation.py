"""When two cumulants fail: ground state of the N=8 chain (M=0, dimension 70), g=0.1, Delta varied.
The doublet partner comes close for Delta>1. Exact = full diagonalization. NumPy only.
Usage: python isolation.py [N]. Writes data/iso_N<N>_D<10*Delta>.dat: t, exact/cumulant/two-level s, negativity, r, phase."""
import itertools, sys
import numpy as np
N = int(sys.argv[1]) if len(sys.argv) > 1 else 8
g = .1
B = [b for b in itertools.product((.5, -.5), repeat=N) if sum(b) == 0]; ix = {b: i for i, b in enumerate(B)}; A = np.array(B)
def ham(D):
    H = np.zeros((len(B),)*2)
    for b, i in ix.items():
        for j in range(N-1):
            H[i, i] += D*b[j]*b[j+1]
            if b[j] != b[j+1]:
                c = list(b); c[j], c[j+1] = c[j+1], c[j]; H[ix[tuple(c)], i] += .5
    return H
def neg(r, s, z):
    a, b = (1-r)/2, (1-s)/2; return np.maximum(0, .25*(np.sqrt((a-b)**2+4*z.imag**2)-a-b))
def full(r, s, z):                              # negativity by partial transpose, independent of the formula
    y = np.conj(z); R = np.array([[1, z, z, r], [y, 1, s, y], [y, s, 1, y], [r, z, z, 1]])/4
    e = np.linalg.eigvalsh(R.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)); return -e[e < 0].sum()
def run(D, T):
    H = ham(D); E, V = np.linalg.eigh(H); k = V[:, 0]; w = E[1:]-E[0]; v1 = V[:, 1:].T@(A[:, 0]*k); vN = V[:, 1:].T@(A[:, -1]*k)
    p = []
    for a, b in ((.5, .5), (.5, -.5), (-.5, .5), (-.5, -.5)):
        e, W = np.linalg.eigh(H+g*np.diag(a*A[:, 0]+b*A[:, -1])); p.append((np.exp(-1j*np.outer(T, e))*(W.T@k))@W.T)
    o = lambda b, a: np.einsum('ti,ti->t', p[b].conj(), p[a])
    r, s, z = o(3, 0).real, o(2, 1).real, o(1, 0)
    c = lambda u, v: (u*v*4*np.sin(np.outer(T, w)/2)**2/w**2).sum(1)
    C1, C2 = c(v1, v1), c(v1, vN); ph = -g*g*(v1*vN*(2*T[:, None]/w-2*np.sin(np.outer(T, w))/w**2)).sum(1)
    r2, s2, z2 = np.exp(-g*g*(C1+C2)), np.exp(-g*g*(C1-C2)), np.exp(-g*g*C1/2-.5j*ph)
    x = 2*g*abs(v1)/w; m = x.argmax(); W2 = np.hypot(w[m], 2*g*v1[m])
    stl = 1-2*x[m]**2/(1+x[m]**2)*np.sin(W2*T/2)**2
    err = np.maximum.reduce([abs(r-r2), abs(s-s2), abs(z-z2)])
    chk = max(abs(full(r[i], s[i], z[i])-neg(r, s, z)[i]) for i in range(0, len(T), 40))
    return dict(w=w[m], v=v1[m], sg=np.sign(v1[m]*vN[m]), x=x[m], x2=np.sort(x)[-2], share=(v1[m]/w[m])**2/((v1/w)**2).sum(), chk=chk,
                t=T, s=s, s2=s2, stl=stl, n=neg(r, s, z), n2=neg(r2, s2, z2), r=r, r2=r2, err=err, ph=-2*np.unwrap(np.angle(z)), ph2=ph, z=abs(z), z2=abs(z2))
if __name__ == '__main__':
    T = np.arange(0, 120.01, .25)
    print('Delta   w      v1    par  x     x2nd  noise share | s min exact/cum/2lvl | N max exact/cum | err Gamma t<=10,30,120 | first t err>0.05 | formula check')
    for D in (1, 1.5, 2, 2.5, 3, 4):
        q = run(D, T); e = q['err']; t5 = T[np.argmax(e > .05)] if e.max() > .05 else None
        print('%.1f  %.4f %.3f %+.0f  %.3f %.3f %.2f | %.3f %.3f %.3f | %.4f %.4f | %.4f %.4f %.4f | %s | %.0e' % (D, q['w'], q['v'], q['sg'], q['x'], q['x2'], q['share'], q['s'].min(), q['s2'].min(), q['stl'].min(), q['n'].max(), q['n2'].max(), e[T <= 10].max(), e[T <= 30].max(), e.max(), t5, q['chk']))
        K = ['t', 's', 's2', 'stl', 'n', 'n2', 'r', 'r2', 'ph', 'ph2', 'z', 'z2', 'err']
        np.savetxt('data/iso_N%d_D%02d.dat' % (N, round(10*D)), np.array([q[k] for k in K]).T, fmt='%.6f', header=' '.join(K), comments='')
