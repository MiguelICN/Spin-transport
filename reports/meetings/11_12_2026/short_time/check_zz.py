"""Check the 2nd-order cumulant prediction for the ZZ phase against exact Gamma (ground state, N=10)."""
import numpy as np
exec(open('compute.py').read().split("E=[np.linalg.eigh")[0])     # reuse H, S, Ha
EH,VH=np.linalg.eigh(H); c=VH[:,0].astype(complex)
S1=VH.conj().T@S['z',0]@VH; SN=VH.conj().T@S['z',N-1]@VH; c=VH.conj().T@c
Ea=[np.linalg.eigh(h) for h in Ha]; psi=VH@c
for T in (8.,14.,20.):
    M=1201; s=np.linspace(0,T,M); ds=s[1]-s[0]
    ph=np.exp(-1j*np.outer(s,EH))*c                    # e^{-iEs} c
    Y1=np.array([np.exp(1j*EH*x)*(S1@p) for x,p in zip(s,ph)])   # Z_1(s)c
    Y2=np.array([np.exp(1j*EH*x)*(SN@p) for x,p in zip(s,ph)])   # Z_N(s)c
    f=Y1.conj()@Y2.T                                    # f[i,j]=<Z1(s_i) ZN(s_j)>
    comm=2j*(f.imag-f.imag.T)                           # <[Z1(s1),ZN(s2)]>+<[ZN(s1),Z1(s2)]>
    w=np.tril(np.ones((M,M)),-1)+0.5*np.eye(M); w[:,0]*=.5; w[0,:]*=.5    # trapezoid on s1>s2
    I=(comm*w).sum()*ds*ds
    K=g*g*(1j*I).real                                   # candidate: theta_a = K s_A s_B, phase e^{-i(theta_a-theta_b)}
    phis=[V@(np.exp(-1j*T*e)*(V.conj().T@psi)) for e,V in Ea]
    G=np.array([[np.vdot(phis[b],phis[a]) for b in range(4)] for a in range(4)])
    phi=-0.25*np.angle(G[0,1]*np.conj(G[2,3]))
    print(T,"exact phi_ZZ",phi,"  K/4 =",K/4, " ratio",phi/(K/4))
