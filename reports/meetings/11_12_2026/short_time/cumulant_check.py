"""Check the full O(g^2) cumulant formula for ln Gamma_ab, including the antisymmetric commutator term
   (i/2) g_A g_B Q_ab (I_1N - I_N1),  Q_ab = sA^a sB^b - sA^b sB^a,  I_jk = int_{t1>t2} chi_jk(t1,t2)."""
import numpy as np, sys
src=open('compute.py').read().split("E=[np.linalg.eigh")[0]
g_small=float(sys.argv[1]) if len(sys.argv)>1 else 0.02
src=src.replace("N=10;J=1;D=.5;g=.1",f"N=10;J=1;D=.5;g={g_small}")
exec(src)
EH,VH=np.linalg.eigh(H); E=[np.linalg.eigh(h) for h in Ha]
rng=np.random.default_rng(0)
def r1():
    z=rng.normal(size=2)+1j*rng.normal(size=2); return z/np.linalg.norm(z)
def prod(vs):
    v=np.array([1.+0j])
    for x in vs: v=np.kron(v,x)
    return v
states={'ground':VH[:,0].astype(complex),'B04':VH[:,215].astype(complex),'random product':prod([r1() for _ in range(N)])}
sA=np.array([.5,.5,-.5,-.5]); sB=np.array([.5,-.5,.5,-.5])
T=20.0; M=801; tau=np.linspace(0,T,M); dt=tau[1]-tau[0]
w=np.ones(M); w[0]=w[-1]=.5                          # trapezoid 1D
W2=np.outer(w,w)*dt*dt; Wlow=np.tril(W2,-1)+np.diag(np.diag(W2))*0.5   # tau1>tau2 (rows=tau1)
for name,psi in states.items():
    c=VH.conj().T@psi; ph=np.exp(-1j*np.outer(tau,EH))*c
    S1=VH.conj().T@S['z',0]@VH; SN=VH.conj().T@S['z',N-1]@VH
    Z={1:np.array([np.exp(1j*EH*x)*(S1@p) for x,p in zip(tau,ph)]),N:np.array([np.exp(1j*EH*x)*(SN@p) for x,p in zip(tau,ph)])}
    Kc=np.array([[ (np.conj(c*np.exp(-1j*EH*x))*0).sum() for x in [0]]])
    psit=np.array([np.exp(-1j*EH*x)*c for x in tau])          # bulk state at tau (eigenbasis)
    mean={j:(Z[j]@c.conj()).real for j in (1,N)}   # <Z_j(tau)> = c^dag Z_j(tau) c
    # G_jk(t1,t2) = <Z_j(t1) Z_k(t2)> - <Z_j(t1)><Z_k(t2)>  with <A B> = (A^dag c)^dag (B c) = (Z_j c)^dag (Z_k c)
    G={(j,k):Z[j].conj()@Z[k].T - np.outer(mean[j],mean[k]) for j in (1,N) for k in (1,N)}
    m={j:(w*mean[j]).sum()*dt for j in (1,N)}
    Csym={(j,k):(0.5*(G[(j,k)]+G[(k,j)].T)*W2).sum().real for j in (1,N) for k in (1,N)}
    chi={(j,k):1j*(G[(j,k)]-G[(k,j)].T) for j in (1,N) for k in (1,N)}       # i<[Z_j(t1),Z_k(t2)]>
    I={(j,k):(chi[(j,k)]*Wlow).sum().real for j in (1,N) for k in (1,N)}
    # exact Gamma at T
    phis=[V@(np.exp(-1j*T*e)*(V.conj().T@psi)) for e,V in E]
    G_ex=np.array([[np.vdot(phis[b],phis[a]) for b in range(4)] for a in range(4)])
    gA=gB=g_small; x={1:gA*sA,N:gB*sB}
    err_full=0;err_noQ=0;scale=0
    for a in range(4):
        for b in range(4):
            if a==b: continue
            D={j:x[j][a]-x[j][b] for j in (1,N)}; Sm={j:x[j][a]+x[j][b] for j in (1,N)}
            lin=-1j*sum(D[j]*m[j] for j in (1,N))
            noise=-0.5*sum(D[j]*D[k]*Csym[(j,k)] for j in (1,N) for k in (1,N))
            comm=0.5j*sum(D[j]*Sm[k]*I[(j,k)] for j in (1,N) for k in (1,N))
            P=sA[a]*sB[a]-sA[b]*sB[b]; Q=sA[a]*sB[b]-sA[b]*sB[a]
            commP=0.5j*gA*gB*P*(I[(1,N)]+I[(N,1)])
            lnG=np.log(G_ex[a,b])
            err_full=max(err_full,abs(lnG-(lin+noise+comm))); err_noQ=max(err_noQ,abs(lnG-(lin+noise+commP))); scale=max(scale,abs(lnG))
    print(f"{name:15s} g={g_small}: max|lnGamma|={scale:.2e}  err(full O(g^2))={err_full:.2e}  err(without Q term)={err_noQ:.2e}  "
          f"I_1N+I_N1={I[(1,N)]+I[(N,1)]:+.3e}  I_1N-I_N1={I[(1,N)]-I[(N,1)]:+.3e}")
