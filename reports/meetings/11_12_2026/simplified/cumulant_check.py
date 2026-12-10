"""Full O(g^2) cumulant (incl. crossed term) vs exact ln Gamma in the simplified model, at two small couplings."""
import numpy as np, sys
src=open('model.py').read()
for gs in (0.02,0.005):
    exec(src.replace("g=0.1",f"g={gs}"))
    EH,VH=np.linalg.eigh(H); L=eig_by_M()
    rng=np.random.default_rng(0); v=np.array([1.+0j])
    for _ in range(N):
        z=rng.normal(size=2)+1j*rng.normal(size=2); v=np.kron(v,z/np.linalg.norm(z))
    for name,psi in (("ground",L[0][2].astype(complex)),("B01",L[int(round(1023/19))][2].astype(complex)),("random product",v)):
        T=8.0;M=801;tau=np.linspace(0,T,M);dt=tau[1]-tau[0];c=VH.T@psi
        S1=VH.T@Sz[0]@VH;SN=VH.T@Sz[N-1]@VH;ph=np.exp(-1j*np.outer(tau,EH))*c
        Z={1:np.array([np.exp(1j*EH*x)*(S1@p) for x,p in zip(tau,ph)]),N:np.array([np.exp(1j*EH*x)*(SN@p) for x,p in zip(tau,ph)])}
        mean={j:(Z[j]@c.conj()).real for j in (1,N)}
        Gc={(j,k):Z[j].conj()@Z[k].T-np.outer(mean[j],mean[k]) for j in (1,N) for k in (1,N)}
        w=np.ones(M);w[0]=w[-1]=.5;W2=np.outer(w,w)*dt*dt;Wl=np.tril(W2,-1)+np.diag(np.diag(W2))*.5
        m={j:(w*mean[j]).sum()*dt for j in (1,N)}
        C={(j,k):(0.5*(Gc[(j,k)]+Gc[(k,j)].T)*W2).sum().real for j in (1,N) for k in (1,N)}
        I={(j,k):(1j*(Gc[(j,k)]-Gc[(k,j)].T)*Wl).sum().real for j in (1,N) for k in (1,N)}
        Gex=gamma(psi,np.array([T]))[0]
        x={1:g*np.array([s[0] for s in S]),N:g*np.array([s[1] for s in S])}; err=0
        for a in range(4):
            for b in range(4):
                if a==b: continue
                Dl={j:x[j][a]-x[j][b] for j in (1,N)}; Sm={j:x[j][a]+x[j][b] for j in (1,N)}
                pred=-1j*sum(Dl[j]*m[j] for j in (1,N))-0.5*sum(Dl[j]*Dl[k]*C[(j,k)] for j in (1,N) for k in (1,N))+0.5j*sum(Dl[j]*Sm[k]*I[(j,k)] for j in (1,N) for k in (1,N))
                err=max(err,abs(np.log(Gex[a,b])-pred))
        print(f"g={gs} {name:15s} err={err:.2e}  I1N-IN1={I[(1,N)]-I[(N,1)]:+.2e}")
