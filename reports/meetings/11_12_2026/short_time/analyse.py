import numpy as np
d=np.load('gamma.npz'); t=d['t']; G=d['G']; names=d['names']
def pt(r): return r.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
rng=np.random.default_rng(3)
def r1():
    z=rng.normal(size=2)+1j*rng.normal(size=2); return z/np.linalg.norm(z)
probes=[np.kron(np.array([1,1])/2**.5,np.array([1,1])/2**.5)]+[np.kron(r1(),r1()) for _ in range(300)]
probes=[np.outer(p,p.conj()) for p in probes]
for k,n in enumerate(names):
    phi=-0.25*np.angle(G[k,:,0,1]*np.conj(G[k,:,2,3]))
    deph=1-np.abs(G[k,:,0,1])
    lpp=np.array([np.linalg.eigvalsh(pt(G[k,i]*probes[0])).min() for i in range(len(t))])
    lbest=np.array([min(np.linalg.eigvalsh(pt(G[k,i]*r)).min() for r in probes) for i in range(0,len(t),4)])
    tb=t[::4]
    b1=t[np.argmax(lpp<-1e-10)] if (lpp<-1e-10).any() else None
    b2=tb[np.argmax(lbest<-1e-10)] if (lbest<-1e-10).any() else None
    i1=np.searchsorted(t,1.0); i2=np.searchsorted(t,2.0)
    slope_phi=np.log(abs(phi[i2])/abs(phi[i1]))/np.log(t[i2]/t[i1]); slope_d=np.log(deph[i2]/deph[i1])/np.log(t[i2]/t[i1])
    print(f"{n:20s} birth|++>={b1}  birth best of 300 probes={b2}  slope phi(1..2)={slope_phi:.1f} slope deph={slope_d:.1f}")
