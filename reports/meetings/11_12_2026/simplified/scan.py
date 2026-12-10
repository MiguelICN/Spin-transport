"""Simplified setting: entanglement of |++> probes for 20 eigenstates across the spectrum and non-eigenstate controls, Jt<=500."""
import numpy as np, json
exec(open('model.py').read())
L=eig_by_M(); t=np.arange(0,500.001,0.5)
rng=np.random.default_rng(0)
def r1():
    z=rng.normal(size=2)+1j*rng.normal(size=2); return z/np.linalg.norm(z)
def prod(vs):
    v=np.array([1.+0j])
    for x in vs: v=np.kron(v,x)
    return v
up=np.array([1,0]);dn=np.array([0,1])
states={}
for i in range(20):
    n=int(round(1023*i/19)); E,M,v=L[n]; states[f"B{i:02d}"]=dict(psi=v.astype(complex),E=float(E),M=float(M),n=n,eig=True)
states["random product"]=dict(psi=prod([r1() for _ in range(N)]),eig=False)
states["Neel"]=dict(psi=prod([up if j%2==0 else dn for j in range(N)]).astype(complex),eig=False)
states["polarized up"]=dict(psi=prod([up]*N).astype(complex),eig=True)
h=rng.normal(size=2**N)+1j*rng.normal(size=2**N); states["Haar random"]=dict(psi=h/np.linalg.norm(h),eig=False)
x=np.zeros(2**N,complex)
for bits in range(2**(N//2)):
    b=[(bits>>k)&1 for k in range(N//2)]; x[int(''.join(map(str,b+b[::-1])),2)]=1
states["rainbow"]=dict(psi=x/np.linalg.norm(x),eig=False)
P=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
res={}
for k,d in states.items():
    G=gamma(d['psi'],t); lm=lam_min(G); neg=lm<-1e-10
    q=np.abs(G[:,[a for a,b in P],[b for a,b in P]])
    sf=q[:,[0,1,4,5]]                          # single flips: 00-01,00-10,01-11,10-11
    r=dict(Nmax=float(-lm.min()) if neg.any() else 0.0, birth=float(t[np.argmax(neg)]) if neg.any() else None,
           minq=[float(x) for x in q.min(0)], sf_spread=float((sf.max(1)-sf.min(1)).max()),
           E=d.get('E'),M=d.get('M'),n=d.get('n'))
    res[k]=r; np.save(f"G_{k.replace(' ','_')}.npy",G)
    print(f"{k:15s} E={r['E'] if r['E'] is None else round(r['E'],3)} M={r['M']} Nmax={r['Nmax']:.4f} birth={r['birth']} minq={[round(x,2) for x in r['minq']]} sf_spread={r['sf_spread']:.1e}",flush=True)
np.save('t.npy',t); json.dump(res,open('scan.json','w'),indent=1)
