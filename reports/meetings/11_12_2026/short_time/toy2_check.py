"""Generalized toy: single-flip |G|=q1, |G_00,11|=q2, |G_01,10|=q3, ZZ phase phi. Check closed form; test on real eigenstates."""
import numpy as np
def pt(r): return r.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
def toyG(q1,q2,q3,phi):
    th=np.array([phi,-phi,-phi,phi]); M=np.array([[1,q1,q1,q2],[q1,1,q3,q1],[q1,q3,1,q1],[q2,q1,q1,1]],complex)
    return M*np.exp(-1j*(th[:,None]-th[None,:]))
def lam_closed(q1,q2,q3,phi):
    odd=(2-q2-q3-np.sqrt((q2-q3)**2+16*q1**2*np.sin(2*phi)**2))/8
    even=(2+q2+q3-np.sqrt((q2-q3)**2+16*q1**2*np.cos(2*phi)**2))/8
    return np.minimum(odd,even)
rng=np.random.default_rng(0); err=0;n=0
while n<2000:
    q=rng.uniform(0,1,3); phi=rng.uniform(0,np.pi)
    G=toyG(*q,phi)
    if np.linalg.eigvalsh(G).min()<-1e-12: continue
    n+=1; err=max(err,abs(np.linalg.eigvalsh(pt(G/4)).min()-lam_closed(*q,phi)))
print("closed form max error over 2000 valid Gammas:",err)
# real data
exec(open('compute.py').read().split("rng=np.random")[0])
EH,VH=np.linalg.eigh(H); t=np.arange(0,500.01,0.5)
res={}
for lab,n_ in (("B_00",0),("B_04",215),("B_06",323),("B_19",1023)):
    psi=VH[:,n_].astype(complex); c=[V.conj().T@psi for e,V in E]
    G=np.empty((len(t),4,4),complex)
    for i,tt in enumerate(t):
        ph=np.array([V@(np.exp(-1j*tt*e)*ci) for (e,V),ci in zip(E,c)]); G[i]=(ph.conj()@ph.T).T
    ex=np.array([np.linalg.eigvalsh(pt(Gi/4)).min() for Gi in G])
    q1=np.abs(G[:,[0,0,1,2],[1,2,3,3]]).mean(1); q2=np.abs(G[:,0,3]); q3=np.abs(G[:,1,2])
    phi=-0.25*np.angle(G[:,0,1]*np.conj(G[:,2,3]))
    toy=lam_closed(q1,q2,q3,phi)
    spread=np.abs(G[:,[0,0,1,2],[1,2,3,3]]).std(1).max()
    print(f"{lab}: exact min {ex.min():+.4f}  toy min {toy.min():+.4f}  max|exact-toy| {np.abs(ex-toy).max():.1e}  single-flip spread {spread:.1e}")
    res[lab]=dict(t=t,ex=ex,toy=toy,q1=q1,q2=q2,q3=q3,phi=phi)
np.save('toy2_real.npy',res,allow_pickle=True)
