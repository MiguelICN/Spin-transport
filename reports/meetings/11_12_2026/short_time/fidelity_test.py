"""How pure must the bulk eigenstate be? Ground state of H_E vs mixtures, superpositions and thermal states (N=10)."""
import numpy as np
exec(open('compute.py').read().split("rng=np.random")[0])
EH,VH=np.linalg.eigh(H)
t=np.arange(0,500.01,1.0)
M=[V.conj().T@VH for e,V in E]                   # eigenbasis of H_a vs eigenbasis of H_E
def phis(cvec):                                  # conditional states for bulk pure state sum_n c_n |n>, returns [4,T,1024]
    out=[]
    for (e,V),Ma in zip(E,M):
        x=Ma@cvec; out.append((V@(np.exp(-1j*np.outer(e,t))*x[:,None])).T)
    return np.array(out)
def gamma_pure(cvec):
    P=phis(cvec); return np.einsum('btk,atk->tab',P.conj(),P)
def pt(r): return r.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
def stats(G):
    lm=np.array([np.linalg.eigvalsh(pt(g/4)).min() for g in G]); neg=lm<-1e-10
    return -lm.min(), (t[np.argmax(neg)] if neg.any() else None)
e=np.eye(1024)
G={n:gamma_pure(e[:,n].astype(complex)) for n in range(40)}
print("gap E1-E0 =",EH[1]-EH[0], " E0 =",EH[0])
print("ground:", stats(G[0])); print("first excited:",stats(G[1]))
for p in (0.01,0.05,0.1,0.2,0.3):
    print(f"mixture p={p}:", stats((1-p)*G[0]+p*G[1]))
for eps in (0.01,0.05,0.1,0.3):
    print(f"superposition eps={eps}:", stats(gamma_pure(np.sqrt(1-eps)*e[:,0]+np.sqrt(eps)*e[:,1]+0j)))
for T in (0.02,0.05,0.1,0.2):
    w=np.exp(-(EH[:40]-EH[0])/T); w/=w.sum()
    print(f"thermal T={T}J (p0={w[0]:.3f}, weight beyond 40 levels negligible: {np.exp(-(EH[40]-EH[0])/T):.1e}):", stats(sum(w[n]*G[n] for n in range(40))))
