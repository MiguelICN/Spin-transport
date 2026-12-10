"""Simplified setting: open XXZ bulk, N=10, J=1, Delta=1/2, NO boundary fields; g_A=g_B=g=0.1; probes in |++>."""
import numpy as np
N=10; J=1.0; D=0.5; g=0.1
sx=np.array([[0,.5],[.5,0]]); sy=np.array([[0,-.5j],[.5j,0]]); sz=np.array([[.5,0],[0,-.5]])
def op(o,j): return np.kron(np.kron(np.eye(2**j),o),np.eye(2**(N-j-1)))
Sz=[op(sz,j).real for j in range(N)]
H=sum(J*(op(sx,j)@op(sx,j+1)+op(sy,j)@op(sy,j+1)+D*Sz[j]@Sz[j+1]) for j in range(N-1)).real
S=[(.5,.5),(.5,-.5),(-.5,.5),(-.5,-.5)]                    # (s_A^a, s_B^a) for a=00,01,10,11
Ha=[H+g*sA*Sz[0]+g*sB*Sz[N-1] for sA,sB in S]
Mz=np.array([sum(.5-((n>>(N-1-j))&1) for j in range(N)) for n in range(2**N)])   # total S^z per basis state
_E=[np.linalg.eigh(h) for h in Ha]
def gamma(psi,t):
    """Gamma_ab(t)=<phi_b|phi_a>, array [T,4,4]."""
    P=[]
    for e,V in _E:
        x=V.T@psi; P.append(V@(np.exp(-1j*np.outer(e,t))*x[:,None]))   # [1024,T]
    P=np.array(P)
    return np.einsum('bkt,akt->tab',P.conj(),P)
def pt(r): return r.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
def lam_min(G): return np.array([np.linalg.eigvalsh(pt(x/4)).min() for x in G])
def eig_by_M():
    """Eigenstates with definite total S^z: list of (E, M, vector)."""
    out=[]
    for M in np.unique(Mz):
        idx=np.where(Mz==M)[0]; e,v=np.linalg.eigh(H[np.ix_(idx,idx)])
        for k in range(len(e)):
            vec=np.zeros(2**N); vec[idx]=v[:,k]; out.append((e[k],M,vec))
    out.sort(key=lambda x:(x[0],-x[1])); return out
