import numpy as np
rng=np.random.default_rng(1)
X=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
X/=np.linalg.norm(X,axis=1,keepdims=True)
G=X@X.conj().T
c1,c2,c3,c4,c5,c6=G[0,1],G[0,2],G[0,3],G[1,2],G[1,3],G[2,3]
l22=np.sqrt(1-abs(c1)**2); l32=(np.conj(c4)-c1*np.conj(c2))/l22; l42=(np.conj(c5)-c1*np.conj(c3))/l22
l33=np.sqrt(1-abs(c2)**2-abs(l32)**2); l43=(np.conj(c6)-c2*np.conj(c3)-l42*np.conj(l32))/l33
l44=np.sqrt(1-abs(c3)**2-abs(l42)**2-abs(l43)**2)
L=np.array([[1,0,0,0],[np.conj(c1),l22,0,0],[np.conj(c2),l32,l33,0],[np.conj(c3),l42,l43,l44]])
print(np.abs(L@L.conj().T-G).max())
rho=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4));rho=rho@rho.conj().T
K=[np.diag(L[:,k]) for k in range(4)]
print(np.abs(sum(k@rho@k.conj().T for k in K)-G*rho).max())
