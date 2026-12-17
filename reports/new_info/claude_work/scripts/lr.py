import numpy as np, math
from numpy.linalg import eigh
N=8; J=1.0; D=0.5
sx=np.array([[0,1],[1,0]])/2; sy=np.array([[0,-1j],[1j,0]])/2; sz=np.diag([.5,-.5])
def op(o,j):
    m=np.array([[1]]); 
    for k in range(N): m=np.kron(m,o if k==j else np.eye(2))
    return m
S=[[op(o,j) for j in range(N)] for o in (sx,sy,sz)]
H=sum(J*(S[0][j]@S[0][j+1]+S[1][j]@S[1][j+1]+D*S[2][j]@S[2][j+1]) for j in range(N-1))
E,V=eigh(H); Z1=S[2][0]; ZN=S[2][N-1]
h=J*(2+abs(D))/4; v=6*h
Z1e=V.conj().T@Z1@V; ZNe=V.conj().T@ZN@V
for s in [0.5,1,2,3,4,6,8]:
    ph=np.exp(1j*E*s); Z1s=(ph[:,None]*Z1e*ph.conj()[None,:])
    C=Z1s@ZNe-ZNe@Z1s; nrm=np.linalg.norm(C,2)
    lr=0.5*sum(math.exp(n*math.log(v*s)-math.lgamma(n+1)) for n in range(N-1,400))
    print(f"s={s}: ||[Z1(s),ZN]||={nrm:.3e}  LR bound={min(lr,0.5):.3e} ok={nrm<=lr+1e-12}")
