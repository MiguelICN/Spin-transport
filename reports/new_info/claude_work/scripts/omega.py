import numpy as np
N=4;J=1;D=.5;g=.3;w=0.7
sx=np.array([[0,1],[1,0]])/2;sy=np.array([[0,-1j],[1j,0]])/2;sz=np.diag([.5,-.5]);I2=np.eye(2)
def op(o,j,n):
    m=np.array([[1]])
    for k in range(n): m=np.kron(m,o if k==j else I2)
    return m
n=N+2 # order: A,1..N,B
H=sum(J*(op(sx,j,n)@op(sx,j+1,n)+op(sy,j,n)@op(sy,j+1,n)+D*op(sz,j,n)@op(sz,j+1,n)) for j in range(1,N))
H=H+g*(op(sz,0,n)@op(sz,1,n)+op(sz,N,n)@op(sz,N+1,n))
Hw=H+w*(op(sz,0,n)+op(sz,N+1,n))
plus=np.array([1,1])/np.sqrt(2)
E,V=np.linalg.eigh(sum(J*(op(sx,j,N)@op(sx,j+1,N)+op(sy,j,N)@op(sy,j+1,N)+D*op(sz,j,N)@op(sz,j+1,N)) for j in range(N-1)))
psiE=V[:,0]
psi0=np.kron(np.kron(plus,psiE),plus)
def rho_AB(Hm,t):
    e,v=np.linalg.eigh(Hm); psi=v@(np.exp(-1j*e*t)*(v.conj().T@psi0))
    T=psi.reshape(2,2**N,2); return np.einsum('aeb,ced->abcd',T,T.conj()).reshape(4,4)
def neg(r):
    rt=r.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4); return max(0,-np.linalg.eigvalsh(rt).min())
def phi(r):
    G=4*r; return -(np.angle(G[0,1]*np.conj(G[2,3]))+np.angle(G[0,2]*np.conj(G[1,3])))/8
for t in [1,3,6,10]:
    r0=rho_AB(H,t); r1=rho_AB(Hw,t)
    print(t, neg(r0),neg(r1), phi(r0),phi(r1), np.abs(np.abs(r0)-np.abs(r1)).max())
