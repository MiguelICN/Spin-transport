"""Short-time Schur overlaps Gamma_ab(t) for the N=10 XXZ chain (same H as the deck), several bulk states.
Saves gamma.npz: t grid, Gamma[state, t, 4, 4]."""
import numpy as np
N=10;J=1;D=.5;g=.1
sx=np.array([[0,.5],[.5,0]]);sy=np.array([[0,-.5j],[.5j,0]]);sz=np.array([[.5,0],[0,-.5]])
def op(o,j): return np.kron(np.kron(np.eye(2**j),o),np.eye(2**(N-j-1)))
S={(a,j):op(o,j) for a,o in zip('xyz',(sx,sy,sz)) for j in range(N)}
H=sum(J*(S['x',j]@S['x',j+1]+S['y',j]@S['y',j+1]+D*S['z',j]@S['z',j+1]) for j in range(N-1))
H=H+.5*J*S['x',0]+.5*J*(np.cos(np.pi/3)*S['x',N-1]+np.sin(np.pi/3)*S['y',N-1])
Ha=[H+g*sa*S['z',0]+g*sb*S['z',N-1] for sa in(.5,-.5) for sb in(.5,-.5)]   # order 00,01,10,11
E=[np.linalg.eigh(h) for h in Ha]
rng=np.random.default_rng(0)
def prod(vs):
    v=np.array([1.+0j])
    for s in vs: v=np.kron(v,s)
    return v
up=np.array([1,0]);dn=np.array([0,1])
def rnd1(): z=rng.normal(size=2)+1j*rng.normal(size=2); return z/np.linalg.norm(z)
states={}
states['ground']=np.linalg.eigh(H)[1][:,0].astype(complex)
states['Neel']=prod([up if j%2==0 else dn for j in range(N)])
states['random product']=prod([rnd1() for _ in range(N)])
h=rng.normal(size=2**N)+1j*rng.normal(size=2**N); states['Haar random']=h/np.linalg.norm(h)
# rainbow: Bell pairs (|00>+|11>)/sqrt2 between j and N+1-j -> maximal left/right entanglement incl. sites 1,N
psi=np.zeros(2**N,complex)
for bits in range(2**(N//2)):
    b=[(bits>>k)&1 for k in range(N//2)]; full=b+b[::-1]
    psi[int(''.join(map(str,full)),2)]=1
states['rainbow (1-N Bell)']=psi/np.linalg.norm(psi)
t=np.unique(np.concatenate([np.logspace(-1,np.log10(40),160),np.linspace(0,100,1001)]))
G=np.zeros((len(states),len(t),4,4),complex)
for k,(name,p) in enumerate(states.items()):
    c=[V.conj().T@p for e,V in E]
    for i,tt in enumerate(t):
        ph=np.array([V@(np.exp(-1j*tt*e)*ci) for (e,V),ci in zip(E,c)])
        G[k,i]=ph.conj()@ph.T            # G[a,b]=<phi_a|phi_b>; transpose below
    G[k]=np.transpose(G[k],(0,2,1))     # Gamma_ab=<phi_b|phi_a>
np.savez('gamma.npz',t=t,G=G,names=np.array(list(states)))
print('done',G.shape, np.abs(np.diagonal(G,axis1=2,axis2=3)-1).max())
