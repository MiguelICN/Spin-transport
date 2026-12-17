import numpy as np
N=10;J=1;D=.5;g=.1
sx=np.array([[0,.5],[.5,0]]);sy=np.array([[0,-.5j],[.5j,0]]);sz=np.array([[.5,0],[0,-.5]])
def op(o,j): return np.kron(np.kron(np.eye(2**j),o),np.eye(2**(N-j-1)))
S={(a,j):op(o,j) for a,o in zip('xyz',(sx,sy,sz)) for j in range(N)}
H=sum(J*(S['x',j]@S['x',j+1]+S['y',j]@S['y',j+1]+D*S['z',j]@S['z',j+1]) for j in range(N-1))
H=H+.5*S['x',0]+.5*(np.cos(np.pi/3)*S['x',N-1]+np.sin(np.pi/3)*S['y',N-1])
Ha=[H+g*sa*S['z',0]+g*sb*S['z',N-1] for sa in(.5,-.5) for sb in(.5,-.5)]
def pt(r): return r.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
rng=np.random.default_rng(0)
def prod(sp_):
    v=np.array([1.]); 
    for s in sp_: v=np.kron(v,s)
    return v.astype(complex)
up=np.array([1,0]);dn=np.array([0,1])
states={}
w,v=np.linalg.eigh(H); states['ground']=v[:,0]
E=[np.linalg.eigh(h_) for h_ in Ha]
def expm_multiply(A,psi): pass
states['randprod']=prod([ (lambda z:z/np.linalg.norm(z))(rng.normal(size=2)+1j*rng.normal(size=2)) for _ in range(N)])
states['neel']=prod([up if j%2==0 else dn for j in range(N)])
h=rng.normal(size=2**N)+1j*rng.normal(size=2**N); states['haar']=h/np.linalg.norm(h)
# Bell pair between sites 1 and N, rest up
x=np.zeros(2**N,complex)
for b in (0,1):
    bits=[b]+[0]*(N-2)+[b]; x[int(''.join(map(str,bits)),2)]=1
states['bell1N']=x/np.linalg.norm(x)
ts=np.array([.1,.3,1,2,3,5,8,12,16,20])
for name,psi in states.items():
    out=[]
    for t in ts:
        ph=[V@(np.exp(-1j*t*e)*(V.conj().T@psi)) for e,V in E]
        G=np.array([[np.vdot(ph[b],ph[a]) for b in range(4)] for a in range(4)])
        out.append(np.linalg.eigvalsh(pt(G/4)).min())
    print(f"{name:9s}",' '.join(f"{x:+.1e}" for x in out))
print('t:       ',' '.join(f"{t:8.1f}" for t in ts))
