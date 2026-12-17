import numpy as np
from math import factorial
np.random.seed(3)
sx=np.array([[0,1],[1,0]])/2; sy=np.array([[0,-1j],[1j,0]])/2; sz=np.diag([.5,-.5])
def op(o,j,N):
    m=np.eye(1)
    for k in range(N): m=np.kron(m,o if k==j else np.eye(2))
    return m
def HE(N,D,hz=0.0,Jlist=None):
    H=0
    for j in range(N-1):
        J=1 if Jlist is None else Jlist[j]
        H=H+J*(op(sx,j,N)@op(sx,j+1,N)+op(sy,j,N)@op(sy,j+1,N)+D*op(sz,j,N)@op(sz,j+1,N))
    return H+hz*sum(op(sz,j,N) for j in range(N))
def Gamma(N,H,omega,gA,gB,t):
    s=[.5,-.5]; S1=op(sz,0,N); SN=op(sz,N-1,N); U=[]
    for a in range(4):
        sa,sb=s[a>>1],s[a&1]
        w,v=np.linalg.eigh(H+gA*sa*S1+gB*sb*SN)
        U.append((v*np.exp(-1j*w*t))@v.conj().T)
    G=np.array([[np.trace(omega@U[b].conj().T@U[a]) for b in range(4)] for a in range(4)])
    return G
def negat(G):
    r=G/4; rT=r.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
    return max(0,-np.linalg.eigvalsh(rT).min())
def DD(G): return .5*abs(G[0,2]-G[1,3]), .5*abs(G[0,1]-G[2,3])
N=6; F=np.eye(1)
for k in range(N): F=np.kron(F,2*sx)
R=np.zeros((2**N,2**N))
for i in range(2**N):
    b=format(i,'0%db'%N); R[int(b[::-1],2),i]=1
print("1) Proposition N<=D/2, strong & unequal coupling, random mixed bulk states, any H_E")
worst=-1
for trial in range(300):
    gA,gB=np.random.uniform(-6,6,2); D=np.random.uniform(-3,3); t=np.random.uniform(0,200)
    H=HE(N,D,hz=np.random.uniform(-1,1),Jlist=np.random.uniform(.2,2,N-1))
    X=np.random.randn(2**N,4)+1j*np.random.randn(2**N,4); om=X@X.conj().T; om/=np.trace(om)
    G=Gamma(N,H,om,gA,gB,t); worst=max(worst,negat(G)-.5*min(DD(G)))
print("   max[N - min(D)/2] over 300 draws =",worst)
print("2) Exact threshold with Gibbs state (both F sectors), strong coupling g=3, l:=(1-r)/2")
H=HE(N,0.5); w,v=np.linalg.eigh(H)
for beta in (0.5,3.0):
    om=(v*np.exp(-beta*(w-w[0])))@v.T; om/=np.trace(om)
    err=0; ents=0
    for t in np.linspace(0.1,60,300):
        G=Gamma(N,H,om,3.0,3.0,t); z=G[0,1]; r=G[0,3].real; s=G[1,2].real
        l0,l1=(1-r)/2,(1-s)/2; Dv=abs(z.imag)
        Nf=.25*max(0,np.sqrt((l0-l1)**2+4*Dv**2)-(l0+l1))
        err=max(err,abs(Nf-negat(G)),abs(G[0,3].imag),abs(G[0,1]-G[0,2]),abs(G[1,3]-np.conj(z)))
        ents+=negat(G)>1e-12
    print("   beta=%.1f: max|formula-direct| and symmetry violations = %.1e, entangled at %d/300 times"%(beta,err,ents))
print("3) Same with g_A != g_B or a bulk z field: structure breaks")
for lab,gA,gB,hz in (("gA=3,gB=2.5",3,2.5,0),("bulk field hz=0.3",3,3,0.3)):
    H=HE(N,0.5,hz=hz); w,v=np.linalg.eigh(H); om=np.outer(v[:,0],v[:,0])
    err=0
    for t in np.linspace(0.1,60,300):
        G=Gamma(N,H,om,gA,gB,t); z=G[0,1]; r=G[0,3].real; s=G[1,2].real
        l0,l1=(1-r)/2,(1-s)/2; Dv=abs(z.imag)
        Nf=.25*max(0,np.sqrt((l0-l1)**2+4*Dv**2)-(l0+l1)); err=max(err,abs(Nf-negat(G)))
    print("   %s: max|formula-direct| = %.2e"%(lab,err))
print("4) LR bound D<=g^2/4 tau^(N+1)/(N+1)! at Delta=1/2, g=3 (nonperturbative)")
H=HE(N,0.5); w,v=np.linalg.eigh(H); om=np.outer(v[:,0],v[:,0]); g=3.0
for t in (0.5,1,2,3,4,6):
    G=Gamma(N,H,om,g,g,t); print("   t=%.1f D=%.3e bound=%.3e"%(t,DD(G)[0],min(1,g*g/4*t**(N+1)/factorial(N+1))))
