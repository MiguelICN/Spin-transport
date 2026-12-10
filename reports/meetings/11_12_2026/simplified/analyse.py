import numpy as np, json
exec(open('model.py').read())
L=eig_by_M(); res=json.load(open('scan.json'))
def psi_of(name):
    if name.startswith('B'): return L[res[name]['n']][2].astype(complex)
# --- fine birth times (step 0.05) for ground and Neel
up=np.array([1,0]);dn=np.array([0,1])
def prod(vs):
    v=np.array([1.+0j])
    for x in vs: v=np.kron(v,x)
    return v
neel=prod([up if j%2==0 else dn for j in range(N)]).astype(complex)
for name,psi in (("ground",psi_of("B00")),("Neel",neel)):
    t=np.arange(0,60,0.05); lm=lam_min(gamma(psi,t)); i=np.argmax(lm<-1e-10)
    print(name,"fine birth Jt=",t[i] if (lm<-1e-10).any() else None, " lam_min>0 for Jt<=",t[i-1])
# --- short-time scaling (phi and 1-|G12|) for ground, Neel
for name,psi in (("ground",psi_of("B00")),("Neel",neel)):
    t=np.array([1.0,2.0]); G=gamma(psi,t); phi=np.abs(-0.25*np.angle(G[:,0,1]*np.conj(G[:,2,3]))); d=1-np.abs(G[:,0,1])
    print(name,"slope phi",np.log(phi[1]/phi[0])/np.log(2)," slope deph",np.log(d[1]/d[0])/np.log(2))
# --- Phi second-order check + I_1N - I_N1 for several eigenstates
EH,VH=np.linalg.eigh(H)
def I_terms(psi,T,M=801):
    tau=np.linspace(0,T,M); dt=tau[1]-tau[0]; c=VH.T@psi
    S1=VH.T@Sz[0]@VH; SN=VH.T@Sz[N-1]@VH
    ph=np.exp(-1j*np.outer(tau,EH))*c
    Z1=np.array([np.exp(1j*EH*x)*(S1@p) for x,p in zip(tau,ph)]); ZN=np.array([np.exp(1j*EH*x)*(SN@p) for x,p in zip(tau,ph)])
    m1=(Z1@c.conj()).real; mN=(ZN@c.conj()).real
    G1N=Z1.conj()@ZN.T-np.outer(m1,mN); GN1=ZN.conj()@Z1.T-np.outer(mN,m1)
    chi1N=1j*(G1N-GN1.T); chiN1=1j*(GN1-G1N.T)
    w=np.ones(M); w[0]=w[-1]=.5; W=np.outer(w,w)*dt*dt; Wl=np.tril(W,-1)+np.diag(np.diag(W))*.5
    return (chi1N*Wl).sum().real,(chiN1*Wl).sum().real
for name in ("B00","B01","B04","B05"):
    psi=psi_of(name); I1,I2=I_terms(psi,8.0)
    G=gamma(psi,np.array([8.0]))[0]; phi=-0.25*np.angle(G[0,1]*np.conj(G[2,3]))
    Phi=-(g*g/2)*(I1+I2)
    print(f"{name}: exact phi={phi:+.4e}  Phi/4={Phi/4:+.4e} ratio={phi/(Phi/4):.4f}  I1N-IN1={I1-I2:+.1e} (I1N+IN1={I1+I2:+.2e})")
# --- generalized toy accuracy for all eigenstates
def toy(q1,q2,q3,phi):
    odd=(2-q2-q3-np.sqrt((q2-q3)**2+16*q1**2*np.sin(2*phi)**2))/8
    even=(2+q2+q3-np.sqrt((q2-q3)**2+16*q1**2*np.cos(2*phi)**2))/8
    return np.minimum(odd,even)
t=np.load('t.npy'); worst=0
for name in [k for k in res if k.startswith('B')]:
    G=np.load(f"G_{name}.npy"); ex=lam_min(G)
    q1=np.abs(G[:,[0,0,1,2],[1,2,3,3]]).mean(1); q2=np.abs(G[:,0,3]); q3=np.abs(G[:,1,2])
    phi=-0.25*np.angle(G[:,0,1]*np.conj(G[:,2,3])); err=np.abs(ex-toy(q1,q2,q3,phi)).max(); worst=max(worst,err)
    print(f"{name} toy err {err:.1e}  Nmax {res[name]['Nmax']:.3f}")
print("worst toy error over 20 eigenstates:",worst)
# --- mixture ground + first excited level (M=+-1 pair, equal weight)
t=np.arange(0,500.001,0.5)
G0=gamma(L[0][2].astype(complex),t); G1=0.5*(gamma(L[1][2].astype(complex),t)+gamma(L[2][2].astype(complex),t))
print("first excited level E=",L[1][0],L[2][0],"M=",L[1][1],L[2][1])
for p in (0,0.05,0.1,0.2,0.3,0.5):
    lm=lam_min((1-p)*G0+p*G1); neg=lm<-1e-10
    print(f"mixture p={p}: Nmax={-lm.min() if neg.any() else 0:.4f} birth={t[np.argmax(neg)] if neg.any() else None}")
