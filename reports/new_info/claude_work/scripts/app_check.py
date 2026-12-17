import numpy as np
rng=np.random.default_rng(1)
d=5
def herm():
    X=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); return (X+X.conj().T)/2
H0,A,B=herm(),herm(),herm()
E,U=np.linalg.eigh(H0)
def ev(M,t):  # exp(-iMt)
    w,V=np.linalg.eigh(M); return V@np.diag(np.exp(-1j*w*t))@V.conj().T
psi=U[:,0]; w=np.outer(psi,psi.conj())
rho=herm(); rho=rho@rho; rho/=np.trace(rho)   # generic mixed, non-stationary
def G(eps,t,om): return np.trace(om@ev(H0+eps*B,t).conj().T@ev(H0+eps*A,t))
def kap(t,om,h=1e-3):
    lp,lm=np.log(G(h,t,om)),np.log(G(-h,t,om))
    return (lp-lm)/(2*h),(lp+lm)/(2*h*h)
def formula(t,om,n=4001):
    ts=np.linspace(0,t,n); dt=ts[1]-ts[0]
    def pic(X,tau): u=ev(H0,-tau); return u@X@u.conj().T   # e^{iH0 tau} X e^{-iH0 tau}
    Ai=np.array([pic(A,s) for s in ts]); Bi=np.array([pic(B,s) for s in ts])
    mA=np.einsum('ij,tji->t',om,Ai); mB=np.einsum('ij,tji->t',om,Bi)
    I=np.eye(d)
    dA=Ai-mA[:,None,None]*I; dB=Bi-mB[:,None,None]*I
    Dt=dA-dB; St=(dA+dB)/2
    wts=np.full(n,dt); wts[0]=wts[-1]=dt/2
    k1=-1j*np.sum(wts*(mA-mB))
    Y=np.einsum('t,tij->ij',wts,Dt)
    noise=-0.5*np.trace(om@Y@Y)
    # cumulative trapezoid of S
    cum=np.zeros_like(St)
    for i in range(1,n): cum[i]=cum[i-1]+0.5*dt*(St[i]+St[i-1])
    chi=np.array([1j*np.trace(om@(Dt[i]@cum[i]-cum[i]@Dt[i])) for i in range(n)])
    resp=1j*np.sum(wts*chi)
    return k1,noise+resp,noise,resp
for om,name in [(w,'eigenstate'),(rho,'mixed')]:
    for t in [0.7,3.0]:
        k1n,k2n=kap(t,om); k1f,k2f,no,re=formula(t,om)
        print(name,t,'k1 err %.1e'%abs(k1n-k1f),'k2 num',np.round(k2n,6),'formula',np.round(k2f,6),'err %.1e'%abs(k2n-k2f),' noise',np.round(no,6),' resp',np.round(re,6))
# short time formula
t=1e-3; k1n,k2n=kap(t,rho,h=1e-2)
mA=np.trace(rho@A);mB=np.trace(rho@B); I=np.eye(d)
DD=(A-mA*I)-(B-mB*I)
pred=-0.5*np.trace(rho@DD@DD)*t**2+0.5j*(1j*np.trace(rho@(A@B-B@A)))*t**2
print('short',k2n/t**2,pred/t**2)
# eigenstate: Re k2 and secular slope
k=0; Ak=U.conj().T@A@U; Bk=U.conj().T@B@U; Dk=Ak-Bk
for t in [50.0,100.0]:
    k1n,k2n=kap(t,w)
    om_=E-E[0]
    Re=-sum(abs(Dk[0,m])**2/om_[m]**2*2*np.sin(om_[m]*t/2)**2 for m in range(1,d))
    print('t',t,'Re k2',k2n.real,'pred',Re,' Im k2',k2n.imag)
slope=-sum((abs(Ak[0,m])**2-abs(Bk[0,m])**2)/(E[0]-E[m]) for m in range(1,d))
k2a=kap(100.0,w)[1]; k2b=kap(200.0,w)[1]
print('Im slope num',(k2b.imag-k2a.imag)/100,'pred',slope)
a=kap(100.0,w,h=2e-4)[1]; b=kap(200.0,w,h=2e-4)[1]; print('slope h=2e-4',(b.imag-a.imag)/100)
# generic Dyson-vs-cumulant at long time
eps=0.02
for t in [0.05,500.0]:
    k1,k2=kap(t,w,h=1e-4)
    Gex=G(eps,t,w)
    # Dyson to O(eps^2): 1+eps mu1+eps^2 mu2, mu1=k1, mu2=k2+k1^2/2
    Gd=1+eps*k1+eps**2*(k2+k1**2/2); Gc=np.exp(eps*k1+eps**2*k2)
    print(t,'|Gd|',abs(Gd),'errD',abs(Gd-Gex),'|Gc|',abs(Gc),'errC',abs(Gc-Gex))
