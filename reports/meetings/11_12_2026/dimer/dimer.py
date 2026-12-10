"""Two-site XXZ bulk (N=2) as an exactly solvable toy. Probes |++>, g_A=g_B=g."""
import numpy as np
J=1.0; D=0.5; g=0.1
sx=np.array([[0,.5],[.5,0]]); sy=np.array([[0,-.5j],[.5j,0]]); sz=np.diag([.5,-.5]); I2=np.eye(2)
S1=[np.kron(o,I2) for o in (sx,sy,sz)]; S2=[np.kron(I2,o) for o in (sx,sy,sz)]
HE=J*(S1[0]@S2[0]+S1[1]@S2[1]+D*S1[2]@S2[2]).real
S=[(.5,.5),(.5,-.5),(-.5,.5),(-.5,-.5)]
Ha=[HE+g*(sA*S1[2]+sB*S2[2]).real for sA,sB in S]
E=[np.linalg.eigh(h) for h in Ha]
def gamma(psi,t):
    P=np.array([V@(np.exp(-1j*np.outer(e,t))*(V.conj().T@psi)[:,None]) for e,V in E])
    return np.einsum('bkt,akt->tab',P.conj(),P)
def pt(r): return r.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
def lam(G): return np.array([np.linalg.eigvalsh(pt(x/4)).min() for x in G])
def lam_rho(Gs,ws): return lam(sum(w*G for G,w in zip(Gs,ws)))
def phiZZ(G): return -(np.unwrap(np.angle(G[:,0,1]*np.conj(G[:,2,3])))+np.unwrap(np.angle(G[:,0,2]*np.conj(G[:,1,3]))))/8
ud=np.array([0,1,0,0.]); du=np.array([0,0,1,0.]); uu=np.array([1,0,0,0.])
sing=(ud-du)/np.sqrt(2); trip=(ud+du)/np.sqrt(2)
if __name__=="__main__":
    print("E(singlet-like)",sing@HE@sing," E(triplet0)",trip@HE@trip," E(uu)",uu@HE@uu)
    t=np.linspace(0,1500,6001)
    for name,psi in (("singlet",sing),("triplet0",trip),("up-down product",ud),("polarized",uu)):
        G=gamma(psi.astype(complex),t); lm=lam(G); neg=lm<-1e-12
        print(f"{name:16s} min|G14|={np.abs(G[:,0,3]).min():.6f} min|G23|={np.abs(G[:,1,2]).min():.4f} min q1={np.abs(G[:,0,1]).min():.4f} "
              f"Nmax={-lm.min():.4f} first neg t={t[np.argmax(neg)] if neg.any() else None}  phi(1500)={phiZZ(G)[-1]:+.3f}")
    G=0.5*(gamma(sing.astype(complex),t)+gamma(trip.astype(complex),t)); lm=lam(G); print("50/50 singlet+triplet0 Nmax",max(0,-lm.min()))
    # predictions
    Om=0.5*np.sqrt(J**2+g**2); c=2*(Om-J/2); print("predicted c=",c," ~g^2/(2J)=",g**2/(2*J))
    G=gamma(sing.astype(complex),t); ph=phiZZ(G); print("fitted Phidot=4*phidot",4*np.polyfit(t,ph,1)[0])
    ts=np.array([0.05,0.1,0.2]); G=gamma(sing.astype(complex),ts); print("short-time phi/(J g^2 t^3/48):",phiZZ(G)/(J*g**2*ts**3/48))
    print("1-q1 /(g^2t^2/8):",(1-np.abs(G[:,0,1]))/(g**2*ts**2/8), " lam_min:",lam(G))
    print("G23 phase (singlet) sample:",np.angle(gamma(sing.astype(complex),np.array([3.0,50.0]))[:,1,2]))
