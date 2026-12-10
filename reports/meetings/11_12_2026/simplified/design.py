"""Design test: for eigenstates n of H_E, the ZZ rate is c_n=E00+E11-E01-E10 (static edge-edge susceptibility),
the dephasing is set by the overlaps p_a=|<n_a|n>|. Sector-resolved (H_a conserves M)."""
import numpy as np, sys
N=10; J=1.0; g=0.1
def build(D):
    sx=np.array([[0,.5],[.5,0]]); sy=np.array([[0,-.5j],[.5j,0]]); sz=np.array([[.5,0],[0,-.5]])
    op=lambda o,j: np.kron(np.kron(np.eye(2**j),o),np.eye(2**(N-j-1)))
    Sz=[op(sz,j).real for j in range(N)]
    H=sum(J*(op(sx,j)@op(sx,j+1)+op(sy,j)@op(sy,j+1)+D*Sz[j]@Sz[j+1]) for j in range(N-1)).real
    return H,Sz
S=[(.5,.5),(.5,-.5),(-.5,.5),(-.5,-.5)]
Mz=np.array([sum(.5-((n>>(N-1-j))&1) for j in range(N)) for n in range(2**N)])
def scan(D):
    H,Sz=build(D); out=[]
    for M in np.unique(Mz):
        idx=np.where(Mz==M)[0]; h=H[np.ix_(idx,idx)]; z1=np.diag(Sz[0])[idx]; zN=np.diag(Sz[N-1])[idx]
        e,v=np.linalg.eigh(h)
        ea=[];va=[]
        for sA,sB in S:
            x,y=np.linalg.eigh(h+np.diag(g*(sA*z1+sB*zN))); ea.append(x); va.append(y)
        for k in range(len(e)):
            if (np.abs(e-e[k])<1e-8).sum()>1: continue          # skip degenerate within sector
            Ea=[];p=[]
            for x,y in zip(ea,va):
                ov=np.abs(y.T@v[:,k]); m=np.argmax(ov); Ea.append(x[m]); p.append(ov[m])
            c=Ea[0]+Ea[3]-Ea[1]-Ea[2]; vec=np.zeros(2**N); vec[idx]=v[:,k]
            out.append(dict(E=e[k],M=M,c=c,pmin=min(p),vec=vec))
    return out,H,Sz
if __name__=="__main__":
    out,H,Sz=scan(0.5)
    # compare c/4 with measured phidot from the 500-time scan
    import json; res=json.load(open('scan.json'))
    for k in ("B00","B01","B09","B19"):
        r=res[k]; m=min(out,key=lambda o:abs(o['E']-r['E'])+10*abs(o['M']-r['M']))
        print(k,"predicted phidot=c/4",f"{m['c']/4:+.3e}","pmin",f"{m['pmin']:.4f}")
