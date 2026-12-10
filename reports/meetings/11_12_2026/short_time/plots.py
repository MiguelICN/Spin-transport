"""Figures for the short-time slides (no immediate birth; entangled probes). Uses gamma.npz from compute.py."""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#5F6E7D",
  "axes.labelcolor":"#192B3C","xtick.color":"#5F6E7D","ytick.color":"#5F6E7D"})
INK="#192B3C"; COL={"ground":"#006E7D","Neel":"#B9372D","rainbow (1-N Bell)":"#C98A1B"}
LAB={"ground":"ground state","Neel":"N\u00e9el","rainbow (1-N Bell)":"rainbow (sites $1,N$ in a Bell pair)"}
d=np.load('gamma.npz'); t=d['t']; G=d['G']; names=list(d['names'])
def pt(r): return r.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
def lmin(Gk,rho): return np.array([np.linalg.eigvalsh(pt(Gi*rho)).min() for Gi in Gk])
def neg(Gk,rho): return np.array([-np.clip(np.linalg.eigvalsh(pt(Gi*rho)),None,0).sum() for Gi in Gk])
pp=np.full((4,4),.25)
rng=np.random.default_rng(3)
def r1():
    z=rng.normal(size=2)+1j*rng.normal(size=2); return z/np.linalg.norm(z)
probes=[np.outer(v,v.conj()) for v in (np.kron(r1(),r1()) for _ in range(300))]
# ---------- figure 1: no immediate birth
fig,(a1,a2)=plt.subplots(1,2,figsize=(7.6,3.4))
m=(t>=0.1)&(t<=40)
for n,c in COL.items():
    k=names.index(n)
    ph=np.abs(-0.25*np.angle(G[k,m,0,1]*np.conj(G[k,m,2,3]))); ph[ph<1e-14]=np.nan   # below double-precision floor
    a1.loglog(t[m],ph,color=c,lw=2)
    a1.loglog(t[m],1-np.abs(G[k,m,0,1]),color=c,lw=1.3,ls="--")
tt=np.array([0.15,0.6]); a1.loglog(tt,2e-4*(tt/0.15)**2,color=INK,lw=.8); a1.text(0.32,1.3e-4,"$t^{2}$",fontsize=8)
tt=np.array([1.0,2.0]); a1.loglog(tt,1e-14*(tt/1.0)**11,color=INK,lw=.8); a1.text(2.1,2e-13,"$t^{11}=t^{N+1}$",fontsize=8)
a1.set(ylim=(1e-15,1),xlabel="$Jt$",title="(a) dephasing (dashed) vs $ZZ$ phase $\\varphi$ (solid)")
a1.title.set_fontsize(9)
a1.set_ylabel("$1-|\\Gamma_{12}|$,   $|\\varphi|=|\\Phi|/4$")
m2=t<=40
for n,c in COL.items():
    k=names.index(n); a2.plot(t[m2],lmin(G[k,m2],pp),color=c,lw=2,label=LAB[n])
k=names.index("ground"); tb=t[m2][::3]
best=np.array([min(np.linalg.eigvalsh(pt(G[k,i]*r)).min() for r in probes) for i in np.where(m2)[0][::3]])
a2.plot(tb,best,color="#006E7D",lw=1,ls=":",label="ground, most entangling of 300 product probes")
a2.axhline(0,color=INK,lw=.8); a2.axvline(19.3,color=INK,lw=.6,ls="--"); a2.text(19.8,-1.3e-3,"first birth $Jt=19.3$",fontsize=7.5)
a2.set(xlim=(0,40),ylim=(-1.5e-3,3.2e-3),xlabel="$Jt$",ylabel="$\\lambda_{\\min}(\\rho_{AB}^{T_B})$",title="(b) probes in $|{+}{+}\\rangle$")
a2.title.set_fontsize(9); a2.ticklabel_format(axis="y",style="sci",scilimits=(0,0))
fig.legend(*a2.get_legend_handles_labels(),frameon=False,fontsize=7.5,loc="lower center",ncol=2)
fig.tight_layout(rect=(0,0.13,1,1)); fig.savefig("fig_no_immediate_birth.pdf"); fig.savefig("fig_no_immediate_birth.png",dpi=110)
# ---------- figure 2: entangled probes
s=1/np.sqrt(2)
phip=np.array([s,0,0,s]); psip=np.array([0,s,s,0])
th=np.pi/8; zz=np.array([1,-1,-1,1])
part=np.exp(-1j*th*zz)*np.full(4,.5)   # e^{-i theta sigma^z sigma^z}|++>
P={"$(|00\\rangle+|11\\rangle)/\\sqrt{2}$ (uses $\\Gamma_{14}$)":(phip,"#006E7D"),"$(|01\\rangle+|10\\rangle)/\\sqrt{2}$ (uses $\\Gamma_{23}$)":(psip,"#B9372D"),
   "partially entangled: $e^{-i\\pi\\sigma^z_A\\sigma^z_B/8}|{+}{+}\\rangle$":(part,"#C98A1B")}
fig,(b1,b2)=plt.subplots(1,2,figsize=(7.6,3.2))
for ax,n in ((b1,"ground"),(b2,"Neel")):
    k=names.index(n); m3=t<=100
    for lab,(v,c) in P.items():
        r=np.outer(v,v.conj()); y=neg(G[k,m3],r)
        ax.plot(t[m3],y/y[0],color=c,lw=2,label=lab)
    ax.axhline(1,color=INK,lw=.6,ls="--")
    if n=="ground": ax.axvline(19.3,color=INK,lw=.6,ls=":")
    ax.set(xlim=(0,100),xlabel="$Jt$",ylabel="negativity ratio  $N(t)/N(0)$",title=f"bulk: {LAB[n]}")
    ax.title.set_fontsize(9)
fig.legend(*b1.get_legend_handles_labels(),frameon=False,fontsize=7.5,loc="lower center",ncol=3)
fig.tight_layout(rect=(0,0.09,1,1)); fig.savefig("fig_entangled_probes.pdf"); fig.savefig("fig_entangled_probes.png",dpi=110)
# numbers for the slide
for n in ("ground","Neel"):
    k=names.index(n)
    for lab,(v,c) in P.items():
        r=np.outer(v,v.conj()); y=neg(G[k],r)/neg(G[k][:1],r)[0]
        early=y[t<=15].max(); first_above=t[np.argmax(y>1+1e-9)] if (y>1+1e-9).any() else None
        print(n,lab[:12],"max N/N0 for Jt<=15:",round(early,6),"first exceed at Jt=",first_above,"min:",round(y[t<=100].min(),3),"max:",round(y[t<=100].max(),3))
