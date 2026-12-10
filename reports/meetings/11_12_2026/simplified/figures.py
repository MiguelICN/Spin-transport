"""Figures for the simplified setting (H_bnd=0, g_A=g_B=0.1, |++> probes)."""
import numpy as np, json, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
exec(open('model.py').read())
def phiZZ(G):
    """phi=-(1/8)[arg(G12 G34*)+arg(G13 G24*)], phases continued from zero (slide: Step 3)."""
    return -(np.unwrap(np.angle(G[:,0,1]*np.conj(G[:,2,3])))+np.unwrap(np.angle(G[:,0,2]*np.conj(G[:,1,3]))))/8
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#5F6E7D",
  "axes.labelcolor":"#192B3C","xtick.color":"#5F6E7D","ytick.color":"#5F6E7D"})
INK="#192B3C"; L=eig_by_M(); res=json.load(open('scan.json'))
up=np.array([1,0]);dn=np.array([0,1])
def prod(vs):
    v=np.array([1.+0j])
    for x in vs: v=np.kron(v,x)
    return v
x=np.zeros(2**N,complex)
for bits in range(2**(N//2)):
    b=[(bits>>k)&1 for k in range(N//2)]; x[int(''.join(map(str,b+b[::-1])),2)]=1
ST={"ground state":(L[0][2].astype(complex),"#006E7D"),
    "N\u00e9el":(prod([up if j%2==0 else dn for j in range(N)]).astype(complex),"#B9372D"),
    "rainbow (sites $1,N$ in a Bell pair)":(x/np.linalg.norm(x),"#C98A1B")}
# ---- figure 1: no immediate birth
fig,(a1,a2)=plt.subplots(1,2,figsize=(7.6,3.3))
tl=np.logspace(-1,np.log10(40),160); tb=np.arange(0,60.01,0.05)
for lab,(psi,c) in ST.items():
    G=gamma(psi,tl)
    phase_b = np.unwrap(np.angle(G[:,0,1]*np.conj(G[:,2,3])))
    phase_a = np.unwrap(np.angle(G[:,0,2]*np.conj(G[:,1,3])))
    ph = np.abs(-(phase_b + phase_a) / 8)
    ph[ph < 1e-14] = np.nan
    a1.loglog(tl,ph,color=c,lw=2); a1.loglog(tl,1-np.abs(G[:,0,1]),color=c,lw=1.3,ls="--")
    a2.plot(tb,lam_min(gamma(psi,tb)),color=c,lw=2,label=lab)
tt=np.array([0.15,0.6]); a1.loglog(tt,2e-4*(tt/0.15)**2,color=INK,lw=.8); a1.text(0.32,1.3e-4,"$t^{2}$",fontsize=8)
tt=np.array([1.0,2.0]); a1.loglog(tt,1e-14*(tt/1.0)**11,color=INK,lw=.8); a1.text(2.1,2e-13,"$t^{11}=t^{N+1}$",fontsize=8)
a1.set(ylim=(1e-15,1),xlabel="$Jt$",title="(a) dephasing (dashed) and phase estimate (solid)"); a1.title.set_fontsize(9)
a1.set_ylabel("$1-|\\Gamma_{12}|$,   $|\\widehat{\\varphi}|$")
a2.axhline(0,color=INK,lw=.8)
for tb_,lab in ((8.9,"ground $Jt=8.9$"),(44.8,"N\u00e9el $Jt=44.8$")):
    a2.axvline(tb_,color=INK,lw=.6,ls="--"); a2.text(tb_+0.6,0.008,lab,fontsize=7.5,rotation=90,va="bottom")
a2.set(xlim=(0,60),ylim=(-0.025,0.03),xlabel="$Jt$",ylabel="$\\lambda_{\\min}(\\rho_{AB}^{T_B})$",title="(b) first birth"); a2.title.set_fontsize(9)
fig.legend(*a2.get_legend_handles_labels(),frameon=False,fontsize=7.5,loc="lower center",ncol=3)
fig.tight_layout(rect=(0,0.08,1,1)); fig.savefig("fig_no_immediate_birth.pdf"); fig.savefig("fig_no_immediate_birth.png",dpi=110)
# ---- figure 2: generalized toy on real states
BLUE="#1f77b4"; GREEN="#2ca02c"; RED="#d62728"
t=np.load('t.npy')
cols=[("B00","ground $B_{00}$ (birth $Jt=8.9$)"),("B01","$B_{01}$ (max $\\mathcal{N}=0.40$ on $Jt\\leq500$)"),("random_product","random product (never)")]
fig,ax=plt.subplots(2,3,figsize=(8.6,4.3),sharex=True)
for j,(k,title) in enumerate(cols):
    G=np.load(f"G_{k}.npy"); q1=np.abs(G[:,[0,0,1,2],[1,2,3,3]]).mean(1); q2=np.abs(G[:,0,3]); q3=np.abs(G[:,1,2])
    phi=phiZZ(G); lm=lam_min(G)
    a=ax[0,j]; a.plot(t,q1,color=BLUE,lw=1.3,label="$q_1$: single flips (mean of 4)")
    a.plot(t,q2,color=GREEN,lw=1.3,label="$q_2=|\\Gamma_{00,11}|$"); a.plot(t,q3,color=RED,lw=1.3,label="$q_3=|\\Gamma_{01,10}|$")
    a.set(ylim=(0,1.02),title=title); a.title.set_fontsize(9)
    b=ax[1,j]; lhs=2*q1*np.abs(np.sin(2*phi)); rhs=np.sqrt(np.clip((1-q2)*(1-q3),0,None))
    b.fill_between(t,0,1,where=lm<-1e-10,color="#E4E8EC",lw=0,transform=b.get_xaxis_transform())
    b.plot(t,lhs,color=INK,lw=1.3,label="$2q_1|\\sin2\\varphi|$  ($ZZ$ drive)"); b.plot(t,rhs,color="#C98A1B",lw=1.3,label="$\\sqrt{(1-q_2)(1-q_3)}$  (threshold)")
    b.set(xlim=(0,500),xlabel="$Jt$")
ax[0,0].set_ylabel("$|\\Gamma|$"); ax[1,0].set_ylabel("toy condition")
h1,l1=ax[0,0].get_legend_handles_labels(); h2,l2=ax[1,0].get_legend_handles_labels()
fig.legend(h1+h2,l1+l2,frameon=False,fontsize=7.5,loc="lower center",ncol=5)
ax[1,2].text(0.97,0.9,"shaded: entangled (exact)",transform=ax[1,2].transAxes,ha="right",fontsize=7.5,color=INK)
fig.tight_layout(rect=(0,0.06,1,1)); fig.savefig("fig_toy2_real.pdf"); fig.savefig("fig_toy2_real.png",dpi=110)
