"""Toy Schur channel: lambda_min = (1-q)/4 - (q/2)|sin 2phi|. Figure for slide 10."""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False,
                     "axes.edgecolor":"#5F6E7D","axes.labelcolor":"#192B3C","xtick.color":"#5F6E7D","ytick.color":"#5F6E7D"})
INK="#192B3C"
def lam(q,phi): return (1-q)/4-q/2*np.abs(np.sin(2*phi))
def lam_direct(q,phi):          # check against diagonalisation of the partial transpose
    th=np.array([phi,-phi,-phi,phi]); G=q*np.exp(-1j*(th[:,None]-th[None,:])); np.fill_diagonal(G,1)
    r=(G/4).reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4); return np.linalg.eigvalsh(r).min()
t=np.linspace(0,12,1200)
traj={  # label: (q(t), phi(t), colour)
 "phase fast: $|\\dot\\varphi|>|\\dot q|/4$": (np.exp(-0.15*t), 0.06*t, "#006E7D"),
 "dephasing fast: $|\\dot\\varphi|<|\\dot q|/4$": (np.exp(-0.6*t), 0.05*t, "#B9372D"),
 "slow $ZZ$ phase + coherence revival": (1-0.35*np.sin(0.35*t)**2, 0.004*t**3/(1+0.005*t**3), "#C98A1B"),
}
for q,p,_ in traj.values():
    assert max(abs(lam(a,b)-lam_direct(a,b)) for a,b in zip(q[::50],p[::50]))<1e-12
fig,(a1,a2)=plt.subplots(1,2,figsize=(7.4,3.3),gridspec_kw={"width_ratios":[1,1.25]})
P=np.linspace(0,np.pi/4,400); a1.fill_between(P,1/(1+2*np.sin(2*P)),1.0,color="#E4E8EC",lw=0)
a1.plot(P,1/(1+2*np.sin(2*P)),color=INK,lw=1)
a1.text(0.52,0.47,"entangled\n$\\lambda_{\\min}<0$",color=INK,ha="center",fontsize=8.5)
a1.text(0.27,0.12,"separable\n$2q|\\sin2\\varphi|<1-q$",color=INK,ha="center",fontsize=8.5)
for lab,(q,p,c) in traj.items():
    m=p<=np.pi/4; a1.plot(p[m],q[m],color=c,lw=2)
a1.plot(0,1,"o",color=INK,ms=5,clip_on=False); a1.annotate("$t=0$",(0,1),(0.03,1.02),fontsize=8,annotation_clip=False,color=INK)
a1.set(xlim=(0,np.pi/4),ylim=(0,1.0),xlabel="$ZZ$ phase $\\varphi$",ylabel="coherence $q=|\\Gamma_{12}|$",title="(a) state space of the toy")
a1.title.set_fontsize(9)
for lab,(q,p,c) in traj.items(): a2.plot(t,lam(q,p),color=c,lw=2,label=lab)
a2.axhline(0,color=INK,lw=0.8); a2.axhspan(-0.5,0,color="#E4E8EC",lw=0)
a2.set(xlim=(0,12),ylim=(-0.5,0.27),xlabel="time $t$ (arb. units)",ylabel="$\\lambda_{\\min}(\\rho^{T_B})$",title="(b) sign of $\\lambda_{\\min}$ = entanglement")
a2.title.set_fontsize(9); a2.legend(frameon=False,fontsize=7.5,loc="upper left",bbox_to_anchor=(0,-0.22),ncol=1)
a2.text(11.8,-0.47,"entangled",ha="right",fontsize=8,color=INK)
fig.tight_layout(); fig.savefig("fig_toy_entanglement.pdf"); fig.savefig("fig_toy_entanglement.png",dpi=110)
