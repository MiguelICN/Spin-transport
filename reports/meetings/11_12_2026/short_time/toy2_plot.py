"""Figure: generalized toy condition 2 q1|sin2phi| > sqrt((1-q2)(1-q3)) on real eigenstates (data from toy2_check.py)."""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#5F6E7D",
  "axes.labelcolor":"#192B3C","xtick.color":"#5F6E7D","ytick.color":"#5F6E7D"})
INK="#192B3C"; BLUE="#1f77b4"; GREEN="#2ca02c"; RED="#d62728"   # same hues as the deck's Schur-overlap panels
res=np.load('toy2_real.npy',allow_pickle=True).item()
cols=[("B_00","ground $B_{00}$ (birth $Jt=19.3$)"),("B_04","$B_{04}$ (strongest, birth $Jt=59.9$)"),("B_19","top state $B_{19}$ (never)")]
fig,ax=plt.subplots(2,3,figsize=(8.6,4.3),sharex=True)
for j,(k,title) in enumerate(cols):
    r=res[k]; t=r['t']
    a=ax[0,j]
    a.plot(t,r['q1'],color=BLUE,lw=1.4,label="$q_1$: single flips (4 equal)")
    a.plot(t,r['q2'],color=GREEN,lw=1.4,label="$q_2=|\\Gamma_{00,11}|$")
    a.plot(t,r['q3'],color=RED,lw=1.4,label="$q_3=|\\Gamma_{01,10}|$")
    a.set(ylim=(0.5,1.01),title=title); a.title.set_fontsize(9)
    b=ax[1,j]
    lhs=2*r['q1']*np.abs(np.sin(2*r['phi'])); rhs=np.sqrt(np.clip((1-r['q2'])*(1-r['q3']),0,None))
    b.fill_between(t,0,1,where=lhs>rhs,color="#E4E8EC",lw=0,transform=b.get_xaxis_transform())
    b.plot(t,lhs,color=INK,lw=1.4,label="$2q_1|\\sin2\\varphi|$  ($ZZ$ drive)")
    b.plot(t,rhs,color="#C98A1B",lw=1.4,label="$\\sqrt{(1-q_2)(1-q_3)}$  (threshold)")
    b.set(xlim=(0,500),ylim=(0,max(0.05,1.1*max(lhs.max(),rhs.max()))),xlabel="$Jt$")
ax[0,0].set_ylabel("$|\\Gamma|$"); ax[1,0].set_ylabel("toy condition")
h1,l1=ax[0,0].get_legend_handles_labels(); h2,l2=ax[1,0].get_legend_handles_labels()
fig.legend(h1+h2,l1+l2,frameon=False,fontsize=7.5,loc="lower center",ncol=5)
ax[1,2].text(0.97,0.9,"shaded: entangled",transform=ax[1,2].transAxes,ha="right",fontsize=7.5,color=INK)
fig.tight_layout(rect=(0,0.06,1,1)); fig.savefig("fig_toy2_real.pdf"); fig.savefig("fig_toy2_real.png",dpi=110)
