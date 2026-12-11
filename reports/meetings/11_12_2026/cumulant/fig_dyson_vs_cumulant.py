"""Classical-field example: Gamma_ab = exp(-i d hbar t) exp(-d^2 sigma^2 t^2 / 2), d = g (s^a - s^b).
Solid: exact. Dashed: Dyson series of Gamma truncated at second order in g."""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#5F6E7D",
  "axes.labelcolor":"#192B3C","xtick.color":"#5F6E7D","ytick.color":"#5F6E7D"})
INK="#192B3C"; TEAL="#006E7D"; BRICK="#B9372D"
x=np.linspace(0,6,600)
ex=np.exp(-1j*x); dy=1-1j*x-x**2/2
fig,ax=plt.subplots(1,3,figsize=(9.6,2.9))
ax[0].plot(x,np.abs(ex),color=TEAL,lw=2,label="exact $\\Gamma_{ab}$ $=\\exp$(1st + 2nd order of $\\ln\\Gamma_{ab}$)")
ax[0].plot(x,np.abs(dy),color=BRICK,lw=2,ls="--",label="Dyson series of $\\Gamma_{ab}$ truncated at 2nd order in $g$")
ax[0].axvspan(0,1,color="#E4E8EC",lw=0); ax[0].text(0.5,2.75,"short times",ha="center",fontsize=7.5)
ax[0].set(ylim=(0,3),xlabel="$\\delta\\bar h\\,t$",ylabel="$|\\Gamma_{ab}|$",title="(a) mean field: magnitude")
ax[1].plot(x,-np.unwrap(np.angle(ex)),color=TEAL,lw=2); ax[1].plot(x,-np.unwrap(np.angle(dy)),color=BRICK,lw=2,ls="--")
ax[1].axvspan(0,1,color="#E4E8EC",lw=0)
ax[1].axhline(np.pi,color=INK,lw=.6,ls=":"); ax[1].text(5.9,np.pi+0.15,"$\\pi$",fontsize=8,ha="right")
ax[1].set(xlabel="$\\delta\\bar h\\,t$",ylabel="$-\\arg\\Gamma_{ab}$",title="(b) mean field: phase")
y=np.linspace(0,4,600)
ax[2].plot(y,np.exp(-y**2/2),color=TEAL,lw=2); ax[2].plot(y,1-y**2/2,color=BRICK,lw=2,ls="--")
ax[2].axvspan(0,1,color="#E4E8EC",lw=0); ax[2].axhline(0,color=INK,lw=.6)
ax[2].set(ylim=(-1.2,1.05),xlabel="$\\delta\\sigma\\,t$",ylabel="$\\Gamma_{ab}$",title="(c) field spread: decay")
for a in ax: a.title.set_fontsize(9)
fig.legend(*ax[0].get_legend_handles_labels(),frameon=False,fontsize=8,loc="lower center",ncol=2)
fig.tight_layout(rect=(0,0.09,1,1)); fig.savefig("fig_dyson_vs_cumulant.pdf"); fig.savefig("fig_dyson_vs_cumulant.png",dpi=110)
