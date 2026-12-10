import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from dimer import *
plt.rcParams.update({"font.size":9,"axes.spines.top":False,"axes.spines.right":False,"axes.edgecolor":"#5F6E7D",
  "axes.labelcolor":"#192B3C","xtick.color":"#5F6E7D","ytick.color":"#5F6E7D"})
INK="#192B3C"; BLUE="#1f77b4"; GREEN="#2ca02c"; RED="#d62728"
fig,ax=plt.subplots(1,3,figsize=(9.6,3.1))
t=np.linspace(0,40,2000); G=gamma(sing.astype(complex),t)
eta=np.arctan(g/J)
a=ax[0]; a.plot(t,np.abs(G[:,0,1]),color=BLUE,lw=1.4,label="$q_1$ (single flips)"); a.plot(t,np.abs(G[:,0,3]),color=GREEN,lw=1.4,label="$q_2=|\\Gamma_{00,11}|=1$")
a.plot(t,np.abs(G[:,1,2]),color=RED,lw=1.4,label="$q_3=|\\Gamma_{01,10}|$")
a.axhline(np.cos(eta),color=BLUE,lw=.7,ls=":"); a.axhline(np.cos(2*eta),color=RED,lw=.7,ls=":")
a.text(40,np.cos(eta)+0.001,"$\\cos\\eta$",ha="right",va="bottom",fontsize=7.5); a.text(40,np.cos(2*eta)+0.001,"$\\cos2\\eta$",ha="right",va="bottom",fontsize=7.5)
a.set(ylim=(0.975,1.003),xlabel="$Jt$",title="(a) singlet: bounded dephasing"); a.legend(frameon=False,fontsize=7,loc="lower left"); a.title.set_fontsize(9)
T=np.linspace(0,700,1400); c=np.sqrt(J**2+g**2)-J
ST=[("singlet",sing,"#006E7D","-"),("triplet$_0$",trip,"#C98A1B","-"),("product $|{\\uparrow\\downarrow}\\rangle$",ud,"#B9372D","-"),("polarized $|{\\uparrow\\uparrow}\\rangle$",uu,"#5F6E7D","--")]
Gs={}
for lab,psi,col,ls in ST:
    Gs[lab]=gamma(psi.astype(complex),T); ax[1].plot(T,phiZZ(Gs[lab]),color=col,lw=1.6,ls=ls,label=lab)
Gm=0.5*(Gs["singlet"]+Gs["triplet$_0$"]); ax[1].plot(T,phiZZ(Gm),color=INK,lw=1.2,ls=":",label="50/50 singlet+triplet$_0$")
ax[1].plot(T,c*T/4,color=INK,lw=.7,alpha=.6); ax[1].plot(T,-c*T/4,color=INK,lw=.7,alpha=.6)
ax[1].text(430,c*430/4+0.1,"$\\pm ct/4$",fontsize=7.5)
ax[1].set(xlabel="$Jt$",ylabel="$\\varphi$",title="(b) $ZZ$ phase"); ax[1].title.set_fontsize(9)
for lab,psi,col,ls in ST:
    ax[2].plot(T,np.maximum(0,-lam(Gs[lab])),color=col,lw=1.6,ls=ls)
ax[2].plot(T,np.maximum(0,-lam(Gm)),color=INK,lw=1.2,ls=":")
ax[2].axvline(np.pi/c,color=INK,lw=.6,ls="--"); ax[2].text(np.pi/c+8,0.05,"$\\pi/c$",fontsize=7.5)
ax[2].set(xlabel="$Jt$",ylabel="negativity $\\mathcal{N}$",ylim=(-0.01,0.52),title="(c) probe entanglement"); ax[2].title.set_fontsize(9)
fig.legend(*ax[1].get_legend_handles_labels(),frameon=False,fontsize=7.5,loc="lower center",ncol=5)
fig.tight_layout(rect=(0,0.08,1,1)); fig.savefig("fig_dimer.pdf"); fig.savefig("fig_dimer.png",dpi=110)
# exactness of block formula
q1=np.abs(Gs["singlet"][:,0,1]); q3=np.abs(Gs["singlet"][:,1,2]); ph=phiZZ(Gs["singlet"])
pred=((1-q3)-np.sqrt((1-q3)**2+16*q1**2*np.sin(2*ph)**2))/8
print("block-formula error:",np.abs(pred-lam(Gs["singlet"])).max())
