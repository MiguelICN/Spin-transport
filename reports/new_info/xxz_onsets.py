"""Reproduce both figures and CSV tables with Python 3, numpy, scipy and matplotlib.
Run in the desired output directory. Times are Jt. Spin matrices are Pauli / 2.
"""
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["MKL_NUM_THREADS"]="1"
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from math import factorial
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, MultipleLocator
from matplotlib.lines import Line2D
import csv

g=.1
Delta=.5

def system(N):
    # Basis in the M=0 or M=+1/2 sector. A global flip maps the other sector
    # onto this one while reversing the signs of both boundary fields.
    idx=[i for i in range(2**N) if i.bit_count()==N//2]
    loc={i:j for j,i in enumerate(idx)}
    H=np.zeros((len(idx),len(idx)))
    z=np.array([[.5-((i>>j)&1) for j in range(N)] for i in idx])
    for m,i in enumerate(idx):
        for j in range(N-1):
            H[m,m]+=Delta*z[m,j]*z[m,j+1]
            if z[m,j]!=z[m,j+1]:
                H[m,loc[i^(3<<j)]]+=.5
    E,V=eigh(H)
    gs=V[:,0]
    # Verify that no other absolute magnetization has a lower energy.
    for k in range(N//2):
        ids=[i for i in range(2**N) if i.bit_count()==k]
        lookup={i:j for j,i in enumerate(ids)}
        h=np.zeros((len(ids),len(ids)))
        for m,i in enumerate(ids):
            for j in range(N-1):
                opposite=((i>>j)^(i>>(j+1)))&1
                h[m,m]+=Delta*(1-2*opposite)/4
                if opposite: h[m,lookup[i^(3<<j)]]=.5
        assert np.linalg.eigvalsh(h)[0]>E[0]+1e-9
    spec=[eigh(H+np.diag(g/2*(a*z[:,0]+b*z[:,-1]))) for a in (1,-1) for b in (1,-1)]
    def calc(t, raw=False):
        t=np.atleast_1d(t)
        v=np.array([((U.T@gs)*np.exp(-1j*np.outer(t,e-E[0])))@U.T for e,U in spec]).transpose(1,0,2)
        G0=v@v.conj().transpose(0,2,1)
        if raw: return G0
        # The two odd-N magnetizations do not interfere after the trace.
        # A pure spin-flip eigenstate and the equal mixture give this same G.
        G=(G0+G0[:,::-1,::-1])/2
        if N%2==0: assert np.max(abs(G-G0))<1e-10
        def pt(M):
            return np.linalg.eigvalsh(M.reshape(-1,2,2,2,2).transpose(0,1,4,3,2).reshape(-1,4,4)/4)[:,0]
        D=abs(G[:,0,2]-G[:,1,3])/2
        a,b=[np.sum(abs(v[:,i]-v[:,3-i])**2,axis=1)/4 for i in [0,1]]
        thr=np.sqrt(a*b)
        return np.array([t,D,thr,(np.hypot(a-b,2*D)-a-b)/4,-pt(G),-pt(G0),g**2/4*t**(N+1)/factorial(N+1),a,b])
    return calc

def first_root(f,X,i,j=None):
    # Locate a resolved positive lobe, then refine the zero, not the tolerance.
    d=X[i]-X[j] if j is not None else X[i]
    first=np.where(d>1e-12)[0][0]
    while first>0 and d[first-1]>0: first-=1
    def delta(t):
        x=f(t)
        return x[i,0]-(x[j,0] if j is not None else 0)
    return brentq(delta,*X[0,first-1:first+1],xtol=1e-13)

def compute():
    results=[]
    traces={}
    for N in range(3,11):
        f=system(N)
        X=np.hstack([f(t) for t in np.array_split(np.linspace(0,20,10001),20)])
        err=np.max(abs(np.maximum(X[3],0)-np.maximum(X[4],0)))
        assert err<1e-12 and np.max(X[1]-X[6])<1e-12
        def roots(xx):
            return np.array([first_root(f,xx,1,2),first_root(f,xx,5),first_root(f,xx,6,2)])
        y=roots(X)
        assert np.max(abs(y-roots(X[:,::5])))<1e-8
        assert abs(y[0]-first_root(f,X,4))<1e-8
        results.append([N,*y,(N+1)/(np.e*3.75),err])
        print(N,*y,'max error',err)
        traces[N]=X[:,::5]
    with open('onsets.csv','w',newline='') as out:
        w=csv.writer(out)
        w.writerow(['N','Jt_onset_spin_flip_parity','Jt_onset_fixed_M','Jt_LR_threshold_crossing_parity','Jt_slide23_scale','max_negativity_difference_parity'])
        w.writerows(results)
    with open('curves.csv','w',newline='') as out:
        w=csv.writer(out)
        w.writerow(['N','Jt','D_parity','threshold_parity','negativity_parity','negativity_fixed_M','LR_upper_bound_D_capped','ell_00','ell_01'])
        for n,X in traces.items():
            for t,d,h,_,p,m,l,a,b in X.T:
                w.writerow([n,round(t,3),d,h,max(0,p),max(0,m),min(1,l),a,b])
    return np.array(results),traces

ink='#16334a'
teal='#006f81'
orange='#bc550d'
violet='#763d83'
grey='#667886'
plt.rcParams.update({'font.size':11,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'text.color':ink,
    'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,
    'mathtext.fontset':'dejavusans','pdf.fonttype':42,'axes.titleweight':'bold','axes.titlecolor':ink})

def export(fig,base):
    fig.savefig(base+'.png',dpi=190)
    fig.savefig(base+'.pdf')
    plt.close(fig)

def panels(res,traces):
    fig=plt.figure(figsize=(12.2,14.4))
    fig.text(.04,.96,'When the edge spins first become entangled',weight='bold',fontsize=21)
    fig.text(.04,.932,r'Open XXZ bulk   •   $\Delta=1/2$    $g/J=0.1$    $H_{\rm bnd}=0$    •   Probes in $|{+}{+}\rangle$    •   Ground state with definite spin-flip parity',fontsize=12)
    handles=[Line2D([],[],color=c,lw=2.4,ls=s,label=l) for c,s,l in
        [(teal,'-',r'Distinguishability $D$'),(orange,'--',r'Threshold $\sqrt{\ell_{00}\ell_{01}}$'),(violet,'-',r'Negativity $\mathcal{N}$'),(grey,':',r'First onset $Jt_*$')]]
    fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.031,.922),frameon=False,ncol=4,fontsize=12,columnspacing=2)
    outer=fig.add_gridspec(4,2,left=.075,right=.975,top=.855,bottom=.078,hspace=.41,wspace=.19)
    for n in range(3,11):
        row,col=divmod(n-3,2)
        inner=outer[row,col].subgridspec(2,1,height_ratios=[1.6,1],hspace=.12)
        ax,bx=[fig.add_subplot(k) for k in inner]
        t,d,h,_,neg,*rest=traces[n]
        neg=np.maximum(0,neg)
        tb=res[n-3,1]
        ax.set_title(f'N = {n}',loc='left',pad=8,fontsize=14)
        ax.set_title(r'$Jt_* = $'+f'{tb:.3f}',loc='right',pad=8,fontsize=12)
        ax.plot(t,d*1000,lw=2,color=teal)
        ax.plot(t,h*1000,lw=2,ls='--',color=orange)
        ax.fill_between(t,d*1000,h*1000,where=d>h,color=teal,alpha=.1)
        ax.plot(tb,np.interp(tb,t,d)*1000,'o',ms=5,color=ink)
        scale=1e5 if n%2 else 1e3
        bx.plot(t,neg*scale,lw=1.9,color=violet)
        bx.fill_between(t,neg*scale,color=violet,alpha=.1)
        for k,peak in [(ax,max(d.max(),h.max())*1000),(bx,neg.max()*scale)]:
            k.set_xlim(0,20)
            k.set_ylim(-.045*peak,peak*1.09)
            k.set_axisbelow(True)
            k.grid(axis='y',color='#dce4ec',lw=.8)
            k.axvline(tb,color=grey,ls=':',lw=1.55)
            k.set_xticks([0,4,8,12,16,20])
            k.tick_params(length=0,labelsize=10,pad=4)
            k.yaxis.set_major_locator(MaxNLocator(nbins=3,min_n_ticks=2))
        ax.set_ylabel(r'$10^3 D,\ 10^3$ thr.',fontsize=10)
        bx.set_ylabel(r'$10^5\mathcal{N}$' if n%2 else r'$10^3\mathcal{N}$',fontsize=11,color=violet)
        ax.tick_params(labelbottom=False)
        if row==3: bx.set_xlabel(r'Time $Jt$',fontsize=12)
    fig.text(.04,.016,'Odd chains use an equal superposition of the two ground states related by spin flip. The negativity scales differ by column.',fontsize=11)
    export(fig,'XXZ_onsets_N3-10')

def scaling(res):
    n,p,m,l,s,_=res.T
    fig,ax=plt.subplots(figsize=(10.4,6.4))
    fig.subplots_adjust(left=.093,right=.96,top=.729,bottom=.167)
    fig.text(.035,.925,'Entanglement onset depends on the ground-state choice',weight='bold',fontsize=18)
    fig.text(.035,.865,r'XXZ bulk   •   $\Delta=1/2$    $g/J=0.1$    $H_{\rm bnd}=0$    •   Probes in $|{+}{+}\rangle$',fontsize=12)
    ax.set_xlim(2.74,10.27)
    ax.set_ylim(-.2,18)
    ax.set_xticks(n)
    ax.yaxis.set_major_locator(MultipleLocator(3))
    ax.set_axisbelow(True)
    ax.grid(axis='y',lw=.8,color='#dce4ec')
    ax.tick_params(length=0,pad=7)
    ax.set_xlabel('Number of bulk spins $N$',labelpad=10,fontsize=12)
    ax.set_ylabel(r'Time $Jt$',labelpad=8,fontsize=12)
    for mask,Y,c,mark,lab in [(n%2==0,p,teal,'o','Even, unique ground state'),(n%2==1,p,violet,'D','Odd, spin-flip parity'),(n%2==1,m,orange,'s','Odd, fixed magnetization')]:
        x=n[mask];y=Y[mask]
        ax.plot(x,y,color=c,lw=2,marker=mark,ms=7,markeredgecolor='white',zorder=5,label=lab)
        print(lab,np.polyfit(x,y,1))
    ax.plot(n,l,ls='--',lw=1.8,c=grey,marker='.',ms=6,label='LR bound meets parity threshold')
    ax.plot(n,s,ls=':',lw=2.3,c='#869797',label='Slide 23 time scale')
    h,lab=ax.get_legend_handles_labels()
    idx=[0,3,1,4,2]
    fig.legend([h[i] for i in idx],[lab[i] for i in idx],loc='upper left',bbox_to_anchor=(.025,.851),frameon=False,ncol=3,columnspacing=1.25,fontsize=10.6,handlelength=2.3)
    fig.text(.035,.024,'Solid lines connect calculated onsets. The dashed curve uses the spin-flip parity preparation for every size.',fontsize=10.7)
    export(fig,'XXZ_onset_scaling')
if __name__=='__main__':
    res,traces=compute()
    panels(res,traces)
    scaling(res)
