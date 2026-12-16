"""Run python reproduce.py from this directory with Python >=3.10."""
from xxz_onsets import system, compute, panels, scaling, export, first_root, np, plt, teal, orange, violet, ink

def compare():
    f=system(10)
    t=np.linspace(0,20,1001)
    X=f(t)
    tb=first_root(f,X,1,2)
    G=f(t,raw=True)
    states={'+':np.ones(2)/np.sqrt(2),'0':np.array([1,0]),'1':np.array([0,1])}
    values={}
    for label in ['++','+0','+1','0+','1+']:
        psi=np.kron(*[states[c] for c in label])
        rho=G*np.outer(psi,psi.conj())
        pt=rho.reshape(-1,2,2,2,2).transpose(0,1,4,3,2).reshape(-1,4,4)
        values[label]=np.maximum(0,-np.linalg.eigvalsh(pt)[:,0])
        print(label,values[label].max())
    assert all(max(values[k])<1e-13 for k in list(values)[1:])
    assert max(abs(values['++']-np.maximum(X[3],0)))<1e-13
    print('First crossing Jt',tb)
    np.savetxt('N10_comparison.csv',np.column_stack([t,X[1],X[2],*values.values()]),delimiter=',',header='Jt,D,threshold,N_pp,N_p0,N_p1,N_0p,N_1p',comments='')
    for both in [True,False]:
        fig,axes=plt.subplots(2 if both else 1,1,squeeze=False,figsize=(9,6 if both else 4.4),sharex=True)
        fig.subplots_adjust(top=.79 if both else .73,bottom=.14 if both else .18,left=.115,right=.97,hspace=.22)
        fig.text(.055,.92,'Entanglement onset for a ten-spin XXZ bulk' if both else 'Entanglement requires both probes to be in superposition',fontsize=15,weight='bold')
        fig.text(.055,.855 if both else .83,r'Ground state    •    $N=10$    •    $g/J=0.1$    •    $\Delta=1/2$    •    No boundary fields',fontsize=11)
        for ax in axes[:,0]:
            ax.set_xlim(0,20)
            ax.grid(axis='y',color='#dae4eb')
            ax.axvline(tb,color=ink,ls=':',lw=1.6)
            ax.set_xticks(range(0,21,2))
        if both:
            a=axes[0,0]
            a.plot(t,X[1],color=teal,lw=2,label='Distinguishability D')
            a.plot(t,X[2],color=orange,lw=2,ls='--',label='Parity threshold')
            a.legend(frameon=False,loc='upper left')
        ax=axes[-1,0]
        ax.plot(t,values['++'],lw=2.5,color=violet,label=r'$|++\\rangle$'.replace('\\\\','\\'))
        if not both:
            for k in list(values)[1:]:
                ax.plot(t,values[k],lw=2,ls='--',color=teal,label=r'$|+0\rangle, |+1\rangle, |0+\rangle, |1+\rangle$' if k=='+0' else None)
            ax.legend(frameon=False,loc='upper left',fontsize=11)
        ax.text(tb+.25,.0051,r'$Jt_* = 8.869$',fontsize=11)
        ax.set_ylim(-.00035,.0066)
        ax.set(xlabel='Time $Jt$',ylabel='Negativity')
        export(fig,'XXZ_entanglement_onset' if both else 'XXZ_probe_comparison')
if __name__=='__main__':
    compare()
    results,traces=compute()
    panels(results,traces)
    scaling(results)
