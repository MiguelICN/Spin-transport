"""Which Schur overlaps stay near 1 in states that entangle? Set-B eigenstates with d=1, Jt in [0,500]."""
import numpy as np, csv
exec(open('compute.py').read().split("rng=np.random")[0])     # H, Ha, E (eigendecomps of the 4 H_a)
EH,VH=np.linalg.eigh(H)
rows=[r for r in csv.DictReader(open('../eigenstate_scan_v2/results/S1_selected_states.csv')) if r['set']=='B']
t=np.arange(0,500.01,0.5)
def pt(r): return r.reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)
P=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]; L=['00,01','00,10','00,11','01,10','01,11','10,11']
out=[]
for r in rows:
    if r['d_k']!='1': continue
    n=int(r['n_index']); assert abs(EH[n]-float(r['E']))<1e-8
    psi=VH[:,n].astype(complex); c=[V.conj().T@psi for e,V in E]
    G=np.empty((len(t),4,4),complex)
    for i,tt in enumerate(t):
        ph=np.array([V@(np.exp(-1j*tt*e)*ci) for (e,V),ci in zip(E,c)]); G[i]=(ph.conj()@ph.T).T
    lm=np.array([np.linalg.eigvalsh(pt(Gi/4)).min() for Gi in G])
    mins=[np.abs(G[:,a,b]).min() for a,b in P]
    out.append((r['label'],float(r['E']),lm.min(),mins))
    print(f"{r['label']:5s} E={float(r['E']):+.2f} lam_min={lm.min():+.4f} | "+" ".join(f"{l}:{m:.2f}" for l,m in zip(L,mins)),flush=True)
d=np.load('../eigenstate_scan/results/S3_C_RandomProduct.npz'); ov=np.abs(d['overlaps'])
print("RandProd lam_min=%+.4f | "%d['MinPPT'].min()+" ".join(f"{l}:{m:.2f}" for l,m in zip(L,ov.min(0))))
np.save('pairs_scan.npy',np.array([(o[2],*o[3]) for o in out]))
