"""Spot checks of closed-form claims in friday_beamer.tex (math review, 21 Dec 2026)."""
import numpy as np
np.set_printoptions(precision=6, suppress=True)
s = {0: 0.5, 1: -0.5}
confs = [(0,0),(0,1),(1,0),(1,1)]

# 1. crossed-phase matrix e^{i kappa Q_ab}
kap = 0.3
Q = np.array([[s[a[0]]*s[b[1]] - s[b[0]]*s[a[1]] for b in confs] for a in confs])
M = np.exp(1j*kap*Q)
print("crossed: min eig", np.linalg.eigvalsh(M).min(), " -2 sin(kappa/2) =", -2*np.sin(kap/2))

# 2. dimer N=2 in M=0 sector, singlet
def expmh(H, t):
    w, v = np.linalg.eigh(H); return v @ np.diag(np.exp(-1j*w*t)) @ v.conj().T
J, g, Dz = 1.0, 0.3, 0.7
sx = np.array([[0,1],[1,0]]); sz = np.diag([1,-1])
psi = np.array([1,-1])/np.sqrt(2)
eta = np.arctan(g/J); Om = 0.5*np.sqrt(J**2+g**2); c = np.sqrt(J**2+g**2)-J
worst = {}
for t in np.linspace(0.1, 40, 400):
    U = {a: expmh(-J*Dz/4*np.eye(2) + J/2*sx + g/2*(s[a[0]]-s[a[1]])*sz, t) for a in confs}
    G = np.array([[psi.conj() @ U[b].conj().T @ U[a] @ psi for b in confs] for a in confs])
    q1 = np.sqrt(1 - np.sin(eta)**2*np.sin(Om*t)**2)
    worst['|G12|-q1'] = max(worst.get('|G12|-q1',0), abs(abs(G[0,1])-q1))
    worst['G12-G13'] = max(worst.get('G12-G13',0), abs(G[0,1]-G[0,2]))
    worst['G12-conj G24'] = max(worst.get('G12-conj G24',0), abs(G[0,1]-np.conj(G[1,3])))
    worst['Im G23'] = max(worst.get('Im G23',0), abs(G[1,2].imag))
    worst['cos2eta - G23 (want <=0)'] = max(worst.get('cos2eta - G23 (want <=0)',-9), np.cos(2*eta)-G[1,2].real)
    worst['G14-1'] = max(worst.get('G14-1',0), abs(G[0,3]-1))
    # partial transpose and odd-block formula
    GT = np.zeros((4,4),complex)
    for i,a in enumerate(confs):
        for j,b in enumerate(confs):
            GT[i,j] = G[confs.index((a[0],b[1])), confs.index((b[0],a[1]))]
    lam = np.linalg.eigvalsh(GT/4).min()
    phi = -np.angle(G[0,1])/2; q3 = G[1,2].real
    lam_f = ((1-q3) - np.sqrt((1-q3)**2 + 16*q1**2*np.sin(2*phi)**2))/8
    worst['lam formula'] = max(worst.get('lam formula',0), abs(lam-lam_f))
    v = np.array([1,0,0,-1])/np.sqrt(2); u = np.array([0,1,-1,0])/np.sqrt(2)
    blk = np.array([[v@GT@v, v@GT@u],[u@GT@v, u@GT@u]])
    want = np.array([[1-q3, 2j*q1*np.sin(2*phi)],[-2j*q1*np.sin(2*phi), 0]])
    worst['odd block (v,u)'] = max(worst.get('odd block (v,u)',0), np.abs(blk-want).max())
for k,v in worst.items(): print(f"dimer {k}: {v:.2e}")
# long-time phase rate: arg G12 ~ -c t/2
t = 4000.0
U = {a: expmh(-J*Dz/4*np.eye(2) + J/2*sx + g/2*(s[a[0]]-s[a[1]])*sz, t) for a in [(0,0),(0,1)]}
ph = np.unwrap([np.angle(psi.conj() @ expmh(J/2*sx + g/2*sz, tt).conj().T @ expmh(J/2*sx, tt) @ psi) for tt in np.linspace(0,t,40001)])
print("dimer phase rate", ph[-1]/t, " -c/2 =", -c/2)
