import re,sys
p='friday_beamer.tex'
s=open(p,encoding='utf-8').read()
nf=open(sys.argv[1],encoding='utf-8').read()
new={}
for part in nf.split('%%%')[1:]:
    name,body=part.split('\n',1); new[name.strip()]=body.strip()+'\n\n'
# split into preamble + frame chunks
idx=[m.start() for m in re.finditer(r'\\begin\{frame\}',s)]
pre=s[:idx[0]]; chunks=[s[a:b] for a,b in zip(idx,idx[1:]+[len(s)])]
def find(key):
    r=[i for i,c in enumerate(chunks) if key in c.split('\n',1)[0] or ('\\label{'+key+'}') in c[:400]]
    assert len(r)==1,(key,r); return r[0]
def get(key): return chunks[find(key)]
def edit(c,a,b):
    assert c.count(a)==1,(a[:60]); return c.replace(a,b)
title,msg,model,mp,schur,fact,setting=[chunks[i] for i in range(7)]
inter=get('fr:interaction'); secular=get('fr:secular'); dyson=get('fr:dyson'); timeorder=get('fr:timeorder')
dyson2=get('fr:dyson2'); dyson3=get('fr:dyson3'); contour=get('fr:contourdetail')
# chunks between connected and ising (inclusive)
i0=find('fr:connected'); i1=find('fr:ising'); middle=chunks[i0:i1+1]
iS=find('fr:spectral'); iT=find('fr:tcumulants')
assert iS==i1+1 and iT==iS+1
iTest=find('fr:test1')
part3a=chunks[iT:iTest]          # tcumulants .. failure
iApp=find('fr:app_second')
part3b=chunks[iTest:iApp+1]      # tests .. appendix A.3
rest=chunks[iApp+1:]
# --- edits
msg=edit(msg,r"\footnotesize Part I: model and exact channel. Part II: the expansion and its four factors. Part III: long-time validity across the spectrum. Part IV: short times, two-spin bulk, probe fields.",
 r"\footnotesize Part I: model, exact channel, and the exact object $\Gamma_{ab}(t)$. Part II: the result we want, the method (interaction picture and expansion of $\ln\Gamma_{ab}$), and the derivation of the four factors. Part III: when the result is accurate at long times, and the regimes. Part IV: short times, two-spin bulk, probe fields.")
model=edit(model,r"\begin{frame}{Part I. Model and initial conditions}",r"\begin{frame}{Part I. Model and initial conditions}")
inter=edit(inter,r"\begin{frame}{Part II. Step 1: interaction picture with respect to the bulk}",r"\begin{frame}{Step 1: interaction picture with respect to the bulk}")
new['TARGET']=new['TARGET'].replace(r"\begin{frame}{The result we want to derive}",r"\begin{frame}{Part II. The result we want to derive}")
secular=edit(secular,r"(derived in Part III, slide~\ref{fr:spectral})",r"(slide~\ref{fr:spectral})")
j=secular.index(r"\vspace{2pt}"+"\n"+r"\begin{tikzpicture}")
k=secular.index(r"\end{tikzpicture}",j)+len(r"\end{tikzpicture}")+1
secular=secular[:j]+secular[k:]
dyson=edit(dyson,r"which fix the coefficients of $\ln\Gamma_{ab}$ (Step 2b).",r"which fix the coefficients $\kappa_1,\kappa_2$ of $\ln\Gamma_{ab}$ (slide~\ref{fr:expansion}).")
mid="".join(middle)
mid=mid.replace("Step 2c","Step 2b").replace("Step 2d","Step 2c").replace("Step 2e","Step 2d")
# remove the numerical check line in whyresponse
m=re.search(r"\{\\scriptsize\\color\{muted\}Check \(\$N=10\$.*?\}\n",mid,re.S); assert m
mid=mid[:m.start()]+mid[m.end():]
mid=edit(mid,r"\begin{frame}{Step 3: separate the probe phases and dephasing}",r"\begin{frame}{Step 3: separate the four factors---the result of slide~\ref{fr:target}}")
p3a="".join(part3a)
p3a=edit(p3a,r"\begin{frame}{Cumulants in time: why C2 is required}",r"\begin{frame}{Part III. When is the result accurate? Cumulants in time}")
p3a=edit(p3a,r"\textbf{Characteristic function of $\Delta$.} Under C1, $\Gamma_{ab}(t)\approx",r"\textbf{Characteristic function of $\Delta$.} Under C1, the exact object of slide~\ref{fr:spectral} is $\Gamma_{ab}(t)\approx")
p3a=edit(p3a,r"then every $\kappa_n$ grows at most $\propto t$",r"then the secular part of every $\kappa_n$ grows at most $\propto t$")
contour=edit(contour,r"\begin{frame}{Step 2b (detail): $\kappa_2$ directly from the contour cumulant}",r"\begin{frame}{A.3b. Applying A.3 to the probes: $\kappa_2$ directly from the contour}")
contour=edit(contour,r"On slide~\ref{fr:expansion}, Kubo's second",r"With the contour of slide~\ref{fr:cumulant}, Kubo's second")
contour=edit(contour,r"boxed $\kappa_2$ of Step 2c",r"boxed $\kappa_2$ of Step 2b")
out=(pre+title+msg+model+mp+schur+fact+setting+new['OBJECT']+new['SPECTRAL']+new['TARGET']+inter+new['EXPANSION']+new['EXACTCOEF']
     +secular+dyson+dyson2+timeorder+dyson3+mid+p3a+new['CHECKS']+"".join(part3b)+contour+"".join(rest))
open(p,'w',encoding='utf-8',newline='').write(out)
print('frames',out.count(r'\begin{frame}'),'was',s.count(r'\begin{frame}'))
