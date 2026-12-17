import sys
p=sys.argv[1]; s=open(p,encoding='utf8').read()
def frame(title):
    a=s.index(r"\begin{frame}{"+title); b=s.index(r"\end{frame}",a)+len(r"\end{frame}"); return a,b
def replace_frame(title,new):
    global s; a,b=frame(title); s=s[:a]+new+s[b:]
def rep(o,n):
    global s; assert s.count(o)==1,(s.count(o),o[:70]); s=s.replace(o,n)
HDR=r"""\footnotesize
\setlength{\abovedisplayskip}{3pt}\setlength{\belowdisplayskip}{3pt}
\setlength{\abovedisplayshortskip}{2pt}\setlength{\belowdisplayshortskip}{2pt}
"""
TO=r"\int_0^t\!d\tau_1\!\int_0^{\tau_1}\!d\tau_2\,"   # time-ordered double integral
SQ=r"\int_0^t\!d\tau_1\!\int_0^{t}\!d\tau_2\,"       # full square

# ---- slide 8 inline fix
rep(r"(one factor $\int_0^tV_a$ per order)",r"(one factor $\int_0^t d\tau\,V_a(\tau)$ per order)")

# ---- Step 2a -> two slides
replace_frame("Step 2a: the Dyson terms",r"""\begin{frame}{Step 2a: the Dyson terms of $\Gamma_{ab}$ (i): the two propagators}
\label{fr:dyson}
"""+HDR+r"""\textbf{Role.} The Dyson series is \emph{not} used as an approximation of $\Gamma_{ab}$. We only extract its terms of order $g$ and $g^2$, which fix the coefficients of $\ln\Gamma_{ab}$ (Step 2b).

\medskip
\textbf{Boundary coefficients.} The indices $j,k$ run over the two coupled sites $\{1,N\}$:
\[
V_a(\tau)=\sum_{j\in\{1,N\}}x_j^a\,Z_j(\tau),\qquad x_1^a=g\,s_A^a,\qquad x_N^a=g\,s_B^a .
\]
For a pair of configurations $(a,b)$ define the difference and the sum (each equal to $0$ or $\pm g$):
\[
\xi_j=x_j^a-x_j^b,\qquad \bar x_j=x_j^a+x_j^b .
\]
\textbf{Dyson series of each branch} to second order in $g$:
\[
U^I_a(t)=1-i\int_0^t\!d\tau\,V_a(\tau)-"""+TO+r"""V_a(\tau_1)V_a(\tau_2)+O(g^3),
\]
\[
U^{I\dagger}_b(t)=1+i\int_0^t\!d\tau\,V_b(\tau)-"""+TO+r"""V_b(\tau_2)V_b(\tau_1)+O(g^3).
\]
The adjoint reverses the operator order: in $U^{I\dagger}_b$ the earlier time $\tau_2$ stands on the left.
\end{frame}

\begin{frame}{Step 2a: the Dyson terms of $\Gamma_{ab}$ (ii): product and bulk average}
\label{fr:dyson2}
"""+HDR+r"""\textbf{Multiply} $U^{I\dagger}_bU^I_a$ and keep all terms up to $O(g^2)$:
\begin{align*}
U^{I\dagger}_b(t)\,U^I_a(t)=1&-i\int_0^t\!d\tau\,\bigl[V_a(\tau)-V_b(\tau)\bigr]
+\underbrace{"""+SQ+r"""V_b(\tau_1)V_a(\tau_2)}_{\text{one }V\text{ from each branch}}\\
&-\underbrace{"""+TO+r"""\bigl[V_a(\tau_1)V_a(\tau_2)+V_b(\tau_2)V_b(\tau_1)\bigr]}_{\text{two }V\text{'s from the same branch}}+O(g^3).
\end{align*}
\textbf{Average over the bulk.} Define the bulk mean, its time integral, and the two-time correlator
\[
\mu_j(\tau)=\langle Z_j(\tau)\rangle,\qquad m_j=\int_0^t\!d\tau\,\mu_j(\tau),\qquad M_{jk}(\tau_1,\tau_2)=\langle Z_j(\tau_1)Z_k(\tau_2)\rangle .
\]
Then $\Gamma_{ab}=1+\Gamma^{(1)}+\Gamma^{(2)}+O(g^3)$ with
\begin{align*}
\Gamma^{(1)}&=-i\sum_{j\in\{1,N\}}\xi_j\,m_j,\\
\Gamma^{(2)}&=\sum_{j,k\in\{1,N\}}\Bigl[x_j^bx_k^a"""+SQ+r"""M_{jk}(\tau_1,\tau_2)-x_j^ax_k^a"""+TO+r"""M_{jk}(\tau_1,\tau_2)-x_j^bx_k^b"""+TO+r"""M_{kj}(\tau_2,\tau_1)\Bigr].
\end{align*}
\begin{tikzpicture}
\node[draw=brick!60,fill=brick!5,rounded corners=1.4mm,inner sep=4pt,text width=.95\linewidth,align=left]{%
\textbf{Keep the terms, not the sum.} $1+\Gamma^{(1)}+\Gamma^{(2)}$ approximates $\Gamma_{ab}$ only for $gt\ll1$, but $\Gamma^{(1)}$ and $\Gamma^{(2)}$ are the exact $O(g)$ and $O(g^2)$ coefficients at every $t$.};
\end{tikzpicture}
\end{frame}""")

# ---- Step 2c -> two slides
replace_frame("Step 2c: subtracting",r"""\begin{frame}{Step 2c: subtracting $\tfrac12\kappa_1^2$ (i): means and fluctuations}
\label{fr:connected}
"""+HDR+r"""\textbf{Split each correlator into mean and fluctuation.} With $\delta Z_j(\tau)=Z_j(\tau)-\mu_j(\tau)$,
\[
M_{jk}(\tau_1,\tau_2)=G_{jk}(\tau_1,\tau_2)+\mu_j(\tau_1)\,\mu_k(\tau_2),\qquad
G_{jk}(\tau_1,\tau_2)=\langle\delta Z_j(\tau_1)\,\delta Z_k(\tau_2)\rangle\quad(\text{connected function}).
\]
\textbf{Integrate the mean part} over the two regions that appear in $\Gamma^{(2)}$.

\smallskip
\emph{Full square:} the integral factorizes,
\[
"""+SQ+r"""\mu_j(\tau_1)\,\mu_k(\tau_2)=m_j\,m_k .
\]
\emph{Time-ordered triangle:} for any real coefficients $y_j$,
\[
\sum_{j,k}y_jy_k"""+TO+r"""\mu_j(\tau_1)\,\mu_k(\tau_2)=\tfrac12\sum_{j,k}y_jy_k\,m_j\,m_k .
\]
Reason: swapping $j\leftrightarrow k$ and renaming $\tau_1\leftrightarrow\tau_2$ leaves the summand unchanged but maps the triangle $\tau_2<\tau_1$ onto the triangle $\tau_1<\tau_2$. The two triangles therefore contribute equally, and together they form the full square.

\smallskip
The third term of $\Gamma^{(2)}$ contains $M_{kj}(\tau_2,\tau_1)$, whose mean part $\mu_k(\tau_2)\mu_j(\tau_1)$ is the same product.
\end{frame}

\begin{frame}{Step 2c: subtracting $\tfrac12\kappa_1^2$ (ii): only connected correlations remain}
\label{fr:connected2}
"""+HDR+r"""\textbf{Mean part of $\Gamma^{(2)}$.} Using the two integrals of the previous slide ($y=x^a$ and $y=x^b$ for the triangles):
\[
\Gamma^{(2)}\big|_{\text{means}}=\sum_{j,k}m_j\,m_k\Bigl[x_j^bx_k^a-\tfrac12x_j^ax_k^a-\tfrac12x_j^bx_k^b\Bigr].
\]
Since the sum is symmetric in $j,k$, the bracket is a complete square:
\[
\sum_{j,k}m_jm_k\Bigl[x_j^bx_k^a-\tfrac12x_j^ax_k^a-\tfrac12x_j^bx_k^b\Bigr]=-\tfrac12\sum_{j,k}\xi_j\,\xi_k\,m_j\,m_k
=\tfrac12\Bigl(-i\sum_j\xi_j\,m_j\Bigr)^2=\tfrac12\kappa_1^2 .
\]
\textbf{So $\tfrac12\kappa_1^2$ cancels the means exactly}, and $\kappa_2=\Gamma^{(2)}-\tfrac12\kappa_1^2$ contains only the connected function:
\[
\boxed{\kappa_2=\sum_{j,k\in\{1,N\}}\Bigl[x_j^bx_k^a"""+SQ+r"""G_{jk}(\tau_1,\tau_2)-x_j^ax_k^a"""+TO+r"""G_{jk}(\tau_1,\tau_2)-x_j^bx_k^b"""+TO+r"""G_{kj}(\tau_2,\tau_1)\Bigr]}
\]
\begin{tikzpicture}
\node[draw=accent!60,fill=accent!6,rounded corners=1.4mm,inner sep=4pt,text width=.95\linewidth,align=left]{%
\textbf{Meaning.} $\kappa_1$: the mean edge fields, a phase. $\kappa_2$: the \emph{fluctuations} of the edge spins, through $G_{jk}$ only. $G_{jk}$ is complex because $Z_j(\tau_1)$ and $Z_k(\tau_2)$ need not commute: Step 2d splits it.};
\end{tikzpicture}
\end{frame}""")

# ---- Step 2d -> two slides
replace_frame("Step 2d: split",r"""\begin{frame}{Step 2d: correlation and response (i): definitions}
\label{fr:corrresp}
"""+HDR+r"""\textbf{Operator identity.} Any product is half anticommutator plus half commutator. The means drop out of the commutator, $[\delta Z_j,\delta Z_k]=[Z_j,Z_k]$:
\[
\delta Z_j(\tau_1)\,\delta Z_k(\tau_2)=\tfrac12\bigl\{\delta Z_j(\tau_1),\delta Z_k(\tau_2)\bigr\}+\tfrac12\bigl[Z_j(\tau_1),Z_k(\tau_2)\bigr].
\]
\textbf{Average in $\omega_E$} and name the two pieces:
\[
\boxed{G_{jk}(\tau_1,\tau_2)=S_{jk}(\tau_1,\tau_2)-\tfrac i2\,\chi_{jk}(\tau_1,\tau_2)}
\]
\[
S_{jk}(\tau_1,\tau_2)=\tfrac12\bigl\langle\bigl\{\delta Z_j(\tau_1),\delta Z_k(\tau_2)\bigr\}\bigr\rangle\quad(\text{correlation}),\qquad
\chi_{jk}(\tau_1,\tau_2)=i\bigl\langle\bigl[Z_j(\tau_1),Z_k(\tau_2)\bigr]\bigr\rangle\quad(\text{response}).
\]
\textbf{Both are real.} For Hermitian operators the anticommutator has a real mean and the commutator an imaginary one, so
\[
S_{jk}=\operatorname{Re}G_{jk},\qquad \chi_{jk}=-2\operatorname{Im}G_{jk}.
\]
\textbf{Symmetries} under exchange of the two operators:
\[
S_{jk}(\tau_1,\tau_2)=S_{kj}(\tau_2,\tau_1)\quad(\text{symmetric}),\qquad
\chi_{jk}(\tau_1,\tau_2)=-\chi_{kj}(\tau_2,\tau_1)\quad(\text{antisymmetric}).
\]
\end{frame}

\begin{frame}{Step 2d: correlation and response (ii): meaning and integrated forms}
\label{fr:corrresp2}
"""+HDR+r"""\begin{columns}[T]
\column{.48\textwidth}
\textbf{Correlation $S_{jk}$: how the bulk fluctuates.}
\begin{itemize}\setlength\itemsep{3pt}
\item The symmetrized covariance of the edge spins in $\omega_E$, classical and quantum correlations alike.
\item A classical random field has \emph{only} this part.
\item Integrated over both times:
\[
C_{jk}="""+SQ+r"""S_{jk}(\tau_1,\tau_2).
\]
\item With $X_j=\int_0^t\!d\tau\,\delta Z_j(\tau)$, $C_{jk}=\tfrac12\langle\{X_j,X_k\}\rangle$ is a covariance matrix. For any real vector $v$,
\[
v^{\mathsf T}Cv=\Bigl\langle\Bigl(\sum_jv_jX_j\Bigr)^2\Bigr\rangle\ge0,
\]
so $C\succeq0$.
\end{itemize}
\column{.5\textwidth}
\textbf{Response $\chi_{jk}$: how the bulk reacts.}
\begin{itemize}\setlength\itemsep{3pt}
\item Kubo: add a weak field on site $k$, $H_E\to H_E-h_k(\tau)S_k^z$. Then site $j$ shifts by
\[
\delta\langle Z_j(\tau_1)\rangle=\int_0^{\tau_1}\!d\tau_2\,\chi_{jk}(\tau_1,\tau_2)\,h_k(\tau_2).
\]
\item Retarded; zero for commuting variables; for $j\neq k$ suppressed outside the light cone.
\item Integrated over the time-ordered triangle:
\[
I_{jk}="""+TO+r"""\chi_{jk}(\tau_1,\tau_2),
\]
the integrated response of site $j$ to a constant field on site $k$ switched on at $\tau=0$. Each probe acts as such a field, $h_k=-x_k^a$.
\end{itemize}
\end{columns}
\end{frame}""")

# ---- Step 2e -> two slides
replace_frame("Step 2e: insert",r"""\begin{frame}{Step 2e: insert into $\kappa_2$ (i): the correlation part}
\label{fr:kappa2}
"""+HDR+r"""\textbf{Start} from Step 2c and use $G=S-\tfrac i2\chi$:
\[
\kappa_2=\sum_{j,k}\Bigl[x_j^bx_k^a"""+SQ+r"""G_{jk}(\tau_1,\tau_2)-x_j^ax_k^a"""+TO+r"""G_{jk}(\tau_1,\tau_2)-x_j^bx_k^b"""+TO+r"""G_{kj}(\tau_2,\tau_1)\Bigr].
\]
\textbf{Correlation part} (replace $G\to S$):
\[
\kappa_2\big|_S=\sum_{j,k}\Bigl[x_j^bx_k^a"""+SQ+r"""S_{jk}(\tau_1,\tau_2)-x_j^ax_k^a"""+TO+r"""S_{jk}(\tau_1,\tau_2)-x_j^bx_k^b"""+TO+r"""S_{kj}(\tau_2,\tau_1)\Bigr].
\]
\textbf{Two facts}, both from the symmetry of $S$:
\begin{itemize}\setlength\itemsep{2pt}
\item $S_{kj}(\tau_2,\tau_1)=S_{jk}(\tau_1,\tau_2)$, so the last two terms have the same integrand.
\item As for the means (Step 2c), the time-ordered triangle gives half the square:
$\displaystyle\sum_{j,k}y_jy_k"""+TO+r"""S_{jk}(\tau_1,\tau_2)=\tfrac12\sum_{j,k}y_jy_k\,C_{jk}$.
\end{itemize}
\textbf{Result}, again a complete square:
\[
\kappa_2\big|_S=\sum_{j,k}C_{jk}\Bigl[x_j^bx_k^a-\tfrac12x_j^ax_k^a-\tfrac12x_j^bx_k^b\Bigr]=-\tfrac12\sum_{j,k\in\{1,N\}}\xi_j\,\xi_k\,C_{jk}.
\]
Real and negative semidefinite ($C\succeq0$): it can only \emph{shrink} $|\Gamma_{ab}|$.
\end{frame}

\begin{frame}{Step 2e: insert into $\kappa_2$ (ii): the response part}
\label{fr:kappa2b}
"""+HDR+r"""\textbf{Response part} (replace $G\to-\tfrac i2\chi$):
\[
\kappa_2\big|_\chi=-\tfrac i2\sum_{j,k}\Bigl[x_j^bx_k^a"""+SQ+r"""\chi_{jk}(\tau_1,\tau_2)-x_j^ax_k^a"""+TO+r"""\chi_{jk}(\tau_1,\tau_2)-x_j^bx_k^b"""+TO+r"""\chi_{kj}(\tau_2,\tau_1)\Bigr].
\]
\textbf{Two facts}, both from the antisymmetry of $\chi$:
\begin{itemize}\setlength\itemsep{2pt}
\item Full square $=$ triangle $\tau_2<\tau_1$ plus triangle $\tau_1<\tau_2$; on the second, $\chi_{jk}(\tau_1,\tau_2)=-\chi_{kj}(\tau_2,\tau_1)$:
$\displaystyle"""+SQ+r"""\chi_{jk}(\tau_1,\tau_2)=I_{jk}-I_{kj}$.
\item $\displaystyle"""+TO+r"""\chi_{kj}(\tau_2,\tau_1)=-I_{jk}$.
\end{itemize}
\textbf{Insert} both:
\[
\kappa_2\big|_\chi=\tfrac i2\sum_{j,k}\Bigl[-x_j^bx_k^a\bigl(I_{jk}-I_{kj}\bigr)+x_j^ax_k^a\,I_{jk}-x_j^bx_k^b\,I_{jk}\Bigr].
\]
\textbf{Relabel} $j\leftrightarrow k$ in the $I_{kj}$ piece, $\sum_{j,k}x_j^bx_k^aI_{kj}=\sum_{j,k}x_j^ax_k^bI_{jk}$, and factorize:
\[
\kappa_2\big|_\chi=\tfrac i2\sum_{j,k}I_{jk}\Bigl[x_j^ax_k^a-x_j^bx_k^b-x_j^bx_k^a+x_j^ax_k^b\Bigr]
=\tfrac i2\sum_{j,k}\bigl(x_j^a-x_j^b\bigr)\bigl(x_k^a+x_k^b\bigr)I_{jk}=\tfrac i2\sum_{j,k\in\{1,N\}}\xi_j\,\bar x_k\,I_{jk}.
\]
\textbf{Result} (real part: correlation, decay of $|\Gamma_{ab}|$; imaginary part: response, phases):
\[
\boxed{\kappa_2=-\tfrac12\sum_{j,k\in\{1,N\}}\xi_j\,\xi_k\,C_{jk}\;+\;\tfrac i2\sum_{j,k\in\{1,N\}}\xi_j\,\bar x_k\,I_{jk}}
\]
\end{frame}""")
open(p,'w',encoding='utf8').write(s)
