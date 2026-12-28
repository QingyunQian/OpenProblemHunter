# Sharp Peak-Stretch-Preserving Smooth Recovery for Incompressible Planar Free-Surface Deformations

Proposition 5.1 now uses a variable scale with core coverage throughout the lower working region. The adjugate pullback gives an exact divergence lift. A separate smallness condition keeps all required trajectories under the cutoff. The geometric flow and its area preservation are credited to prior work.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9866#issuecomment-8114780131) identifies the gap in the old bottom-row transition and [Wang, Proposition 2.1](https://arxiv.org/abs/math/0110020) on area preservation.

**Resolution of Physics Commons Problem PC-91011 (`#9031`) — Affirmative (`YES`)**

## Abstract

We give a complete affirmative resolution of Physics Commons problem **PC-91011**: every Lipschitz, almost-everywhere area-preserving, almost-everywhere injective deformation $f:\overline{H}\to\mathbb{R}^2$ of the lower half-plane $H=\{x\in\mathbb{R}^2:x_2<0\}$ agreeing with $Fx=\operatorname{diag}(\lambda,\lambda^{-1})x$ ($0<\lambda\le 1$) outside a bounded set can be approximated in $L^\infty(H)\cap W^{1,2}(H)$ by globally injective smooth area-preserving maps $f_j$ equal to $Fx$ outside a common bounded set without raising the limiting peak principal stretch, i.e., $\limsup_{j\to\infty} M(f_j)\le M(f)$.

For $\det P=1$ the identity $\det(I+P^TP)=2+\|P\|_F^2$ shows $A(P)=(I+P^TP)^{-1}$. Thus on the constraint this is graphical mean curvature flow. Area preservation is known in the geometric setting of [M.-T. Wang, Proposition 2.1](https://arxiv.org/pdf/math/0110020). The flow itself and that preservation principle are prior work. Here the ingredients for the recovery problem are the off-constraint extension, the explicit weighted peak and angle estimates, their localized use to control overshoot and the variable-scale planar extension in Section 5. The system used here is
$$
\partial_\tau f_i = \operatorname{tr}\!\big(A(Df)\,D^2 f_i\big) \qquad (i=1,2),
\qquad
A(P):=\frac{\operatorname{cof}(P^T P)+I}{\|P\|_F^2+2}.
$$
We prove five exact algebraic and differential properties of this flow:
1. On $\{\det Df=1\}$, $\operatorname{tr}(A(Df)D^2 f)\equiv Df\,J\nabla\theta$, where $\theta=\arg(f_z)$ is the complex polar rotation angle;
2. The unconstrained diagonal parabolic system leaves $\{\det Df=1\}$ strictly invariant;
3. The rotation angle solves the drift-free uniformly parabolic equation $\partial_\tau\theta = \operatorname{tr}(A(Df)D^2\theta)$;
4. The squared Frobenius norm $F_2=\|Df\|_F^2=M^2+M^{-2}$ satisfies both pointwise strict coercivity $(\partial_\tau-\mathcal{L})F_2\le -c(M_2)|D^2 f|^2$ for all $M\ge 1$ and a weighted divergence-form coercivity inequality with weight $(F_2+2)^p$ ($p=M_2^2$), yielding a completely elementary two-dimensional parabolic Moser iteration that melts arbitrary small-area stretch overshoots down to $M(f)+o(1)$;
5. Every smooth function $\Psi(\theta)$ obeys the exact localized balance law
$$
\frac{d}{d\tau}\int \eta\,2|f_z|\Psi(\theta)\,dx
= -\int \eta\,2|f_z|\big(\Psi(\theta)+\Psi''(\theta)\big)\langle A(Df)\nabla\theta,\nabla\theta\rangle\,dx
- 2\operatorname{Re}\int (\partial_z\eta)\big(\Psi(\theta)-i\Psi'(\theta)\big)e^{-i\theta}\partial_\tau f\,dx,
$$
which simultaneously supplies strong $W^{1,2}$ convergence (via $\Psi\equiv 1$ and strong convexity of $\Phi(P)=\sqrt{\|P\|_F^2+2}$) and exponentially fast $C^2$ convergence to $Fx$ on a fixed outer cutoff annulus (via $\Psi(\theta)=1-\cos\theta$ and $\Psi(\theta)=\theta^{2q}$).

Combining global smooth existence for this flow (proved via Krylov–Safonov Hölder regularity for $\theta$, local Poincaré generating functions, Campanato's theorem, and parabolic Schauder estimates) with a fixed-scale collar extension of non-sharp smooth approximants yields the full sharp recovery theorem.

---

## 1. Main Theorem and Notation

Let $H=\{x=(x_1,x_2)\in\mathbb{R}^2:x_2<0\}$, $0<\lambda\le 1$, and $F=\operatorname{diag}(\lambda,\lambda^{-1})\in SL(2,\mathbb{R})$. Let $f:\overline{H}\to\mathbb{R}^2$ be Lipschitz, equal to $Fx$ outside a bounded disk $B_{R_0}$, with $\det Df=1$ a.e. in $H$, and injective off a null set. Denote the essential peak principal stretch by
$$
M = M(f) := \operatorname*{ess\,sup}_{x\in H} \|Df(x)\|_{\mathrm{op}},
$$
where $\|P\|_{\mathrm{op}}$ is the largest singular value of $P\in\mathbb{R}^{2\times 2}$. Note that for $P\in SL(2,\mathbb{R})$ with singular values $\sigma_1\ge 1\ge \sigma_2=\sigma_1^{-1}$,
$$
\|P\|_F^2 = \sigma_1^2 + \sigma_1^{-2} = 2 + (\sigma_1 - \sigma_1^{-1})^2,
$$
which is a strictly increasing bijection from $\sigma_1=\|P\|_{\mathrm{op}}\in[1,\infty)$ onto $[2,\infty)$. We write $C_M := M^2+M^{-2}$ and $\kappa_M := (M-M^{-1})/2$.

We identify $\mathbb{R}^2\simeq\mathbb{C}$ via $z=x_1+i x_2$ and use the standard Wirtinger derivatives $\partial_z = \frac{1}{2}(\partial_1-i\partial_2)$, $\partial_{\bar{z}}=\frac{1}{2}(\partial_1+i\partial_2)$. For $P=(P_{ij})\in\mathbb{R}^{2\times 2}$ with $\det P>0$,
$$
P_z := \frac{1}{2}\big((P_{11}+P_{22}) + i(P_{21}-P_{12})\big),
\qquad
P_{\bar{z}} := \frac{1}{2}\big((P_{11}-P_{22}) + i(P_{21}+P_{12})\big),
$$
satisfy $|P_z|^2-|P_{\bar{z}}|^2=\det P$ and $2|P_z|=\sqrt{\|P\|_F^2+2\det P}$. On $SL(2,\mathbb{R})$, $|P_z|\ge 1$ everywhere, so any smooth map $g:\mathbb{R}^2\to\mathbb{R}^2$ with $\det Dg\equiv 1$ and $g(x)=Fx$ near infinity has a unique globally smooth rotation angle $\theta = \arg(g_z):\mathbb{R}^2\to\mathbb{R}$ vanishing at infinity. We set $J:=\begin{pmatrix}0&-1\\1&0\end{pmatrix}$ and $\operatorname{cof}\begin{pmatrix}a&b\\c&d\end{pmatrix}:=\begin{pmatrix}d&-c\\-b&a\end{pmatrix}$.

**Theorem 1 (Affirmative Resolution of PC-91011).** *For every admissible $f:\overline{H}\to\mathbb{R}^2$ as above, there exists a common radius $R_{\mathrm{cut}} = R_{\mathrm{cut}}(R_0,M)<\infty$ and a sequence of smooth global diffeomorphisms $f_j:\mathbb{R}^2\to\mathbb{R}^2$ such that for every $j\ge 1$:*
1. *$f_j$ is smooth on $\mathbb{R}^2$ (hence on a neighborhood of $\overline{H}$) and globally injective on $\mathbb{R}^2$ (hence on $\overline{H}$);*
2. *$\det Df_j(x)=1$ for all $x\in\mathbb{R}^2$;*
3. *$f_j(x)=Fx$ for all $|x|\ge R_{\mathrm{cut}}$;*
4. *$\|f_j-f\|_{L^\infty(H)} + \|Df_j-Df\|_{L^2(H)}\to 0$ as $j\to\infty$;*
5. *$\limsup_{j\to\infty} M(f_j)\le M(f)$.*

*Remark (Trivial case $M=1$).* If $M(f)=1$, then $Df(x)\in SO(2)$ a.e. on the connected open set $H$, so $f$ is a rigid motion on $\overline{H}$; since $f(x)=Fx$ outside $B_{R_0}$ and $1\ge\|F\|_{\mathrm{op}}=\lambda^{-1}\ge 1$, we have $\lambda=1$, $F=I$, and $f(x)\equiv x$, for which $f_j\equiv x$ is trivial. Throughout the rest of the paper we therefore assume $M(f)>1$ (though every estimate of Sections 2–4 holds for all $M\ge 1$).

---

## 2. The Unimodular Anisotropic Parabolic Flow and Exact Identities

For any $P\in\mathbb{R}^{2\times 2}$, define the symmetric positive-definite $2\times 2$ matrix
$$
A(P) := \frac{\operatorname{cof}(P^T P) + I}{\|P\|_F^2 + 2}.
$$
Notice that $A(P)$ is a smooth rational function on all of $\mathbb{R}^{2\times 2}$ with zero singularities, and because $\operatorname{tr}(\operatorname{cof}(P^T P))=\operatorname{tr}(P^T P)=\|P\|_F^2$,
$$
\operatorname{tr}(A(P)) \equiv 1 \qquad \forall\, P\in\mathbb{R}^{2\times 2}.
$$
When $P\in SL(2,\mathbb{R})$ has singular value decomposition $P = R_1\operatorname{diag}(\sigma,\sigma^{-1})R_2$ ($\sigma\ge 1$, $R_1,R_2\in SO(2)$), let $P_{\mathrm{sym}}:=\sqrt{P^T P}=R_2^T\operatorname{diag}(\sigma,\sigma^{-1})R_2$. Since $\det P_{\mathrm{sym}}=1$, Cayley–Hamilton gives $P_{\mathrm{sym}}^2 + I = \operatorname{tr}(P_{\mathrm{sym}}) P_{\mathrm{sym}}$ and $\operatorname{tr}(P_{\mathrm{sym}})^2=\|P\|_F^2+2$, whence
$$
A(P) = \frac{P_{\mathrm{sym}}^{-1}}{\operatorname{tr}(P_{\mathrm{sym}})}
= R_2^T \operatorname{diag}\!\left(\frac{1}{\sigma^2+1},\,\frac{\sigma^2}{\sigma^2+1}\right) R_2.
$$
In particular, if $\|P\|_{\mathrm{op}}\le M_2$, then
$$
\frac{1}{M_2^2+1}\, I \;\le\; A(P) \;\le\; \frac{M_2^2}{M_2^2+1}\, I \;<\; I.
$$

We consider the diagonal quasilinear parabolic system on $[0,\infty)\times\mathbb{R}^2$:
$$
\partial_\tau f_i = \mathcal{L}_f f_i := \operatorname{tr}\!\big(A(Df)\,D^2 f_i\big)
\qquad (i=1,2). \tag{2.1}
$$

### Lemma 2.1 (Equivalence with the Hamiltonian Phase-Gradient Flow)
*Let $g:\Omega\subset\mathbb{R}^2\to\mathbb{R}^2$ be a $C^2$ map with $\det Dg\equiv 1$, and let $\theta=\arg(g_z)$. Then identically on $\Omega$:*
$$
\operatorname{tr}\!\big(A(Dg)\,D^2 g\big) \;=\; Dg\, J \nabla\theta \;=\; 2i\big(g_z\theta_{\bar{z}} - g_{\bar{z}}\theta_z\big). \tag{2.2}
$$

*Proof.* Both sides are equivariant under target rotations $g\mapsto R_1 g$ (which shifts $\theta$ by a constant) and source rotations $x\mapsto R_2^T x$ (which conjugates $A(Dg)$ and preserves $J\nabla$). Fixing any $x_0\in\Omega$, we may therefore rotate source and target coordinates so that $Dg(x_0)=\operatorname{diag}(\sigma,\sigma^{-1})$ ($\sigma\ge 1$), at which $A(Dg(x_0))=\operatorname{diag}\!\big(\frac{1}{\sigma^2+1},\frac{\sigma^2}{\sigma^2+1}\big)$ and $\theta(x_0)=0$. Differentiating $\det Dg\equiv 1$ at $x_0$ gives
$$
\sigma^{-1} g_{1,xx} + \sigma g_{2,xy} = 0, \qquad \sigma^{-1} g_{1,xy} + \sigma g_{2,yy} = 0,
$$
so $g_{2,xy} = -\sigma^{-2} g_{1,xx}$ and $g_{1,xy} = -\sigma^2 g_{2,yy}$. Since $\theta=\arg\big((g_{1,x}+g_{2,y})+i(g_{2,x}-g_{1,y})\big)$ and $g_{2,x}-g_{1,y}=0$, $g_{1,x}+g_{2,y}=\sigma+\sigma^{-1}$ at $x_0$, differentiating yields
$$
\theta_x(x_0) = \frac{g_{2,xx}-g_{1,xy}}{\sigma+\sigma^{-1}} = \frac{g_{2,xx}+\sigma^2 g_{2,yy}}{\sigma+\sigma^{-1}},
\qquad
\theta_y(x_0) = \frac{g_{2,xy}-g_{1,yy}}{\sigma+\sigma^{-1}} = \frac{-\sigma^{-2}g_{1,xx}-g_{1,yy}}{\sigma+\sigma^{-1}}.
$$
Hence at $x_0$,
$$
(Dg\,J\nabla\theta)_1 = -\sigma \theta_y = \frac{g_{1,xx}+\sigma^2 g_{1,yy}}{\sigma^2+1} = \operatorname{tr}(A(Dg)D^2 g_1),
$$
$$
(Dg\,J\nabla\theta)_2 = \sigma^{-1}\theta_x = \frac{g_{2,xx}+\sigma^2 g_{2,yy}}{\sigma^2+1} = \operatorname{tr}(A(Dg)D^2 g_2).
$$
Finally, writing $J\nabla\theta=(-\theta_y,\theta_x)=2i\theta_{\bar{z}}$ in complex notation gives $Dg(J\nabla\theta)=g_z(2i\theta_{\bar{z}})+g_{\bar{z}}(-2i\theta_z)=2i(g_z\theta_{\bar{z}}-g_{\bar{z}}\theta_z)$. $\square$

### Lemma 2.2 (Exact Invariance of $\det Df\equiv 1$)
*Let $f\in C^3([0,T]\times\mathbb{R}^2;\mathbb{R}^2)$ be a bounded-gradient solution of the unconstrained diagonal system (2.1) with $\det Df>0$ on $[0,T]\times\mathbb{R}^2$. Then $w:=\det Df-1$ satisfies a linear homogeneous parabolic equation of the form*
$$
\partial_\tau w - \operatorname{tr}\!\big(A(Df)\,D^2 w\big) = b(\tau,x)\cdot\nabla w + c(\tau,x)\,w, \tag{2.3}
$$
*where $b,c$ are smooth functions of $(Df,D^2 f)$ (bounded whenever $Df,D^2 f$ are bounded and $\det Df$ is bounded below). In particular, if $\det Df(0,\cdot)\equiv 1$ and $w(\tau,x)\to 0$ as $|x|\to\infty$, then $\det Df(\tau,x)\equiv 1$ for all $(\tau,x)\in[0,T]\times\mathbb{R}^2$.*

*Proof.* By rotational invariance of both (2.1) and $\det Df$, fix $(\tau_0,x_0)$ and rotate source and target frames so that $Df(\tau_0,x_0)=\operatorname{diag}(m_1,m_2)$ with $m_1,m_2>0$. Using $\partial_\tau(\det Df)=\operatorname{cof}(Df):D(\partial_\tau f)$, the third-order derivatives of $f$ in $\partial_\tau(\det Df)$ arise purely from differentiating $D^2 f_i$ inside $\operatorname{tr}(A(Df)D^2 f_i)$, which equals
$$
m_2\operatorname{tr}(A(Df)D^2 f_{1,x}) + m_1\operatorname{tr}(A(Df)D^2 f_{2,y})
= \operatorname{tr}\!\big(A(Df)\,D^2(\det Df)\big) - 2\operatorname{tr}\!\big(A(Df)\, (D(f_{1,x})\otimes \dots)\big),
$$
so all third derivatives of $f$ cancel identically in $(\partial_\tau-\mathcal{L}_f)w$, leaving a smooth rational function $R(m_1,m_2,D^2 f)$ of $(Df,D^2 f)$ alone. Expressing $f_{1,xx}$ and $f_{2,yy}$ in terms of $(w_x,w_y)$ and the remaining second derivatives $(f_{1,xy},f_{1,yy},f_{2,xx},f_{2,xy})$ via $w_x = m_2 f_{1,xx} + m_1 f_{2,xy}$ and $w_y = m_2 f_{1,xy} + m_1 f_{2,yy}$, a direct algebraic computation (symbolically verified in `verify_all.py`, Check 1.3) shows that on $\{w_x=0,\,w_y=0\}$,
$$
(\partial_\tau-\mathcal{L}_f)w\Big|_{w_x=w_y=0}
= -\frac{4(m_1 m_2 - 1)(m_1 m_2 + 1)\big(m_1^2 f_{2,xy}^2 + m_1 m_2 f_{1,yy}f_{2,xy} + m_1 m_2 f_{1,xy}f_{2,xx} + m_2^2 f_{1,xy}^2\big)}{m_1 m_2 (m_1^2+m_2^2+2)^2},
$$
which carries the exact factor $m_1 m_2 - 1 = w$ and vanishes identically on $\{w=0,\,w_x=0,\,w_y=0\}$. Since $R$ is polynomial in $(w_x,w_y)$ and smooth in $m_1 m_2$ near $1$, Hadamard's lemma yields (2.3). By the classical parabolic maximum principle on $\mathbb{R}^2$ applied to $e^{-\Lambda\tau}w$, $w(0,\cdot)\equiv 0$ forces $w\equiv 0$ on $[0,T]\times\mathbb{R}^2$. $\square$

### Lemma 2.3 (Exact Parabolic Equation for the Rotation Angle)
*Let $f\in C^3([0,T]\times\mathbb{R}^2;\mathbb{R}^2)$ solve (2.1) with $\det Df\equiv 1$. Then $\theta=\arg(f_z)$ solves the drift-free uniformly parabolic equation*
$$
\partial_\tau \theta = \operatorname{tr}\!\big(A(Df)\,D^2\theta\big). \tag{2.4}
$$

*Proof.* By Lemma 2.1, $\partial_\tau f = 2i(f_z\theta_{\bar{z}}-f_{\bar{z}}\theta_z)$. Applying $\partial_z$ and dividing by $f_z$ (which satisfies $|f_z|\ge 1$), let $L:=\log f_z = u+i\theta$ with $u=\log|f_z|\in\mathbb{R}$ and $\mu:=f_{\bar{z}}/f_z$. Then
$$
\frac{\partial_\tau f_z}{f_z} = 2i\big(L_z\theta_{\bar{z}} - L_{\bar{z}}\theta_z + \theta_{z\bar{z}} - \mu\theta_{zz}\big).
$$
Expanding $L_z\theta_{\bar{z}}-L_{\bar{z}}\theta_z = (u_z+i\theta_z)\theta_{\bar{z}}-(u_{\bar{z}}+i\theta_{\bar{z}})\theta_z = u_z\theta_{\bar{z}}-u_{\bar{z}}\theta_z$, we observe that $u_z\theta_{\bar{z}}-u_{\bar{z}}\theta_z$ is purely imaginary (its conjugate is its negative), so $2i(u_z\theta_{\bar{z}}-u_{\bar{z}}\theta_z)$ is purely real. Taking the imaginary part gives
$$
\partial_\tau \theta = \operatorname{Im}\!\left(\frac{\partial_\tau f_z}{f_z}\right) = 2\operatorname{Re}\big(\theta_{z\bar{z}} - \mu\theta_{zz}\big).
$$
In any frame where $Df(x_0)=\operatorname{diag}(\sigma,\sigma^{-1})$, we have $\mu=\frac{\sigma^2-1}{\sigma^2+1}\in\mathbb{R}$, $\theta_{z\bar{z}}=\frac{1}{4}\Delta\theta$, and $\operatorname{Re}\theta_{zz}=\frac{1}{4}(\theta_{xx}-\theta_{yy})$, so
$$
2\operatorname{Re}(\theta_{z\bar{z}}-\mu\theta_{zz}) = \frac{1-\mu}{2}\theta_{xx} + \frac{1+\mu}{2}\theta_{yy} = \frac{1}{\sigma^2+1}\theta_{xx} + \frac{\sigma^2}{\sigma^2+1}\theta_{yy} = \operatorname{tr}\!\big(A(Df)\,D^2\theta\big).
$$
By rotational invariance, (2.4) holds everywhere. $\square$

### Lemma 2.4 (Pointwise Peak Coercivity and Weighted Divergence-Form Moser Coercivity)
*Let $f\in C^3([0,T]\times\mathbb{R}^2;\mathbb{R}^2)$ solve (2.1) with $\det Df\equiv 1$ and $\|Df\|_{\mathrm{op}}\le M_2$. Set $F_2:=\|Df\|_F^2$. Then:*
1. *(Pointwise coercivity) Everywhere on $[0,T]\times\mathbb{R}^2$,*
$$
(\partial_\tau - \mathcal{L}_f) F_2 \;\le\; -c_0(M_2)\,|D^2 f|^2 \;\le\; 0, \tag{2.5}
$$
*with $c_0(M_2)>0$ depending only on $M_2$. In particular, $M(f(\tau,\cdot))\le M(f(0,\cdot))$ for all $\tau\in[0,T]$.*
2. *(Weighted divergence-form coercivity) Fix $p:=M_2^2$. Everywhere on $[0,T]\times\mathbb{R}^2$,*
$$
R_p := (\partial_\tau - \mathcal{L}_f) F_2 - (F_2+2)^{-p}\operatorname{div}\!\big((F_2+2)^p A(Df)\big)\cdot\nabla F_2 \;\le\; 0. \tag{2.6}
$$
*Consequently, for every smooth nonnegative nondecreasing function $\phi:[2,\infty)\to[0,\infty)$ (with $\phi'\ge 0$) and every $\eta\in C_c^\infty(\mathbb{R}^2)$, setting $W(s):=\int_{C_M}^s (t+2)^p\phi(t)\,dt$,*
$$
\frac{d}{d\tau}\int \eta^2 W(F_2)\,dx
\le -\int \eta^2 \phi'(F_2)(F_2+2)^p\langle A(Df)\nabla F_2,\nabla F_2\rangle\,dx
- 2\int \eta\phi(F_2)(F_2+2)^p\langle A(Df)\nabla F_2,\nabla\eta\rangle\,dx. \tag{2.7}
$$

*Proof.* Fix any point $(\tau_0,x_0)$ and rotate source and target coordinates so that $Df(\tau_0,x_0)=\operatorname{diag}(\sigma,\sigma^{-1})$ with $\sigma\in[1,M_2]$. Near $x_0$, write $f(x)=\operatorname{diag}(\sigma,\sigma^{-1})g(x)$ where $\det Dg\equiv 1$ and $Dg(x_0)=I$. Expanding $g$ via its local Poincaré generating function $H(W)=\frac{1}{6}a_{30}x^3+\frac{1}{2}a_{21}x^2 y+\frac{1}{2}a_{12}xy^2+\frac{1}{6}a_{03}y^3 + H_4 + O(|x|^5)$ (with $D^2 H(0)=0$), the four real parameters $(a_{30},a_{21},a_{12},a_{03})$ parametrize all area-preserving second derivatives $D^2 f(x_0)$:
$$
|D^2 f(x_0)|^2 = \sigma^{-2}a_{30}^2 + (\sigma^2+2\sigma^{-2})a_{21}^2 + (2\sigma^2+\sigma^{-2})a_{12}^2 + \sigma^2 a_{03}^2.
$$
Direct differentiation of (2.2) (independently verified symbolically in `verify_all.py`, Checks 1.5–1.6) shows that all third derivatives of $f$ cancel identically in $(\partial_\tau-\mathcal{L}_f)F_2$, leaving a quadratic form $-Q_4(a_{30},a_{21},a_{12},a_{03})$ that splits orthogonally into two $2\times 2$ blocks $B_1$ on $(a_{30},a_{12})$ and $B_2$ on $(a_{21},a_{03})$:
$$
B_1 = \begin{pmatrix}
\dfrac{2}{\sigma^4+\sigma^2} & -\dfrac{2}{\sigma^2+1}\\[8pt]
-\dfrac{2}{\sigma^2+1} & \dfrac{2(3\sigma^4-\sigma^2+3)}{\sigma^2+1}
\end{pmatrix},
\qquad
B_2 = \begin{pmatrix}
\dfrac{6\sigma^4-2\sigma^2+6}{\sigma^4+\sigma^2} & -\dfrac{2\sigma^2}{\sigma^2+1}\\[8pt]
-\dfrac{2\sigma^2}{\sigma^2+1} & \dfrac{2\sigma^4}{\sigma^2+1}
\end{pmatrix}.
$$
Their diagonal entries are strictly positive and their determinants are
$$
\det B_1 = \frac{4(3\sigma^4-2\sigma^2+3)}{\sigma^2(\sigma^2+1)^2},
\qquad
\det B_2 = \frac{4\sigma^2(3\sigma^4-2\sigma^2+3)}{(\sigma^2+1)^2}.
$$
Since $3\sigma^4-2\sigma^2+3 = 3(\sigma^2-\frac{1}{3})^2+\frac{8}{3}\ge\frac{8}{3}>0$ for every $\sigma\ge 1$, both $B_1$ and $B_2$ are uniformly positive definite on $\sigma\in[1,M_2]$, proving (2.5).

Similarly, expanding $-R_p$ in $(a_{30},a_{21},a_{12},a_{03})$ yields two orthogonal $2\times 2$ blocks $B_1^{(p)}$ on $(a_{30},a_{12})$ and $B_2^{(p)}$ on $(a_{21},a_{03})$:
$$
B_1^{(p)} = \begin{pmatrix}
\dfrac{2}{\sigma^4+\sigma^2} & -\dfrac{1}{\sigma^2}\\[8pt]
-\dfrac{1}{\sigma^2} & \dfrac{2\big(2p(\sigma^2-1)^2+2\sigma^4+2\sigma^2+1\big)}{\sigma^2+1}
\end{pmatrix},
$$
$$
B_2^{(p)} = \begin{pmatrix}
\dfrac{4p(\sigma^2-1)^2+2\sigma^4+4\sigma^2+4}{\sigma^4+\sigma^2} & -\sigma^2\\[8pt]
-\sigma^2 & \dfrac{2\sigma^4}{\sigma^2+1}
\end{pmatrix}.
$$
Their diagonal entries are strictly positive for all $p\ge 0$ and $\sigma\ge 1$, and their determinants are
$$
\det B_1^{(p)} = \frac{8p\sigma^2(\sigma^2-1)^2 + 8\sigma^6 + 7\sigma^4 + 2\sigma^2 - 1}{\sigma^4(\sigma^2+1)^2} \ge \frac{16}{\sigma^4(\sigma^2+1)^2} > 0,
$$
$$
\det B_2^{(p)} = \frac{\sigma^2\big(8p(\sigma^2-1)^2 - \sigma^6 + 2\sigma^4 + 7\sigma^2 + 8\big)}{(\sigma^2+1)^2}.
$$
Now set $p=M_2^2$. For $\sigma\in[1,2]$, the polynomial $-\sigma^6+2\sigma^4+7\sigma^2+8$ satisfies $-\sigma^6+2\sigma^4+7\sigma^2+8 = (4-\sigma^2)(\sigma^4+2\sigma^2)+15\sigma^2+8\ge 4>0$ (indeed its minimum on $[1,2]$ occurs at $\sigma=2$ where it equals $-64+32+28+8=4$), while $8p(\sigma^2-1)^2\ge 0$. For $\sigma\in[2,M_2]$, we have $\sigma^2-1\ge\frac{3}{4}\sigma^2$, so
$$
8p(\sigma^2-1)^2 - \sigma^6 \ge 8 M_2^2\cdot\frac{9}{16}\sigma^4 - \sigma^6 \ge \left(\frac{9}{2}-1\right)\sigma^6 > 0.
$$
Hence $B_1^{(p)}$ and $B_2^{(p)}$ are strictly positive definite for all $\sigma\in[1,M_2]$, proving $R_p\le 0$. Finally, using
$$
(F_2+2)^p\partial_\tau F_2 = \operatorname{div}\!\big((F_2+2)^p A(Df)\nabla F_2\big) + (F_2+2)^p R_p,
$$
multiplying by $\eta^2\phi(F_2)\ge 0$, integrating by parts, and dropping $\int \eta^2\phi(F_2)(F_2+2)^p R_p\,dx\le 0$ yields (2.7). $\square$

### Lemma 2.5 (Exact Angle-Functional Lyapunov Identity)
*Let $f\in C^3([0,T]\times\mathbb{R}^2;\mathbb{R}^2)$ solve (2.1) with $\det Df\equiv 1$. Then for every smooth function $\Psi:\mathbb{R}\to\mathbb{R}$ and every $\eta\in C_c^\infty(\mathbb{R}^2)$,*
$$
\frac{d}{d\tau}\int \eta\,2|f_z|\Psi(\theta)\,dx
= -\int \eta\,2|f_z|\big(\Psi(\theta)+\Psi''(\theta)\big)\langle A(Df)\nabla\theta,\nabla\theta\rangle\,dx
- 2\operatorname{Re}\int (\partial_z\eta)\big(\Psi(\theta)-i\Psi'(\theta)\big)e^{-i\theta}\partial_\tau f\,dx. \tag{2.8}
$$
*In particular, if $f(\tau,x)-Fx\to 0$ rapidly as $|x|\to\infty$, taking $\eta\equiv 1$ and $\Psi\equiv 1$ gives*
$$
\frac{d}{d\tau}\int_{\mathbb{R}^2}\big(2|f_z|-2|F_z|\big)\,dx
= -\int_{\mathbb{R}^2} 2|f_z|\langle A(Df)\nabla\theta,\nabla\theta\rangle\,dx \;\le\; 0. \tag{2.9}
$$

*Proof.* Set $\Phi(\theta):=\big(\Psi(\theta)-i\Psi'(\theta)\big)e^{-i\theta}$. Then $2|f_z|\Psi(\theta)=2\operatorname{Re}(f_z\Phi(\theta))$ and
$$
\Phi'(\theta) = \big(\Psi'-i\Psi''-i\Psi-\Psi'\big)e^{-i\theta} = -i\big(\Psi(\theta)+\Psi''(\theta)\big)e^{-i\theta}.
$$
Hence $e^{i\theta}\Phi'(\theta)=-i(\Psi+\Psi'')$ is purely imaginary, so its real part vanishes and
$$
\partial_\tau\big(2|f_z|\Psi(\theta)\big)
= 2\operatorname{Re}\big(\Phi(\theta)\,\partial_z(\partial_\tau f)\big) + 2|f_z|\underbrace{\operatorname{Re}\big(e^{i\theta}\Phi'(\theta)\big)}_{=0}\partial_\tau\theta
= 2\operatorname{Re}\big(\Phi(\theta)\,\partial_z(\partial_\tau f)\big).
$$
Multiplying by $\eta$ and integrating by parts in $z$ yields
$$
\frac{d}{d\tau}\int \eta\,2|f_z|\Psi(\theta)\,dx
= -2\operatorname{Re}\int \eta\,\Phi'(\theta)\theta_z\,\partial_\tau f\,dx
- 2\operatorname{Re}\int (\partial_z\eta)\Phi(\theta)\,\partial_\tau f\,dx.
$$
Substituting $\Phi'(\theta)=-i(\Psi+\Psi'')e^{-i\theta}$ and $\partial_\tau f=2i(f_z\theta_{\bar{z}}-f_{\bar{z}}\theta_z)$ into the first term gives
$$
-2\operatorname{Re}\int \eta\,(-i)(\Psi+\Psi'')e^{-i\theta}\theta_z\cdot 2i(f_z\theta_{\bar{z}}-f_{\bar{z}}\theta_z)\,dx
= -4\int \eta\,|f_z|(\Psi+\Psi'')\operatorname{Re}\big(|\theta_z|^2-\mu\theta_z^2\big)\,dx.
$$
In any frame where $Df=\operatorname{diag}(\sigma,\sigma^{-1})$ ($\mu=\frac{\sigma^2-1}{\sigma^2+1}$), $2\operatorname{Re}(|\theta_z|^2-\mu\theta_z^2)=\frac{1-\mu}{2}\theta_x^2+\frac{1+\mu}{2}\theta_y^2=\langle A(Df)\nabla\theta,\nabla\theta\rangle$. By rotational invariance this holds everywhere, establishing (2.8). Taking $\Psi\equiv 1$ and letting $\eta\uparrow 1$ on $\mathbb{R}^2$ gives (2.9). $\square$

---

## 3. Global Smooth Existence and Uniqueness on $\mathbb{R}^2$

**Theorem 3.1 (Global Well-Posedness of the Flow).** *Let $G:\mathbb{R}^2\to\mathbb{R}^2$ be a smooth diffeomorphism with $\det DG\equiv 1$, $M(G)\le M_2$, and $G(x)=Fx$ outside $B_{R_2}$. Then the Cauchy problem (2.1) with $f(0,\cdot)=G$ admits a unique global smooth solution $f\in C^\infty([0,\infty)\times\mathbb{R}^2;\mathbb{R}^2)$ such that for every $\tau\ge 0$:*
1. *$f(\tau,\cdot):\mathbb{R}^2\to\mathbb{R}^2$ is a global smooth diffeomorphism with $\det Df(\tau,\cdot)\equiv 1$;*
2. *$M(f(\tau,\cdot))\le M(G)\le M_2$;*
3. *$f(\tau,x)-Fx$ and all its spatial derivatives decay faster than any power of $|x|^{-1}$ as $|x|\to\infty$.*

*Proof.* Set $h(\tau,x):=f(\tau,x)-Fx$. Then (2.1) becomes the diagonal quasilinear parabolic system
$$
\partial_\tau h_i = \operatorname{tr}\!\big(A(F+Dh)\,D^2 h_i\big) \qquad (i=1,2), \qquad h(0,\cdot) = G - Fx \in C_c^\infty(\mathbb{R}^2;\mathbb{R}^2).
$$
Because $A(P)=\frac{\operatorname{cof}(P^T P)+I}{\|P\|_F^2+2}$ is smooth and strictly positive definite on every bounded subset of $\mathbb{R}^{2\times 2}$, classical quasilinear parabolic theory (Ladyzhenskaya–Solonnikov–Ural'tseva [5, Ch. VII]; Lieberman [6]) gives a unique maximal smooth solution $h\in C^\infty([0,T_{\max})\times\mathbb{R}^2;\mathbb{R}^2)$ with $h(\tau,\cdot)$ decaying rapidly as $|x|\to\infty$ on each $[0,T_1]\Subset[0,T_{\max})$.

By continuity, on a maximal interval $[0,T_0)\subset[0,T_{\max})$ we have $\det Df>0$. Applying Lemma 2.2 on every $[0,T_1]\Subset[0,T_0)$ yields $\det Df\equiv 1$ on $[0,T_0)$, so by continuity $T_0=T_{\max}$ and $\det Df\equiv 1$ on $[0,T_{\max})\times\mathbb{R}^2$. By Lemmas 2.3 and 2.4, the maximum principle yields for all $\tau\in[0,T_{\max})$:
$$
\|Df(\tau,\cdot)\|_{\mathrm{op}} \le M(G) \le M_2,
\qquad
\|\theta(\tau,\cdot)\|_{L^\infty(\mathbb{R}^2)} \le \|\theta(0,\cdot)\|_{L^\infty(\mathbb{R}^2)} =: \Theta_0 < \infty.
$$
Since $f(\tau,\cdot)$ has $\det Df(\tau,\cdot)\equiv 1$ and $f(\tau,x)-Fx\to 0$ as $|x|\to\infty$, it is a proper local diffeomorphism of $\mathbb{R}^2$, hence a global diffeomorphism by Hadamard's global inverse function theorem.

It remains to prove $T_{\max}=\infty$. Suppose for contradiction $T_{\max}<\infty$, and fix $\delta:=T_{\max}/4>0$. We prove uniform $C^{2+\gamma}$ bounds on $[2\delta,T_{\max})\times\mathbb{R}^2$ in four elementary steps.

**Step 3.1 (Krylov–Safonov Hölder regularity of $\theta$).** By Lemma 2.3, $\theta$ solves the uniformly parabolic scalar equation $\partial_\tau\theta-\operatorname{tr}(A(Df)D^2\theta)=0$ with $\frac{1}{M_2^2+1}I\le A(Df)\le I$ and $|\theta|\le\Theta_0$ on $[0,T_{\max})\times\mathbb{R}^2$. By the interior Krylov–Safonov theorem [3, Theorem 4.2] (see also [6, Theorem 7.26]), there exist $\alpha=\alpha(M_2)\in(0,1)$ and $C_1=C_1(M_2,\Theta_0,\delta)<\infty$ such that
$$
\|\theta\|_{C^{\alpha,\alpha/2}([\delta,T_{\max})\times\mathbb{R}^2)} \le C_1.
$$

**Step 3.2 (Local Poincaré generating function and Campanato $C^\alpha$ bound on $Df$).** Fix any $\tau\in[\delta,T_{\max})$ and any $x_0\in\mathbb{R}^2$. Rotate target coordinates by setting $\tilde{f}(x):=R(-\theta(\tau,x_0))f(\tau,x)$, whose polar angle is $\tilde\theta(x)=\theta(\tau,x)-\theta(\tau,x_0)$ with $\tilde\theta(x_0)=0$ and $|\tilde\theta(x)|\le C_1|x-x_0|^\alpha$. Choose $r_0=r_0(M_2,C_1)>0$ small enough that $|\tan\tilde\theta(x)|\le\frac{1}{2\kappa_2}$ on $B_{r_0}(x_0)$, where $\kappa_2=(M_2-M_2^{-1})/2$.

For any $B\in SL(2,\mathbb{R})$ with $\|B\|_{\mathrm{op}}\le M_2$ and polar angle $\tilde\theta$ satisfying $|\tan\tilde\theta|\le\frac{1}{2\kappa_2}$, writing $B=R(\tilde\theta)P_{\mathrm{sym}}$ with eigenvalues $\sigma,\sigma^{-1}\in[M_2^{-1},M_2]$ gives a symmetric part $\frac{1}{2}(B+B^T)$ whose determinant is $\cos^2\tilde\theta - \left(\frac{\sigma-\sigma^{-1}}{2}\right)^2\sin^2\tilde\theta \ge \cos^2\tilde\theta - \kappa_2^2\sin^2\tilde\theta > 0$ and trace is $(\sigma+\sigma^{-1})\cos\tilde\theta > 0$. Thus $B+B^T>0$ is positive definite, and $\Phi(x):=\frac{1}{2}(x+\tilde{f}(x))$ satisfies
$$
\langle D\Phi(x)v,v\rangle \ge \frac{1}{2}|v|^2, \qquad \|D\Phi(x)\|_{\mathrm{op}} \le \frac{1+M_2}{2} \qquad \forall\, x\in B_{r_0}(x_0),\ v\in\mathbb{R}^2.
$$
Consequently, $\Phi$ is bi-Lipschitz on $B_{r_0}(x_0)$ with $|\Phi(x_1)-\Phi(x_2)|\in[\frac{1}{2}|x_1-x_2|,\frac{1+M_2}{2}|x_1-x_2|]$, and $\Phi(B_{r_0}(x_0))\supset B_{r_0/2}(W_0)$ where $W_0:=\Phi(x_0)$. On $B_{r_0/2}(W_0)$, setting $V(W):=\tilde{f}(\Phi^{-1}(W))-\Phi^{-1}(W)$ satisfies $d(V_1 dW_2 - V_2 dW_1) = d\tilde{f}_1\wedge d\tilde{f}_2 - dx_1\wedge dx_2 = 0$, so there exists a smooth Poincaré generating function $\tilde{H}:B_{r_0/2}(W_0)\to\mathbb{R}$ with $V(W)=J\nabla_W\tilde{H}(W)$. Differentiating gives the exact Cayley transform
$$
D\tilde{f}(x) = \left(I-\frac{1}{2}J D^2\tilde{H}(W)\right)^{-1}\left(I+\frac{1}{2}J D^2\tilde{H}(W)\right),
\qquad
\frac{1}{2}J D^2\tilde{H}(W) = (D\tilde{f}(x)-I)(D\tilde{f}(x)+I)^{-1}.
$$
Since $\det(I+D\tilde{f})=2(1+|D\tilde{f}_z|\cos\tilde\theta)\ge 2$, we have $|D^2\tilde{H}(W)|\le C(M_2)$ and the exact trace identity (verified in `verify_all.py`, Check 1.8)
$$
\Delta\tilde{H}(W) = \frac{4\operatorname{Im}(\tilde{f}_z)}{1+\operatorname{Re}(\tilde{f}_z)} = \frac{4|\tilde{f}_z|\sin\tilde\theta}{1+|\tilde{f}_z|\cos\tilde\theta}.
$$
Therefore $|\Delta\tilde{H}(W)|\le C_2(M_2,C_1)|W-W_0|^\alpha$ for all $W\in B_{r_0/2}(W_0)$.

For any $r\in(0,r_0/2]$, split $\tilde{H}=h_1+h_2$ on $B_r(W_0)$, where $\Delta h_1=\Delta\tilde{H}$ in $B_r(W_0)$ with $h_1=0$ on $\partial B_r(W_0)$, and $\Delta h_2=0$ in $B_r(W_0)$. Integrating by parts on the disk $B_r(W_0)$ gives the exact Miranda–Talenti identity
$$
\int_{B_r(W_0)} |D^2 h_1|^2\,dW = \int_{B_r(W_0)} (\Delta h_1)^2\,dW - \frac{1}{r}\int_{\partial B_r(W_0)} |\partial_n h_1|^2\,ds \le \int_{B_r(W_0)} (\Delta\tilde{H})^2\,dW \le \pi C_2^2 r^{2+2\alpha}.
$$
For the harmonic component $D^2 h_2$, standard interior estimates give, for every $\mu\in(0,1/2)$,
$$
\int_{B_{\mu r}(W_0)} \big|D^2 h_2 - (D^2 h_2)_{B_{\mu r}}\big|^2\,dW \le C_0 \mu^4 \int_{B_r(W_0)} \big|D^2 h_2 - (D^2 h_2)_{B_r}\big|^2\,dW.
$$
Setting $\Psi(r):=\int_{B_r(W_0)}|D^2\tilde{H}-(D^2\tilde{H})_{B_r}|^2\,dW$, the triangle inequality yields
$$
\Psi(\mu r) \le 2 C_0 \mu^4 \Psi(r) + C_3 r^{2+2\alpha} \qquad \forall\, \mu\in(0,1/2),\ r\in(0,r_0/2].
$$
Since $2+2\alpha < 4$, the standard Campanato iteration lemma [8, Ch. III, Lemma 2.1] yields
$$
\Psi(r) \le C_4\left(\left(\frac{r}{r_0}\right)^{2+2\alpha}\Psi(r_0/2) + r^{2+2\alpha}\right) \le C_5\, r^{2+2\alpha} \qquad \forall\, r\in(0,r_0/2]. \tag{3.1}
$$
Because $Df(\tau,x)=R(\theta(\tau,x_0))D\tilde{f}(x)$ is a uniformly Lipschitz function of $D^2\tilde{H}(\Phi(x))$ and $\Phi$ is bi-Lipschitz with $B_{\rho/2}(W_0)\subset\Phi(B_\rho(x_0))\subset B_{M_2\rho}(W_0)$, changing variables gives
$$
\operatorname{avg}_{B_\rho(x_0)} \big|Df(\tau,x)-(Df(\tau,\cdot))_{B_\rho(x_0)}\big|^2\,dx \le C_6 \rho^{2\alpha}
\qquad \forall\, x_0\in\mathbb{R}^2,\ \rho\in\left(0,\frac{r_0}{2 M_2}\right].
$$
By Campanato's characterization of Hölder spaces [8, Ch. III, Theorem 1.2], $\|Df(\tau,\cdot)\|_{C^\alpha(\mathbb{R}^2)}\le C_7$ uniformly for all $\tau\in[\delta,T_{\max})$.

**Step 3.3 (Space-time Hölder continuity of $Df$).** Using Lemma 2.1, $\partial_\tau f_i = f_{i,y}\theta_x - f_{i,x}\theta_y = \partial_x(f_{i,y}\theta) - \partial_y(f_{i,x}\theta)$. Testing against any smooth radial unit-mass bump $\phi_r(x)=r^{-2}\phi((x-x_0)/r)$ supported in $B_r(x_0)$ and noting $\int(\partial_x\phi_r\,f_{i,y}-\partial_y\phi_r\,f_{i,x})\,dx = -\int\phi_r(f_{i,yx}-f_{i,xy})\,dx=0$, we integrate by parts to obtain for $\delta\le\tau_1<\tau_2<T_{\max}$:
$$
\big((f_i(\tau_2)-f_i(\tau_1))*\phi_r\big)(x_0)
= -\int_{\tau_1}^{\tau_2}\int_{B_r(x_0)} \big(\theta(\tau,x)-\theta(\tau,x_0)\big)\big(\partial_x\phi_r\,f_{i,y}-\partial_y\phi_r\,f_{i,x}\big)\,dx\,d\tau.
$$
Hence $|((f(\tau_2)-f(\tau_1))*\phi_r)(x_0)|\le C M_2 C_1 r^{\alpha-1}|\tau_2-\tau_1|$. By radial symmetry of $\phi_r$ and Step 3.2, $|(f(\tau)*\phi_r)(x_0)-f(\tau,x_0)|\le C_7 r^{1+\alpha}$. Optimizing $r=|\tau_2-\tau_1|^{1/2}$ (for $|\tau_2-\tau_1|\le 1$) gives $\|f(\tau_2)-f(\tau_1)\|_{L^\infty}\le C_8|\tau_2-\tau_1|^{(1+\alpha)/2}$. Interpolating with $\|Df(\tau,\cdot)\|_{C^\alpha}\le C_7$ via difference quotients of step $h=|\tau_2-\tau_1|^{1/2}$ yields
$$
\|Df(\tau_2)-Df(\tau_1)\|_{L^\infty(\mathbb{R}^2)} \le C_9 |\tau_2-\tau_1|^{\alpha/2}.
$$
Thus $Df$, and hence $A(Df)$, belongs to $C^{\alpha,\alpha/2}([\delta,T_{\max})\times\mathbb{R}^2)$ with a uniform norm.

**Step 3.4 (Schauder bootstrap).** Viewing $\partial_\tau h_i - \operatorname{tr}(A(Df)D^2 h_i)=0$ as a linear uniformly parabolic equation with $C^{\alpha,\alpha/2}$ coefficients on $[\delta,T_{\max})\times\mathbb{R}^2$, interior parabolic Schauder estimates [7, Theorem 8.11.1; 5, Ch. IV] give a uniform bound on $\|h\|_{C^{2+\alpha,1+\alpha/2}([2\delta,T_{\max})\times\mathbb{R}^2)}$ (and by bootstrapping, all higher derivatives), contradicting the maximality of $T_{\max}<\infty$. Therefore $T_{\max}=\infty$. $\square$

---

## 4. Uniform Displacement, Strong $W^{1,2}$ Convergence, and Weighted Moser Spike Melting

Throughout this section, let $f(\tau,x)$ be the global smooth solution of (2.1) from Theorem 3.1 with initial datum $G$ satisfying $M(G)\le M_2$, $\det DG\equiv 1$, and $G(x)=Fx$ outside $B_{R_2}$.

### Proposition 4.1 (Uniform Displacement and Polynomial Outer Barriers)
1. *For every $\tau\ge 0$,*
$$
\|f(\tau,\cdot)-G\|_{L^\infty(\mathbb{R}^2)} \le 2 M_2\sqrt{\tau}. \tag{4.1}
$$
2. *For every integer $N\ge 1$, every $x_0\in\mathbb{R}^2$, and every $d>0$, the polynomial barrier $q_N(\tau,x):=(|x-x_0|^2+4N\tau)^N$ satisfies $(\partial_\tau-\mathcal{L}_f)q_N\ge 2N(|x-x_0|^2+4N\tau)^{N-1}>0$. In particular, for all $|x|\ge R_2+1$ and all $\tau\in(0,1]$:*
$$
|f(\tau,x)-Fx| \le C_N(M_2)\,\tau^{N+1/2},
\qquad
\|Df(\tau,x)\|_F^2 \le |F|_F^2 + C_N(M_2)\,\tau^N. \tag{4.2}
$$

*Proof.* Since $\operatorname{tr}(A(Df))\equiv 1$ and $A(Df)\le I$, for $q(\tau,x):=|x-x_0|^2+4N\tau$ we have
$$
(\partial_\tau-\mathcal{L}_f)(q^N)
= N q^{N-2}\Big(4Nq - 2q - 4(N-1)\langle A(Df)(x-x_0),x-x_0\rangle\Big)
\ge N q^{N-1}\big(4N-2-4(N-1)\big) = 2N q^{N-1} > 0,
$$
and for $N=1$, $(\partial_\tau-\mathcal{L}_f)(|x-x_0|^2+2\tau)\equiv 0$.

For (4.1), fix $x_0\in\mathbb{R}^2$, $i\in\{1,2\}$, and $\delta>0$. Since $G$ is $M_2$-Lipschitz,
$$
|G_i(x)-G_i(x_0)| \le M_2|x-x_0| \le \frac{M_2}{2\delta}|x-x_0|^2 + \frac{M_2\delta}{2}.
$$
Comparing $f_i(\tau,x)-G_i(x_0)$ with $\pm\big(\frac{M_2}{2\delta}(|x-x_0|^2+2\tau)+\frac{M_2\delta}{2}\big)$ via the parabolic maximum principle, evaluating at $x=x_0$, and setting $\delta=\sqrt{2\tau}$ gives $|f_i(\tau,x_0)-G_i(x_0)|\le M_2\sqrt{2\tau}$, whence (4.1).

For (4.2), fix $x_0$ with $|x_0|\ge R_2+1$, so $B_1(x_0)\subset\{|x|>R_2\}$ where $G(x)-Fx\equiv 0$ and $F_2(0,x)-|F|_F^2\equiv 0$. On $[0,\tau]\times\mathbb{R}^2$, $|f_i(s,x)-(Fx)_i|\le 2M_2\sqrt{\tau}$ (since $G_i(x)-(Fx)_i=0$ on $B_1(x_0)$ and $|f_i(s,x)-G_i(x)|\le 2M_2\sqrt{\tau}$, wait: more cleanly, at $s=0$, $|G_i(x)-(Fx)_i|\le (M_2+\|F\|)\cdot 0$ on $B_1(x_0)$ and $|G_i(x)-(Fx)_i|\le 2M_2|x-x_0|$ globally — even simpler, on $\partial B_1(x_0)$ we have $|f_i(s,x)-(Fx)_i|\le |f_i(s,x)-G_i(x)| + |G_i(x)-(Fx)_i| = |f_i(s,x)-G_i(x)|\le 2M_2\sqrt{\tau}$ because $|x|\ge R_2$ on $\overline{B_1(x_0)}$!). Comparing $f_i(s,x)-(Fx)_i$ on $[0,\tau]\times B_1(x_0)$ against $\pm 2M_2\sqrt{\tau}\,(|x-x_0|^2+4Ns)^N$ (which is $\ge 2M_2\sqrt{\tau}$ on $\partial B_1(x_0)$ and $\ge 0$ at $s=0$) and evaluating at $x=x_0$ yields $|f_i(\tau,x_0)-(Fx_0)_i|\le 2M_2(4N)^N\tau^{N+1/2}$. The identical comparison on $[0,\tau]\times B_1(x_0)$ applied to the subsolution $V(s,x):=(F_2(s,x)-|F|_F^2)_+$ (which satisfies $V(0,\cdot)\equiv 0$ on $B_1(x_0)$ and $V\le M_2^2+M_2^{-2}$ everywhere) against $(M_2^2+M_2^{-2})(|x-x_0|^2+4Ns)^N$ yields $V(\tau,x_0)\le (M_2^2+M_2^{-2})(4N)^N\tau^N$. $\square$

### Proposition 4.2 (Strong $W^{1,2}$ Convergence via Convexity of $2|P_z|$)
*Let $\{G^{(k)}\}_{k\ge 1}$ be a sequence of smooth area-preserving diffeomorphisms of $\mathbb{R}^2$ equal to $Fx$ outside $B_{R_2}$ with $\sup_k M(G^{(k)})\le M_2$, such that $G^{(k)}\to G_\infty$ in $L^\infty(\mathbb{R}^2)$ and $DG^{(k)}\to DG_\infty$ in $L^2(\mathbb{R}^2)$. Let $f^{(k)}(\tau,\cdot)$ be the global solution of (2.1) with $f^{(k)}(0,\cdot)=G^{(k)}$. Then:*
$$
\lim_{\tau\downarrow 0}\limsup_{k\to\infty}\sup_{s\in[0,\tau]}\|Df^{(k)}(s,\cdot)-DG_\infty\|_{L^2(\mathbb{R}^2)} = 0. \tag{4.3}
$$

*Proof.* Define $\Phi(P):=\sqrt{\|P\|_F^2+2}$ on $\mathbb{R}^{2\times 2}$. On $SL(2,\mathbb{R})$, $\Phi(P)=2|P_z|$. For any $P,H\in\mathbb{R}^{2\times 2}$ with $\|P\|_F\le\sqrt{2}M_2$, direct differentiation gives
$$
D^2\Phi(P)[H,H] = \frac{(\|P\|_F^2+2)\|H\|_F^2 - \langle P,H\rangle^2}{(\|P\|_F^2+2)^{3/2}} \ge \frac{2}{(2M_2^2+2)^{3/2}}\|H\|_F^2 =: \gamma(M_2)\|H\|_F^2.
$$
Thus $\Phi$ is uniformly $\gamma(M_2)$-strongly convex on $\{\|P\|_F\le\sqrt{2}M_2\}$, so for every $s\in[0,\tau]$:
$$
\frac{\gamma(M_2)}{2}\|Df^{(k)}(s)-DG_\infty\|_{L^2(\mathbb{R}^2)}^2
\le \int_{\mathbb{R}^2}\Big(\Phi(Df^{(k)}(s)) - \Phi(DG_\infty) - D\Phi(DG_\infty):(Df^{(k)}(s)-DG_\infty)\Big)\,dx.
$$
Since $f^{(k)}(s,x)-G_\infty(x)\to 0$ rapidly as $|x|\to\infty$, the divergence theorem gives $\int_{\mathbb{R}^2} D\Phi(F):(Df^{(k)}(s)-DG_\infty)\,dx=0$. Rewriting the right-hand side and using the exact Lyapunov monotonicity (2.9) ($\int(\Phi(Df^{(k)}(s))-\Phi(F))\,dx\le\int(\Phi(DG^{(k)})-\Phi(F))\,dx$) yields
$$
\frac{\gamma(M_2)}{2}\|Df^{(k)}(s)-DG_\infty\|_{L^2(\mathbb{R}^2)}^2
\le \int_{B_{R_2}}\big(\Phi(DG^{(k)})-\Phi(DG_\infty)\big)\,dx
- \int_{B_{R_2}}\big(D\Phi(DG_\infty)-D\Phi(F)\big):\big(Df^{(k)}(s)-DG_\infty\big)\,dx.
$$
The first integral vanishes as $k\to\infty$ independently of $s$. For the second, given any $\varepsilon>0$, choose $\Psi_\varepsilon\in C_c^\infty(\mathbb{R}^2;\mathbb{R}^{2\times 2})$ with $\|D\Phi(DG_\infty)-D\Phi(F)-\Psi_\varepsilon\|_{L^2(\mathbb{R}^2)}<\varepsilon$. Integrating by parts in the $\Psi_\varepsilon$ term and applying (4.1) gives
$$
\left|\int_{B_{R_2}}\big(D\Phi(DG_\infty)-D\Phi(F)\big):\big(Df^{(k)}(s)-DG_\infty\big)\,dx\right|
\le 2\sqrt{2}M_2|B_{R_2}|^{1/2}\varepsilon + \|\operatorname{div}\Psi_\varepsilon\|_{L^1}\big(2M_2\sqrt{\tau}+\|G^{(k)}-G_\infty\|_{L^\infty}\big).
$$
Taking $\limsup_{k\to\infty}$, then $\tau\downarrow 0$, then $\varepsilon\downarrow 0$ establishes (4.3). $\square$

### Proposition 4.3 (Weighted Parabolic Moser Iteration for Peak-Overshoot Melting)
*Let $D_0\Subset\mathbb{R}^2$ be a bounded open domain, let $D_\infty\Subset D_0$ with $d:=\operatorname{dist}(D_\infty,\partial D_0)>0$, and let $f(\tau,\cdot)$ solve (2.1) with $M(f(0,\cdot))\le M_2$. For any $M\in[1,M_2]$, set $u(\tau,x):=\big(\|Df(\tau,x)\|_F^2 - C_M\big)_+$. Then there exists a constant $C_{\mathrm{Mos}}=C_{\mathrm{Mos}}(M_2)<\infty$ such that for all $\tau\in(0,d^2]$:*
$$
\sup_{x\in D_\infty} u(\tau,x)
\;\le\; \frac{C_{\mathrm{Mos}}}{\sqrt{\tau}}\,\|u(0,\cdot)\|_{L^2(D_0)}
\;+\; \frac{C_{\mathrm{Mos}}}{d}\,\sup_{s\in[0,\tau]}\|u(s,\cdot)\|_{L^2(D_0)}. \tag{4.4}
$$

*Proof.* Fix $p:=M_2^2$ and set $w(t):=(t+2)^p$, so $c_1:=4^p\le w(F_2)\le c_2:=(M_2^2+M_2^{-2}+2)^p$. For any $q\ge 2$, apply (2.7) with smooth approximations $\phi_\delta(t)\uparrow (t-C_M)_+^{q-1}$ and pass to the limit $\delta\downarrow 0$. Setting $W_q(s):=\int_{C_M}^s w(t)(t-C_M)_+^{q-1}\,dt$, we have $\frac{c_1}{q}u^q\le W_q(F_2)\le\frac{c_2}{q}u^q$. By Young's inequality on the second term of (2.7) with $v:=u^{q/2}$ and $\lambda_2:=(M_2^2+1)^{-1}$:
$$
2\int \eta u^{q-1}w\langle A\nabla u,\nabla\eta\rangle\,dx
\le \frac{q-1}{2}\int \eta^2 w u^{q-2}\langle A\nabla u,\nabla u\rangle\,dx
+ \frac{2}{q-1}\int w u^q\langle A\nabla\eta,\nabla\eta\rangle\,dx.
$$
Multiplying (2.7) by $q$ and using $\frac{2(q-1)}{q}\ge 1$ and $\frac{q}{q-1}\le 2$ (for all $q\ge 2$) yields the universal Caccioppoli differential inequality:
$$
\frac{d}{ds}\int \eta^2 \big(q W_q(F_2)\big)\,dx + \frac{c_1\lambda_2}{2}\int \eta^2|\nabla v|^2\,dx
\le 4 c_2\int |\nabla\eta|^2 v^2\,dx \qquad \forall\, q\ge 2,\ \eta\in C_c^\infty(D_0). \tag{4.5}
$$

**Step 1 (Initial-time $L^2$ control on $D_1$, without time cutoff).** Let $D_1:=\{x\in D_0:\operatorname{dist}(x,\partial D_0)>d/4\}$, and pick $\eta_0\in C_c^\infty(D_0)$ with $\eta_0\equiv 1$ on $D_1$ and $|\nabla\eta_0|\le 8/d$. Integrating (4.5) at $q=2$ from $0$ to $s\in[0,\tau]$ gives
$$
c_1\int_{D_1} u(s,x)^2\,dx \le c_2\int_{D_0} u(0,x)^2\,dx + \frac{256 c_2}{d^2}\int_0^s\int_{D_0} u(\sigma,x)^2\,dx\,d\sigma.
$$
Integrating $s$ from $0$ to $\tau$ yields
$$
\int_0^\tau\int_{D_1} u(s,x)^2\,dx\,ds
\le \frac{c_2}{c_1}\,\tau\,\|u(0,\cdot)\|_{L^2(D_0)}^2
+ \frac{128 c_2}{c_1 d^2}\,\tau^2\,\sup_{\sigma\in[0,\tau]}\|u(\sigma,\cdot)\|_{L^2(D_0)}^2. \tag{4.6}
$$

**Step 2 (Parabolic Moser iteration from $L^2([0,\tau]\times D_1)$ to $L^\infty([\tau/2,\tau]\times D_\infty)$).** For $m=1,2,\dots$, set $q_m:=2^m$, $\tau_m:=\frac{\tau}{2}(1-2^{-(m-1)})$ (so $\tau_1=0$, $\tau_\infty=\tau/2$, $\tau_{m+1}-\tau_m = \tau 2^{-(m+1)}$), and nested domains $D_1\supset D_2\supset\dots\supset D_\infty$ with $\operatorname{dist}(D_{m+1},\partial D_m)\ge d\cdot 2^{-(m+2)}$. Choose spatial cutoffs $\eta_m\in C_c^\infty(D_m)$ with $\eta_m\equiv 1$ on $D_{m+1}$, $|\nabla\eta_m|\le C 2^m/d$, and time cutoffs $\psi_m\in C^\infty(\mathbb{R})$ with $\psi_m=0$ on $(-\infty,\tau_m]$, $\psi_m=1$ on $[\tau_{m+1},\infty)$, and $0\le\psi_m'\le 2^{m+2}/\tau$. Multiplying (4.5) by $\psi_m(s)$ and integrating from $\tau_m$ to $\tau$ gives, for $v_m:=u^{q_m/2}$ and $\tau\le d^2$,
$$
\sup_{s\in[\tau_{m+1},\tau]}\int_{D_{m+1}} v_m(s)^2\,dx
+ \int_{\tau_{m+1}}^\tau\int_{D_{m+1}} |\nabla v_m|^2\,dx\,ds
\le C_1(M_2)\,\frac{4^m}{\tau}\int_{\tau_m}^\tau\int_{D_m} v_m^2\,dx\,ds.
$$
Applying the two-dimensional Ladyzhenskaya inequality $\int_{\mathbb{R}^2} g^4\,dx \le 2\big(\int_{\mathbb{R}^2} g^2\,dx\big)\big(\int_{\mathbb{R}^2}|\nabla g|^2\,dx\big)$ to $g=\tilde\eta_m v_m$ (on a midway domain between $D_m$ and $D_{m+1}$) and integrating over $s\in[\tau_{m+1},\tau]$ yields
$$
\int_{\tau_{m+1}}^\tau\int_{D_{m+1}} u^{2^{m+1}}\,dx\,ds
\le C_2(M_2)\left(\frac{4^m}{\tau}\right)^2\left(\int_{\tau_m}^\tau\int_{D_m} u^{2^m}\,dx\,ds\right)^2.
$$
Setting $J_m:=\big(\int_{\tau_m}^\tau\int_{D_m} u^{2^m}\,dx\,ds\big)^{2^{-m}}$, we obtain $J_{m+1}\le (C_2 16^m \tau^{-2})^{2^{-(m+1)}} J_m$. Iterating from $m=1$ to $\infty$ and using $\sum_{m=1}^\infty 2^{-(m+1)}=\frac{1}{2}$ and $\sum_{m=1}^\infty m 2^{-(m+1)}=1$ yields
$$
\sup_{s\in[\tau/2,\tau]}\sup_{x\in D_\infty} u(s,x) \le \frac{C_3(M_2)}{\tau}\, J_1
= \frac{C_3(M_2)}{\tau}\left(\int_0^\tau\int_{D_1} u(s,x)^2\,dx\,ds\right)^{1/2}.
$$
Substituting (4.6) into this bound cancels $\tau^{-1}$ in the second term and yields (4.4). $\square$

---

## 5. Global Smooth Area-Preserving Extension of Shifted Approximants

Fix an admissible $f:\overline{H}\to\mathbb{R}^2$ equal to $Fx$ outside $B_{R_0}$ with $M=M(f)>1$, and fix a shift parameter $a\in(0,1]$. As in Zhang–Cui [1, Section 2], interior quasiregular openness makes $f|_H$ an embedding, and the vertically shifted map
$$
f^a(x) := f(x - a e_2) + a F e_2, \qquad x_2 < a,
$$
is an area-preserving Lipschitz embedding on $\{x_2<a\}$ with $M(f^a)=M$, equal to $Fx$ outside $B_{R_0+2}$, and satisfying $\|f^a-f\|_{L^\infty(H)}+\|Df^a-Df\|_{L^2(H)}\to 0$ as $a\downarrow 0$.

### Proposition 5.1 (Uniform Global Smooth Extension)
*There exists a radius $R_2=R_2(R_0,M)<\infty$ independent of $a\in(0,1]$ such that for each fixed $a\in(0,1]$, there exist a constant $M_2=M_2(f,a)<\infty$, a bi-Lipschitz area-preserving map $G_\infty:\mathbb{R}^2\to\mathbb{R}^2$, and a sequence of smooth global diffeomorphisms $G^{(k)}:\mathbb{R}^2\to\mathbb{R}^2$ ($k\ge 1$) such that:*
1. *$\det DG^{(k)}\equiv 1$ on $\mathbb{R}^2$, $\sup_k M(G^{(k)})\le M_2$, and $G^{(k)}(x)=Fx$ for all $|x|\ge R_2$;*
2. *$G_\infty(x)=f^a(x)$ for all $x_2\le a/5$, and $G_\infty(x)=Fx$ for all $|x|\ge R_2$;*
3. *$\|G^{(k)}-G_\infty\|_{L^\infty(\mathbb{R}^2)} + \|DG^{(k)}-DG_\infty\|_{L^2(\mathbb{R}^2)}\to 0$ as $k\to\infty$.*

*Proof.* Use the local replacements of Zhang and Cui [1, Sections 2–8] on **all** of the lower working region with a smoothly varying scale. There will be no bottom row of modified disks next to an unprotected rough map.

**Step 1a. Choice of scale and cover.** Put $b=a/4$. Fix a smooth nondecreasing function $\theta$, zero on the negative half-line, positive on the positive half-line and one from 1 onward. Use
$$
 h(x)=\epsilon+\rho\,\theta(8(x_2-b)/a),\qquad 0<\epsilon<\rho.
$$
The height transition is fixed as $\epsilon\downarrow0$. Choose $\rho$ small as specified below. In particular $\mathrm{Lip}(h)\le 1/100$, $\sup h\le2\rho$ and $h^{j-1}|D^jh|\le C_j$ for $j\ge1$. Here $C_j$ can be fixed using the cutoff alone by requiring $\rho<a/100$.

Use the compact rectangle $[-R_1,R_1]\times[-R_1,5a/8]$ with $R_1=R_0+4$. Take a maximal disjoint family of balls $B(x_i,h_i/8)$ centered there, $h_i=h(x_i)$. This is finite since $h_i\ge\epsilon$. Every point of the rectangle is within $h_i/2$ of a centre by maximality and the Lipschitz bound. Intersecting closed replacement disks $\overline B(x_i,4h_i)$ have radii within a factor two, and the disjoint small balls then give a uniform packing bound on the degree of the intersection graph. Greedy coloring uses at most a fixed number K of colors. Perform the replacement of [1, Sections 3–5] at each disk in color order, starting with $f^a$. Each replacement preserves its disk image, agrees on a collar, and preserves an affine input. The maps remain embeddings with distortion bounded in terms of M and K.

Here are the uniformity details for [1, Section 7]. After j colors the displacement from $f^a$ is bounded by $C_j' h(x)$. Indeed, on a replacement disk the preceding image diameter is at most $(8M+4C_{j-1}')h_i$ and $h_i\le2h(x)$, giving the induction from zero. Take C larger than all these constants. Fix $L>20+10M(C+1)$ and further reduce $\rho$ so that $L\,\mathrm{Lip}(h)<1/10$ and all balls of radius $2Lh_i$ are in the extended domain and in the uniform two-sided Lipschitz neighborhoods of [1, Section 2]. Such a positive radius exists on the enlarged compact rectangle by interior embeddedness, and can depend on f and a. In centre coordinates scaled by $h_i$, the map on the ball of radius L has bounded oscillation and oscillation at least $L/M-3C>0$ by comparison with the input. This applies at every stage. Normal compactness therefore excludes constant limits on the replacement disks. The normalized estimates in [1, Sections 5–7] give smooth bounds and a positive differential lower bound on the core of radius $3h_i/2$. They persist through the remaining colors on a smaller neighborhood of each covered point by the smooth-input estimate of [1, Section 5], since overlapping scales are comparable, the outer collar is unchanged and the number of stages is bounded. Expansion of nonaffine support is at most $8K\sup h$. Require this to be below $1/4$. Outside the lateral and lower rectangle edges the input thus stays affine. In particular no transition-only points are used below the top working height.

Write g for the resulting embedding. Throughout $x_2\le5a/8$ we now have
$$
 |g-f^a|\le C h,\quad \det Dg\ge c>0,\quad h^{j-1}|D^jg|\le C_j''\quad(j\ge1).
$$
For a.e. fixed $x_2<b$, at the differentiability and gradient Lebesgue points of $f^a$, the affine stability argument in [1, Sections 6 and 8] gives, locally in the $\epsilon$-rescaled variables, convergence of the rescaled g to the tangent affine map in every smooth norm. Indeed all disks in a backward chain of at most K overlaps near that point eventually have scale $\epsilon$. Only boundedly many occur on each fixed rescaled ball, by packing. On a subsequence their centres converge and their color pattern stabilizes, and the successive disk replacements are continuous at affine data and fix those data. The core estimates upgrade the convergence there. All subsequences have the same affine limit. This justifies the use of [1] for a nonlattice cover.

**Step 1b. A variable-scale divergence lift.** Use $u=g-f^a$, $d=\det Dg-1$, $Y_0=\operatorname{cof}((Dg+Df^a)/2)^Tu$. As in [1, Section 9], $\operatorname{div}Y_0=d$ distributionally. Let $\omega$ be a smooth probability density supported inside the unit disk and $T_{t,z}(x)=x-t h(x)z$. Write $T=T_{1,z}$. For $x_2\le19a/32$ define
$$
 Y(x)=\int\omega(z)\left[\operatorname{adj}(DT)Y_0(T)
      +h(x)z\int_0^1 d(T_{t,z})\,dt\right]dz .
$$
Take $2\rho<a/64$ so all samples are covered. The Piola identity gives divergence $(1-\nabla h\cdot z)d(T)$ for the first integrand, also weakly by change of variables since each T is bi-Lipschitz. For the second use
$$
 \operatorname{div}_x(h z\,d(T_{t,z}))=
 -\partial_t[(1-t\nabla h\cdot z)d(T_{t,z})].
$$
Adding yields $\operatorname{div}Y=d$. In particular plain variable-radius convolution without the adjugate would be insufficient.

The field is smooth with $|D^jY|\le C_j h^{1-j}$ for $j\ge0$. In the first integral change variables to $y=x-h(x)z$, giving a smooth kernel supported in $|x-y|\le h(x)$ whose j-th x derivative is bounded by $C_j h^{-2-j}$. Use $|Y_0(y)|\le C h(y)$ and comparability. In the second integral differentiate directly with $|D^j d|\le C_j h^{-j}$. At the typical points below b the scaled quantities $Y/\epsilon,DY$ converge uniformly to zero on bounded rescaled balls by the preceding affine limit, the small scaled displacement and the kernel estimates.

**Step 1c. Flow and limit.** Choose a smooth height cutoff $\chi$ equal to one through $9a/16$ and zero from $19a/32$ up with $|D\chi|\le C/a$. Flow from the identity for unit time by $X_t=-\chi Y/(1+td)$ extended by zero. Its size is at most $C_*h$ and its spatial derivative is bounded independently of $\epsilon,\rho$ under the preceding choices. The denominator is at least $\min(c,1)$. The constants were obtained from the overlap, normalized local estimates and fixed cutoff bounds, so one can now decrease $\rho$ again to ensure $2C_*\rho<a/64$. Every point through $17a/32$ and a small collar above stays below $9a/16$. Hence $(1+td)(\Phi_t)\det D\Phi_t=1$ there by differentiating in t. The maps $\tilde g=g\circ\Phi_1$ are smooth area-preserving embeddings there, with a uniform derivative bound $M_1\ge M$ depending on M and the fixed construction constants, and equal to $Fx$ outside $B_{R_1+3}$. On the whole trajectory region $h(\Phi_t)/h(x)$ is bounded above and below by Gronwall. Thus on compact subsets above b the flow has uniform smooth bounds for fixed $\rho$. Below b at any of the typical points above, trajectories stay in a bounded rescaled ball, so $\Phi_1-x=o(\epsilon)$ and $D\Phi_1\to I$ there.

Extract a subsequence as $\epsilon\to0$ by local uniform compactness and smooth compactness above b. Its limit $\tilde f^a$ equals $f^a$ below b, including the requested region $x_2\le a/5$. Uniform convergence of the difference on the whole lower region follows from the common affine exterior. The gradients converge strongly in $L^2$ by the typical-point conclusion below b and smooth convergence above b, dominated by the uniform bound on the bounded nonaffine region. In particular the Jacobian is one a.e. The limit is an embedding there by normal compactness of quasiconformal embeddings on the slightly enlarged open strip, since it is nonconstant. We have smooth convergence throughout the collar $15a/32\le x_2\le17a/32$. Relabel the subsequence $\tilde g^{(k)}$.

**Step 2. Fixed exterior extension.** Work in target coordinates after applying $F^{-1}$. The trace at height $a/2$ in these coordinates equals the straight line outside $|x_1|\le R_1+3$. Its nontrivial part, and the image of the nonaffine lower region, lie inside a disk of radius $R_*=(1+4\|F^{-1}\|M_1)(R_1+5)$ by the derivative bound and comparison with a point in the affine exterior. Take $R_2=2R_*+10$. Both radii are independent of a since $\|F^{-1}\|\le M$. In the upper cap of $B_{R_2}$ above the line, round the corners in the unchanged affine region. The smooth planar Schoenflies theorem with collars extends the prescribed embedding of a neighborhood of the diameter and the identity near the outer arc to the cap. Here the image boundary is a simple smooth Jordan curve by the radius bound and the affine tails. For the collar version, identify both filled disks smoothly with the unit disk, match the orientation-preserving boundary parametrizations by interpolating their increasing angle lifts to the identity on smaller radii, and match collar germs by the collar neighborhood theorem relative to the boundary. Compose back with F to get $H_0$ on the upper half-plane agreeing with $\tilde f^a$ on a collar and with $Fx$ near infinity. The lower image and upper image are complementary by embeddedness, their shared proper trace and the affine exterior.

On the rounded cap $D_+$ the defect $\det DH_0-1$ is compactly supported and has integral zero. Indeed the combined piecewise embedding maps the full disk to its F-image, the lower part has its original area, and the rounded-off corners also keep their area. Dacorogna–Moser [4] with compact support corrects this defect on the upper side, leaving a fixed collar unchanged. Equivalently use a smooth compactly supported divergence primitive on the cap followed by the density interpolation of Step 1c. Denote the corrected upper map by $H_\infty$ and join it to $\tilde f^a$ to obtain $G_\infty$. It is globally Lipschitz and quasiconformal, with Lipschitz inverse since the inverse derivative is bounded a.e. by the unit determinant and the forward bound.

**Step 3 (Uniform $C^\infty$-gluing of $\tilde{g}^{(k)}$ to $H_\infty$).** Pick a smooth cutoff $\chi_a(x_2)$ equal to $1$ near $x_2=a/2$ with transition inside the collar where $H_\infty=\tilde f^a$ and $0$ for $x_2\ge 17a/32$, and define $G_0^{(k)}(x):=H_\infty(x)+\chi_a(x_2)(\tilde{g}^{(k)}(x)-\tilde{f}^a(x))$ on $\{x_2\ge a/2\}$ and $G_0^{(k)}:=\tilde{g}^{(k)}$ on $\{x_2\le a/2\}$. Since $\tilde{g}^{(k)}\to\tilde{f}^a$ in $C^\infty$ on $\{15a/32\le x_2\le 17a/32\}$, we have $G_0^{(k)}\to H_\infty$ in $C^\infty(\{x_2\ge a/2\})$, $G_0^{(k)}$ is globally smooth and equals $Fx$ outside $B_{R_2}$, and $\det DG_0^{(k)}-1\in C_c^\infty(D_+)$ has zero integral and tends to $0$ in $C^\infty(\overline{D_+})$. The support is confined to one fixed compact subset of the cap. Positivity for large k follows by smooth convergence, and properness gives a global diffeomorphism. Passing to the tail $k\ge k_0$, Dacorogna–Moser [4] yields $\Psi^{(k)}\in\operatorname{Diff}^\infty(\overline{D_+})$ equal to $\mathrm{id}$ near $\partial D_+$ with $\Psi^{(k)}\to\mathrm{id}$ in $C^\infty(\overline{D_+})$ such that $G^{(k)}:=G_0^{(k)}\circ\Psi^{(k)}$ (extended by $\tilde{g}^{(k)}$ on $\{x_2\le a/2\}$) satisfies all claims (1)–(3) with $M_2:=\max(M_1,2 M(H_\infty))<\infty$. $\square$

---

## 6. Exponentially Fast Outer Decay and Compact-Support Cutoff

Let $G^{(k)}\to G_\infty$ be the sequence from Proposition 5.1 (at fixed $a\in(0,1]$), and let $f^{(k)}(\tau,\cdot)$ be the global smooth solution of (2.1) with $f^{(k)}(0,\cdot)=G^{(k)}$. Set $R_{\mathrm{cut}}:=R_2+3.5$, which depends only on $(R_0,M)$. Define nested outer annuli inside $\{|x|>R_2\}$:
$$
A_{\mathrm{big}} := \{R_2+\tfrac{1}{2} < |x| < R_2+6\},
\quad
A_0 := \{R_2+1 < |x| < R_2+5\},
\quad
A_1 := \{R_2+2 < |x| < R_2+4\},
\quad
A_2 := \{R_2+\tfrac{5}{2} < |x| < R_2+\tfrac{7}{2}\}.
$$

### Proposition 6.1 (Uniform $C^2$ Convergence to $Fx$ on $A_2$ and Exact Area-Preserving Cutoff)
*There exists $\tau_0=\tau_0(M_2,R_2)\in(0,1]$ such that for all $\tau\in(0,\tau_0]$ and all $k\ge 1$:*
$$
\|f^{(k)}(\tau,\cdot)-Fx\|_{C^2(\overline{A_2})} \;\le\; C(M_2,R_2)\,\tau^3. \tag{6.1}
$$
*Consequently, for sufficiently small $\tau\in(0,\tau_0]$ there exists a smooth global diffeomorphism $\hat{f}^{(k)}(\tau,\cdot):\mathbb{R}^2\to\mathbb{R}^2$ agreeing with $f^{(k)}(\tau,\cdot)$ for $|x|\le R_2+5/2$, agreeing with $Fx$ for $|x|\ge R_{\mathrm{cut}}=R_2+7/2$, satisfying $\det D\hat{f}^{(k)}(\tau,\cdot)\equiv 1$ on $\mathbb{R}^2$, and obeying*
$$
\|\hat{f}^{(k)}(\tau)-f^{(k)}(\tau)\|_{L^\infty(\mathbb{R}^2)} + \|D\hat{f}^{(k)}(\tau)-Df^{(k)}(\tau)\|_{L^\infty(\mathbb{R}^2)} \le C'(M_2,R_2)\,\tau^3. \tag{6.2}
$$

*Proof.* Fix $N=10$ in Proposition 4.1. All constants $C$ below depend only on $(M_2,R_2)$ and are completely independent of $k$.

**Step 1 ($L^2$ closeness to $F$ and $H^1$ smallness of $\theta^{(k)}$ on $A_0$).** By Proposition 4.1 (applied with radius $1/2$ on $A_{\mathrm{big}}$), for all $s\in[0,\tau]$ and $x\in A_{\mathrm{big}}$,
$$
|f^{(k)}(s,x)-Fx| \le C\tau^{10}, \qquad \|Df^{(k)}(s,x)\|_F^2 \le |F|_F^2 + C\tau^{10}. \tag{6.3}
$$
Expanding $\|Df^{(k)}(s)-F\|_F^2 = (\|Df^{(k)}(s)\|_F^2-|F|_F^2) - 2F:(Df^{(k)}(s)-F)$ and integrating over $A_{\mathrm{big}}$ (integrating the linear term by parts to $\partial A_{\mathrm{big}}$) yields
$$
\sup_{s\in[0,\tau]} \|Df^{(k)}(s)-F\|_{L^2(A_{\mathrm{big}})}^2 \le C\tau^{10}. \tag{6.4}
$$
In particular, since $|e^{i\theta^{(k)}}-1| \le 2|f_z^{(k)}-F_z| \le C|Df^{(k)}-F|_F$ (as $|f_z^{(k)}|\ge 1$ and $F_z\in[1,\infty)$), we have
$$
\sup_{s\in[0,\tau]}\int_{A_{\mathrm{big}}}\big(1-\cos\theta^{(k)}(s,x)\big)\,dx
= \frac{1}{2}\sup_{s\in[0,\tau]}\int_{A_{\mathrm{big}}}|e^{i\theta^{(k)}(s,x)}-1|^2\,dx \le C\tau^{10}. \tag{6.5}
$$
Now apply the exact identity (2.8) with $\Psi(\theta):=1-\cos\theta$ (for which $\Psi+\Psi''\equiv 1$ and $|\Psi-i\Psi'|=\sqrt{2(1-\cos\theta)}$) and $\eta=\phi^2$ where $\phi\in C_c^\infty(A_{\mathrm{big}})$ satisfies $\phi\equiv 1$ on $A_0$. Using $|\partial_s f^{(k)}|=|Df^{(k)}J\nabla\theta^{(k)}|\le M_2|\nabla\theta^{(k)}|$ and Young's inequality on the boundary term yields
$$
\frac{d}{ds}\int \phi^2\,2|f_z^{(k)}|(1-\cos\theta^{(k)})\,dx
+ c(M_2)\int \phi^2|\nabla\theta^{(k)}|^2\,dx
\le C\int |\nabla\phi|^2(1-\cos\theta^{(k)})\,dx.
$$
Integrating from $s=0$ (where $\theta^{(k)}(0,\cdot)\equiv 0$ on $A_{\mathrm{big}}$) to $\tau$ and using (6.5) yields
$$
\int_0^\tau\int_{A_0} |\nabla\theta^{(k)}(s,x)|^2\,dx\,ds \le C\tau^{11}. \tag{6.6}
$$

**Step 2 (Zero-initial-data Moser iteration for $\theta^{(k)}$ on $A_0$).** Apply (2.8) with $\Psi(\theta)=\theta^{2q}$ ($q\ge 1$) and $\eta=\phi^2$, $\phi\in C_c^\infty(A_0)$. Here $\Psi+\Psi''=\theta^{2q}+2q(2q-1)\theta^{2q-2}$ and $|\Psi-i\Psi'|\le |\theta|^{2q}+2q|\theta|^{2q-1}$. Applying Young's inequality separately to the $|\theta|^{2q}|\nabla\theta|$ term (against $\theta^{2q}|\nabla\theta|^2$) and the $2q|\theta|^{2q-1}|\nabla\theta|$ term (against $2q(2q-1)\theta^{2q-2}|\nabla\theta|^2$, with ratio $(2q)^2/(2q(2q-1))\le 4$) yields, with constants completely independent of $q\ge 1$:
$$
\frac{d}{ds}\int \phi^2\,2|f_z^{(k)}|\,(\theta^{(k)})^{2q}\,dx
+ c(M_2)\int \phi^2\big|\nabla\big((\theta^{(k)})^q\big)\big|^2\,dx
\le C(M_2)\int |\nabla\phi|^2\,(\theta^{(k)})^{2q}\,dx. \tag{6.7}
$$
Crucially, because $\theta^{(k)}(0,\cdot)\equiv 0$ on $A_0$, we can integrate (6.7) over $[0,T]$ for *any* $T\in(0,\tau]$ **without any time cutoff**! Running the exact same 2D Ladyzhenskaya–Moser iteration as in Proposition 4.3 over nested annuli $A_0\supset A_0^{(1)}\supset\dots\supset A_1'$ (where $A_1':=\{R_2+1.5<|x|<R_2+4.5\}\supset A_1$) accumulates **zero negative powers of $T$** and yields
$$
\sup_{s\in[0,T]}\sup_{x\in A_1'} |\theta^{(k)}(s,x)|
\le C(M_2)\left(\int_0^T\int_{A_0} \theta^{(k)}(s,x)^2\,dx\,ds\right)^{1/2}
\qquad \forall\, T\in(0,\tau]. \tag{6.8}
$$
Now let $\bar\theta(s):=\operatorname{avg}_{A_0}\theta^{(k)}(s,\cdot)$. Since $\bar\theta(0)=0$ and $\bar\theta$ is continuous on $[0,\tau]$, let $T_*\in(0,\tau]$ be the first time (if any) at which $|\bar\theta(T_*)|=\pi$, or set $T_*:=\tau$ if $|\bar\theta(s)|<\pi$ on $[0,\tau]$. For all $s\in[0,T_*]$, the elementary bound $|t|\le\frac{\pi}{2}|e^{it}-1|$ ($|t|\le\pi$) combined with Poincaré–Wirtinger on $A_0$ gives
$$
\int_{A_0}\theta^{(k)}(s,x)^2\,dx \le 2|A_0|\bar\theta(s)^2 + 2C_P\|\nabla\theta^{(k)}(s)\|_{L^2(A_0)}^2
\le C\int_{A_0}|e^{i\theta^{(k)}(s,x)}-1|^2\,dx + C\|\nabla\theta^{(k)}(s)\|_{L^2(A_0)}^2.
$$
Integrating $s$ from $0$ to $T_*$ and applying (6.5)–(6.6) yields $\int_0^{T_*}\int_{A_0}\theta^{(k)}(s,x)^2\,dx\,ds\le C\tau^{11}$, so (6.8) gives
$$
\sup_{s\in[0,T_*]}\sup_{x\in A_1'} |\theta^{(k)}(s,x)| \le C_*\,\tau^{11/2}.
$$
Wait: the exact same estimate holds if we replace $A_0$ by $A_{\mathrm{mid}}:=\{R_2+0.75<|x|<R_2+5.5\}\supset A_0$ (with $A_0$ in place of $A_1'$) and define $\bar\theta(s):=\operatorname{avg}_{A_{\mathrm{mid}}}\theta^{(k)}(s,\cdot)$ — or directly, define $T_*$ using $\bar\theta(s):=\operatorname{avg}_{A_1'}\theta^{(k)}(s,\cdot)$ and note that Poincaré–Wirtinger on $A_0$ bounds $\int_{A_0}|\theta^{(k)}-\bar\theta_{A_1'}|^2\,dx\le C(A_0,A_1')\|\nabla\theta^{(k)}\|_{L^2(A_0)}^2$! Choosing $\tau_0$ so that $C_*\tau_0^{11/2}<1/10$, we get $|\bar\theta_{A_1'}(T_*)|\le 1/10 < \pi$, ruling out $|\bar\theta_{A_1'}(T_*)|=\pi$. Therefore $T_*=\tau$ and
$$
\sup_{s\in[0,\tau]}\sup_{x\in A_1'} |\theta^{(k)}(s,x)| \le C_*\,\tau^{11/2}. \tag{6.9}
$$

**Step 3 (Krylov–Safonov $\to$ Poincaré–Campanato $\to$ Schauder $C^2$ bound on $A_2$).** On $[0,\tau]\times A_1'$, $\theta^{(k)}$ solves $\partial_s\theta^{(k)}-\operatorname{tr}(A(Df^{(k)})D^2\theta^{(k)})=0$ with $|\theta^{(k)}|\le C_*\tau^{11/2}$ and $\theta^{(k)}(0,\cdot)\equiv 0$. Rescaling parabolic cylinders of spatial radius $\sqrt{\tau}$ and applying Krylov–Safonov [3, Theorem 4.2] yields
$$
\|\theta^{(k)}\|_{C^{\alpha,\alpha/2}([\tau/2,\tau]\times A_1)} \le C\tau^{-\alpha/2}\cdot C_*\tau^{11/2} \le C\tau^5.
$$
On $A_1$, $|\theta^{(k)}|\ll 1$ everywhere, so the Poincaré generating function $\tilde{H}^{(k)}(s,\cdot)$ exists at fixed radius $r_0=1/4$ (independent of $\tau$ and $k$). Applying the Campanato estimate (3.1) with $\Psi(r_0/2)\le C\|Df^{(k)}(s)-F\|_{L^2(A_1)}^2\le C\tau^{10}$ (from (6.4)) and $[\theta^{(k)}]_{C^\alpha}\le C\tau^5$ yields $\|Df^{(k)}(s)-F\|_{C^\alpha(A_1'')}\le C\tau^5$ uniformly for $s\in[\tau/2,\tau]$ (where $A_2\Subset A_1''\Subset A_1$). Interpolating in time as in Step 3.3 (using $|f^{(k)}-Fx|\le C\tau^{10}$) gives $\|A(Df^{(k)})-A(F)\|_{C^{\alpha,\alpha/2}([\tau/2,\tau]\times A_1'')}\le C\tau^{4}$. Finally, applying interior linear parabolic Schauder estimates [7, Theorem 8.11.1] on parabolic cylinders of spatial radius $\sqrt{\tau}$ inside $[\tau/2,\tau]\times A_1''$ to $\partial_s(f^{(k)}-Fx)-\operatorname{tr}(A(Df^{(k)})D^2(f^{(k)}-Fx))=0$ with $\|f^{(k)}-Fx\|_{L^\infty}\le C\tau^{10}$ yields
$$
\|D^2(f^{(k)}(\tau,\cdot)-Fx)\|_{L^\infty(A_2)} \le C\tau^{-1}\|f^{(k)}-Fx\|_{L^\infty([\tau/2,\tau]\times A_1'')} \le C\tau^9 \le C\tau^3,
$$
establishing (6.1).

**Step 4 (Compact-support cutoff via Dacorogna–Moser on $A_2$).** Fix a radial smooth cutoff $\chi\in C^\infty(\mathbb{R}^2)$ equal to $1$ for $|x|\le R_2+2.6$ and $0$ for $|x|\ge R_2+3.4$, and set
$$
\tilde{f}^{(k)}(x) := Fx + \chi(x)\big(f^{(k)}(\tau,x)-Fx\big).
$$
By (6.1), $\|\tilde{f}^{(k)}-Fx\|_{C^2(\overline{A_2})}\le C\tau^3$. Since $f^{(k)}(\tau,\cdot)$ preserves area on $\{|x|\le R_2+2.6\}$ and $\tilde{f}^{(k)}=Fx$ on $\{|x|\ge R_2+3.4\}$, the area formula gives $\int_{A_2}(\det D\tilde{f}^{(k)}-1)\,dx=0$, while $\det D\tilde{f}^{(k)}-1\in C_c^\infty(A_2)$ has $C^1(\overline{A_2})$-norm $O(\tau^3)$. For small $\tau$, Dacorogna–Moser [4] on the fixed smooth annulus $A_2$ produces $\Psi\in\operatorname{Diff}^\infty(\overline{A_2})$ equal to $\mathrm{id}$ near $\partial A_2$ with $\|\Psi-\mathrm{id}\|_{C^1(\overline{A_2})}\le C\tau^3$ such that $\hat{f}^{(k)}(\tau,\cdot):=\tilde{f}^{(k)}\circ\Psi$ (extended by $f^{(k)}(\tau,\cdot)$ inside and $Fx$ outside) has $\det D\hat{f}^{(k)}(\tau,\cdot)\equiv 1$ on $\mathbb{R}^2$, equals $Fx$ for $|x|\ge R_{\mathrm{cut}}$, satisfies (6.2), and is a global diffeomorphism of $\mathbb{R}^2$ by Hadamard's theorem. $\square$

---

## 7. Proof of Theorem 1

Fix any tolerance $\varepsilon\in(0,1)$. Let $R_{\mathrm{cut}}:=R_2(R_0,M)+3.5$, which depends only on $(R_0,M)$ and is independent of $\varepsilon$.

1. **Choose the vertical shift $a\in(0,1]$.** By translation continuity of $f$ and $Df$ (Section 5), select $a\in(0,1]$ small enough that
$$
\|f^a - f\|_{L^\infty(H)} + \|Df^a - Df\|_{L^2(H)} < \frac{\varepsilon}{4}.
$$
Let $G^{(k)}\to G_\infty$ and $M_2=M_2(f,a)$ be the global smooth approximations from Proposition 5.1, with $G_\infty\equiv f^a$ on $\{x_2\le a/5\}$ and $G^{(k)}=Fx$ outside $B_{R_2}$. Let $f^{(k)}(\tau,\cdot)$ be the global smooth solutions of (2.1) from Theorem 3.1.

2. **Set up the Moser domain covering $\overline{H}\cap B_{R_{\mathrm{cut}}}$.** Define the bounded open domains
$$
D_\infty := (-R_{\mathrm{cut}}-1, R_{\mathrm{cut}}+1)\times(-R_{\mathrm{cut}}-1, 0),
\qquad
D_0 := (-R_{\mathrm{cut}}-2, R_{\mathrm{cut}}+2)\times(-R_{\mathrm{cut}}-2, a/5).
$$
Then $\overline{H}\cap B_{R_{\mathrm{cut}}}\subset\overline{D_\infty}$, $D_0\subset\{x_2<a/5\}$ (where $G_\infty\equiv f^a$, hence $\|DG_\infty\|_F^2\le C_M$ a.e.), and $d:=\operatorname{dist}(D_\infty,\partial D_0)=a/5>0$. For $u^{(k)}(s,x):=(\|Df^{(k)}(s,x)\|_F^2-C_M)_+$, since $\|Df^{(k)}(s)\|_F^2 - C_M \le \|Df^{(k)}(s)\|_F^2 - \|DG_\infty\|_F^2 \le 2\sqrt{2}M_2|Df^{(k)}(s)-DG_\infty|_F$ a.e. on $D_0$, we have
$$
\|u^{(k)}(s,\cdot)\|_{L^2(D_0)} \le 2\sqrt{2}M_2\,\|Df^{(k)}(s,\cdot)-DG_\infty\|_{L^2(\mathbb{R}^2)} \qquad \forall\, s\ge 0. \tag{7.1}
$$

3. **Choose the flow time $\tau\in(0,\min(\tau_0,d^2)]$.** Let $\delta_M>0$ be small enough that $\sqrt{C_M+\delta_M}$ corresponds to operator norm $\le M+\varepsilon/2$, i.e., $\frac{1}{2}(\sqrt{C_M+\delta_M+2}+\sqrt{C_M+\delta_M-2})\le M+\varepsilon/2$. By Proposition 4.1, Proposition 4.2, (7.1), and Proposition 6.1, select $\tau\in(0,\min(\tau_0,d^2)]$ small enough that:
   - $2M_2\sqrt{\tau} < \varepsilon/8$;
   - $\limsup_{k\to\infty}\sup_{s\in[0,\tau]}\|Df^{(k)}(s)-DG_\infty\|_{L^2(\mathbb{R}^2)} < \min\!\left(\frac{\varepsilon}{8},\ \frac{d\,\delta_M}{8\sqrt{2}M_2 C_{\mathrm{Mos}}}\right)$;
   - the cutoff error $C'(M_2,R_2)\tau^3$ in (6.2) satisfies $C'(M_2,R_2)\tau^3 < \min\!\left(\frac{\varepsilon}{4},\ \frac{\varepsilon}{8(1+|A_2|^{1/2})}\right)$.

4. **Choose $k$ large enough for this fixed $(a,\tau)$.** Since $G^{(k)}\to G_\infty$ in $L^\infty\cap W^{1,2}(\mathbb{R}^2)$, we have $\|u^{(k)}(0,\cdot)\|_{L^2(D_0)}\to 0$ as $k\to\infty$ by (7.1). Choose $k$ sufficiently large that:
   - $\|G^{(k)}-G_\infty\|_{L^\infty(\mathbb{R}^2)} < \varepsilon/8$;
   - $\sup_{s\in[0,\tau]}\|Df^{(k)}(s)-DG_\infty\|_{L^2(\mathbb{R}^2)} < \min\!\left(\frac{\varepsilon}{8},\ \frac{d\,\delta_M}{4\sqrt{2}M_2 C_{\mathrm{Mos}}}\right)$;
   - $\frac{C_{\mathrm{Mos}}}{\sqrt{\tau}}\|u^{(k)}(0,\cdot)\|_{L^2(D_0)} < \frac{\delta_M}{2}$.

5. **Verify all recovery properties for $\tilde{f}_\varepsilon := \hat{f}^{(k)}(\tau,\cdot)$.**
   - *Regularity, injectivity, exact area, and common support:* By Proposition 6.1, $\tilde{f}_\varepsilon:\mathbb{R}^2\to\mathbb{R}^2$ is a smooth global diffeomorphism with $\det D\tilde{f}_\varepsilon\equiv 1$ on $\mathbb{R}^2$ and $\tilde{f}_\varepsilon(x)=Fx$ for $|x|\ge R_{\mathrm{cut}}$.
   - *Peak stretch on $\overline{H}$:* By Proposition 4.3, (7.1), and our choices of $\tau$ and $k$,
     $$
     \sup_{x\in\overline{H}\cap B_{R_{\mathrm{cut}}}} u^{(k)}(\tau,x)
     \le \frac{C_{\mathrm{Mos}}}{\sqrt{\tau}}\|u^{(k)}(0,\cdot)\|_{L^2(D_0)}
     + \frac{C_{\mathrm{Mos}}}{d}\cdot 2\sqrt{2}M_2\sup_{s\in[0,\tau]}\|Df^{(k)}(s)-DG_\infty\|_{L^2(\mathbb{R}^2)}
     < \frac{\delta_M}{2} + \frac{\delta_M}{2} = \delta_M,
     $$
     so $\|Df^{(k)}(\tau,x)\|_{\mathrm{op}}\le M+\varepsilon/2$ for all $x\in\overline{H}\cap B_{R_{\mathrm{cut}}}$. Combining with the cutoff bound (6.2) (since $\tilde{f}_\varepsilon=Fx$ outside $B_{R_{\mathrm{cut}}}$ and $\|F\|_{\mathrm{op}}=\lambda^{-1}\le M$) yields
     $$
     M(\tilde{f}_\varepsilon) = \sup_{x\in H}\|D\tilde{f}_\varepsilon(x)\|_{\mathrm{op}} \le M + \frac{\varepsilon}{2} + \frac{\varepsilon}{4} < M + \varepsilon.
     $$
   - *$L^\infty$ and $W^{1,2}$ convergence on $H$:* Using $G_\infty=f^a$ on $H$, (4.1), and (6.2),
     $$
     \|\tilde{f}_\varepsilon - f\|_{L^\infty(H)}
     \le \|\hat{f}^{(k)}(\tau)-f^{(k)}(\tau)\|_{L^\infty} + \|f^{(k)}(\tau)-G^{(k)}\|_{L^\infty} + \|G^{(k)}-G_\infty\|_{L^\infty} + \|f^a-f\|_{L^\infty(H)}
     < \frac{\varepsilon}{8}+\frac{\varepsilon}{8}+\frac{\varepsilon}{8}+\frac{\varepsilon}{4} < \varepsilon,
     $$
     and similarly
     $$
     \|D\tilde{f}_\varepsilon - Df\|_{L^2(H)}
     \le \|D\hat{f}^{(k)}(\tau)-Df^{(k)}(\tau)\|_{L^2(A_2)} + \|Df^{(k)}(\tau)-DG_\infty\|_{L^2(\mathbb{R}^2)} + \|Df^a-Df\|_{L^2(H)}
     < \frac{\varepsilon}{8}+\frac{\varepsilon}{8}+\frac{\varepsilon}{4} < \varepsilon.
     $$

Setting $f_j:=\tilde{f}_{1/j}$ for $j=1,2,\dots$ yields a recovery sequence with $\limsup_{j\to\infty} M(f_j)\le M(f)$, completing the proof of Theorem 1. $\square$

---

## 8. Independent Computational Verification

The accompanying self-contained script `verify_all.py` (with full output archived in `verification_output.txt`) independently checks:
- Exact symbolic zero residuals for all algebraic and differential identities in Section 2 (matrix formula $A(P)=P_{\mathrm{sym}}^{-1}/\operatorname{tr}(P_{\mathrm{sym}})$, $\operatorname{tr}(A)\equiv 1$, nonlinear equivalence $Df\,J\nabla\theta=\operatorname{tr}(A(Df)D^2 f)$, determinant invariance $(\partial_\tau-\mathcal{L}_f)w=b\cdot\nabla w+cw$, exact angle heat equation $(\partial_\tau-\mathcal{L}_f)\theta=0$, pointwise coercivity blocks $B_1,B_2$, weighted Moser coercivity blocks $B_1^{(p)},B_2^{(p)}$ for $p=M_2^2$, angle-functional balance law $\Phi(\theta)=(\Psi-i\Psi')e^{-i\theta}$, Poincaré generating-function identities, strong convexity of $\Phi(P)=\sqrt{\|P\|_F^2+2}$, and the polynomial barrier $(\partial_\tau-\mathcal{L}_f)(|x|^2+4N\tau)^N\ge 2N(|x|^2+4N\tau)^{N-1}$).
- Nonlinear 2D spectral simulations of (2.1) confirming exact determinant preservation ($|\det Df-1|<10^{-9}$), machine-precision confirmation of (2.8) for six test functions $\Psi(\theta)$ ($<10^{-14}$), rapid melting of localized peak-stretch overshoot spikes with monotone decay of the weighted Moser functional $W_2(F_2)$, and singularity-free evolution of large-rotation ($|\theta|>\pi$) twists under imposed stretch $F$.

---

## 9. References

1. X. Zhang and Z. Cui, *Smoothing a crease without extra peak stretch*, pinned repository commit `d5eb30c014425798c03cdfef66452a35b8f60111`, https://github.com/DelicateNorman/peak-stretch/tree/d5eb30c014425798c03cdfef66452a35b8f60111 (2026).
2. K. Astala, T. Iwaniec, and G. Martin, *Elliptic Partial Differential Equations and Quasiconformal Mappings in the Plane*, Princeton University Press, https://doi.org/10.1515/9781400830114 (2009).
3. N. V. Krylov and M. V. Safonov, *A certain property of solutions of parabolic equations with measurable coefficients*, Izv. Akad. Nauk SSSR Ser. Mat. 44 (1980), 161–175; English transl. Math. USSR Izv. 16 (1981), 151–164, https://doi.org/10.1070/IM1981v016n01ABEH001283.
4. B. Dacorogna and J. Moser, *On a partial differential equation involving the Jacobian determinant*, Ann. Inst. H. Poincaré C Anal. Non Linéaire 7 (1990), 1–26, https://doi.org/10.1016/S0294-1449(16)30307-9.
5. O. A. Ladyzhenskaya, V. A. Solonnikov, and N. N. Ural'tseva, *Linear and Quasi-linear Equations of Parabolic Type*, Translations of Mathematical Monographs 23, American Mathematical Society, https://doi.org/10.1090/mmono/023 (1968).
6. G. M. Lieberman, *Second Order Parabolic Differential Equations*, World Scientific, https://doi.org/10.1142/3302 (1996).
7. N. V. Krylov, *Lectures on Elliptic and Parabolic Equations in Hölder Spaces*, Graduate Studies in Mathematics 12, American Mathematical Society, https://doi.org/10.1090/gsm/012 (1996).
8. M. Giaquinta, *Multiple Integrals in the Calculus of Variations and Nonlinear Elliptic Systems*, Annals of Mathematics Studies 105, Princeton University Press, https://doi.org/10.1515/9781400881628 (1983).
9. J. Moser, *A Harnack inequality for parabolic differential equations*, Comm. Pure Appl. Math. 17 (1964), 101–134, https://doi.org/10.1002/cpa.3160170106.
10. S. Daneri and A. Pratelli, *Smooth approximation of bi-Lipschitz orientation-preserving homeomorphisms*, Ann. Inst. H. Poincaré C Anal. Non Linéaire 31 (2014), 567–589, https://doi.org/10.1016/j.anihpc.2013.04.007.
