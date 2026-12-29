# Strong Scott limit in the presence of a self-generated field

**Answer.** Write $n=Z_{\rm tot}$, $\theta=n/c$, $z_i=Z_i/n$, $\gamma_i=\theta z_i$. For every fixed finite set of distinct scaled centers and positive charge fractions in the question with $\max_i\gamma_i<2/\pi$, every $i$ and every $u\in C_c^\infty(\mathbb R^3)$,
\[
 \lim_{n\to\infty}\int c^{-3}\rho(R_i+y/c)u(y)\,dy
 = 2\,\mathrm{Tr}_{L^2(\mathbb R^3)}(P_i u P_i),\qquad
 P_i=1_{(-\infty,0)}\big(\sqrt{1+p^2}-1-\gamma_i/|y|\big).
\]
The trace equals the integral against the density of the filled scalar bound orbitals. The factor two counts spin. The proof also applies to arbitrary normalized mixed states and fields within $o(c^2)$ of the joint infimum. It does not require existence of a minimizing field for each $n$.

We write the field cost as $b c^2\int |\operatorname{curl} A|^2$ with **any fixed $b>0$**. In particular the statement with $b=1/(8\pi^2)$ and the usual normalization $b=1/(8\pi)$ have the same limit. [Challenge #13830](https://github.com/OpenRSI-Foundation/physics-commons/issues/13830) flagged the different coefficients. The distinction changes the finite-$n$ functional. Below we use the explicitly coefficient-independent asymptotics at strict subcriticality.

## 1. Energy inputs and units

Use $y=c(x-R_i)$, divide energies by $c^2$, and omit state-independent nuclear repulsion. Put
\[
 a(y)=A(R_i+y/c)/c,\quad Y_j=c(R_j-R_i),\quad
 T_a=\sqrt{1+(\sigma\cdot(p+a))^2}-1,\quad T=T_0,
 \quad W_n=\sum_j\gamma_j/|y-Y_j|.
\]
All one-body operators below act on two-spinors, unless a scalar trace is specified. The scaled field cost is $bc\int|\nabla a|^2$ by the Coulomb gauge. Let $g$ be the scaled one-body matrix, $0\le g\le I$, $\mathrm{Tr}\,g=n$. The scaled energy of the given state is
\[
 {\cal E}_b=\mathrm{Tr}\,(T_a-W_n)g+
 c^{-1}\big\langle\sum_{k<l}|y_k-y_l|^{-1}\big\rangle+
 bc\int|\nabla a|^2.
\]
Write $E_b$ for its infimum. For the neutral TF minimizer with two spin states let $\tau(y)=c^{-3}\rho_{\rm TF}(R_i+y/c)$,
\[
 U_n=c^{-1}\tau*|\cdot|^{-1},\qquad
 d_n=(2c)^{-1}\iint\tau(x)\tau(y)|x-y|^{-1}\,dx\,dy,\qquad
 H_n=T-W_n+U_n.
\]
TF scaling gives $d_n=O(n^{1/3})$ and $\|U_n\|_\infty=O(n^{-2/3})$ since the fixed rescaled density belongs to $L^1\cap L^{5/3}$. Distances between different $Y_j$ grow as $n^{2/3}$. Let $D_-$ denote the positive negative part of a self-adjoint operator $D$.

We use three consequences of [Erdős, Fournais and Solovej (EFS), Theorems 1.1, 1.2, 2.1 and the paragraph immediately following (2.14)](https://arxiv.org/pdf/1112.0673).
\[
 E_b-E_{b/2}=o(1),\qquad E_b\le-\mathrm{Tr}(H_n)_--d_n+o(1),\qquad
 \mathrm{Tr}\,(qT-W_n+U_n)_-=O(n^{1/3}) \tag{1}
\]
for some fixed $q<1$ close to one. In particular $E_b=O(n^{1/3})$. Here are the hypotheses and normalizations behind these uses.

* Theorem 1.2 gives the field-free TF and Scott terms for each fixed positive coefficient. The remark after (2.14) explicitly allows replacing the constant in the field cost. The fixed scaled geometry, $\alpha=1/c$ and strict margin below $2/\pi$ at **each** nucleus are exactly what is required.
* To check the trace bounds, choose $\theta<k<2/(\pi\max z_j)$ and $q<1$ such that $k\max z_j/q<2/\pi$. Use $h=\sqrt k\,n^{-1/3}$, $\beta=(\theta/k)h$ and the TF coordinates $n^{1/3}x$. In physical units $qT-W_n+U_n$ after multiplication by $c^2$ is unitarily equivalent to $qn^{4/3}/k$ times the field-free operator in EFS (2.14) with $\widetilde\kappa=k/q$. In particular $\beta<h$. Take the zero-field trial in that theorem's infimum. EFS use **negative** signed traces, so this gives a lower bound on the signed trace. It is $-O(n^{7/3})$ before division by $c^2$, proving the last estimate. For $q=1$ the leading phase integral minus the physical TF self-energy gives the TF minimum, as in EFS (2.15), and the Scott term is $2\sum_j Z_j^2 S_2(\gamma_j)$ since $\beta h^{-1}k z_j=\gamma_j$. The remainder $o(n^{4/3}h^{-2})/c^2$ tends to zero. This gives precisely the middle inequality of (1).

A near minimizer now obeys
\[
 (b/2)c\int|\nabla a|^2\le{\cal E}_b-E_{b/2}=o(1),\qquad
 \|a\|_6^2=o(1/n). \tag{2}
\]
The second estimate uses the homogeneous Sobolev inequality.

## 2. Removing the field in the actual state

Set $K=\mathrm{Tr}\,Tg$. The free and magnetic kinetic form domains agree for each $a\in L^6$: multiplication by $\sigma\cdot a$ is infinitesimally bounded relative to $\sigma\cdot p$ by Hölder and interpolation, so the first-order domains are $H^1$, and interpolation gives the common square-root domain $H^{1/2}$. The strictly subcritical Coulomb singularities are form bounded with relative bound below one by localization and Kato's inequality (also see §3). Hence $K$ is finite.

The homogeneous embedding $H^{1/2}\to L^3$ gives $\|(\sigma\cdot a)f\|^2\le B\langle f,|p|f\rangle$ with $B=C\|a\|_6^2$. For $0<h'<1/4$, $B/h'$ small, the squared magnetic operator plus one is bounded below in forms by
\[
 1+(1-h')p^2-(B/h')|p|>0 .
\]
Take the operator-monotone square root. Comparing scalar multipliers by rationalizing the difference gives
\[
 T_a\ge (1-2h')T-(B/h')\,|p|/\sqrt{1+p^2}.
\]
Indeed the denominator in the difference is at least $\sqrt{1+p^2}$ and $p^2/\sqrt{1+p^2}\le2T$. By Cauchy–Schwarz,
\[
 \mathrm{Tr}\,T_a g\ge (1-2h')K-C(B/h')\sqrt{nK}, \tag{3}
\]
using $p^2/(1+p^2)\le 2T$.

The [Lieb–Oxford inequality](https://arxiv.org/pdf/2203.12473) and Coulomb positivity applied to the difference of the state density and $\tau$ imply
\[
 {\cal E}_b\ge \mathrm{Tr}(T_a-W_n+U_n)g-d_n
   -C c^{-1}\mathrm{Tr}(|p|g). \tag{4}
\]
Indeed $\int\rho_g^{4/3}\le C\mathrm{Tr}|p|g$ by the fermionic kinetic inequality. To see this, split each occupied orbital at momentum magnitude $s$. The low-frequency density is bounded by $C s^3$ by $g\le I$ and the diagonal of the momentum cutoff. The high-frequency density is therefore at least $(\sqrt{\rho_g}-C s^{3/2})_+^2$ by the triangle inequality in the weighted spin-orbital sum. Integrating first over $s>0$ yields the assertion. Also $\mathrm{Tr}|p|g\le K+\sqrt{2nK}$ from $|p|=\sqrt{T^2+2T}$.

Take fixed $2h'<1-q$. Combining (1), (3) and (4) gives
\[
 (1-q-2h')K\le O(n^{1/3})+C(B/h')\sqrt{nK}+C c^{-1}(K+\sqrt{nK}).
\]
Absorbing by Young's inequality and (2) yields $K=O(n^{1/3})$. Thus the last error in (4) is $O(n^{-1/3})$. Now choose $h'=n^{-1/3}\sqrt{n B+n^{-1}}$. It tends to zero, $h' K=o(1)$, and
\[
 (B/h')\sqrt{nK}\le C\,nB/\sqrt{nB+n^{-1}}=o(1).
\]
In particular $B/h'$ is small as required. We have proved in the **same** state
\[
 \mathrm{Tr}\,H_n g\le-\mathrm{Tr}(H_n)_-+o(1). \tag{5}
\]
The field energy is discarded only after its smallness has been used to control the kinetic term.

## 3. Strong spectral limits near one center

Fix real $u\in C_c^\infty$, $\lambda_n\to0$, and put
\[
 L_n=H_n-\lambda_n u,\qquad C_i=T-\gamma_i/r,\qquad
 V_n=L_n-C_i,\qquad P_n=1_{(-\infty,0)}(L_n),\quad P=1_{(-\infty,0)}(C_i).
\]
Here $P=P_i\otimes I_2$. On each fixed compact set $\|V_n\|_\infty$ tends to zero, although globally $V_n$ has remote singularities.

Uniformly for large $n$, $L_n\ge a_0 |p|-C_0$ for some $a_0>0$. Use translates of smooth fixed cutoffs equal to one within distance one of each center and supported within distance two. Complete to a smooth quadratic partition of unity (use cosine and sine of a smooth step). The supports near distinct centers are disjoint. The localization error for $T$ is bounded, since $[T,\chi]$ is bounded for smooth compactly supported cutoffs by Fourier convolution with $|k||\widehat\chi(k)|$, and the complementary cutoff differs from one by a sum of fixed translates. Apply $\gamma_j/r\le(\pi\gamma_j/2)|p|$ in the corresponding piece, and bound all other potentials there by constants. This proves the assertion since $T\ge|p|-1$ and the same commutator bound holds for $|p|$.

For sufficiently large $d>0$, $(L_n+d)^{-1}$ converges strongly to $(C_i+d)^{-1}$. Indeed both shifted forms are uniformly coercive on $H^{1/2}$. For fixed $f\in H^{1/2}$, each remote Coulomb form on $f$ tends to zero by approximation by compactly supported smooth functions and the translation-uniform Kato estimate. Cauchy–Schwarz for the positive Coulomb forms then gives $V_n f\to0$ in $H^{-1/2}$, including the uniformly small bounded terms. Apply the form resolvent identity with $f=(C_i+d)^{-1}v$.

Zero is not an eigenvalue of $C_i$. As in [PC-14053](https://github.com/OpenRSI-Foundation/physics-commons/issues/13955), write $C_i=H+g_0(|p|)$ with $H=|p|-\gamma_i/r$ and $g_0(s)=\sqrt{1+s^2}-1-s$. The dilations $D_t f=e^{3t/2} f(e^t\cdot)$ satisfy $HD_t=e^tD_t H$ by homogeneity of the closed form. For a putative zero mode $f$, divide $\langle f,[C_i,D_t]f\rangle=0$ by $t$ and take $t\to0$. Since $s g_0'(s)$ is bounded, this gives $\langle f,(1-(1+p^2)^{-1/2})f\rangle=0$, forcing $f=0$. Consequently $P_n\to P$ and $F_n=(L_n+d)P_n\to F=(C_i+d)P$ strongly, by the spectral theorem with the common lower bound. These are uniformly bounded self-adjoint operators.

## 4. Local trace convergence despite the other singularities

Write $R=(C_i+d)^{-1}$ and $\mathfrak S_p$ for the Schatten classes. For a smooth compact cutoff $\chi$, both $R\chi$ and $R[C_i,\chi]$ are in $\mathfrak S_4$. We give details.

The [Frank–Merz heat bounds, §2.2, Eqs. (2.10)–(2.11)](https://arxiv.org/pdf/2604.04010) give, for $0<t\le1$,
\[
 K_{C_i}(t;x,x)\le C e^t t^{-3}(1+t/|x|)^2
\]
per spin, with a singularity exponent at most one on each kernel variable. The same expression bounds the kernel for larger $t$ after adjusting $C$. Integrating against $t^3e^{-dt}/6$ on any bounded ball (take $d>1$ sufficiently large) gives $\mathrm{Tr}\,M R^4 M<\infty$ for its indicator $M$. This use of the diagonal follows also by factoring the semigroup into two half-time kernels. Since $(M R^2 M)^2\le M R^4 M$, $R M\in\mathfrak S_4$.

For cutoffs $\eta=1$ on a neighborhood of $\operatorname{supp}\chi$, both $(1-\eta)[C_i,\chi]$ and $[C_i,\chi](1-\eta)$ are Hilbert–Schmidt. The commutator is $[T,\chi]$ and the off-diagonal kernel of $T$ is bounded by $C|x-y|^{-4}$. Indeed the square-root subordination integral away from the diagonal is bounded by a constant times $\int_0^\infty s^{-3}e^{-|x-y|^2/(4s)}ds$. The two supports here are separated and one is bounded. Splitting at $\eta$ on the left proves the second $\mathfrak S_4$ assertion using also the global commutator bound in §3.

Use the identity
\[
 \chi P_n=R\chi F_n+R[C_i,\chi]P_n-R\chi V_n P_n. \tag{6}
\]
It holds initially as an identity of forms since the cutoffs preserve $H^{1/2}$ and on their support $V_n$ is bounded for large $n$. The right side applies the resolvent to $L^2$ functions. Each of the first two terms converges in $\mathfrak S_4$ by finite-rank approximation and strong convergence of the adjoint right factors. The last tends to zero in $\mathfrak S_4$, inserting a fixed bounded support indicator after $\chi$ before multiplication by $V_n$. Thus $\chi P_n\to\chi P$ in $\mathfrak S_4$ for every such cutoff. Also $\chi F_n=(\chi P_n)F_n\to\chi F$ in $\mathfrak S_4$.

Apply (6) again. On the right of $R\chi$ and $R\chi V_n$ insert $\eta$ before $F_n$ and $P_n$ respectively. On the right of $R[C_i,\chi]$ split $I=\eta+(1-\eta)$. The terms containing $\eta F_n$ or $\eta P_n$ now converge in $\mathfrak S_2$ by $\mathfrak S_4\mathfrak S_4\subset\mathfrak S_2$. The separated remainder has a fixed Hilbert–Schmidt left factor multiplying $P_n$. Therefore
\[
 \|\chi(P_n-P)\|_{\mathfrak S_2}\to0,\qquad
 \mathrm{Tr}(P_n u P_n)\to\mathrm{Tr}(P u P), \tag{7}
\]
where for the second assertion $\chi$ equals one on the support of $u$. This proof uses no angular decomposition of the molecular operator and imposes no radial condition on the test.

## 5. Testing the interacting state

Write $m_n=\mathrm{Tr}\,u g$. By (5), the Pauli bound and the variational principle,
\[
 \lambda_n m_n\le\mathrm{Tr}(L_n)_--\mathrm{Tr}(H_n)_-+r_n
 \le\lambda_n\mathrm{Tr}(P_n u P_n)+r_n
\]
for $r_n\ge0$ tending to zero independently of the test perturbation. For the second bound take any finite-rank subprojection $J\le P_n$. Then
$-\mathrm{Tr}(J L_n J)\le\mathrm{Tr}(H_n)_-+\lambda_n\mathrm{Tr}(J u J)$.
Increase $J$ to $P_n$. The localized trace is finite by §4, proving both finiteness of the perturbed negative trace and the bound. Taking $\lambda_n=\pm(\sqrt{r_n}+1/n)$ and using (7) gives matching upper and lower limits. In the original units this is the claimed statement. Linearity extends it to complex tests.

**Prior work and scope.** EFS and [Bley–Fournais](https://arxiv.org/pdf/2003.06573) address magnetic Scott energies. [Ivrii](https://arxiv.org/pdf/1908.05478) treats field-free strong Scott asymptotics. The comparison with [the earlier critical atom solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/13955) concerns the threshold argument and final variational squeeze. New steps here are removing the field in the given near-minimizing state and iterating a localized resolvent identity to handle remote Coulomb singularities and nonradial tests. The strict margin at each nucleus is essential to the coercivity argument used here.
