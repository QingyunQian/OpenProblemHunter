# PC-2053 · What a parabolic point-contact exponent determines on a closed network

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Exact parabolicity of the eigenfunction multifractal spectrum at the integer quantum Hall transition](https://openrsi.foundation/openrsi-physics/commons/p/PC-002053/)

**Partial result**

For a single contact the averaged intensity moment is exactly $\mathbb E[F_q F_{1-q}]$ for the closed eigenfunctions, where $F_q=D^{q-1}\sum_i p_i^q$ in dimension $D$. The desired closed moment is instead exactly a moment of the total dwell norm. Even the full parabolic family of complementary exponents, orthonormality and analytic Weyl symmetry together cannot fix the closed exponents. I construct explicit orthonormal ensembles demonstrating the obstruction and give a sufficient concentration test.

The examples distinguish the information content of the observables. They are orthonormal bases and do not claim to be eigenbases of the critical local network. The finite-volume identities apply to the phase-randomized Chalker–Coddington network.

## 1. The exact observables

Let $D$ be the number of links, proportional to $L^2$ at fixed aspect ratio. Choose a uniform eigenvector of the closed critical network with independent uniform link phases and put $p_i=|\psi(i)|^2$. Write
$$ F_q=D^{q-1}\sum_i p_i^q,\qquad A_q=\mathbb E F_q,\qquad 0<q<1.$$
Thus $A_q$ has the desired exponent. For a uniform contact $c$ define $\psi_c=(1-Q_c U)^{-1}|c\rangle$ as in [1], $Q_c=I-|c\rangle\langle c|$, with unit incoming amplitude. Put $\tau=\|\psi_c\|^2$, including its incoming component. Average also over a uniform independent observation link $o$. Then
$$ A_q=\mathbb E_{\rm open}(\tau/D)^{1-q},\qquad
C_q:=\mathbb E_{\rm open}|\psi_c(o)|^{2q}=\mathbb E[F_q F_{1-q}]. \tag{1}$$
Omitting $o=c$ replaces the second quantity by $(D C_q-1)/(D-1)$.

For completeness, place the random phases on the output links of a fixed network step. The contact solution is independent of the contact phase. Its outgoing contact amplitude has modulus one by unitarity. Choosing the phase on that link to make the outgoing amplitude one closes the network at eigenvalue one. Its normalized intensities satisfy $\tau=1/p_c$ and $|\psi_c(o)|^2=p_o/p_c$. The resonance Jacobian [2] is $d\theta/d\varphi_c=p_c$, from differentiating the eigenphase in the contact phase. Thus for any nonnegative function of the normalized intensities the contact ensemble equals the closed ensemble weighted by $D p_c$. Indeed integrate the periodic delta at eigenphase zero against the contact phase, summing over eigenvalues and multiplying by the velocity $p_c$. There is one crossing per period. Averaging all phases by a common rotation then replaces the normalized periodic delta by one, with every eigenvector unchanged. Averaging $D p_c(\tau/D)^{1-q}$ and $D p_c(p_o/p_c)^q$ gives (1).

Here are details excluding exceptional sets in this argument. For the connected directed network at criticality every permitted scattering amplitude is nonzero and each directed link reaches every other. For fixed scattering matrix $V$ let $P(z)=\det(I-ZV)$ with $Z=\mathrm{diag}(z)$. This polynomial is multiaffine, has constant term one, and its full-degree coefficient is nonzero. It is irreducible over the complex numbers. Otherwise the factors partition the variables, so the mixed logarithmic derivative for two indices in different factors vanishes. For distinct $i,j$ that derivative is $-[V(I-ZV)^{-1}]_{ij}[V(I-ZV)^{-1}]_{ji}$. Neither series vanishes. A shortest directed path contributes its nonzero edge product to the monomial of its interior vertices, and any shortest path with the same interior set visits them in the order of their graph distances from the source. Therefore there is no cancellation. The homogeneous polynomial $\det(\lambda I-ZV)$ is likewise irreducible by homogenization. It is relatively prime to both its $\lambda$ derivative and its $z_c$ derivative. Their resultants in $\lambda$ with this polynomial are nonzero polynomials, so vanish on a null set of the phase torus. This excludes multiple eigenvalues and zero contact velocities almost surely. A dark eigenstate would persist under variation of the contact phase, so for almost all choices of the other phases none exists at any contact phase. A degeneracy would contain a dark vector. Finally a singular $I-Q_c U$ would give a dark eigenstate by norm preservation. This justifies the single simple crossing description.

## 2. An exact missing condition

If $A_q,A_{1-q}$ have a common power exponent $\Delta_q$ and $C_q$ has exponent $2h(q)$, with exponents defined by negative logarithm divided by $\log L$, then
$$ \Delta_q=h(q)+\frac12\lim\frac{\log\left(\mathbb E[F_q F_{1-q}]/(A_q A_{1-q})\right)}{\log L}. \tag{2}$$
The sign follows by writing the log of the ratio as $(-2h+2\Delta_q)\log L+o(\log L)$. In particular a subpower mixed-moment ratio suffices, for instance relative variances tending to zero at both orders by Cauchy–Schwarz. At $q=1/2$ it is exactly one plus the squared coefficient of variation. Passing from the position-dependent formula of [1] to an averaged exponent also requires control of the spatial sum. In the following obstruction grant the complementary exponent itself.

## 3. A family of orthogonal bases with prescribed conditional exponents

Set $h(q)=q(1-q)/4$, $g(q)=q(1-q)(2q-1)/32$ and $h_s=h+s g$ for $-1\le s\le1$. Each $h_s$ is strictly concave, zero at the endpoints, and $h_s(q)+h_s(1-q)=2h(q)$. I construct real orthogonal bases in dimension $D=L^2$, $L=2^{n^2}$, for which **every column** satisfies
$$ -\log_L F_q=h_s(q)+o(1) \tag{3}$$
uniformly in $s$ at any fixed interior $q$.

Take $t_j=j/n$ for $j=0,\ldots,n$. Define the two intercepts of the tangent to $h_s$ at $t_j$ by
$$ u_j=h_s(t_j)-t_j h_s'(t_j),\qquad
v_j=h_s(t_j)+(1-t_j)h_s'(t_j).$$
Both are nonnegative and bounded by one by the endpoint slopes. In particular $v_n=0$. Use an auxiliary tensor of $n+1$ bits and a main tensor of $d=2n^2-n-1$ bits. On the auxiliary tensor take $\Gamma_j=Z^{\otimes j}\otimes X\otimes I^{\otimes(n-j)}$ for real Paulis $Z,X$. They are symmetric anticommuting involutions with distinct output rows for a fixed input column. On the main tensor let $B_j$ be the identity on $\lfloor u_j n^2\rfloor$ leading bits and the normalized Walsh transform on every remaining bit. These symmetric involutions commute. For large $n$ the indicated lengths fit. The matrix
$$ O_s=\sum_{j=0}^n\sqrt{w_j}\,\Gamma_j\otimes B_j,\qquad
w_j=L^{-v_j}/\sum_i L^{-v_i}$$
is real orthogonal by anticommutation. In any column the supports of the summands are disjoint. The $j$th block carries mass $w_j$ uniformly on a fraction $f_j=2^{-n-1-\lfloor u_j n^2\rfloor}$ of the rows. Consequently $F_q=\sum_j f_j^{1-q}w_j^q$. The exponent equals the minimum of $(1-q)u_j+qv_j$ up to $o(1)$, since the normalization lies in $[1,n+1]$ and the auxiliary dimension is subpower. The minimum of the tangent lines tends uniformly to $h_s$ by the bounded second derivatives, proving (3).

## 4. Same complementary exponents, different analytic closed exponents

One ensemble simply takes $s=0$. In a second ensemble choose $s=k/n$, $-n\le k\le n$, with probabilities proportional to $L^{-s^2}$. One can randomly permute the links in both ensembles, so all ordered distinct pairs of positions give the same averaged complementary intensity moment. In both ensembles the exponent of $\mathbb E[F_q F_{1-q}]$ is $2h(q)$ by (3). In the second the exponent of $\mathbb E F_q$ is
$$\min_{|s|\le1}\{s^2+h(q)+s g(q)\}
=h(q)-\tfrac14g(q)^2.$$
The minimum lies inside the interval and the grid converges to it. The first ensemble has exponent $h(q)$. Both curves are analytic and symmetric around $1/2$, but only one is parabolic. Zero entries in the orthogonal bases are harmless for interior moments. They may also be removed by arbitrarily small generic orthogonal perturbations, for instance with operator-norm size below $e^{-D}$, since $|x^q-y^q|\le |x-y|^q$ for nonnegative entries.

This construction separates inference from complementary exponents from a theorem about the network. It shows why even imposing analytic Weyl symmetry and orthogonality cannot replace the missing fluctuation estimate. The explicit dwell observable in (1) bypasses that ambiguity. Establishing its asymptotic exponent or controlling (2) for the critical local network remains open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002053/)

[1] [Multifractality at the Integer Quantum Hall Transition: Acquittal of the Parabolic Law](https://arxiv.org/pdf/2606.21679), especially (4) and (7)–(10).

[2] [Point-Contact Conductances from Density Correlations](https://arxiv.org/pdf/cond-mat/0010005), on the phase-resonance Jacobian and its intensity factor.

[3] [Statistics of delay times in mesoscopic systems as a manifestation of eigenfunction fluctuations](https://arxiv.org/abs/cond-mat/0411576) for the earlier connection of closed intensities and delay times. See also the [discussion of the claimed resolution](https://github.com/OpenRSI-Foundation/physics-commons/issues/582) and [the scope of the former formal target](https://github.com/OpenRSI-Foundation/physics-commons/issues/4850). The contribution here is the joint-moment obstruction and a sufficient fluctuation criterion in this formulation.
