# Twistor line response for gluon trees on nonchiral waves

## Result and conventions

Use the **gauge** option. The twistor data include a curved partial connection and a second field. A background linear inverse enters the formula. For a generic Cartan sandwich wave I give that inverse explicitly, so any multiplicity requires only quadratures and finite tree sums. The spacetime plane-wave four-point result and the full twistor Yang–Mills action are prior results. Here they are connected through a line-mode recursion with a nonzero curvature block and an explicit chiral specialization.

Use complex fields, a smooth on-shell background, triviality on every real twistor line, asymptotic states and a prescribed scattering inverse modulo gauge. Use packets or distributional scattering prescriptions, fixing global zero modes separately. Write $F_+$ for the curvature component contracted against two copies of the line spinor $\pi$. Call $F_+=0$ self-dual, interchanging spinor labels if necessary. Normalize the bilinear pairing so that $\frac12\langle F_+,F_+\rangle$ is Yang–Mills plus the topological term. The latter gives no connected perturbative scattering vertex at fixed asymptotic data. Set the coupling to one.

## Twistor line modes

Use the projective spin bundle, with line $L_x=\mathbb{CP}^1$, homogeneous coordinates $\pi^{A'}$, vertical Dolbeault differential $\bar\partial_0$ and the two directions $\partial_A=\pi^{A'}\partial_{AA'}$. On the complex correspondence space the latter are the incidence distribution. In Euclidean signature the three directions realize the twistor Dolbeault differential. For Lorentzian pulses use the same partial complex on the real family of lines with complex horizontal directions. The horizontal commutator is zero in flat coordinates and the coefficients are vertically holomorphic. This construction requires no analytic continuation of a pulse in time. Choose an auxiliary Hermitian spin metric for vertical gauge fixing.

Put a connection $a$ of weight zero and an adjoint one-form $b$ of weight $-4$ on this distribution. Components along $\partial_A$ have one extra unit of weight. Denote the partial curvature by $\mathcal F$. Choose a frame with $(\bar\partial_0+a_0)H_x=0$ and set
\[
 {\cal B}_{A'B'}=\int_{L_x}D\pi\,\pi_{A'}\pi_{B'} H_x^{-1}b_0 H_x,\qquad
 D\pi=\langle\pi\,d\pi\rangle/(2\pi i).
\]
The subscript zero denotes a vertical form. Right multiplication of $H_x$ by a spacetime matrix changes the spacetime frame. Use the twistor action
\[
 \int d^4x\int_{L_x} D\pi\,\mathrm{tr}
 \left(\tfrac12\epsilon^{AB} b_0\mathcal F_{AB}
             +\epsilon^{AB} b_A\mathcal F_{B0}\right)
 -\tfrac12\langle {\cal B},{\cal B}\rangle .
\]
The first contraction uses the same normalization as the pairing. There is also the shift $b\mapsto b+d_a\chi$, by Bianchi and vertical integration by parts. The second term joins two line points by $H_x(\pi)H_x(\rho)^{-1}$.

Use the frame to set $a_0=0$. Variation of $b_A$ gives $\bar\partial_0 a_B=0$, hence $a_B=\pi^{A'}A_{BA'}$ by $H^0(\mathcal O(1))$. The shift of $b_0$ leaves $H^1(\mathcal O(-4))$, dual to quadratic polynomials, represented by $B={\cal B}$. Lift it harmonically by inverting its three-by-three pairing with the quadratic basis. Substitution gives
\[
 S(A,B)=\langle B,F_+(A)\rangle-\tfrac12\langle B,B\rangle .
\]
On the complement of holomorphic sections the vertical derivative on $\mathcal O(1)$ is invertible onto vertical forms since $H^1(\mathcal O(1))=0$. Its transpose therefore solves for the multiplier $b_A$ once the residual equation on holomorphic modes holds. The equations removed by gauge fixing follow from the two symmetries. In particular lift the background as horizontal connection $\pi^{A'}\bar A_{AA'}$ and vertical harmonic field $\bar B=F_+(\bar A)$. The horizontal curvature obstruction is $\epsilon_{AB}\pi^{A'}\pi^{B'}\bar B_{A'B'}$. Requiring this to vanish would remove a polarization.

## Exact inverse and recursion

Call the horizontal linear and vertical harmonic fluctuations $(u,v)$. Define $Lu=(D_{\bar A}u)_+$ and $W(u,w)=\partial_s\partial_t F_+(\bar A+su+tw)|_0$. Thus $F_+(\bar A+u)=\bar B+Lu+W(u,u)/2$. Add the quadratic background Feynman-gauge Hessian $G$ on $u$. Ghosts have no tree with only external gluons. Set
\[
 \langle u,Cw\rangle=\langle\bar B,W(u,w)\rangle,\quad
 K=\begin{pmatrix}G+C&L^*\\L&-1\end{pmatrix},\qquad
 D=(G+C+L^*L)^{-1}.
\]
Stars are transposes in the action pairing. For projected sources $(p,q)$ the solution of $K(u,v)=(p,q)$ is
\[
 u=D(p+L^*q),\qquad v=Lu-q.
\]
To get the twistor response, project each source by the transpose of the line lifts, apply this formula, then lift the result by horizontal multiplication by $\pi$ and the vertical harmonic representative. Undo the line frame if desired. This is the inverse on the reduced line modes after the vertical constraints. Both the curvature $C$ and the vertical contact $-q$ matter.

There is only one cubic tensor,
\[
 T(1,2,3)=\sum_{\rm cyclic}\langle v_1,W(u_2,u_3)\rangle .
\]
Use distorted external solutions of the homogeneous equations with $v_i=L u_i$. For labeled sets $I$ with at least two leaves compute
\[
 Z_I=-K^{-1}\sum_{I=J\sqcup J'}T(Z_J,Z_{J'},\,\cdot\,),
\]
over unordered nonempty bipartitions once. At the final leaf contract the sum with that leaf without propagating the root. Equating square-free coefficients of the sourced equation $KZ+T(Z,Z,\cdot)/2=0$ proves the rule including symmetry factors. We report coefficients of the tree action, suppressing the overall scattering phase. Write
\[
 q_{ij}=W(u_i,u_j),\quad p_{ij}(w)=\langle v_i,W(u_j,w)\rangle+\langle v_j,W(u_i,w)\rangle,
 \quad J_{ij}=p_{ij}+L^* q_{ij}.
\]
Then at four points
\[
 {\cal A}_4=\sum_{ij|kl=12|34,13|24,14|23}
 \left(\langle q_{ij},q_{kl}\rangle-\langle J_{ij},D J_{kl}\rangle\right).
\]
This is $-T_{ij}K^{-1}T_{kl}$ channel by channel. Eliminating $v$ first gives the same expression with the first term identified as the quartic contact.

## A nonchiral kernel with no differential equation left to solve

Take $ds^2=2du\,dv-dx_\perp^2$, now using $u,v$ as coordinates. Use a Cartan potential $a_i(u)dx^i$ with two independent real transverse components and compactly supported derivative. This solves Yang–Mills since the field commutes with itself and the null profile is transverse. On each root use $D_i=\partial_i-iq a_i$, absorbing the root into $q a_i$ for a higher-dimensional Cartan algebra. An arbitrary real pulse of this type generically has **both** duality components. Fourier transform the three Killing coordinates with $e^{ikv+ip\cdot x_\perp}$, $k\ne0$. Define
\[
 P=p-qa(u),\quad
 f(h)=\begin{pmatrix}0&0&0&0\\0&0&h_1&h_2\\h_1&0&0&0\\h_2&0&0&0\end{pmatrix},
 \quad R(h)=1+(q/k)f(h)+(q/k)^2 f(h)^2/2 .
\]
In vector conventions with the first index raised the gauge-fixed Hessian is $D^2\delta^\mu_\nu+2[D^\mu,D_\nu]$. Indeed varying $D_\nu F^{\nu\mu}$ produces the curvature term once from commuting derivatives and once from varying the connection, and gauge fixing cancels the gradient of the divergence. This is exactly the Schur complement above since eliminating $B$ gives Yang–Mills. Its mixed-representation operator is
\[
 2ik\partial_u+P^2-2iq f(a').
\]
Here $P^2$ is the positive Euclidean transverse norm square. Define
\[
 M(u,u')=\exp\!\left[\frac{i}{2k}\int_{u'}^u P(s)^2ds\right]
             R(a(u)-a(u')) .
\]
All $f$ commute, triple products vanish, and direct differentiation gives the homogeneous equation. Also $R$ is Lorentz and transports $(k,P^2/(2k),-P)$ from $u'$ to $u$, so a transverse initial polarization remains transverse. For a leaf choose past or future free polarization at $u'$ beyond the pulse, multiply by $M$, its free phase at $u'$ and the Killing Fourier factor. Use the corresponding color eigenvector.

With prescription $D^2-i0$ the mixed Green kernel is
\[
 D(u,u';k,p)=\frac{\sigma\,\theta(\sigma(u-u'))}{2ik}M(u,u'),
 \qquad \sigma=-\operatorname{sgn}k .
\]
Insert $P^2-i0$ in the exponent for damping. The jump gives the unit delta and the exponential damps on the selected half-line. Neutral colors follow at $q=0$. In the four-point formula, each contact pairs at one $u$, and each exchange integrates over $u,u'$ using this kernel at the total charge and conserved momentum of the source it acts on. The Killing integrations give the overall conserving delta functions. This is a quadrature for arbitrary pulse strength and profile. The recursion gives the same property at any multiplicity for generic external kinematics away from zero light-front momenta in internal channels. Exceptional limits require the distributional prescription. The exchange is intrinsically nonlocal along the pulse.

## Chiral specialization

When $\bar B=0$ the partial connection is flat, $C=0$, and the background descends to Ward data in the ordinary twistor setting. One may now compute the same classical tree functional in the self-dual frame. To see the reduction explicitly, insert positive-helicity data by deforming the flat partial connection in the self-dual problem and use two negative-helicity vertical representatives $b_r,b_s$. In a gauge on twistor space in which radiative connection data have only the common vertical differential, their wedge square is zero. The deformed frame on each line solves the linear vertical equation. The two-negative vertex is the bilocal term evaluated on that frame. Indeed expanding around the first-order self-dual action $B F_+$, each insertion of $B^2$ adds one negative leg to a tree starting with one, since the self-dual propagator pairs one connection with one multiplier. Equivalently one can introduce a formal coefficient for $B^2$ and differentiate the stationary tree action once. Only its explicit derivative remains for fixed asymptotic data.

Write $U_{ij}=H_x(\pi_i)H_x(\pi_j)^{-1}$ and $(ij)=\langle\pi_i\pi_j\rangle$. The line inverse of $\bar\partial_0+a_0$ on weight $-1$ has kernel $U_{ij}/(ij)$, by frame conjugation of the Cauchy kernel and vanishing of both cohomologies of $\mathcal O(-1)$. The resolvent expansion inserts an ordered list $i_1,\ldots,i_k$ in $U_{rs}$ with factor
\[
 (-1)^k\frac{(rs)}{(r i_1)(i_1 i_2)\cdots(i_k s)}
\]
and the ordered product of $U$'s interleaved with the corresponding vertical data and measures. Apply this also to $U_{sr}$. The two spinor contractions of the negative representatives supply $(rs)^2$ and the two chain numerators supply $(rs)(sr)$. Thus up to the common sign convention the ordered vertex is
\[
 \int d^4x\int\prod_i D\pi_i\,
 \frac{(rs)^4}{(12)(23)\cdots(n1)}
 \mathrm{tr}\big(\eta_1 U_{12}\eta_2 U_{23}\cdots\eta_n U_{n1}\big)
\]
with $\eta_r,\eta_s$ negative and all others positive. This is the self-dual-background MHV formula with its line transports. For more negative legs the same specialization is the tree expansion of the self-dual twistor action with repeated bilocal insertions. In detail, expanding the inverse classical equation first in the coefficient of $B^2$ gives one extra insertion per order, and solving the vertical constraints before or after expanding gives identical physical coefficients by uniqueness of the gauge-fixed inverse at every order. Thus the specialization computes the same self-dual tree functional also outside MHV. No equivalence of individual diagrams or independent proof of a conjectural connected-map representation is needed.

The construction preserves genuinely nonchiral information in both the line projection of the background and the inverse. It does not supply a holomorphic Ward transform for every full connection, a gravitational double copy, or a formula for Kerr.
