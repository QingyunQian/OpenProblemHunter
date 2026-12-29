# PC-5100 · Smooth physical perturbation towers on the two minimal-coupling Colling–Liu families

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5100) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11205#issuecomment-8173853287) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5454f224aae31436d4c5a7a7e7508f6f4863cf90/problems/PC-005100-5d-emcs-extremal-horizon-exponents)

## Statement

On each regular nonhomogeneous $S^3$ near horizon of Colling and Liu (CL) §§4.3 and 4.4 at $\lambda=1$, with the §4.3 correction checked below, the following stationary biaxisymmetric **linearized five-dimensional solutions** occur. The labels refer to the transported angular equation and $m$ is a root weight, with both azimuthal Fourier numbers zero.

| $m$ | $j$ | Exponent $\gamma$ | Independent real modes constructed |
|---:|---:|---:|---:|
| 1 | every integer $\ge 0$ | $1+j$ | 4 |
| 2 | every integer $\ge 0$ | $2+j$ | 1 |

The modes are smooth at the future horizon and both axes. Multiplicities are lower bounds. Horowitz and Santos (HS), §4.3, already report integer scaling dimensions at minimal coupling and refer to the known solution in their (3.3). The increment here is a construction by polarization, with constraints, regularity and a gauge test, also on the nonhomogeneous §4.3 branch that CL distinguish from CCLP after (4.23). Existence of a positive exponent alone implies neither that its amplitude is nonzero in an exterior solution nor that such an exterior exists.

## Matching the backgrounds

Use the conventions of [CL v3](https://arxiv.org/pdf/2606.26263v3), (2.2) and (2.13), which at minimal coupling agree with [Kunduri and Lucietti (KL)](https://arxiv.org/pdf/1104.2260), (4.1)–(4.2). Reduce on **the two spacelike axial generators** $\partial_{\phi_1},\partial_{\phi_2}$, keeping time in the base. Let $L=(g_{\phi_i\phi_j})$, $\tau=\det L$, $x=2y-1$, $w=1-x^2$. The angular coordinate in the interior can be shifted by a function of radius when changing time slicings, leaving these generators unchanged.

### A denominator in (4.21a)

The PDF of CL v3, p. 23, displays $3\Gamma(y)^2$ in the denominator of the $d\phi_2^2$ term. The regular solution used here has **$3\Gamma(y)$** in that position. Indeed for $y=s^2$ near zero the radial line element starts with $c_2^2 ds^2$ and the printed angular coefficient starts with $s^2$, giving the wrong circumference for generic $c_2$ and a $2\pi$ period. With the correction it starts with $c_2^2s^2$. The other end passes the same test with the roles exchanged.

Here is a field-equation check independent of this conical argument. Write $a=c_1$, $b=c_2$, $z=1-y$, $\Gamma=(ay+bz)^2$, $E=\Gamma/(4yz)$, $s_0=\sqrt{3ab-q^2}$. Use
$$
L=\frac{1}{3\Gamma}
\begin{pmatrix}
a^2(3a^2 y+q^2 z)z & ab(3ab-q^2)yz\\
ab(3ab-q^2)yz & b^2(3b^2 z+q^2 y)y
\end{pmatrix},
\quad K=\frac{2s_0}{q}\binom{b/a}{-a/b},\quad
B_{yi}=\frac{s_0}{2\Gamma}(a^2,b^2)_i,\quad \psi=-q/\Gamma .
$$
In this paragraph a prime means $d/dy$. Since $E\tau$ is constant the horizon Christoffel trace vanishes. With $D_0=E'/(2E)$, $U=-L'/(2E)$ and $T=L^{-1}L'/2$, its nonzero Ricci blocks are $R_{yy}=D_0'-D_0^2-\operatorname{tr} T^2$ and $R_{ij}=(U'-UT-T^TU)_{ij}$. The Hessian blocks of $\Gamma$ are $\Gamma''-D_0\Gamma'$ and $-U\Gamma'$. For the column $B_y=(B_{yi})$ put $P=L^{-1}B_y/E$. The angular divergence in CL (2.12b) is $L(\Gamma P)'$ and $(\star B)_i=\sqrt{E\tau}(-P_2,P_1)_i$. The first part of [the check](verify_all.py) substitutes these blocks symbolically with $a,b,q>0$, $q^2\le3ab$. Both blocks of (2.12a) vanish after moving all terms to one side, as do the angular Maxwell residuals. The mixed metric equations and radial divergence equation vanish by the block form. Equation (2.12c) follows from $K^T B_y=0$ and constant $\Gamma\psi$. Equation (2.14) gives $\alpha=4$. Thus the stated family is independently specified even if the typeset formula changes.

### Base and charge matrix

The angular determinants in §§4.3 and 4.4 respectively give
$$
\tau=\frac{D\,w}{4\Gamma},\qquad
D=\frac{a^2 b^2 q^2}{3}\quad\text{or}\quad
D=a^3 b^3\frac{H(\kappa,1)}{F(\kappa,1)} .
$$
Here $a,b$ still denote $c_1,c_2$, and $F,H$ are CL (4.24b). In the second identity use $H-F=G$ at $\lambda=1$. Restrict throughout to regular parameter ranges with $\Gamma,D>0$. In particular $x$ is a normalized volume coordinate, since the horizon volume density in $(x,\phi_1,\phi_2)$ is $\sqrt D/4$. The base metric $h$ in
$$
g=L_{ij}(d\phi^i+\omega^i)(d\phi^j+\omega^j)+\tau^{-1}h
$$
is, in the static patch of the unit-radius AdS factor,
$$
h=\frac{D}{16}\left[dx^2+w(-r^2 dt^2+dr^2/r^2)\right].
$$
Indeed $r=\rho$ of CL (2.13), $4v=t-1/r$, and the radial pure gradient in the background torus connections is absorbed into the angles. Equivalently, the $\alpha=4$ normalization follows from KL (3.13)–(3.17) and the displayed determinant and $dy^2$ coefficient. This step requires no match to any asymptotically flat solution.

Use the KL (4.3) rescaling for magnetic $b_i$ and electric $\mu$ potentials and denote the twists by $Y_i$. All depend only on $x$ by KL (3.7)–(3.12). For a concrete prescription for the charge matrix, set the five integration constants to zero at $x=0$. In this paragraph primes mean $d/dx$. With orientation $dv\wedge dr\wedge dx\wedge d\phi_1\wedge d\phi_2>0$ the values needed there are
$$
b_i'=B_{yi}/\sqrt3,\qquad
\mu'=-\psi\sqrt D/(2\sqrt3),\qquad
Y_i'=\frac{\sqrt D}{4\Gamma}L_{ij}K^j .
$$
These follow by contracting CL (2.13) as in KL (2.4), (2.5), (2.11). For instance the electric horizontal form is $\Gamma\psi\,dv\wedge dr$ and the magnetic term gives $B_{yi}dx/2$ before rescaling. Build the real symmetric positive matrix $M(L,b,\mu,Y)$ of KL (4.5)–(4.7) and set
$$
N_{\rm orig}=\tfrac12 M(0)^{-1}M'(0)
=\tfrac w2 M(x)^{-1}M'(x).
$$
The check prints the resulting matrix for $c_1=1,c_2=2,q=2$ and verifies the cubic identity $N_{\rm orig}^3=N_{\rm orig}$ as well as both traces. The second equality follows from KL (2.21) on the base above. The trace is zero and $\operatorname{tr}N_{\rm orig}^2=4$ by (2.20) with factor $1/8$ and $R_{xx}(h)=2/w^2$. Moreover $N_{\rm orig}$ is self-adjoint for $M(0)$. Each eigenvalue $\sigma$ yields the power $[(1+x)/(1-x)]^\sigma$ by contracting $M$ on a corresponding eigenvector. Some finite power of $w$ times $M$ is smooth at each end by the scalar formulas in KL (4.6), since the potentials are smooth and $\tau$ has simple zeros. Thus each $\sigma$ is integral as in KL §3.2. Even without a simple-pole assumption the two trace conditions then force two $+1$, two $-1$ and three zeros.

We need a **coset** frame change. In the split symmetric space $G_{2(2)}/SO(4)$ take a constant congruence sending $M(0)$ to the identity. Its tangent space $\mathfrak p$ consists of the symmetric Lie algebra directions. A maximal abelian subspace is the two-dimensional diagonal traceless vacuum block embedded by KL (4.12), since the split rank is two. Every symmetric tangent can be moved there by the compact isotropy. To see this, maximize its trace pairing with a regular element of that plane on the compact orbit. Stationarity under skew generators forces the commutator to vanish by nondegeneracy on the compact algebra, and the regular element has exactly that plane as centralizer in $\mathfrak p$. Permuting the three vacuum indices then gives
$$
N=\operatorname{diag}(1,0,-1,-1,0,1,0),\qquad
M_0=Q^T S^2 Q,\qquad S=\exp(N\operatorname{arctanh}x),\qquad
N_{\rm orig}=Q^{-1}NQ .
$$
This fixes a representative up to the constant stabilizer. Integration constants may be chosen differently, for instance to keep $\mu$ nonzero at both axes. In that case repeat the normalization for that choice of potentials. We use this latter convention for the regularity proof.

## Polarizations and constraints

For each $A$ below let
$$
\delta h=0,\qquad \delta M=Q^TS A S Q\,r^\gamma f(x).
$$
Use three real symmetric vacuum tangents $A_{ij}=\operatorname{diag}(e_{ij}+e_{ji},-e_{ij}-e_{ji},0)$ for $ij=12,23,13$ where $e_{ij}$ are three by three matrix units. Also differentiate KL (4.5)–(4.7) at $L=I$ and $b_i=\mu=Y_i=0$ in $b_1$ and $\mu$. With $E_{ij}$ now denoting **symmetric** seven by seven units (both off-diagonal entries equal to one), these give
$$
A_b=\sqrt2(E_{17}+E_{47})-E_{35}+E_{26},\qquad
A_\mu=-\sqrt2(E_{37}+E_{67})-E_{15}+E_{24}.
$$
They are coset tangents by construction, including after transport by $SQ$. The four $A_{12},A_{23},A_b,A_\mu$ have $[N,[N,A]]=A$, while $A_{13}$ has $[N,[N,A]]=4A_{13}$. They are linearly independent.

Suppressing the outer constant conjugation, the variation of $J=M^{-1}dM$ is
$$
\delta J_x=r^\gamma S^{-1}\big(f'A+[N,A]f/w\big)S,\qquad
\delta J_r=\gamma r^{\gamma-1}S^{-1}AfS,\qquad \delta J_t=0 .
$$
The background has only $J_x=2N/w$. Every displayed variation is off diagonal so all $\delta\operatorname{tr}(J_\alpha J_\beta)$ vanish. This verifies the **whole** linearized base Einstein equation, including the mixed constraint. The current equation is $\partial_x(w\delta J_x)+\partial_r(r^2\delta J_r)=0$. Differentiating the two frame factors cancels the single-commutator derivative and gives
$$
(wf')'-m^2 f/w+\gamma(\gamma+1)f=0,\qquad
f=w^{m/2}C_j^{m+1/2}(x),\qquad \gamma=m+j .
$$
Indeed dividing out $w^{m/2}$ leaves the Gegenbauer equation with eigenvalue $j(j+2m+1)$. The final part of the check evaluates the untransported current directly for four degrees and all five directions.

## Reconstruction at the axes

Here the apparently singular frame factors matter. A nonzero entry $A_{ik}$ connects weights with $|n_i-n_k|=m$, $n_i=N_{ii}$. Its multiplier in $SASf$ apart from the polynomial is
$$
(1+x)^{(m+n_i+n_k)/2}(1-x)^{(m-n_i-n_k)/2}.
$$
Both powers are nonnegative integers for the five tangents. Consequently $\delta M/r^\gamma$ is polynomial in the **original** frame, bounded for $m=1$ and $O(w)$ for $m=2$.

For clarity, all orders below are at one axis, with the displayed radial powers factored out. By KL (4.6)–(4.11), $1/\tau=M_{33}$, and $\mu,\widetilde Y_i=Y_i-\mu b_i,b_i$ are constant linear combinations of ratios $M_{3k}/M_{33}$ (use $k=7,i,3+j$ respectively). Since $M=O(w^{-1})$ we have
$$
\delta\tau=O(w^2),\qquad \delta\mu,\delta b_i,\delta Y_i=O(w).
$$
Also $b^i=M_{i+3,7}/\sqrt2+\mu M_{3,3+i}$ gives $\delta b^i=O(1)$. The choice of integration constants here only needs $\mu(\pm1)\ne0$, attainable by adding a constant. In KL (4.27) the denominator $\tau+\mu^2$ therefore stays nonzero. The numerator is built from $\tau M_{ij}$, $\widetilde Y_i\widetilde Y_j$, $\tau(2+b_k b^k)b_i b_j$ and terms proportional to $\mu\tau b_i b^k$ with a constant alternating symbol. Each variation is $O(w)$ even if $b^i=O(1/w)$. Thus $\delta L=O(w)$. In the primitive basis $(v,u)$ with $v$ the collapsing circle, $L_{uu}$ tends to a positive constant and $L_{vv},L_{vu}=O(w)$. Differentiating the determinant now gives $\delta L_{vv}=O(w^2)$. Since $\delta(\tau^{-1}h_{xx})=O(1)$ and $w$ is proportional to the squared polar distance, the leading angular and radial cone coefficients are unchanged. All these quotients have smooth Taylor expansions at the axes.

It remains to check the connections. KL (2.11), (2.13) and (4.3) give, with a fixed orientation sign for dualization,
$$
d\omega^i=\pm\star_h W^i,\quad W=\tau^{-1}L^{-1}\Omega,\quad
\Omega_i=dY_i-b_i[3d\mu+(b_1db_2-b_2db_1)] .
$$
The linearized curvatures are closed by the twist equations of the reduced system. In the background $W_x=O(1/w)$ by (3.11) or by differentiating the background connections. Since $\delta\Omega_x=O(1)$, $\delta\Omega_r=O(w)$ after stripping $r^\gamma,r^{\gamma-1}$, we obtain
$$
\delta W_x=r^\gamma p(x),\quad p=O(w^{-2}),\qquad
\delta W_r=r^{\gamma-1}q(x),\quad q=O(w^{-1}).
$$
For the first estimate use $L^{-1}\delta L=O(1)$. These bounds can be sharpened **using closure**. The duals of $dx,dr$ have factors proportional to $w,r^2$ respectively, so
$$
(wp)' +(\gamma+1)q=0.
$$
A simple pole of $wp$ would produce a double pole which $q$ cannot cancel. All coefficients are ratios of smooth functions with at most integer poles (in fact rational by the explicit $M_0$). Thus $wp$ is smooth, and then $q$ is smooth too. Integration gives $\delta\omega^i=r^{\gamma+1}a^i(x)dt$ with $a^i$ smooth, since one can divide the $dr\wedge dt$ coefficient by $\gamma+1$ and closure fixes the other component. This is a single choice on the entire open interval extending to both ends.

For the Maxwell field, KL (2.9)–(2.10) give magnetic terms proportional to $db_i\wedge(d\phi^i+\omega^i)$ and an electric horizontal term proportional to
$$
\star_h\left[\tau^{-1}(d\mu+b_1 db_2-b_2 db_1)\right].
$$
Its varied $dx,dr$ coefficients inside the star are at worst $O(1/w),O(1)$ apart from the same radial powers. The dual is therefore smooth. For the magnetic terms $\delta b_v=O(w)$ and the background $b_v$ is constant along the axis, which ensure smoothness of the terms containing $d\phi^v$ in Cartesian polar coordinates. These reconstructions are the inverse spacelike reduction, so the current equations, the base Einstein equations and the dual definitions give the linearized five-dimensional equations on the interior. Smoothness extends them to both axes.

## Future horizon and gauge

Use $V=t-1/r$ and regular angles for which the background $(d\phi^i+\omega^i)$ become $d\varphi^i+k^i r\,dV$ by the usual logarithmic angular shift. Then $dt=dV-dr/r^2$. The varied connections give powers $r^{\gamma+1}dV-r^{\gamma-1}dr$ and the varied electric terms have the same or higher regularity. The remaining base metric perturbation is just a smooth scalar multiple of the background horizontal metric. All extend smoothly for the stated positive integers. In static coordinates every perturbed coefficient in the dilation-invariant coframe has weight $\gamma$, the convention of HS §4.

Finally suppose a linear combination of the constructed modes were pure gauge. Average its generator over the compact torus. Since the background and perturbation are invariant, this retains the same gauge variation and makes the generator commute with both axial fields. The scalars reconstructed from the metric and field strength then vary only by $\xi^x M_0'(x)$ plus shifts from the arbitrary integration constants of the potentials, KL (2.14)–(2.16). The latter depend on $x$ alone, and Maxwell gauge leaves the field strength unchanged. Differentiate in $r$ to eliminate those shifts. Pull the resulting variation back by $Q^{-1}$ and $S^{-1}$ on the two sides. The gauge contribution is diagonal, proportional to $N$, whereas the mode contribution is off diagonal. Independence of the five matrices and nonzero radial derivatives for every $\gamma>0$ force all coefficients to vanish. This also works for finite sums across grades by independence of different radial powers.

The earlier nonminimal and global completion claims remain withdrawn. The construction establishes existence without a completeness assumption on the fixed-base sector.


## Scope of the conclusion

Physical linearized exponents and lower bounds on multiplicities on the minimal-coupling branches, including the nonhomogeneous §4.3 family. Horowitz and Santos already reported integrality at minimal coupling. This supplies explicit constrained polarizations. Completeness, nonminimal spectra and exterior completions remain open.

[Sources and reproduction](README.md)
