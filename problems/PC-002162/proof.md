# Leading strong-coupling angle splitting for scalar and pseudoscalar fields in a 16-mode ball

Retain both real functions M and Π pointwise. A constant axial rotation only fixes the phase of their leading projected coefficient. The orthogonal part of Π must still be varied.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9925#issuecomment-8114993273) identified the missing field and suggested the order of its correction. Its example at g = 1 concerns the instability of zero, with reported temperatures 1.700042 versus 1.700031. No general-coupling global edge follows from that instability alone.

Here is an asymptotic result at one specified cutoff. It includes an analytic sign determination in a controlled strong-coupling regime. There is no assumption that the mass is spatially uniform. The sign is a property of this prescription. In particular, imposing a boundary introduces a length scale in addition to the local thermal invariants.

## Regulated problem and answer at arbitrary angle

Use units $\hbar=c=k_B=1$, one four-component species and the chiral NJL saddle with $\Pi=-g\langle\bar\psi i\gamma^5\psi\rangle$, with $M=-g\langle\bar\psi\psi\rangle$. Flavor and color multiplicity can be absorbed into $g$ for the per-copy condensate. At time zero on a ball of radius $R$, put $N=1-az$, $\mathbf a=a\hat z$, $\mathbf\Omega=w(\sin\theta,0,\cos\theta)$ and require $R(a+w)<1$. Carry the ball along the Killing flow. Its norm squared divided by the central inverse temperature squared is $N^2-|\mathbf\Omega\times x|^2>0$, preserved along the flow. The lapse gives the equal-time energy weight and the rotation is tangential.

Cut off the scalar Dirichlet wavenumbers of the ball at $5/R$, tensoring with the full spin space. This keeps precisely the first s and first p multiplets. This is a spatial Galerkin UV prescription for the fermion, with no continuum Dirac Dirichlet spectral assumption. Denote the real orthonormal orbitals by $\phi=(s,p_x,p_y,p_z)$ with $s\propto j_0(\pi r/R)$ and $p_i\propto j_1(\xi r/R)x_i/r$, $\xi$ the first positive zero of spherical Bessel $j_1$. Choose positive radial normalizations. Write $P$ for this projection, $D_M=\int N M\phi\phi^t d^3x$ and
\[
 H=K+\mathcal B(M,\Pi),\quad \mathcal B(M,\Pi)=\beta_D D_M+i\beta_D\gamma^5 D_\Pi,\quad K=P\{N,\boldsymbol\alpha\cdot p\}P/2-\mathbf\Omega\cdot(\mathbf L+\mathbf S),
 \qquad p=-i\nabla.
\]
$\beta_D$ is the Dirac mass matrix. The symmetric derivative, including the derivative of $N$, follows by integrating the symmetric energy density against the lapse. This realizes the time-zero boost and rotation combination in the question. The matrices are Hermitian by the vanishing boundary values. No commutation between boost and rotation is used.

Use the sea of the comoving generator, cutting off the zero-temperature part along with the thermal part and subtracting a mass-independent reference. In particular each eigenvalue contributes $-|E|/2-T\log(1+e^{-|E|/T})$. This implements the Rindler-type choice of [Zhu et al.](https://arxiv.org/abs/2511.03230), with a different finite UV regulator than their Eq. (64). No acceleration-dependent Minkowski sea correction is added. With $\|M\|_N^2=\int NM^2$ the exact subtracted potential is
\[
 F_T(M,\Pi)=(\|M\|_N^2+\|\Pi\|_N^2)/(2g)-T\operatorname{Tr}\{\log\cosh(H/2T)-\log\cosh(K/2T)\}.
\]
The trace includes spin. The solution is the minimum over two copies of the real span of $\phi_i\phi_j$ (discard linear dependencies). Orthogonal components cost a positive square and do not enter $H$. The gap and exact global restoration criterion are
\[
 M_j(x)=\tfrac g2\operatorname{tr}_D[\Gamma_j\,\phi(x)^t\tanh(H/2T)\phi(x)],\quad
 (M_1,M_2)=(M,\Pi),\quad (\Gamma_1,\Gamma_2)=(\beta_D,i\beta_D\gamma^5).
\]
\[
 \frac1g\ \ge\
 \sup_{\|U\|_N^2+\|V\|_N^2=1,t>0}\frac{2T}{t^2}\operatorname{Tr}\log\cosh[(K+t\mathcal B(U,V))/2T]
 -\frac{2T}{t^2}\operatorname{Tr}\log\cosh(K/2T)
\]
where **both terms** on the right are inside the supremum. Equality allows coexistence. This supplies a finite angle-dependent boundary even away from a continuous transition. The gap is the derivative of $F_T$ and the condensate pair is the negative minimizing pair divided by $g$. The matrix log-cosh trace is Lipschitz with a bound linear in $t$ after multiplication by $T$, so the quotient vanishes uniformly at infinity. At zero use its continuous limit by the simultaneous sign reversal implemented by $\gamma^5$.

## Explicit shift and onset

Define the top simple eigenvalue $\lambda=\max_{\|U\|_N=1}\operatorname{tr}D_U^2$, the unit positive maximizing function $u$, and $D=D_u$. Here $\operatorname{tr}$ acts on orbitals. The kernel in measure $N\,d^3x$ is $(\phi(x)^t\phi(y))^2$, strictly positive almost everywhere, proving simplicity and positivity by the Rayleigh principle. In orbital order $s,x,y,z$ write
\[
 D=\begin{pmatrix}d_0&0&0&b\\0&d_t&0&0\\0&0&d_t&0\\ b&0&0&d_z\end{pmatrix},
 \qquad B=\beta_D D,\quad
 C_\theta=4\operatorname{Tr} K^2 B^2+2\operatorname{Tr} KBKB .
\]
For fixed geometry as $g\to\infty$, the central restoration temperature is
\[
 T_c(\theta)=g\lambda-\frac{C_\theta}{96g\lambda^2}+O(g^{-3}),\quad
 T_c(\theta)-T_c(0)=
 -\frac{w^2\sin^2\theta}{6g\lambda^2}
 [(d_z-d_t)(d_z+2d_t)+b^2]+O(g^{-3}).
\]
In particular at fixed nonzero acceleration and rotation a fixed nonparallel orientation lowers this boundary for sufficiently large $g$. The splitting starts at mixed order in the two fields. Just below this transition, fixing the global phase and writing the pair amplitude along a critical unit vector $u_\theta=(u,0)+O(g^{-2})$ as $t$, one gets
\[
 \lim_{T\uparrow T_c}\frac{t^2}{T_c-T}=
 \frac{48\lambda T_c}{\operatorname{Tr}B^4}(1+O(g^{-2})),\qquad
 (\langle\bar\psi\psi\rangle,\langle\bar\psi i\gamma^5\psi\rangle)=\mp |t|u_\theta/g+O(|t|^3)
\]
at fixed large $g$. Thus at temperatures between the split transitions only one orientation may remain ordered.

### Proof

Expand $T\log\cosh(H/2T)=H^2/(8T)-H^4/(192T^3)+O(T^{-5})$ at bounded fields. In the quadratic coefficient the four adjacent and two alternating placements give precisely $C_\theta$. The two mass matrices are Hermitian involutions with zero mutual trace. Thus $\operatorname{Tr}\mathcal B(U,V)^2=4\operatorname{tr}(D_U^2+D_V^2)$. The leading Hessian has a two-dimensional lowest eigenspace spanned by $(u,0),(0,u)$, separated from its complement by $(\lambda-\lambda_2)/T$ where $\lambda_2<\lambda$ is the next orbital kernel eigenvalue. Since $[\gamma^5,K]=0$, conjugation by $\exp(i\varphi\gamma^5/2)$ rotates the pair globally and preserves the potential. Each symmetric Hessian block restricted to that plane is therefore scalar. Its fourth-trace correction can be evaluated on $(u,0)$ and gives exactly the displayed $C_\theta$. Off-plane couplings are $O(T^{-3})$. The complementary resolvent near the lowest eigenvalue has norm $O(T)$ by the gap, so the Schur correction is $O(T^{-5})$ and the eigenvector admixture $O(T^{-2})$. This proof allows scalar and pseudoscalar mixing with different orbital profiles. The exact doublet remains degenerate by global rotations. Consequently the lowest eigenvalue is
$1/g-\lambda/T+C_\theta/(96T^3)+O(T^{-5})$. Its zero gives the stated temperature. This is the global restoration edge for large $g$. Indeed the scalar second derivative of $T\log\cosh(E/2T)$ is at most $1/(4T)$, so its trace Hessian obeys the same bound in Frobenius norm by divided differences. Hence, by the two-field trace norm identity, no ordering above $g\lambda$. For $T/g$ near $\lambda$, rescale $(M,\Pi)=gY$ and divide the potential by $g$. Coercivity is uniform by the Lipschitz bound. At $T/g=\lambda$ the limiting potential has unique minimum zero since $\log\cosh x<x^2/2$ off zero. All competing minima approaching this ratio must therefore have $Y\to0$. On the complement of the leading plane the scaled Hessian is strictly positive. Eliminating this complement analytically by stationarity leaves an analytic rotation-invariant expansion in the squared radius of the critical plane with positive quartic coefficient, in original units $\operatorname{Tr} B^4/(192T_c^3)+O(T_c^{-5})$. There is no cubic term, and in the critical eigenbasis the eliminated variables start at cubic order. The Hessian slope is $\lambda/T_c^2+O(T_c^{-4})$, so a possible $O(T_c^{-5})$ change relative to the scalar-only calculation moves the zero by at most $O(g^{-3})$. Differentiating the reduced expansion proves the onset formula and excludes a preempting first-order change near the edge.

For the splitting, time reversal changes $w$ to $-w$, eliminating the linear term. The spin square is isotropic and the mixed spin-orbital trace vanishes. The remaining rotation contribution along $i$ is
$8w^2(2\operatorname{tr}L_i^2D^2+\operatorname{tr}L_iDL_iD)$.
For $i=z$ the parenthesis is $6d_t^2$, and for $i=x$ it is $2(d_t^2+d_z^2+b^2)+2d_t d_z$. Axial symmetry kills cross terms. This proves the coefficient.

Finally the positive eigenfunction can be obtained by iterating the kernel from the constant. If a current iterate is $A(r)-B(r)\cos\vartheta+C(r)\cos^2\vartheta$ with nonnegative coefficients, multiplication by $N$ produces an even part $A+(C+arB)\cos^2\vartheta$ and a nonpositive odd part in the northern hemisphere. Thus $D_{sz}\le0$, $D_{zz}\ge D_{xx}$ by spherical integration, and the next iterate $\phi^tD\phi$ has the same coefficient signs. The limiting positive function has $b<0$ when $a>0$ from the lapse term itself. Hence the bracket is strictly positive. At small $a$, reflection and analyticity give $b=O(a)$ and $d_z-d_t=O(a^2)$, with a strictly nonzero linear term in $b$ by the same integral. At $a=0$ the angle has no effect exactly.

This is a finite-cutoff mean-field transition. Neither a universal sign at phenomenological couplings nor spontaneous symmetry breaking in an exact finite quantum trace is implied.
