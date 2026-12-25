# Actual channel multipliers at order $`1/N`$

This supplement strengthens the spectral part of [the solution](proof.md). The result below controls eigenvalues and collective weights of the exact time-ordered channels, including when the rotation number is irrational. Small residuals of approximate eigenvectors alone would not suffice.

## The result

Fix any elliptic point $`|d|<1`$ of the decision rule in the main solution. Keep $`g,\Omega,\omega_0,\kappa`$ fixed as $`N\to\infty`$. Use the pullbacks

```math
U_{a,b}f=f\circ\varphi(b,a),\qquad U=U_{0,T},
\qquad B_N=\Phi_N(T,0)^* .
```

Here $`U`$ acts on scalar functions on the sphere, whereas $`B_N`$ acts on spin matrices. The adjoint is the complex Hilbert space adjoint. Its spectrum is the conjugate of the state-channel spectrum, also the same set with multiplicities since the channel preserves Hermiticity.

Under conjugacy by a fixed Möbius transformation $`U`$ is a rotation. Let $`G`$ be the compact closure of its powers, and take a smooth strictly positive probability density $`p`$ for which $`G`$ acts unitarily on $`L^2(p\,d\sigma)`$, with $`d\sigma`$ normalized round area. For example transport round area under the conjugacy from the rotation coordinates to the physical sphere. Write $`P_\mu`$ for the orthogonal projection in this space onto $`E_\mu=\ker(U-\mu)`$ for a rotation character $`\mu`$. In rotation coordinates keep the azimuthal indices $`m`$ with $`e^{2\pi i m\nu}=\mu`$, choosing the axis orientation accordingly. In particular at a rational resonance one keeps a whole congruence class.

Form the following operator on the fixed two-dimensional sphere, using normalized Haar measure on $`G`$.

```math
R=\kappa(X_x^2+X_y^2-D_z),\qquad
A_0=\int_0^T U_{0,t}R U_{0,t}^{-1}\,dt,\qquad
A=\int_G H A_0 H^{-1}\,dH .
```

Here $`X_i=(e_i\times n)\cdot\nabla`$ and $`D_i=(e_i-n_i n)\cdot\nabla`$. The sign of the second-order part is that of a heat generator. The following assertions hold.

1. $`A`$ is uniformly elliptic and commutes with $`G`$. If $`z`$ is an eigenvalue of $`A|_{E_\mu}`$ of algebraic multiplicity $`r`$, exactly $`r`$ quantum multipliers, counted algebraically, lie in a sufficiently small fixed disk about $`z`$ in the rescaled coordinate $`N(\lambda/\mu-1)`$ for all sufficiently large $`N`$. They satisfy

```math
\lambda=\mu\big(1+z/N+o(N^{-1})\big).
```

Conversely every sequence with $`1-|\lambda|=O(1/N)`$ has a subsequence of this form. The only coefficient with zero real part is $`z=0`$ for the stationary branch at $`\mu=1`$.
2. In particular, denoting the largest subunit modulus by $`r_N`$,

```math
\lim_{N\to\infty} -N\log r_N
=\min_{z\in\operatorname{spec}(A)\setminus\{0\}}(-\Re z)>0.
```

Divide by $`T`$ for the rate per unit time.
3. Write $`\Pi_{N,z,\mu}`$ for the quantum spectral projection onto this cluster and $`\Pi_{z,\mu}`$ for the Riesz projection of $`A|_{E_\mu}`$ at $`z`$. For the coherent preparation $`P(n)`$ of the main solution, uniformly in $`n`$,

```math
\operatorname{Tr}\!\left(P(n)\Pi_{N,z,\mu}(S^i/S)\right)
\longrightarrow
(\Pi_{z,\mu}P_\mu n_i)(n). \tag{2}
```

The right side is nonzero on an open set for some $`i,z`$ at the fundamental $`\mu=e^{2\pi i\nu}`$ and at its conjugate. Thus actual poles carrying spin weight approach the unit circle with a strictly positive $`1/N`$ damping coefficient. We use the sum of spectral projections when a limiting pole is multiple. At most $`r`$ distinct multipliers make up that sum. Wherever its modulus is bounded below by $`c`$, at least one individual projection has weight of modulus at least $`c/r`$. A projection here includes the whole generalized eigenspace, so no assumption on diagonalizability is needed.

The same spectral argument applies to $`F=\pm I`$ with $`G`$ trivial and only $`\mu=1`$, without the assertion of a nonconstant frequency. These results are pointwise in the drive parameters. The proof does not use a uniform estimate as an elliptic point tends to a parabolic boundary.

## 1. Corrected symbols in both time directions

Set $`\epsilon=1/N=1/(2S)`$ and use the Hilbert–Schmidt norm normalized by $`\tau_N=\operatorname{Tr}/(N+1)`$. Scalar products are antilinear in their first argument. Denote the coherent quantization of the main solution by $`Q_N`$ using the particle index, and the spherical Laplacian by $`\Delta`$ (negative spectrum). The classical velocity acts on functions by

```math
V_t=\omega_0 X_x+h(t)X_z-\kappa D_z,\qquad V_t^\dagger=-V_t-2\kappa n_z .
```

For scalar operators here $`\dagger`$ uses round area, unless a weight is explicitly indicated. The identities in the main solution give **exactly**

```math
\begin{aligned}
\mathcal L_t^* Q_N f&=Q_N\{ V_t f+\epsilon\kappa(X_x^2+X_y^2-D_z-n_z\Delta)f\},\\
\mathcal L_t Q_N f&=Q_N\{ V_t^\dagger f+\epsilon\kappa(X_x^2+X_y^2+3D_z+n_z\Delta-4n_z)f\}.
\end{aligned}
```

In the first line use $`D_xX_y-D_yX_x=n_z\Delta-D_z`$, by expanding the tangent vector fields. In the second, exchange $`S^-`$ and $`S^+`$ in the adjoint dissipator and add $`-\{S^z,\cdot\}`$ before multiplying by $`\kappa/S`$.

Put $`K_N f=Q_N(f-\epsilon\Delta f/2)`$. Since $`[\Delta,V_t]=2\kappa n_z\Delta`$ and $`[\Delta,n_z]=2D_z-2n_z`$, the corrected equations are

```math
\mathcal L_t^* K_N f=K_N (V_t+\epsilon R)f+O(\epsilon^2),
\qquad
\mathcal L_t K_N f=K_N (V_t^\dagger+\epsilon R^\dagger)f+O(\epsilon^2).
\tag{3}
```

Indeed the correction to the first-order coefficient is one half the commutator of $`\Delta`$ with the leading operator in the corresponding line. Errors are in operator norm for fixed smooth $`f`$ and uniformly on bounded smooth families, directly by positivity and unitality of $`Q_N`$.

To compare Hilbert spaces identify matrices isometrically with the round spherical harmonics of degrees $`0`$ through $`N`$. Take the polar identification of $`Q_N`$ so that its image as a function is $`(Q_N^\dagger Q_N)^{1/2} f`$. The latter positive square root refers to the spherical integral operator with kernel

```math
(N+1)\left[(1+n\cdot n')/2\right]^N
```

before taking the square root. Indeed that is $`(N+1)\operatorname{Tr}(P(n)P(n'))`$. The integral eigenvalues on harmonics of degree $`\ell`$ are $`N!(N+1)!/[(N-\ell)!(N+\ell+1)!]`$ for $`\ell\le N`$ and zero otherwise, by integrating against the Legendre polynomial using Rodrigues' formula. Dimension counting now gives the isometric identification. Both $`Q_N f`$ and $`K_N f`$ converge strongly in this identification to $`f`$ for fixed smooth $`f`$. It intertwines rotations, so $`\sum_i\|[S^i,O]\|_2^2`$ has weights $`\ell(\ell+1)`$ in these coordinates. Smooth-function convergence below can use either round or $`p`$-weighted $`L^2`$ because the norms are equivalent.

## 2. A moving energy estimate and compactness

Let $`p_t=U_{0,t}^\dagger p`$ be the transported density, extended periodically. It is smooth with positive minimum. Set $`W_t=Q_N p_t`$. Then, with constants independent of $`N`$ and $`t`$,

```math
cI\le W_t\le CI,\qquad
 \|\dot W_t-\mathcal L_t W_t\|_\infty\le C\epsilon,\qquad
 \|[S^i,W_t]\|_\infty\le C .
\tag{4}
```

These follow from the exact equations and the commutator identity for $`Q_N`$. Here $`\|\cdot\|_\infty`$ on matrices means operator norm.

For $`O(t)=\Phi_N(b,t)^* O_b`$ define

```math
E(t)=\tfrac12\tau_N W_t(O^\dagger O+OO^\dagger),\qquad J=S^- .
```

Thus $`\dot O=-\mathcal L_t^*O`$. Write $`\delta_t=\dot W_t-\mathcal L_t W_t`$. The Lindblad product rule gives

```math
\dot E=\tfrac12\tau_N\delta_t(O^\dagger O+OO^\dagger)
 +\kappa\epsilon\,\tau_N W_t
 \left([J,O]^\dagger[J,O]+[J,O^\dagger]^\dagger[J,O^\dagger]\right).
\tag{5}
```

The unweighted sum of the two squares under the trace is $`2(\|[S^x,O]\|_2^2+\|[S^y,O]\|_2^2)`$. The latter sum has harmonic weights $`\ell(\ell+1)-m^2\ge\ell`$. In particular $`\dot E\ge-C\epsilon E`$, which bounds the backward propagation in normalized Hilbert–Schmidt norm on every bounded time interval, also uniformly on lengths of order $`N`$. Its Hilbert adjoint has the same bound.

Integrating (3) over a period by variation of constants gives for fixed smooth $`f`$

```math
\begin{aligned}
 B_N K_N f&=K_N(U+\epsilon A_0 U)f+O(\epsilon^2),\\
 B_N^\dagger K_N f&=K_N(U^\dagger+\epsilon U^\dagger A_0^\dagger)f+O(\epsilon^2).
\end{aligned} \tag{6}
```

The first estimate holds in operator norm by unital complete positivity, and the second in normalized Hilbert–Schmidt norm by (5). For example the first correction on $`[a,b]`$ is $`\int_a^b U_{a,t}R U_{t,b}f\,dt`$. Substitute the leading solution plus this correction times $`\epsilon`$ into (3). The residual is $`O(\epsilon^2)`$ throughout the interval. For the forward expansion take the round adjoint of this scalar evolution and use the second equation of (3). The same argument on partial periods gives strong convergence of the quantum pullbacks on **any** strongly converging sequence of inputs, even for converging endpoints in $`[0,T]`$, by density and the norm bound.

We will use the following compactness consequence. Suppose $`\|O_N\|_2=1`$, $`|u_N|=1`$, $`u_N\to u`$, and

```math
B_N O_N-u_N O_N=o(1)\ \text{in normalized Hilbert–Schmidt norm},\qquad
|E(T)-E(0)|=O(\epsilon)
```

for $`O_b=O_N`$, $`b=T`$. This holds for a residual $`O(\epsilon)`$, and also for exact eigenvectors with modulus $`1-O(\epsilon)`$ by periodicity of $`W`$. Equation (5) bounds $`\int_0^T\sum_{\ell,m}\ell |O(t)_{\ell m}|^2dt`$ uniformly. Choose a time $`t_N`$ where the integrand is bounded by its average. The harmonic tails there have squared norm $`O(1/\ell_{\rm cut})`$, giving a strongly convergent subsequence after also taking $`t_N`$ convergent. Propagate back from $`t_N`$ to 0 by the preceding paragraph. This proves precompactness of $`B_N O_N`$ and hence of $`O_N`$ itself. Every limit has norm one and satisfies $`UO=uO`$.

## 3. The effective operator has discrete spectrum

The principal quadratic form of $`A_0`$ is the integrated sum of squares of the two rotation fields pulled back along the flow, with positive coefficient $`\kappa`$. Off the equator these two fields already span the tangent plane. The same reasoning works if the trajectory ever leaves the equator. A trajectory remaining there has $`n_y=\kappa/\omega_0`$ from $`\dot n_z=0`$ and constant $`n_x=\pm\sqrt{1-n_y^2}\ne0`$. Thus it is fixed with $`h=0`$. At this point the fields span the vertical tangent line. The linearized velocity sends $`e_z`$ to $`-\omega_0 e_y+\kappa n`$, a nonzero perpendicular tangent. The pulled-back line therefore rotates and spans the plane as time varies. In every case the integral is positive definite, hence uniformly so by compactness. Averaging over $`G`$ preserves ellipticity.

Consequently $`A`$ on $`H^2`$ in round $`L^2`$ has compact resolvent by the elliptic estimate and compact Sobolev embedding. To recall the sector bound, the real principal part can be put in divergence form with smooth real positive definite coefficients, leaving a bounded first-order perturbation from $`H^1`$ to $`L^2`$. For the divergence part $`D\le0`$, the self-adjoint spectral theorem gives $`\|(\lambda-D)^{-1}\|_{2\to2}=O(|\lambda|^{-1})`$ and $`\|(\lambda-D)^{-1}\|_{2\to H^1}=O(|\lambda|^{-1/2})`$ on every closed sector avoiding the negative real ray, by the energy form. The Neumann series gives the same bounds for $`A`$ and its formal adjoint at large modulus. These statements use the standard second-order elliptic estimate on the smooth closed sphere. The adjoint has domain $`H^2`$ by elliptic regularity.

Eigenfunctions are smooth. For $`Af=zf`$ with $`\Re z\ge0`$, $`A|f|^2=2\Re(z)|f|^2`$ plus a nonnegative derivative square which controls $`|\nabla f|^2`$. By the strong maximum principle $`|f|^2`$ is constant, so $`f`$ is constant. Thus only $`0`$ is on or to the right of the imaginary axis. It is simple since a Jordan chain would require $`Af=1`$, impossible at a maximum of $`\Re f`$. The sector bound now gives a strictly positive spectral separation in real part.

We will also need completeness for the **adjoint** root vectors. Here are the hypotheses explicitly. The graph domain embeds in $`L^2`$ by a Hilbert–Schmidt inclusion since $`\sum_{\ell\ge0}(2\ell+1)(1+\ell(\ell+1))^{-2}<\infty`$. Choose finitely many rays avoiding the negative real ray with consecutive angular gaps less than $`\pi/2`$. They are rays of minimal growth by the preceding resolvent bound. The Dunford–Schwartz criterion, as stated in [Krainer, Theorem 2.1](https://arxiv.org/pdf/1004.0391), applies with Schatten index two. Thus a function annihilated by every Riesz projection is zero, by orthogonality to the generalized adjoint eigenvectors. The same conclusions hold in the equivalent weighted norm. Each group projection $`P_\mu`$ preserves smoothness and commutes with $`A`$, so the same separation of nonzero functions by spectral projections holds on $`E_\mu`$. In finite-dimensional generalized eigenspaces only finitely many characters occur.

## 4. Passage to rescaled resolvents

Let $`C_{\mu,N}=N(\mu^{-1} B_N-I)`$. For a smooth $`\psi\in E_\mu`$ we have $`U^\dagger(p\psi)=\bar\mu p\psi`$. If $`O_N\to O\in E_\mu`$ strongly, (6) gives the following weak identity, with no derivative bound on the sequence.

```math
\lim_N\langle K_N(p\psi),C_{\mu,N}O_N\rangle
=\mu^{-1}\langle U^\dagger A_0^\dagger(p\psi),O\rangle
=\langle\psi,A O\rangle_p . \tag{7}
```

The right side is interpreted distributionally. Indeed the leading term cancels exactly, $`UO=\mu O`$, and the matrix element between vectors of the same character is unchanged under the group average. The projection onto that character is the group integral weighted by the conjugate character, also on smooth functions.

For every compact set in the resolvent of $`A|_{E_\mu}`$, $`(\zeta-C_{\mu,N})^{-1}`$ exists and is uniformly bounded in normalized Hilbert–Schmidt space for all large $`N`$. Otherwise take converging $`\zeta_N`$ in that set and unit vectors $`O_N`$ with $`(\zeta_N-C_{\mu,N})O_N\to0`$. Their residual for $`B_N-\mu`$ is $`O(\epsilon)`$, so Section 2 gives a strong nonzero limit on a subsequence. By (7), $`(\zeta-A)O=0`$. Testing on the one character is enough, since both sides are in that character in distributions and one can first project arbitrary smooth test functions. Elliptic regularity then contradicts the chosen resolvent set.

The same argument on bounded right sides shows that the resolvents have collectively precompact images of unit balls as $`N\to\infty`$. Indeed for a sequence of outputs tending to zero in norm this is immediate, and otherwise normalize a subsequence bounded below and use Section 2. On strongly converging inputs $`f_N\to f`$ the limit is unique.

```math
(\zeta-C_{\mu,N})^{-1} f_N\longrightarrow
(\zeta-A|_{E_\mu})^{-1}P_\mu f . \tag{8}
```

This follows by (7) with the right side retained, and holds for converging $`\zeta_N`$ on the same compact sets.

Integrating on a small circle around $`z`$ proves strong convergence of the cluster projections. Their images of unit balls also remain precompact, by uniform Riemann-sum approximation from the resolvent identity and bound. To see rank equality, apply the projections to approximations of a basis of the limiting range for the lower bound. If the ranks were larger, choose $`r+1`$ orthonormal vectors in the quantum ranges and pass to strong limits simultaneously. Their limits would be orthonormal and fixed by the limiting projection, a contradiction. The same argument for arbitrarily small circles proves convergence with the asserted multiplicities.

For the converse, choose any eigenvalues $`\lambda_N`$ with $`1-|\lambda_N|=O(1/N)`$, normalized eigenvectors $`O_N`$ and a convergent subsequence of phases with limit $`\mu`$. Section 2 gives a further strong subsequence with limit $`O\in E_\mu`$ of norm one. Choose smooth $`\psi\in E_\mu`$ with $`\langle\psi,O\rangle_p\ne0`$. Equation (7) then forces the scalars $`N(\lambda_N/\mu-1)`$ to converge along this subsequence. Testing all $`\psi`$ shows that the limit belongs to the spectrum of $`A|_{E_\mu}`$. If that limit were zero, then $`\mu=1`$ and rank equality at zero admits only the stationary eigenvalue, which is present for every $`N`$. For a nonzero eigenvalue of $`A`$ with maximal real part choose a character in its eigenspace. The corresponding quantum cluster bounds $`\limsup -N\log r_N`$ from above by the claimed constant. Apply the converse to the maximizing subunit multipliers to get the reverse inequality. This proves assertions 1 and 2. No lower bound on the spacing of **different** classical rotation phases has been used.

## 5. Collective weights for individual coherent preparations

Strong convergence in normalized Hilbert–Schmidt norm would only directly control averaged weights. We prove a smoothing estimate over a fixed positive fraction of $`N`$ periods and then let that fraction go to zero.

Use $`\rho\ge0`$ solving $`\dot\rho=\mathcal L_t\rho`$ with $`\tau_N\rho=1`$. Set $`Y=W_t^{-1}\rho`$ and $`e=\tau_N Y^\dagger W_tY=\tau_N\rho W_t^{-1}\rho`$. By (4), $`e`$ is comparable to both $`\|Y\|_2^2`$ and $`\|\rho\|_2^2`$. Also $`\|Y\|_1\le C`$ in normalized trace norm. Direct differentiation gives

```math
\dot e=-2\kappa\epsilon\,\tau_N W_t[J,Y^\dagger]^\dagger[J,Y^\dagger]
       -\tau_N\delta_t YY^\dagger .
```

In detail the two derivatives on $`\rho`$ give $`\tau_N W_t((\mathcal L_t^*Y)Y^\dagger+Y\mathcal L_t^*Y^\dagger)`$, and the derivative on the inverse gives $`-\tau_N\dot W_t YY^\dagger`$. The same Lindblad product rule as in (5) proves the identity. Since $`Y=W_t^{-1}Y^\dagger W_t`$, (4) implies
$`\|[J,Y]\|_2\le C(\|[J,Y^\dagger]\|_2+\|Y\|_2)`$. The two commutators together control the horizontal squares, so

```math
\dot e\le C\epsilon e-c\epsilon\sum_{\ell,m}\ell |Y_{\ell m}|^2.
```


For normalized Hilbert–Schmidt orthonormal tensor matrices $`T_{\ell m}`$ of a fixed rank, $`\sum_m T_{\ell m}^\dagger T_{\ell m}=(2\ell+1)I`$ by rotation invariance and trace. Thus

```math
\sum_m |\tau_N T_{\ell m}^\dagger Y|^2\le(2\ell+1)\|Y\|_1^2.
```

Indeed every unit linear combination of the $`T_{\ell m}`$ has operator norm at most $`\sqrt{2\ell+1}`$ by applying Cauchy–Schwarz on vectors. The low ranks $`\ell\le L`$ therefore account for at most $`C(L+1)^2`$. For $`e`$ large choose $`L=\lfloor c_0\sqrt e\rfloor`$ with sufficiently small fixed $`c_0`$, so at least a constant times $`e`$ of squared norm remains above it. This yields

```math
\dot e\le C'\epsilon e-c'\epsilon e^{3/2}.
```

Integrate the linear differential inequality for $`e^{-1/2}`$. At $`m=\lfloor aN\rfloor`$ periods for any fixed $`a>0`$ and all sufficiently large $`N`$, $`\|\rho(mT)\|_2\le C_a`$ independently of the initial density. Apply this to $`\rho(0)=(N+1)|v\rangle\langle v|`$ and use duality. For general complex observables the operator norm is bounded by twice the numerical radius. Hence

```math
\|B_N^m Y_0\|_\infty\le C'_a\|Y_0\|_2 . \tag{9}
```


Now take $`f_N=S^i/S\to f=n_i`$. Let $`a_N=\Pi_{N,z,\mu}f_N`$ and $`a_*=\Pi_{z,\mu}P_\mu f`$. On the quantum cluster define $`b_N=(B_N/\mu)^{-m}a_N`$. The contour formula (8) with integrand multiplied by $`(1+\zeta/N)^{-m}`$ gives strong convergence $`b_N\to b_*=\exp(-aA)a_*`$, where the latter exponential only acts in a finite smooth root space. By (9),

```math
\|a_N-\mu^{-m}B_N^mK_N b_*\|_\infty\to0
```

for each fixed $`a>0`$. Since $`b_*`$ has character $`\mu`$, (6) and operator-norm contractivity bound the distance of the second term to $`K_N b_*`$ by $`Cm/N\le Ca`$, uniformly for $`0<a\le1`$ (the family $`b_*`$ is bounded in every smooth norm). Letting $`a\downarrow0`$ proves $`\|a_N-K_N a_*\|_\infty\to0`$. The coherent expectation of $`K_N a_*`$ converges uniformly to $`a_*`$ by the kernel in Section 1. This proves (2).

At a fundamental nontrivial character, $`P_\mu n_i\ne0`$ for some $`i`$ by the local tangent calculation of the main solution in rotation coordinates. The adjoint completeness in Section 3 gives at least one nonzero projection $`\Pi_{z,\mu}P_\mu n_i`$, a smooth function nonvanishing on an open patch. This is precisely the collective visibility claim. When $`\mu=-1`$ the two angular signs belong to one character, and the argument tests their actual stroboscopic sum.

## 6. The whole response on the $`N`$-period damping scale

There is a direct dynamical interpretation of the same operator. For each fixed smooth $`f`$, uniformly for $`0\le m\le aN`$ at fixed $`a`$,

```math
B_N^m K_N f=K_N\!\left(U^m e^{(m/N) A} f\right)+O_a(N^{-1})
 \quad\text{in operator norm}. \tag{10}
```

In particular the expectation of $`S^i/S`$ in a coherent preparation equals $`(U^m e^{(m/N)A} n_i)(n)+O_a(1/N)`$, since $`K_N n_i`$ differs from $`S^i/S`$ by $`O(1/N)`$ and the kernel estimate is uniform. This describes the damping envelope without fitting independent exponential decays to the different spin components.

Here is a useful finite-harmonic property. The six tangent fields $`X_i,D_i`$ are the infinitesimal projective actions of $`-i\sigma_i/2,\sigma_i/2`$ respectively. Conjugating their derivations by a Möbius pullback corresponding to a spinor matrix $`M`$ replaces a generator $`H`$ by $`M^{-1}HM`$. It stays in their real linear span. In coordinates where $`U`$ is a rotation about $`z`$, the span transforms with angular indices $`0,\pm1`$. Hence conjugating $`A_0`$, which consists of fields and products of two fields, uses only indices $`0,\pm1,\pm2`$. The sums

```math
H_m=\sum_{j=1}^m(U^{-j} A_0 U^j-A)
```

have uniformly bounded smooth coefficients of all orders. In fact the invariant terms cancel and every remaining coefficient is a finite geometric sum with ratio different from one. This step works for irrational angles without a Diophantine condition. At period two the second harmonic is **retained** by the group average.

Use the approximants

```math
K_N U^m(I+\epsilon H_m)e^{m\epsilon A} f .
```

By standard smooth parabolic evolution for the elliptic generator $`A`$, all required smooth norms are bounded on this bounded slow-time interval, including at zero for smooth $`f`$. Apply the first line of (6) for one step. The terms of order $`\epsilon`$ agree with the next approximant because $`H_{m+1}-H_m=U^{-(m+1)}A_0 U^{m+1}-A`$. The residual is uniformly $`O_a(\epsilon^2)`$. Sum it using operator-norm contractivity of $`B_N`$, then drop the bounded corrector times $`\epsilon`$ to obtain (10).

## 7. Numerical checks without fitting the damping constant

[The symbol check](symbols.py) tests both exact generator formulas on all 36 spherical harmonics of degree at most five at $`N=6,12,24`$. It integrates the coherent-projector quantization separately from the differential operators. The absolute errors are below $`10^{-10}`$.

[The effective calculation](effective.py) uses the two amplitudes defined by the trace equations in the main solution at $`\kappa=1,\omega_0=2,\Omega=3`$. Let $`V`$ now denote a spinor eigenbasis matrix of $`F`$, ordered to give the positive rotation angle. At each quadrature node transform each infinitesimal spinor generator by the inverse adjoint action of $`U(t)V`$, where $`U(t)`$ here denotes the two-component propagator of the main solution. This implements Section 6 in the rotation frame. Integrate the coefficient matrix of the resulting quadratic polynomial in the six fields by Gauss–Legendre quadrature.

Project onto spherical harmonics in the desired character. Compression to a character already implements the group average. The two-step products retain one extra intermediate harmonic before projection, since a $`D_i`$ changes degree by one. For the incommensurate case take $`m=1`$ for the spin branch, and for period two take all odd $`m`$. For the slowest decay compare all character blocks. To compute the weight use left and right eigenvectors on the projected physical spin functions in rotation coordinates, and evaluate at the inverse image of the south pole. This is the limiting prescription (2), with no data from diagonalizing finite quantum channels.

The table compares $`-N\log|\lambda|`$, $`N(\arg\lambda-2\pi\nu)`$, the vector weight norm, and $`-N\log r_N`$. Use the branch of positive frequency just below its target. The prediction row gives $`-\Re z`$, $`\Im z`$, the projected weight and the global decay coefficient. These are numerical evaluations of the operators in the theorem.

| Branch | Calculation | Visible decay | Phase correction | Weight | Slowest decay |
|---|---|---:|---:|---:|---:|
| Period two | Effective | 4.39919 | −1.23848 | 0.62547 | 2.89582 |
| Period two | Quantum 160 | 4.42221 | −1.19714 | 0.62185 | 2.90453 |
| Incommensurate | Effective | 4.60994 | −1.31834 | 0.61223 | 3.22296 |
| Incommensurate | Quantum 160 | 4.63890 | −1.26423 | 0.60747 | 3.23521 |

![Comparison of channel calculations with asymptotic predictions](spectrum.svg)

The effective results at degree cutoffs 16 and 24 agree to $`10^{-5}`$ or better in the four diagnostics. This is a convergence check, not a rigorous enclosure of these decimals. [The larger-spin run](larger.py) uses the original time-dependent Lindblad generator and left and right Arnoldi iterations, checking errors with tighter tolerances as in the main solution. Execute `python3 -IB check.py` first for the spectrum through 96 and the effective coefficients. For the more expensive separate check use `python3 -IB larger.py` and compare with [the output](larger.txt). Use one BLAS thread throughout. Then `python3 -IB figure.py` redraws the comparison from the saved outputs.

Related approaches include the [weak-dissipation superspin expansion](https://arxiv.org/abs/2507.06998) and [irreducible tensor representation of collective spin generators](https://arxiv.org/abs/2604.14291). The result here uses fixed dissipation and a finite time-dependent longitudinal drive. In particular the compactness and projected resolvent argument is needed to turn a rotating-frame expansion into conclusions about actual multipliers despite nonnormality.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
