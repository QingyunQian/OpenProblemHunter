# Removing the whole electrostatic channel and controlling absolute interpolation error

## Factorization

Use periodic Wannier coordinates. All matrices below are finite basis matrices, with convergence in the plane-wave or product basis a separate limit. Assume smooth localized form factors, a gapped smooth static independent-particle response $X=\chi_{\rm ref}\le0$, and an ordinary bulk or isolated sheet Coulomb head. No low-energy transition is excluded. In a chart of the origin split
$$
 v=U+a f f^\dagger,\qquad a=\zeta(q) C_d/|q|^{d-1}
$$
with $C_3=4\pi,C_2=2\pi$ in Coulomb units. Here $f$ is the column of head form factors, $\zeta$ a smooth cutoff equal to one near the origin, zero before the chart boundary. One may absorb a smooth positive form factor square into $a$. For a sheet this rank-one formula applies directly to planar sources. For a layer of finite thickness see below. In a periodic microscopic representation all other reciprocal vectors contribute to smooth $U$. Choose the regular inverse stable. With $U\ge0$ this follows directly from $X\le0$.

Compute on the coarse mesh, including the *regular* zero cell,
$$
 H=(I-UX)^{-1}U,\quad F=(I+HX)f,\quad
 b=-f^\dagger(X+XHX)f.
$$
Then
$$
 W^p=H+\frac{a F F^\dagger}{1+a b}. \tag{1}
$$
Indeed for a source $s$ the potential obeys $V=v(s+XV)$. Solving with $U$ first leaves $V=Hs+aF f^\dagger(s+XV)$, a scalar feedback equation giving (1). This includes local-field screening of the numerator. One can project the output on the desired products after solving in the larger basis. The coarse data needed are regular-response blocks or their contractions, accessible in the same perturbation calculation. A finite table of projected singular matrices alone does not uniquely determine arbitrary unmeasured Taylor coefficients.

$H$ is the remainder after subtracting the entire second term. Its Wannier coefficients decay faster than any power for smooth periodic data, by integration by parts. Smooth factors defined only on the chart can be extended with a second cutoff equal to one on the support of the first. Equivalently interpolate $H,X$ or regular matrix contractions and evaluate the known bare form factors exactly. This avoids a seam. Removing only the leading inverse powers can leave bounded angular jumps.

### Orders and convergence

Charge conservation gives $X(0)f(0)=0$, $F(0)=f(0)$ and $b=O(|q|^2)$ by smoothness, nonnegativity and $b(0)=0$. Write $q=r n$, $F F^\dagger=N_0+r N_1+\cdots$, $b=r^2 b_2+r^3 b_3+\cdots$ on a ray. For the pure head above the bulk long part is
$$
 \frac{C_3N_0}{r^2 D}+\frac{C_3}{r}
 \left(\frac{N_1}{D}-\frac{C_3 b_3 N_0}{D^2}\right)+O(1),
 \qquad D=1+C_3 b_2(n).
$$
In the reciprocal scalar case $b_3=0$. $N_1$ includes both dipoles and screening wings. The sheet long part is
$$
 C_2 N_0/r+C_2 N_1-C_2^2 b_2(n) N_0+O(r).
$$
Thus the direction dependence survives even for a sheet whose leading coefficient is isotropic.

Use odd-grid trigonometric interpolation on regular fields. For smooth data the aliasing error in every fixed derivative norm tends to zero: bound discarded Fourier tails with the corresponding power of frequency and note that alias frequencies are no larger. In 3D constrain the error in $F$ to vanish through degree one, and that in $b$ through degree three at the origin. In 2D impose degree zero for $F$ and one for $b$ (use degree two to match the bounded sheet coefficient exactly). This can be done by adding the missing Taylor polynomial times a fixed smooth bump. It requires macroscopic derivatives, obtainable by differentiating the regular response equations, unless the factorization already enforces the jets. Corrections tend to zero in every fixed norm. Thus in 3D the two errors are bounded by $\epsilon_M r^2,\epsilon_M r^4$ where $\epsilon_M\to0$. Since the denominator is bounded away from zero, the output error is bounded by a constant times
$$
 \|\delta H\|_\infty + |a|\,|\delta F|+a^2|\delta b|.
$$
This proves **uniform absolute** convergence on the punctured zone. The same argument with $r,r^2$ proves the sheet statement. Without exact jets one still obtains fixed off-grid convergence away from zero, but even tiny dielectric errors can be amplified without bound on approaching zero.

For finite transverse thickness use the planar kernel $2\pi e^{-r|z-z'|}/r$. The term with $-\sinh(r|z-z'|)/r$ is regular in $q$. The remaining $\cosh(r(z-z'))/r$ has two separable channels with opposite signs, with factors $\cosh(rz)$ and $\sinh(rz)/r$, and coefficients $2\pi/r,-2\pi r$. Project on localized transverse profiles with finite exponential moments. Screen the second channel after the regular solve using the same scalar update, then the first. The second update changes the regular solution by $O(r)$ and its contribution to first-channel $b$ is $O(r^3)$ because the mixed response vanishes at zero by charge conservation. Interpolate the smooth **pre-update** contractions, enforcing the zero of the mixed term and the sheet jets as above. Its squared mixed term then has error $O(\epsilon_M r^2)$ before multiplication by $r$, and the same absolute bound follows. This local construction needs nonsingular intermediate inverses, achievable near zero when the neutral regular solve is stable. Outside the chart interpolate the smooth full answer and blend on an annulus. The smooth remainder in that version is the blended regular solve and outer solution.

## Direct independent-particle perturbation benchmark

Use a square or simple cubic array of identical aligned molecular dimers with two orthogonal tight-binding orbitals per cell, site centers 0 and $s=(.38,.19,-.12)$ truncated to the spatial dimension, unit lattice spacing. Take onsite density products with Gaussian charge form factors of width .25 and omit overlap charges by definition of this lattice model. Its two spinless bands have dispersion
$$
 h(k) \pm 1.05,\quad h(k)=\sum_j t_j\cos k_j,\quad t=(.41,.25,.19).
$$
The eigenvectors are symmetric and antisymmetric site combinations. The indirect gap is positive. Fill the lower band. The site-density transition vector is $e/2$ with $e=(1,-1)^T$. First-order occupied-to-empty perturbations and their adjoints therefore give $X=-g ee^T$, with
$$
 g=\tfrac14\langle (2.1+\delta)^{-1}+(2.1-\delta)^{-1}\rangle_k,\qquad
 \delta=h(k+q)-h(k).
$$
The two denominators follow by interchanging the occupied momentum and using inversion. Use an inversion-symmetric eight-point mesh per axis for this average. This is all-band linear response in the selected crystal, followed by self-consistent Hartree screening. The direct calculation solves the full site Dyson system at each off-grid point. It makes no head subtraction.

The bare matrix is the reciprocal sum over $K=q+2\pi m$ of $C_d e^{-.25^2|K|^2} f(K)f(K)^\dagger/|K|^{d-1}$, $f=(1,e^{iK\cdot s})^T$. Both comparisons use indices from $-3$ to $3$ per axis. The continuum convergence argument uses the full periodic sum. The fixed reciprocal cutoff leaves a tiny nonperiodicity at the faces and is a numerical precision limit. For the regular solve attenuate only the $m=0$ summand by $1-\zeta$. The code uses a product of degree-17 beta smoothsteps, constant near zero, with eight matched derivatives. This finite regularity also suffices for the interpolation below.

The sampled fields are
$$
 c=(1/g+e^T Ue)^{-1},\quad u=cUe,\quad H=U-u e^T U.
$$
Set $F=f-u(1-e^{iq\cdot s})$, $b=c|1-e^{iq\cdot s}|^2$. Here no extra derivative input is needed. Interpolation matches $u(0)$ and $c(0)$ exactly and preserves the even parity of $c$. Hence the $F,b$ errors have the required second and fourth order zeros. The nonzero displacement $s$ produces a directional screening proportional to $(n\cdot s)^2$, and complex off-diagonal matrix elements test the dipole terms.

### Held-out errors

Four directions are the first two axes, the all-ones vector and $(-1,2,1)$ truncated to dimension, all normalized. Use radii .025, .08 and .19 plus 36 fixed off-mesh zone points. Entries are maxima of absolute complex matrix-element errors over the twelve near points and over all 48 points, respectively.

| Mesh per axis | Sheet near | Sheet all | Bulk near | Bulk all |
|---:|---:|---:|---:|---:|
| 9 | .09380 | .1821 | .3468 | .3468 |
| 17 | .003385 | .004865 | .01645 | .01645 |
| 33 | 2.347e-6 | 5.277e-6 | 2.137e-4 | 2.137e-4 |
| 49 | 9.393e-8 | 1.005e-7 | 1.938e-6 | 1.938e-6 |

The largest relative Frobenius errors at 49 are $2.832\,10^{-8}$ and $5.343\,10^{-8}$. The direct and factorized calculations at identical unsampled momenta are also checked before interpolation. See the code and captured output. This is a model-crystal perturbation benchmark, not a material-specific DFT calculation. The novelty sought relative to the dielectric interpolation work linked in the README is the absolute-error condition for the screened product including its wings, and a direct test in both dimensions.
