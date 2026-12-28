# Absolute-error control for screened interpolation with explicit regular-response derivatives

The final section derives the required Taylor data from smooth Hamiltonian and vertex derivatives. A second benchmark includes two independent interband transition channels, local fields and nonzero first derivatives.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9712#issuecomment-8112305487) proposed the direct-response baseline and the test with moving eigenvectors.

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

## Derivative inputs and a moving-eigenvector control

**Obtaining the regular data.** Assume an orthonormal finite Bloch basis, a gapped one-body Hamiltonian $h(k)$ and potential vertices $D_a(k,q)$ from k to $k+q$, including any basis-response contributions. Take the mesh weights, the bare regular Coulomb matrix and head form factors as inputs. For derivative matching supply momentum derivatives through order three of the smooth inputs, for example by differentiating their Fourier sums. Write $R_k(z)=(z-h(k))^{-1}$. In a fixed basis with density and potential paired by adjoints the static independent-particle block is
$$
 X_{ab}(q)=\sum_k w_k\oint_{\Gamma_{\rm occ}}\frac{dz}{2\pi i}
 \operatorname{Tr}\big[D_a^\dagger R_{k+q}(z)D_b R_k(z)\big] .
$$
The common counterclockwise contour surrounds the occupied spectrum. Residues for eigenvalues i and j give $(f_i-f_j)/(E_i-E_j)$ for occupation indicators f, with zero for equal energies in this gap. Thus the formula also handles internal degeneracies. Spin weights can be included in k. The measured variables here are fixed linear density vertices. Explicit variations of a measurement operator itself would require its separate contact term.

Differentiate under the finite sum and contour. For multi-index $\alpha$ of positive degree use
$$
 R_\alpha=R\sum_{0<\beta\le\alpha}\binom{\alpha}{\beta}h_\beta R_{\alpha-\beta}.
$$
Subscripts denote derivatives, including order zero. Form $A=I-UX$ using the Leibniz rule. Solve with the same regular factorization at zero,
$$
 A H_\alpha=U_\alpha-\sum_{0<\beta\le\alpha}\binom{\alpha}{\beta}A_\beta H_{\alpha-\beta}.
$$
Then differentiate $F=(I+HX)f$ and $b=-f^\dagger X F$ by products. This gives every jet used above without differencing singular screened matrices. Inexact data leave a finite radius of accuracy. Uniform convergence all the way to the puncture requires exact matching.

**Baseline on the original dimers.** [baseline.py](baseline.py) interpolates the scalar response and solves the target Dyson equation with the exact bare matrix. Already at 9 points per axis its maximum errors over the small radii are $2.12\,10^{-8}$ in 2D and $1.77\,10^{-6}$ in 3D ([output](baseline.txt)), much smaller than in the original factor table. There is no accuracy advantage for factorization there.

**Two coupled density channels.** To test nontrivial derivatives take two distinguishable insulating flavors supported on site pairs (1,2) and (2,3). The site-2 density sums both. Each pair has bands $\pm1$ and eigenvectors $(1,\pm e^{i\phi(k)})/\sqrt2$, with $\phi_1=k+1.7\sin k$ and $\phi_2=-2k+.8\sin(2k)$ along x and no transverse dispersion. Fill the lower bands. In the convention with phase difference $\phi(k+q)-\phi(k)$ in the upper off-diagonal transition product, the two transitions across each gap 2 and the k average give
$$
 X=-\frac14\begin{pmatrix}1&-g&0\\-\bar g&2&-h\\0&-\bar h&1\end{pmatrix},
\quad g=e^{iq}J_0(3.4\sin(q/2)),\quad h=e^{-2iq}J_0(1.6\sin q).
$$
Here q is the x component. The Bessel factors follow by averaging the exponential of the sinusoidal phase difference. In particular $g'(0)=i$ and $h'(0)=-2i$. Set $U=\operatorname{diag}(2,1,3)$ and $f=(1,1,1)^T/\sqrt3$ with the bulk head on the x axis. U couples charge and neutral components in their adapted basis. The test is confined to the inner chart. The regular fields depend only on x, so the interpolation there reduces to a one-dimensional periodic grid. Use 50 decimal digits with mpmath in [jets.py](jets.py), differentiating the analytic regular blocks, and solve the full Dyson equation independently at the target. As a control correct X through degree three instead of correcting F and b. Such X matching suffices too, by the same product recursions.

|M|q|raw X|raw factors|matched X|matched factors|
|---:|---:|---:|---:|---:|---:|
|7|.00003|5.06e7|1.63e8|.307|.220|
|11|.00003|7.88e6|1.89e7|.0397|.0794|
|17|.03|.00205|.682|.0000762|.00728|
|17|.00003|2062|688566|.0000762|.00730|

[All radii](jets.txt) show the growth of absolute errors near zero without matching. Both corrections suppress this growth. In this example matched X is more accurate on the two finer grids. Factorization permits a different computational tradeoff. Given the interpolated H and vector contractions it requires an outer product and a scalar division per target, with quadratic work in the matrix dimension, instead of a new dense Dyson factorization. This comparison assumes a dense unstructured solve and does not establish a runtime advantage over optimized alternatives.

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
