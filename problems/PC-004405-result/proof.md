# A wall endpoint correction to damped spectral flow and an exactly soluble avoided crossing

The signed count for continuum coupled-mode generators with a compactified bulk and possibly unequal wall limits. The thermal inference can also be tested independently of this model.

For compression plus a decaying compact surface perturbation and a finite surface block, the signed flow is $`C+n_-(A_-)-n_-(A_+)`$. An explicitly coupled, passive wall cancels a unit flow by opening an avoided crossing. Such a wall has distinct high-momentum limits. The calculation does not establish its realizability as a Maxwell termination.

## An index with two wall limits

Use time dependence $`\exp(-i\omega t)`$, put the medium at $`x<0`$ and increase the tangential momentum $`t=k_y`$. Subtract a real reference frequency inside the vertical strip. Let $`H(k,t)`$ be a bounded continuous matrix on the one-point compactification of the momentum plane, with spectrum disjoint from $`|\mathrm{Re}\,z|\le b`$ there for some $`b>0`$. Here $`k=k_x`$. The bundle is the range of the left Riesz idempotent $`P`$, oriented by $`dk\wedge dt`$. Use the convention $`C=(2\pi i)^{-1}\int \mathrm{tr}\,Q\,dQ\wedge dQ`$ for a smooth orthogonal representative $`Q`$.

Write $`T(H)`$ for zero extension from the negative half-line, multiplication by $`H`$ in Fourier space (plane waves $`e^{ikx}`$), and restriction. Consider

```math
L(t)=(T(H)(t)\oplus A(t))+K(t).
```

Here $`A`$ is a continuous fixed-size matrix with limits $`A_\pm`$ at $`\pm\infty`$ gapped across the reference line. The compact operators $`K(t)`$ are norm continuous and tend to zero at both ends. This allows reciprocal or nonreciprocal coupling to surface variables. Passivity in a fixed energy norm means nonpositive imaginary part, in the sense of quadratic forms. The theorem works even without this inequality. Let $`n_-`$ count eigenvalues with negative real part with algebraic multiplicity. With left-to-right motion positive,

```math
\mathrm{Sf}(L)=C+n_-(A_-)-n_-(A_+).
```

At another vertical cut in the bulk strip use the corresponding endpoint counts, assuming no endpoint on the cut. For matched wall limits every cut gives the bulk number.

### Why spectral flow is well defined

For fixed $`t`$ the inverse bulk symbol at any $`z`$ in the open strip gives an inverse modulo compact operators after compression. Indeed, the off-diagonal half-line blocks of a Fourier multiplier constant at infinity are compact. Subtract the constant, approximate uniformly by smooth compactly supported functions of momentum, and use the Hilbert-Schmidt bound from integrating $`s|\widehat f(\pm s)|^2`$ for $`s>0`$. Thus products compress modulo compacts. The finite block makes no difference to Fredholmness. The index is zero by moving vertically to $`|z|>\|L(t)\|`$. Analytic Fredholm inversion, with that same invertible point, leaves only isolated poles of finite algebraic multiplicity in the strip. Boundedness excludes escape to infinite imaginary frequency. Both limiting operators are invertible along the reference line, with uniformly bounded resolvents there, so the tails have no crossing.

For precision, subdivide the compact remaining parameter interval into pieces with a common auxiliary spectral cut $`\mathrm{Re}\,z=c`$ in $`(0,b)`$ free of spectrum on each piece. Such cuts exist locally by discreteness and continuity. On each piece take the ending minus starting Riesz count in $`0\le\mathrm{Re}\,z<c`$. At each endpoint include whole generalized eigenspaces, even on the reference line. A change of auxiliary cut changes the count by a constant along that piece. Consequently subdivision and choices do not matter. The same construction on small rectangles in a continuous homotopy gives zero oriented boundary sum by telescoping. Internal sides cancel and gapped end paths have zero flow. This also handles defective eigenvalues without assigning permanent labels to branches.

Scale $`K`$ to zero. The finite block contributes the decrease in its left count, by the same subdivision argument. To compute the remaining term deform $`H`$ linearly to $`1-2P`$. On each Riesz summand the eigenvalues contract to the appropriate side's sign. Next deform $`P`$ linearly to the orthogonal projection onto its range. Each interpolant maps into this range and fixes it, hence is idempotent. In these deformations the limiting bulk matrix stays gapped and all compression families are norm continuous. Homotopies are used for the index only.

For completeness the final projection computation reduces to one generator. Adding constant occupied and empty bands contributes zero. Complex rank-$`p`$ projections in dimension $`p+q`$ with both ranks positive have $`\pi_2`$ equal to the kernel of $`(a,b)\mapsto a+b`$ from $`\mathbb Z^2`$ to $`\mathbb Z`$, by the unitary-group fibration, and trivial $`\pi_1`$. The kernel coordinate is the determinant winding of an occupied clutching map, equivalently the first Chern number up to a fixed sign. Thus on the compactified plane two projections of matched ranks and equal Chern number are homotopic. Stabilization, direct sums and reflection $`t\mapsto-t`$ reduce the normalization to the next example. Constant-rank zero or full projections are trivial.

### Exact half-line normalization and a passive cancellation

Use Pauli matrices and set

```math
H_0(k,t)=\sigma_z+\frac{2k\sigma_x+2t\sigma_y-2\sigma_z}{k^2+t^2+1}.
```

This is a Hermitian involution. Its unit vector has degree $`-1`$ since the south pole has the single preimage at the origin with reversed orientation. Thus the lower bundle has $`C=1`$ by the Pauli trace formula. Set $`r=\sqrt{1+t^2}`$ and $`D=2t\sigma_y-2\sigma_z`$. The kernel from $`x'>0`$ to $`x<0`$ is

```math
e^{r(x-x')}(D-2ir\sigma_x)/(2r).
```

The numerator has rank one, Frobenius norm $`4r`$, and range spanned by the normalized vector $`u`$ proportional to $`(1,i(r-t))^T`$. Hence the cross block $`B`$ has singular value $`1/r`$ and left unit vector $`h_t(x)=\sqrt{2r}e^{rx}u`$. Writing $`T=T(H_0)`$ gives $`I-T^2=BB^*`$, so $`h_t`$ spans a reducing line and the complement has spectrum contained in $`\{-1,1\}`$. Its eigenvalue on the line is

```math
\langle h_t,T h_t\rangle=u^*(\sigma_z+D/(2r^2))u=t/r.
```

Indeed the normalized Fourier weight is $`r/[\pi(k^2+r^2)]`$, the odd term integrates to zero, and the spin expectations are $`1/r,t/r`$ for $`y,z`$. This is one positive crossing. The flattened symbol is already $`1-2Q`$, completing the proof.

Add scalar loss $`-i\gamma`$ with $`\gamma>0`$ to the entire system. For a second wall add a surface variable of real dispersion $`-t/r`$ coupled to $`h_t`$ by real amplitude $`\epsilon/r`$, $`0<\epsilon<1`$. This is a bounded spatially dispersive surface model with no exterior port. The coupling is compact and vanishes in norm at infinity. The dissipation rate of squared norm is exactly $`-2\gamma`$ times squared norm. The two in-gap eigenfrequencies are

```math
-i\gamma\ \pm\sqrt{t^2+\epsilon^2}/r.
```

Neither crosses the middle. Both are hybrid modes for finite $`t`$, so the cancellation does not rely on counting a detached dark band. The endpoint term is $`0-1=-1`$. In contrast a wall response extending to a single point at infinity cannot do this in the stated class. One may shift up by a carrier frequency larger than two and adjoin the negative conjugate reflected copy for real time-domain fields. The added block lies entirely below the carrier cut and contributes zero there.

Passivity and lack of an exterior port in a coupled-mode model do not prove that the direction-dependent wall is implementable in electromagnetism with a given spatial cutoff. In particular the theorem neither classifies Maxwell boundary domains nor assumes that unbounded Maxwell symbols can be flattened before imposing their boundary conditions. These are substantive limits on interpreting the example.

### What the equilibrium argument gives

Integrating a divergence-free current around a corner equates the total signed fluxes through the two end sections if the wall and the interior closing face carry no normal flux. If the interior face carries flux it enters the same equality. Neither statement assigns equal weight to every edge crossing. Even with no leakage, a strip current $`j_s=f(n)`$ in straight wall coordinates (tangent $`s`$, normal $`n`$) can have its integral split into two positive contributions on one section and one on the other. Concretely on a straight strip take $`j_s=f(n)`$, $`j_n=0`$ and split it into $`\theta(s)f(n)`$ and $`(1-\theta(s))f(n)`$, with $`\theta`$ changing smoothly from one to one half. Their opposite exchange terms cancel. This is a logical countermodel to inferring channel multiplicity from the conservation equation alone, not a microscopic heat model. Equating a measured integrated current to a universal factor times an integer requires an additional spectral or transport identity.

When bulk spectrum meets the cut, compression need no longer be Fredholm there. In this translation-invariant model wave packets of increasing width translated far inside the medium give singular sequences at bulk frequencies, unaffected by compact wall terms. The heat equation still constrains the total current, including bulk channels. It cannot alone force identifiable damped edge branches to continue. Uniform scalar loss by itself translates the spectrum vertically and never fills a vertical gap.

## Context and sources

Silveirinha studies cutoff photonic continua and lossy gap invariants. The thermodynamic paradox paper addresses the physical singularity. Tauber, Delplace and Venaille and the work on shallow water show why continuum endpoints need attention. Here I calculate an endpoint correction for a specified bounded dispersive class including nonnormal loss, with a soluble hybridized example. I found no other Commons submission for this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4405) · [arXiv 1608.00228](https://arxiv.org/abs/1608.00228) · [arXiv 1901.01408](https://arxiv.org/abs/1901.01408) · [arXiv 2508.12704](https://arxiv.org/abs/2508.12704) · [arXiv 1902.10050](https://arxiv.org/abs/1902.10050) · [arXiv 2001.00439](https://arxiv.org/abs/2001.00439)
