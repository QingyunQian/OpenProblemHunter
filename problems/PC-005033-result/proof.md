# No joint axial and positive radial photon eigenstate for any of the three radii in the dilation-packet convention

All three choices of radial operator, both helicities, arbitrary axial coordinate and strictly positive radius. Generalized states are defined by locally square-integrable spectral packets as detailed below.

An axial eigenvector has the same radial amplitude at every longitudinal momentum, up to a scalar phase. The two large longitudinal momentum limits force azimuthal number zero. The three radial equations then separately contradict that common amplitude. For the boost radius the obstruction is the nonzero second-order term in a weighted norm identity.

## 1. Reduction and convention

Take flat momentum normalization and units with $`c=\hbar=1`$. Write $`s=p_z`$, $`r=|p_\perp|`$, $`p=(s^2+r^2)^{1/2}`$. Use the helicity frame $`\epsilon=(e_\theta+i\sigma e_\phi)/\sqrt2`$ for $`r>0`$, with polar angle $`\theta`$ of the momentum. Its connection vanishes in the $`s,r`$ directions and $`\epsilon^*\partial_\phi\epsilon=-i\sigma s/p`$. Covariant differentiation is precisely transverse projection of differentiation, diagonal in helicity. Thus the axial equation gives in each angular harmonic

```math
e^{-iz_0s}\epsilon e^{im\phi} f(r),\qquad m\in\mathbb Z .
```

The operators preserve these sectors. Use radial measure $`r\,dr`$. Let

```math
L_s=-\partial_r^2-r^{-1}\partial_r+(m-\sigma s/p)^2/r^2,\quad
 H_l=-\partial_r^2-r^{-1}\partial_r+l^2/r^2,\quad D_l=\sqrt{H_l}
```

with nonnegative Friedrichs realizations from smooth compact annulus tests. The root radius is $`\sqrt{L_s}`$. The even radius is $`E_s^*|\nabla_\perp| E_s`$ in form sense, where $`E_s`$ inserts the normalized angular helicity frame and $`|\nabla_\perp|=\sqrt{-\Delta_\perp}`$ acts componentwise.

The boost convention on the physical space is $`N_j=\sqrt p Q_j\sqrt p`$. At $`s\ne0`$ put $`A=p/|s|`$ and define $`B_s`$ by closing on annulus tests the form

```math
\int A\left(|(\sqrt A u)'|^2+(m-\sigma s/p)^2|\sqrt A u|^2/r^2\right)r\,dr.
```

The boost radius acts on tests by $`A^{-1/2}\sqrt{B_s}A^{-1/2}`$, directly from the definition. The positive sandwich is taken by its closed form (the squared norm of $`B_s^{1/4}A^{-1/2}u`$).

Here is the distributional convention. For a distribution on $`r>0`$ require $`F_\chi=\int_0^\infty\chi(b)f(br)\,db`$ to be in radial $`L^2`$ for all smooth compactly supported $`\chi`$ in $`(0,\infty)`$. The radial equation for radius $`R>0`$ means, weakly on annulus tests, for every such packet and almost all $`s\ne0`$,

```math
T_s F_\chi=G_\chi,\qquad G_\chi=R F_{b\chi}.
\tag{1}
```

Here $`T_s`$ is the chosen radius and $`b\chi`$ means the function $`b\mapsto b\chi(b)`$. This is the equation obtained by smearing the original equation at longitudinal momentum $`bs`$ after removing the axial phase and changing transverse momentum to $`br`$. Each radius is homogeneous of degree minus one, including the sandwich by form scaling. Thus simultaneous scaling multiplies the eigenvalue by $`b`$. Smooth packets tending to a delta at one recover $`f`$ distributionally. This definition avoids pairing a distribution directly with an uncontrolled tail of a nonlocal operator. For example ordinary $`J_l(Rr)`$ waves give square-integrable packets by Hankel inversion.

## 2. Two axial limits

On each annulus test as $`s\to\pm\infty`$, all three operators converge strongly on that test to $`D_{|m\mp\sigma|}`$. For the even radius the limiting frame is a constant circular polarization times $`e^{\mp i\sigma\phi}`$ up to phase. Frame insertion converges in $`H^1`$ on the test and the adjoint multipliers converge strongly.

For the other two radii, the forms of $`L_s,B_s`$ converge to that of $`H_{|m\mp\sigma|}`$ as follows. For any weakly converging sequence of vectors with bounded energies, on each compact annulus coefficients converge smoothly, with the gradient controlled there. Weak lower semicontinuity followed by exhaustion gives the global lower bound. The finite-energy space is the Friedrichs form domain, since cutting out the origin costs arbitrarily little by logarithmic cutoffs for bounded functions, with general finite-energy functions first truncated in magnitude. At infinity use ordinary cutoffs. Recovery follows by density of the annulus core and diagonal approximation. In the minimization of form energy plus $`\|u-g\|^2`$ these two bounds imply weak convergence of the minimizers and convergence of the squared norm term by lower semicontinuity, hence strong resolvent convergence. For square roots on tests one may truncate the spectral variable continuously at height $`K`$, since the norm of the omitted part is at most $`K^{-1/2}`$ times the norm after applying the unsquared second-order operator. The latter is uniformly bounded by local smooth convergence, also on $`A^{-1/2}`$ times a test. The outer multiplier is contractive and converges strongly to one.

Taking the two limits in (1) gives $`D_{|m\mp\sigma|}F_\chi=G_\chi`$ as Hilbert-space equations. Indeed the annulus tests are an operator core for each square root by its form construction. Applying the identities twice, including to $`b\chi`$, and subtracting gives $`4m\sigma F_\chi/r^2=0`$ up to sign. Thus only $`m=0`$ remains.

## 3. The surviving packets

Now $`D_1 F_\chi=G_\chi`$. The Hankel transform of order one diagonalizes $`D_1`$ as multiplication by $`x>0`$. Write $`U\chi`$ for the transformed packet. Then $`x U\chi=R U(b\chi)`$. The packet map is continuous on each fixed compact test support by the closed graph theorem, since distributional pairing is continuous. Applying the identity to $`e^{itRb}\chi`$ and differentiating gives $`U(e^{itRb}\chi)=e^{itx}U\chi`$. Fourier inversion therefore implies

```math
U\chi(x)=c(x)\chi(x/R)
```

with $`c`$ locally square integrable. To see this use a cutoff equal to one on the support of $`\chi`$ and commute multiplication by smooth functions through $`U`$. Such cutoffs give consistent local definitions of $`c`$. Also $`F_\chi(dr)`$, meaning the function evaluated at radius $`d r`$ for $`d>0`$, equals $`F_{\chi(\cdot/d)/d}(r)`$. Hankel scaling gives $`c(x/d)=d c(x)`$ almost everywhere for each $`d`$. Thus $`x c(x)`$ is constant by translation invariance in logarithmic coordinates.

Consequently both packets in (1) have smooth compactly supported order-one transforms away from zero. They are rapidly decreasing and $`O(r)`$ at zero by ordinary two-dimensional Fourier inversion in harmonic one. Below write $`F,G`$ for any such pair.

## 4. Three obstructions

For the root radius square (1) using also $`b\chi`$. In the interior we obtain $`L_s F=H_1 F`$, impossible for nonzero $`F`$ since $`s^2/p^2<1`$. The first equation holds in operator sense because $`F`$ belongs to the form domain of $`L_s`$ and the tests determine the output.

For the even radius pass to $`s\to0`$ on tests. The frame is now $`(-e_z+i\sigma e_\phi)/\sqrt2`$, giving $`(D_0+D_1)F/2=G`$ since the two circular components of $`e_\phi`$ have orders one in magnitude. But $`D_1F=G`$ and
$`\|D_1 F\|^2-\|D_0 F\|^2=\int |F|^2 dr/r`$.

For the boost radius, $`A^{-1/2}F`$ belongs to the form domain of $`B_s`$ by the decay and origin behavior just proved (use annular cutoffs). Consequently the test equation gives $`\sqrt{B_s}A^{-1/2}F=A^{1/2}G`$. Its squared norm yields

```math
\int A |G|^2 r\,dr=\int (A |F'|^2+A^{-1}|F|^2/r^2) r\,dr .
```

Subtract the $`s=\infty`$ identity and multiply by $`2s^2`$. Dominated convergence using $`2s^2|A^{\pm1}-1|\le r^2`$ requires

```math
\|rG\|^2=\|rF'\|^2-\|F\|^2 .
```

In fact $`\|rG\|^2=\|rF'\|^2`$. Lift $`F`$ to the normalized first angular harmonic $`u`$ on the plane. Plancherel gives

```math
\|r|\nabla|u\|^2-\|r\nabla u\|^2
 =\|\nabla_\xi(|\xi|\hat u)\|^2-\sum_j\|\nabla_\xi(\xi_j\hat u)\|^2
 =-\|u\|^2,
```

by expanding and cancelling the identical cross terms. The angular part of $`\|r\nabla u\|^2`$ is $`\|F\|^2`$. This proves the contradiction in the last case as well. Every packet is zero, hence so is the state.

## Additional derivation, 25 December 2026

### Why the leading axial limit is insufficient

The two frame limits give Bessel orders $`|m-\sigma|`$ and $`|m+\sigma|`$. A single limit permits the corresponding cylindrical wave. Taking both limits on the **same** packet and subtracting the squared equations leaves $`4m\sigma/r^2`$ up to sign. This kills every nonzero angular harmonic, yet it gives identically zero for $`m=0`$. Thus even both limits alone leave a candidate.

For that harmonic three tests have different sensitivities. Squaring the root equation is legal after packet formation because multiplying a compactly supported test by the dilation parameter preserves the test class. For the even radius, zero longitudinal momentum splits the frame equally between orders zero and one, so equality of their squared norms would force the centrifugal term to vanish. For the boost radius the leading weighted equality merely repeats $`D_1F=G`$. The first variation in $`s^{-2}`$ is essential.

Here is a separate radial derivation of the last obstruction. Write $`g=\mathcal H_1 F`$ under the unitary order-one Hankel transform. The transform of $`G`$ is $`xg`$. The radial dilation generator $`r\partial_r`$ transforms into $`-2-x\partial_x`$ by scaling the measure. Thus the actual difference $`\|rG\|^2-\|rF'\|^2`$ equals
```math
 \int_0^\infty ( |g+xg'|^2+|g|^2-|2g+xg'|^2 )x\,dx
 =-\int_0^\infty (x^2 |g|^2)'\,dx=0 .
```
The boost equation would require this difference to be $`-\|F\|^2`$. The five Gaussian-polynomial tests have unit normalized defect in every case. They test the norm identity on rapidly decaying profiles, independently of the packet support convention. The displayed integration by parts uses only the smooth compact spectral packets proved in the main argument.

## Context and sources

Koczan gives the Cartesian and radial operators in arXiv:2309.12125. I study joint generalized eigenstates for the three operators in the card. The argument uses scaling to work with honest transverse Hilbert-space vectors before taking operator limits. I found no earlier Commons submission on this question.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5033) · [arXiv 2309.12125](https://arxiv.org/abs/2309.12125)
