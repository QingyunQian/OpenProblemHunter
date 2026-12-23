# A once-subtracted scalar exchange kernel and the leading conformal bubble power

## Revised result

After one local subtraction the continuum insertion gives the same linear soft coefficient as the separated position-space calculation. The spectral density and elementary exchange are known inputs. There is no general spinning, resummed or full positive partial-wave reconstruction here.

### Definition of (5) and its nonlocal part

Use test functions in $`C_c^\infty(0,\infty)`$ of $`\nu`$ for the weak kernel, before convolving with vertices. Assume locally finite measure on the closed mass half-line with $`\int(1+m^2)^{-2}d|\lambda|(m)<\infty`$. In (5) the PV is in $`\nu`$ before the $`m`$ integration. The real resolvent multiplier is subtracted at $`\nu^2=-1`$:

```math
\frac1{\nu^2-m^2}+\frac1{1+m^2}
=\frac{1+\nu^2}{(\nu^2-m^2)(1+m^2)} .
```

This is $`O(m^{-4})`$ uniformly on compact test support at large $`m`$. For $`m`$ in a bounded interval use the smooth change to $`\nu^2`$ and the Hilbert transform of a smooth compact test extended by zero. It is bounded there, so the principal values define a distribution even for atoms. The bubble measure grows as $`m\,dm`$ and needs just this degree-zero subtraction. Faster growth outside the hypothesis is excluded.

At a finite upper mass cutoff the added multiplier is constant in spectral energy. The KL completeness kernel $`(2/\pi^2)\nu\sinh(\pi\nu)P_\nu`$ integrated on the half line is the radial identity, hence this adds only a local vertex after radial integration. Changing the subtraction point likewise changes only a contact term. This is entire in the spectral parameter at the multiplier level. It cannot shift the soft pole, nor produce a term linear in $`s`$ at fixed nonzero hard energies. Perform this subtraction on the **unsplit** kernel. Splitting a divergent contact integral into separate soft powers would not be justified.

More explicitly, at finite cutoff test (5) first on compact radial wavepackets, and undo the KL transform by (1). One obtains the single-mass branch sum (2) integrated against the cutoff measure plus precisely the contact above. For the nonlocal equal-power coefficient one can now use the BD product in §4. The two powers together have finite density-weighted behavior at $`m=0`$ since $`m\tanh\pi m=O(m^2)`$. At infinity the equal-power coefficient after including the density decays exponentially by $`|\Gamma(1+im)|^2=\pi m/\sinh\pi m`$. Thus the cutoff can be removed for this term independently of the contact subtraction. For $`s\sqrt{uv}/2<1`$ shift the full paired contour to imaginary part $`-1/2-\delta`$, $`0<\delta<1/2`$, retaining the next analytic powers separately. The residue product from (5) in these conventions is

```math
(-2\pi i)\frac{-iH^2}{8\pi^3}\frac{H^2(uv)^2s}{2}
=-\frac{H^4(uv)^2s}{8\pi^2}.
```

With the stripped vertex responses $`-2/x,-2/y_{\rm hard}`$ it gives $`-H^4s/(2\pi^2 x y_{\rm hard})`$. This evaluates the leading coefficient with fixed-time expansion followed by the damped vertex transforms. It does not assert absolute termwise convergence of the entire late-time series.

### Normalization audit

Write $`X=2\theta`$. With the branch of $`G_+`$ in (1), (2) equals $`4\sin^2((X-i\pi\mu)/2)P_\mu-2\pi\sin X\,G_+`$. Indeed $`\cos(X-i\pi\mu)=\cos X\cosh\pi\mu+i\sin X\sinh\pi\mu`$ and the imaginary parts cancel. This is [Di Pietro et al., eq. (6.7)](https://arxiv.org/abs/2108.01695) with $`X=\pi(d/2-2i\nu_\phi)`$, after stripping the common external factor and using $`\Gamma(i\mu)\Gamma(-i\mu)=\pi/(\mu\sinh\pi\mu)`$ with radial harmonic $`\mu\sinh(\pi\mu)P_\mu/\pi^2`$ and the overall radial factor $`\pi`$. Opposite branch conventions conjugate both entries.

For $`d=3,\nu_\phi=i/2`$, the product of eight gamma factors in (D.4), divided by $`\Gamma(3/2\pm i\nu)`$ (both signs), is $`\pi^3/\cosh\pi\nu`$. This follows by shifting $`5/4`$ to $`1/4`$ and duplicating the $`1/4,3/4`$ pair. Thus the function in (D.4) is $`1/(16\pi\cosh\pi\nu)`$ and the width in (6.34) is $`\tanh(\pi\nu)/(32\pi\nu)`$. Multiplying respectively by $`4H^2\nu\sinh(\pi\nu)/\pi`$ and $`8H^2\nu^2/\pi`$ gives the density in §4. Equivalently the symmetrized full-line density of [the split representation, §4, eq. (4.12)](https://arxiv.org/abs/2602.09977) is $`\nu\tanh(\pi\nu)/(16\pi^2)`$ in unit-radius conventions. Folding to the half line and Wick contracting the two identical fields supply two factors of two. This is the density cited as eq. (70) in the review. The subsequent chain factorization and resummation there go beyond this single insertion. Compare [the collapsed exchange, eq. (4.27)](https://arxiv.org/abs/2409.02072) and [the KL-Fourier treatment, §§5.2–5.3 and Appendix A](https://arxiv.org/abs/2604.15251). Here the check concerns the local subtraction and the same leading soft term in two representations. The generic three-point intertwiner normalization is left unevaluated.

There are three different operations here. The jump in the mass parameter cuts an AdS resolvent, the monodromy in $`s^2`$ cuts a soft power, and the physical four-point density is a norm after a complete set of states has been inserted. The formulas below connect them, including a continuum example with two independent coefficient checks. In particular reading a positive four-point weight directly from an oscillatory residue would in general give an incorrect answer.

Use $`h=d/2`$, $`\mu^2=m^2/H^2-h^2>0`$, $`q=s^2`$. Take a discontinuity by upper minus lower boundary value at $`q=-r`$, $`r>0`$. Use the scalar harmonic normalization below. External normalizations can be included in the two vertex functions. The contour statements apply to smeared diagrams, with analytic regularization of divergent local integrals and the same subtractions before and after rotation.

## 1. The pole crossing and the real spectral kernel

Remove $`(zz')^h`$ from the two radial legs. In the Euclidean Poincaré patch put $`P_\nu=K_{i\nu}(sz)K_{i\nu}(sz')`$. Kontorovich–Lebedev inversion of the radial delta function gives, initially for $`\Re a>0`$,

```math
G_a=I_a(sz_<)K_a(sz_>)
=\frac2{\pi^2}\int_0^\infty
\frac{\nu\sinh\pi\nu}{\nu^2+a^2}P_\nu\,d\nu .
```

The Bessel Wronskian fixes the derivative jump. On taking $`a=0^+\pm i\mu`$ the positive-axis pole arrives from opposite sides. Thus

```math
G_\pm=G_{\rm pv}\mp \frac{i}{\pi}\sinh(\pi\mu)P_\mu .
\tag{1}
```

Here $`G_{\rm pv}`$ uses the same integral with a principal value. This is a residue with the **half-line** Jacobian $`1/(2\mu)`$.

For clarity derive the in-in combination for a real nondifferentiated cubic coupling. Use the BD mode

```math
f_\mu(u)=H^{(d-1)/2}e^{-i\pi/4}u^h K_{i\mu}(-isu)/\sqrt\pi,\qquad u=-\eta .
```

Rotate $`u=-i\sigma z`$ on branch $`\sigma=\pm`$. Strip $`H^{d-1}/\pi`$ and put the phases from $`u^h`$ into the vertex measure. An opposite-branch propagator gives $`P_\mu`$. For the ket pair the smaller radial argument traverses the lower edge of the negative axis. The Bessel continuation
$`K_{i\mu}(e^{-i\pi}x)=e^{-\pi\mu}K_{i\mu}(x)+i\pi I_{i\mu}(x)`$
and (1) give $`\cosh(\pi\mu)P_\mu+i\pi G_{\rm pv}`$. The bra pair gives the conjugate. One may rotate with a small indentation first, then take boundary values. For the same branch the ordered integrals rotate together with the common end face fixed.

Write the rotated pair vertices as $`-i\sigma e^{-i\sigma\theta}V_L(z)`$ and similarly on the right. For identical leading real weights $`\Delta_e`$ the phase is $`\theta=\pi(2\Delta_e-h)/2`$, from $`du\,u^{-d-1+h+2\Delta_e}`$ with external profiles normalized to the leading power. For conformal scalars in four bulk dimensions $`\theta=\pi/4`$. Adding the four products gives the following operator between $`V_L`$ and $`V_R`$, in units $`H^{d-1}/\pi`$:

```math
\boxed{2(1-\cos(2\theta)\cosh(\pi\mu))P_\mu
-2\pi\sin(2\theta)G_{\rm pv}.} \tag{2}
```

For several vertex structures keep the four branch multipliers separately in this derivation. The same $`2\times2`$ propagator rule applies without assuming a common angle. Contact terms from derivatives are local at the joined point.

## 2. Closing the soft contour

The equal-index parts of $`P_\nu`$ at small $`q`$ are

```math
\frac{\Gamma(-i\nu)^2}{4}(qzz'/4)^{i\nu}
\prod_{w=z,z'}{}_0F_1(1+i\nu;qw^2/4)
\quad+\quad(\nu\to-\nu).
\tag{3}
```

Mixed powers are analytic in $`q`$ at fixed $`\nu\ne0`$. The continuation of $`q^{i\nu}`$ to the two banks multiplies the difference by $`-2\sinh(\pi\nu)`$ relative to $`r^{i\nu}`$. Keep the full pair near zero, where separate coefficients have kinematic poles. For the $`+i\nu`$ power deform into the lower half-plane, since $`\log q<0`$ in hard units. A PV pole on the contour contributes $`-i\pi`$ times its residue. In particular at $`\nu=\mu`$ the PV part of (2) adds $`2i\sin(2\theta)\sinh(\pi\mu)`$ to the atom coefficient. The sum is

```math
2[1-\cos(2\theta+i\pi\mu)]=4\sin^2(\theta+i\pi\mu/2).
```

The upper deformation gives the conjugate. This is the contribution of the identified pole. Further poles encountered in larger shifts must also be included. A finite contour shift, with its remaining line integral, suffices and requires no assumption on semicircles at infinity.

For instance let $`U_L(\nu,q)`$ be the integral of $`V_L(z)z^{i\nu}{}_0F_1(1+i\nu;qz^2/4)`$, and similarly $`U_R`$. The identified pair contributes to the discontinuity

```math
\frac{H^{d-1}}{\pi}
[-2\sinh\pi\mu]\,
\Gamma(-i\mu)^2\sin^2(\theta+i\pi\mu/2)
(r/4)^{i\mu} U_L(\mu,-r)U_R(\mu,-r)
\quad-\quad\text{complex conjugate}
\tag{4}
```

for real vertex profiles. In particular $`U_L(\mu,0)=\Gamma(1/2+i\mu)/x^{1/2+i\mu}`$ for the stripped conformal vertex $`V_L=z^{-1/2}e^{-xz}`$, $`x=k_1+k_2`$. The same result follows directly from the equal powers of the BD product using $`\Gamma(-i\mu)\Gamma(1+i\mu)=i\pi/\sinh(\pi\mu)`$. This checks the branch and the normalization. Exponentially decreasing profiles allow integration of (3) for $`|s|`$ below both hard energies. In a spectral integral perform the splitting on a regulated contour and combine terms before removing any regulator, rather than assuming termwise convergence of a complex-bank expansion.

## 3. From one pole to measures and partial waves

For a once-subtracted scalar two-point insertion with de Sitter Källén–Lehmann measure $`d\lambda(m)`$ use the real label $`m`$ here for the principal frequency. Integrate (2) against this measure. Concretely the resulting half-line **exchange** coefficient of $`P_\nu`$, in the same units, is the distribution

```math
2(1-\cos(2\theta)\cosh\pi\nu)d\lambda(\nu)
-\frac4\pi\sin(2\theta)\,\nu\sinh\pi\nu\,d\nu
\ {\rm pv}\!\int_0^\infty\left(\frac{1}{\nu^2-m^2}+\frac{1}{1+m^2}\right)d\lambda(m).
\tag{5}
```

Polynomial subtractions of the resolvent are to be matched by local interactions. Equation (5) includes mixing by using a matrix measure between the two couplings. It implements a mass cut by a Cauchy transform, not just substitution of a complex mass in a single block. For a decaying meromorphic density deform the combined equal-index contour in (3). A displaced pole $`\nu_*=\omega-i\gamma`$ yields $`q^{\gamma+i\omega}`$ times its vertex residues, a multiple pole differentiates this expression, and a branch interval yields the integral of the jump with this same multiplier. With a measure satisfying the subtracted integrability condition above, (1) and (5) are weak boundary values and no discrete resonance expansion is implied. Light discrete terms, if present, are separate residues obtained on moving the contour through their poles.

To state precisely the connection to the **full** density, define the split three-point function $`T_\nu(L)=\int V_L(z)K_{i\nu}(sz)\,dz`$ including the appropriate external kernels. The projected exchange partial wave is $`T_\nu(L)T_\nu(R)^*`$ for reflected pairs. This is the shadow pairing since $`K_{i\nu}=K_{-i\nu}`$, with normalization of the momentum primary absorbed in the two factors. Changing to a unit-normalized intertwiner $`T_\nu=b(\nu)\mathcal T_\nu`$ multiplies (5) by $`|b|^2`$ and the stripped common prefactor. Equivalently determine $`b`$ by the three-point integral at any generic normalization configuration. This conversion is essential when comparing different Plancherel conventions.

For arbitrary intermediate states, decompose the pair-created vector into unitary irreducibles on a complete slice. At label $`(\nu,J)`$ its matrix element in multiplicity channel $`a`$ is $`c_a(\nu,J)\mathcal T_{\nu,J}`$ by covariance, with a vector of coefficients if there is more than one structure. Inserting the identity gives

```math
d\rho_{AB}(\nu,J)=\sum_a c_{aA}\overline{c_{aB}}\,d\Pi(\nu,J).
```

Here $`d\Pi`$ includes multiplicity measure and any atoms. This positive matrix is the spectral weight of the full reflected four-point function in that basis. A signed-axis convention must combine the shadow partners once. Apply (3) to the split legs of this expansion, or its projected tensor analog with the spin intertwiners retained. The collapsed coefficient is the continued weight **times** the two equal-index leg factors. For the two-point insertion graphs (5) gives the exchange contribution before adding the disconnected, crossed, local and other interaction terms. The PV term shows explicitly why positivity of the complete density does not make each perturbative term positive. Nor is a displaced soft residue itself a positive atom. The discontinuity alone need not reconstruct the analytic background.

## 4. Bubble with an independent position-space check

For a closed example use $`d=3`$ and insert $`O=:\!\chi^2\!:`$ for a free conformal scalar, so $`\langle OO\rangle=2W_c^2`$. On the antipodal hyperbolic section $`Z=-\cosh R`$, let $`y=\sinh^2(R/2)`$, $`a=3/2+i\nu`$, $`b=\bar a`$. The normalized spherical wave is $`\varphi_\nu={}_2F_1(a,b;2;-y)`$. Here

```math
W_c=\frac{H^2}{16\pi^2(1+y)},\quad
W_\nu=\frac{H^2|\Gamma(a)|^2}{16\pi^2}\varphi_\nu,\qquad
d\Pi_{\mathbb H^4}=\frac{|\Gamma(a)/\Gamma(i\nu)|^2}{8\pi^2}d\nu.
```

The radial volume is $`16\pi^2y(1+y)dy`$. The remaining integral is
$`\int_0^\infty y(1+y)^{-1}\varphi_\nu\,dy=\Gamma(a-1)\Gamma(b-1)`$
by $`t=y/(1+y)`$, the hypergeometric transformation and Gauss summation. Spherical inversion and BD continuation therefore give

```math
d\lambda(\nu)=\frac{H^2}{4\pi^2}\nu\tanh(\pi\nu)\,d\nu,\qquad \nu>0 .
```

The square is radially $`L^2`$ on this section. Short-distance local extensions are irrelevant to the following nonlocal check.

Before the external integrals the equal-power BD coefficient is

```math
-\frac{\pi H^2 (uv)^{3/2+i\nu}}{4\sinh^2(\pi\nu)\Gamma(1+i\nu)^2}
(s/2)^{2i\nu}.
```

Extend the pair of powers to the full line with the even density above. The first lower pole is $`-i/2`$ with measure residue $`-iH^2/(8\pi^3)`$. The mode coefficient there equals $`H^2(uv)^2s/2`$. Multiplication by $`-2\pi i`$ gives

```math
-\frac{H^4}{8\pi^2}(uv)^2s .
```

This shift can be made at fixed positive times for the leading soft term, since the gamma factors supply exponential decay of the integrand along horizontal lines. Directly, at large spatial distance $`R_x`$, $`2W_c^2\sim H^4(uv)^2/(8\pi^4 R_x^4)`$, and the nonlocal part of the spatial Fourier transform of $`R_x^{-4}`$ is $`-\pi^2s`$. The two coefficients agree. At two stripped conformal cubic pair vertices multiply by the branch responses of $`u^2`$ and $`v^2`$, namely $`-2/x`$ and $`-2/y_{\rm hard}`$ for unit couplings and the $`u^{-2}`$ profile. The discontinuity then replaces $`s`$ by $`2i\sqrt r`$. The bubble's first displaced pole gives a real power despite a positive continuum of oscillators.

**Prior work.** The Euclidean continuation, completeness and positivity frameworks are from [Sleight and Taronna](https://arxiv.org/abs/2109.02725), [Di Pietro et al.](https://arxiv.org/abs/2108.01695), [de Sitter spectral inversion](https://arxiv.org/abs/2306.00090) and the [split-representation bubble analysis](https://arxiv.org/abs/2602.09977). See also [nonlocal cut factorization](https://arxiv.org/abs/2308.14802). The calculation above tracks the two different discontinuities in a common radial normalization and checks the contour coefficient against a direct bubble transform.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
