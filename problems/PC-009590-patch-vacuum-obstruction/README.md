# PC-9590 | An obstruction already in the first vacuum column

Consider the scalar cubic contact vertex with three possibly distinct species in $d+1$ dimensions, $d\ge2$, and the expanding-patch Bunch–Davies mode prescription. The result applies also to a single species with the usual symmetry factor. In the entire absolutely convergent mass domain the vacuum-to-three column is nonzero on an open set of physical triangles, yet its squared norm **per comoving volume** diverges by a power. This prevents a specific natural dictionary with the orthonormal global prescription. It also distinguishes finite-cutoff Gram subtraction from a differentiable Fock unitary.

## Mode convention and domain

Set $H=1$, $`x=-\eta>0`$, $`\nu_j=\sqrt{d^2/4-m_j^2}`$ with nonnegative real part, purely imaginary on the principal series. Use $`[a_{\bf k},a^\dagger_{\bf p}]=(2\pi)^d\delta^d({\bf k}-{\bf p})`$ and modes

$$
u_j(k,x)=\tfrac{\sqrt\pi}{2} e^{i\pi(2\nu_j+1)/4}x^{d/2}H^{(1)}_{\nu_j}(kx).
$$

Their early phase is $e^{ikx}$ and the coefficient at large $kx$ is $`x^{(d-1)/2}/\sqrt{2k}`$. Strip one spatial delta function. Up to the vertex factor the outgoing vacuum amplitude is the integral of $`\prod u_j^*`$ against $dx/x^{d+1}$. This is the contact rule of [the patch construction](https://arxiv.org/abs/2309.07092), Eq. (17). The future absolute convergence criterion, also visible in its Eq. (74), is

$$
p=d/2>\sum_j\operatorname{Re}\nu_j.
$$

The strict inequality includes the logarithms at $\nu=0$. For necessity each positive real order has a nonzero leading power, each zero order a log, and a nonzero imaginary order has two powers of unequal modulus, bounded away from complete cancellation for small positive argument. The past is defined by BD damping. For equal complementary masses this requires $`\nu<d/6`$, i.e. $`m^2>2d^2/9`$ in these units.

Rotate $x$ to $-it$, consistent with the damped negative-frequency exponent. The small arc vanishes by the above test. The Hankel-to-$`K`$ identity gives the stripped answer, up to a fixed nonzero constant depending only on masses and convention,

$$
F(k_1,k_2,k_3)=\int_0^\infty t^{p-1}\prod_j K_{\nu_j}(k_j t)\,dt .
$$

For imaginary order one uses $`K_{\bar\nu}=K_\nu`$. The rotation can be performed from a slightly tilted past contour, so no undamped large semicircle is required.

## Nonvanishing even for oscillatory principal modes

Positivity of the integrand would be an invalid argument for imaginary orders. Instead take $`k_2=k_3=1`$ and Mellin transform in $`k_1=y`$. For real

$$
\operatorname{Re}\nu_1<s<p-\operatorname{Re}\nu_2-\operatorname{Re}\nu_3
$$

absolute convergence permits Fubini. Put $q=p-s$. The answer is

$$
2^{s-2}\Gamma((s+\nu_1)/2)\Gamma((s-\nu_1)/2)
\frac{2^{q-3}}{\Gamma(q)}
\prod_{\epsilon,\delta=\pm1}
\Gamma((q+\epsilon\nu_2+\delta\nu_3)/2).
$$

For a direct derivation use $`K_\nu(t)=\tfrac12(t/2)^\nu\int_0^\infty b^{-\nu-1}e^{-b-t^2/(4b)}db`$. One Gaussian power integral gives the single transform. For the pair integrate the common $t$ first, then split the two Schwinger variables into sum and fraction. The sum gives a gamma integral and the fraction a beta integral, producing the four factors above. All gamma arguments have positive real part. The product never vanishes.

The original integral is real analytic in positive momenta by local holomorphic domination. It therefore cannot vanish throughout $`0<y<2`$, the strict triangle interval. By continuity a compact angular patch of momentum pairs with $`{\bf k}_3=-{\bf k}_1-{\bf k}_2`$ exists on which the modulus is bounded below at unit radius, away from soft or folded configurations.

## What fails in a state dictionary

By variable substitution $`F(\lambda k_i)=\lambda^{-d/2}F(k_i)`$. The norm of the three-creation coefficient in the free Fock normalization contains, after removing the translation volume from the squared delta,

$$
\int d^d{\bf k}_1\,d^d{\bf k}_2\,|F(k_1,k_2,|{\bf k}_1+{\bf k}_2|)|^2
\ \ge\ c\int_1^\Lambda R^{2d-1-d}dR
=\frac{c}{d}(\Lambda^d-1).
$$

Here $`R^2=k_1^2+k_2^2`$ and the integral on the right is restricted to the patch just found. This divergence remains in a fixed periodic comoving box with no UV cutoff, since on large dyadic shells an open subcone has order $R^{2d}$ lattice pairs. It does not rely on zero modes or infinite translation volume. It describes the infinite future limit taken before removing comoving cutoffs.

In the global orthonormal bases the vacuum-to-three entry vanishes by construction, [Eq. (6.34)](https://arxiv.org/abs/1209.6039). Consequently:

* Separate unitary identifications of incoming and outgoing bases that preserve the vacuum line and its orthogonal complement cannot identify these two columns. The vanishing property is invariant under arbitrary rotations within the complement.
* At finite regulators write the patch column as $`|0\rangle+g|v\rangle+O(g^2)`$ in the relevant sectors after removing the vacuum phase. A compensating outgoing transformation has first-order generator $`|0\rangle\langle v|-|v\rangle\langle0|`$. This is the elementary off-diagonal Gram rotation, up to block-preserving freedoms. Any cancellation by two differentiable incoming and outgoing unitaries around the common free identification would express the offending three-particle vector as a difference of two finite-norm derivatives on the vacuum. The lower bound forbids such a limit. The same test applies to a proposed field-redefinition dictionary if it is implemented by such unitaries.

This does not preclude inequivalent representations, singular dressing maps, finite-time dictionaries or equality of selected projected connected observables. It also does not settle the exchange graphs or the Hilbert-space and double-patch schemes. The obstruction concerns the unprojected columns, not the established perturbative map to late-time wavefunction data reviewed in [the cosmological-amplitudes review](https://arxiv.org/abs/2609.19252).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
