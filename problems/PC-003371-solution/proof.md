# A finite-radius sign reversal in the spin-two projection

The bound can fail **with or without trimming**. We first give an exact test in terms of radial data. In $`d=2`$ a low-energy spectral splitting of the first scalar and spin-two two-particle levels suffices to violate it. Repulsive weakly coupled massive $`\Phi^4`$ theory on fixed $`\mathrm{AdS}_3`$ gives the splitting. The effect occurs arbitrarily close to $`s=4`$ at fixed radius. No large-radius asymptotic is used.

## Signed radial weights

Set $`a=(\sqrt s-2)/(\sqrt s+2)\in(0,1)`$. The physical radial coordinate is $`-a-i0`$ and the reflected one is $`a`$, with reversed angle, by [Eqs. (3)–(4)](https://arxiv.org/pdf/2210.15683). For **both** projections use the weight built from the original $`t,u`$ as specified in the question. Inserting the reflected $`\tilde t,\tilde u`$ into the square root on just one side would introduce a spurious factor $`4/s`$. Up to the same angle-independent positive constant on both sides the angular multiplier is

```math
W(a,\eta)=\sqrt{(1+a^2)^2-4a^2\eta^2}.
```

Indeed $`(s-4)/(s+4)=2a/(1+a^2)`$. Reflection of the angle is immaterial for even spin. Odd projections vanish for identical bosons. In a radial expansion in powers $`a^E`$ with angular spins $`j`$, only even $`j`$ occur and the contributing descendants of each exchanged primary have even level. This follows also by exchanging the identical pair in the symmetric radial frame.

Let $`w_i`$ denote the real projection at positive radius of the entire contribution from primary $`i`$, including its positive squared OPE coefficient and the multiplier $`W`$. We drop the identity and, for the trimmed version, precisely the indicated low primaries. Analytic continuation gives

```math
\tilde c_\ell=\sum_i w_i,\qquad
c_\ell=\sum_i w_i e^{-i\pi\Delta_i}.
```

A common normalization has been suppressed. These sums converge absolutely at $`a<1`$ by the usual positive Euclidean radial expansion, bounded normalized angular polynomials, and bounded $`W`$. In particular

```math
|\tilde c_\ell|^2-|c_\ell|^2
=4\sum_{i<j} w_i w_j\,\sin^2\!\frac{\pi(\Delta_i-\Delta_j)}{2}.
```

This gives an exact sign criterion. Grouping equal phases first is allowed. Equal signs of all nonzero grouped weights suffice, as does a common phase regardless of signs. For example the disconnected generalized free answer saturates the bound. Without $`W`$, ordinary spin projection of the positive radial expansion has nonnegative weights. With $`W`$, positivity of the radial coefficients alone no longer gives this argument.

## Negative scalar leakage in two boundary dimensions

Write $`\eta=\cos\theta`$ and $`\rho=a e^{i\theta}`$. The chiral global block for identical scalars is $`z^h\,{}_2F_1(h,h;2h;z)`$ with $`z=4\rho/(1+\rho)^2`$. By the quadratic hypergeometric transformation it equals

```math
(4\rho)^h\,{}_2F_1(1/2,h;h+1/2;\rho^2).
```

This identity follows by substitution into the hypergeometric equation and matching the leading term at zero. The multiplier $`W=|1-\rho^2|`$ inserts a square root in each chiral factor, so the normalized radial series begins

```math
(1-x)^{1/2}{}_2F_1(1/2,h;h+1/2;x)
=1-\frac{x}{2(2h+1)}+O(x^2).
```

In particular, using $`d\theta/\pi`$ and $`\cos 2\theta`$ for spin two, a scalar of dimension $`D`$ gives a weight

```math
w_0=-\frac{A_0}{2(D+1)}a^{D+2}[1+O(a^2)],\qquad A_0>0.
```

The negative part comes from the contact normalization exceeding the scalar descendant at this order. A parity pair of spin two of dimension $`E`$ contributes

```math
w_2=\tfrac12 A_2 a^E[1+O(a^2)],\qquad A_2>0
```

in the convention with leading harmonic $`\cos 2\theta`$. Constants include the positive powers of 4.

Consequently suppose these are the only two contributions through angular order $`\max(D+2,E)`$, with a positive gap to the rest, and $`D-E\notin 2\mathbb Z`$. The sum of the other absolute projected weights is then $`o(\min(|w_0|,|w_2|))`$. To see the tail estimate, use absolute radial convergence at a fixed larger radius to bound all high dimensions by a constant times the smaller radius to their common lower cutoff. The finitely many low dimensions are handled by the angular Taylor series above. It follows that the first nonzero term of the signed squared difference is

```math
4w_0w_2\sin^2(\pi(D-E)/2)<0.
```

Here the dimensions are fixed while $`a`$ tends to zero. This is a sufficient **failure** test for exact spectra, without any perturbative assumption.

## Realization by a local bulk interaction

Consider one massive real scalar with $`\mathbb Z_2`$ symmetry, standard quantization and positive small quartic coupling on global $`\mathrm{AdS}_3`$ without gravity. Work in AdS units and keep the renormalized one-particle dimension $`\Delta_\phi>2`$ fixed, for example 4. Units with particle mass one amount to setting the radius accordingly. The physical weak-coupling input is ordinary continuity of the isolated low global-AdS levels and the first-order energy expansion for them. We only need

```math
D=2\Delta_\phi+\gamma g+o(g),\qquad
E=2\Delta_\phi+2+o(g),\qquad \gamma>0
```

for coupling $`g\downarrow0`$. This is the familiar spin-zero first-order shift of a derivative-free contact interaction, as in [Kraus, Megas and Sivaramakrishnan, Sec. 4.1](https://arxiv.org/pdf/2004.08635). Here is a direct identical-particle check.

Normal order the perturbation $`g\Phi^4/4!`$ at first order, absorbing any one-particle shift into the mass. On two-particle states the first-order matrix is a positive constant times the Gram matrix of coincident two-particle wavefunctions, integrated with lapse times spatial volume. This follows by retaining the two-creation two-annihilation term. The lowest two-particle scalar has nonzero coincident wavefunction, hence strictly positive shift. At total energy $`2\Delta_\phi+2`$ and magnetic spin $`+2`$ the one-particle constituents have lowest radial excitation and spins $`l,2-l`$ for $`0\le l\le2`$. There are no four-particle states that low.

In global coordinates $`ds^2=\sec^2 u(-dt^2+du^2+\sin^2u\,d\theta^2)`$ those one-particle modes are proportional to

```math
\sqrt{(\Delta_\phi)_l/l!}\,(\cos u)^{\Delta_\phi}(\sin u)^l
 e^{il\theta-i(\Delta_\phi+l)t}.
```

Substitution gives the free wave equation and the relative normalization follows from the Klein–Gordon norm integral $`(\Delta_\phi+l)\int_0^{\pi/2}\tan u\,\cos^{2\Delta_\phi}u\,\sin^{2l}u\,du`$. The coincident products have identical coordinate dependence, with coefficients $`v_l=\sqrt{(\Delta_\phi)_l(\Delta_\phi)_{2-l}/(l!(2-l)!)}`$ in the ordered tensor basis restricted to Bose symmetry. Their Gram matrix has rank one. Its range is exactly the twice-raised chiral descendant of the ground scalar, since applying the sum of the one-particle raising operators twice gives coefficients $`2v_l`$ by the normalized ladder $`\sqrt{(l+1)(\Delta_\phi+l)}`$. The orthogonal primary has zero first-order shift. The opposite spin is identical. This establishes the stated leading splitting, independent of higher-order shifts.

At zero coupling the two OPE coefficients are strictly positive by the generalized free decomposition and stay nonzero. The next scalar primary starts at $`2\Delta_\phi+2`$, hence leaks into this projection only two powers later. The next spin-two and the higher even spins start at $`2\Delta_\phi+4`$ or above. The four-particle threshold is $`4\Delta_\phi`$. Thus at sufficiently small fixed positive coupling the required gap in projected orders persists. The external field itself is excluded by parity. The first scalar has moved **above** $`2\Delta_\phi`$ and no nonidentity block below it is needed. The spectral gap also exceeds $`\sqrt2\Delta_\phi`$.

For every sufficiently small fixed positive coupling the phase difference is nonzero modulo $`2\pi`$. Choosing $`s>4`$ sufficiently close to threshold now gives the strict reversal. The order of limits avoids a perturbative expansion in $`g\log a`$. Only low-level perturbation theory is used for the physical realization, with no assumption of convergence of a perturbation series for the entire correlator. In particular there is no conflict with a large-radius bound derived by taking a different limit.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
