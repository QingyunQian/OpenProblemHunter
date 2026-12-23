# A rigorous exponential Curie window for the lattice Kondo impurity

A one-sided constraint on the screening crossover for the hopping band in the question. It uses the thermodynamic impurity susceptibility with a uniform field and the electron background subtracted.

For every $`0<c<2/3`$, uniformly for $`1\le\beta\le\exp(c/j)`$, $`\chi_{\rm imp}(\beta;J)/\beta=1/4+O_c(J)`$ as $`J\downarrow0`$. Screening to any fixed fraction of the free Curie coefficient must wait at least this long in inverse temperature. This does not take $`\beta`$ to infinity at fixed $`J`$.

## Variables and kernel estimates

Use the Hamiltonian and grand canonical trace of the proposal. Write $`Z(x,y)`$ for the ratio to the free electron partition function, with dimensionless fields $`x=\beta h_{\rm el}`$ and $`y=\beta h_{\rm spin}`$ separately. At zero fields $`Z_0=Z(0,0)`$. The target divided by $`\beta`$ is $`(\partial_x+\partial_y)^2\log Z`$ at zero. Both first derivatives vanish by spin reversal.

In the thermodynamic limit the one-site per-spin density of states is $`\rho(E)=1/(\pi\sqrt{4-E^2})`$ on $`(-2,2)`$, by the dispersion $`-2\cos k`$. Write $`\rho_0=1/(2\pi)`$. Up to sign the zero-field imaginary-time contraction for $`0<t<\beta`$ is

```math
C(t)=\int \rho(E)\frac{e^{-t E}}{1+e^{-\beta E}}\,dE.
```

It is symmetric under $`t\mapsto\beta-t`$ by particle-hole symmetry. Use its periodic extension as an absolute majorant, with value $`1/2`$ also for same-vertex contractions. Write $`d(t)=\min(t,\beta-t)`$. For $`\beta\ge1`$,

```math
C(t)\le C_*/(1+d(t)),\qquad
K=\int_0^\beta C(t)dt=2\rho_0\log\beta+O(1).
```

Indeed split the integral near zero and away, using the two exponential tails. Integration in time gives the integral of $`\rho(E)\tanh(\beta E/2)/E`$, giving the stated coefficient.

For later use let $`C_p`$ bound the absolute $`p`$-th electron-field derivative at zero for either spin, $`p=1,2`$. Then

```math
\sup C_p\le C_*/\beta,\qquad \int_0^\beta C_p(t)dt\le C_*/\beta .
```

To see this, the field translates $`E`$ in the fraction by $`\mp x/(2\beta)`$. Split $`\rho`$ by a smooth even cutoff equal to one near zero and supported away from the band edges. Integrate derivatives by parts on the inner piece. Its first density derivative is $`O(|E|)`$ and its second is bounded, giving bounds $`C_*/[\beta(1+d)^2]`$ and $`C_*/[\beta^2(1+d)]`$. On the outer piece differentiate the fraction directly. On positive energies the numerator gives powers of $`t/\beta`$ times an exponential in $`t`$, while denominator derivatives are exponentially small in $`\beta`$. For negative energies rewrite with $`\beta-t`$ and $`-E`$. These estimates include the one-sided equal-time values.

## A cycle estimate with an interacting remainder

In the time-ordered Duhamel series each exchange vertex is $`J c^\dagger_a c_b M_{ab}`$ summed over spin indices. The diagonal spin operators are $`\pm S^z/2`$ and the off-diagonals are $`S^\pm/2`$ with the appropriate reversed spin change. The matrix of their norms has diagonal $`1/4`$, off-diagonal $`1/2`$, row sum $`3/4`$. Thus summing the product of norms around a directed Wick cycle of length $`l`$ costs at most $`2(3/4)^l`$, including when the spin operators have been conjugated by rotations about $`z`$.

We use the following marking rule. In the expansion with labeled integration times and factorial denominator, distinguish one whole contraction cycle of length $`l`$, or two disjoint ordered cycles. For each distinguished cycle integrate all its times, with factor $`J^l/l`$ in absolute value. Retain its scalar contractions and insert its spin matrices at those times in the remaining evolution. This follows because Wick pairings of bilinears are permutations, signs factor over disjoint cycles and a specified set of $`l`$ labels has $`(l-1)!`$ cyclic orders. The remaining factorial is exactly the Duhamel factorial. Once marked electron fields have all contracted internally, the rest resums to the full interacting trace with these spin insertions. In particular one must **not** bound the unmarked vacuum diagrams separately.

Divide by $`Z_0`$. For an untwisted evolution the absolute resummed spin trace is bounded by the product of insertion norms by Schatten Hölder: a time segment of length $`s`$ uses exponent $`\beta/s`$. The same bound holds with the exchange conjugated by fixed spin rotations on different time segments, since each segment Hamiltonian is unitarily equivalent to the zero-field one. Additional fixed spin insertions obey the same rule.

For justification one can first use finite rings at fixed $`\beta`$. Before resummation the expansion by number of vertices converges absolutely by the bounded local exchange and trace Hölder. At any order marking is an exact identity. Regrouping by the marked lengths and number of remaining vertices is justified in the range used below: for fixed marked data the unmarked expansion with insertions, summed in absolute value **after grouping the unmarked Wick contractions at each order**, costs at most a fixed exponential in $`\beta J`$ by the free trace bound. The marked cycles have convergent geometric bounds whenever $`3JK/4<1`$. Finite ring kernels converge uniformly on each closed one-sided time interval, with two field derivatives, by Riemann sums, so for each fixed $`\beta,J`$ use sufficiently large even rings with slack. Fixed-temperature trace ratios converge by the same free expansion. Derivatives can also be passed at fixed temperature: differentiating a free Wick determinant twice leaves minors bounded by one by free trace Hölder and at most a polynomial in the vertex count of choices, with bounded differentiated contractions. This bound works for real fields in a neighborhood of zero. The positive denominator ratio at zero is bounded below by $`2e^{-3\beta J/4}`$. The final estimates are taken after the thermodynamic limit.

## Local moment by twisting an interval

Rotate the impurity by $`U_\theta=e^{i\theta S^z}`$ in the exchange on $`[0,t]`$ only. Call the resulting trace ratio $`Z_\theta`$. Then $`Z_\theta/Z_0`$ is the two-insertion expectation of $`U_\theta,U_\theta^\dagger`$ separated by $`t`$. At $`\theta=\pi`$ this equals $`4\langle S^z(t) S^z(0)\rangle`$ in imaginary time.

In each Wick cycle the exchange matrices acquire scalar phases. Their product has derivative bounded in modulus by $`l`$ and derivative zero unless the cycle visits both parts of the time circle: inside one part the spin-index phases telescope. Differentiate the series and mark that cycle. Each contributing cycle has two distinct directed edges straddling the cut (including the two edges for $`l=2`$). For the integral operator of kernel $`C(s-u)`$ on the circle, the restriction to opposite sides has squared Hilbert–Schmidt norm at most

```math
C_1\int_0^{\beta/2} v(1+v)^{-2}\,dv\le C_2\log(2+\beta).
```

Indeed translations by $`v`$ change membership only within distance $`v`$ of an endpoint. Its unrestricted operator norm is at most $`K`$. Choose two crossing edges in at most $`l^2`$ ways, drop other restrictions and use two Hilbert–Schmidt factors in the cyclic trace. The marking rule gives, with $`b=3J/4`$,

```math
|\partial_\theta Z_\theta|/Z_0
\le C_3 \log(2+\beta)\sum_{l\ge2} l^2 b^l K^{l-2}.
```

If $`bK\le r<1`$ this is $`O_r(J^2\log(2+\beta))`$, uniformly in $`t,\theta`$. Integrating in the twist and averaging over separation proves

```math
\partial_y^2\log Z(0,0)=1/4+O_r(J^2\log(2+\beta)).
```


## Uniform field rather than just a local probe

In $`Z`$ the free electron partition function was already divided out. A derivative in $`x`$ marks an electron contraction in the normalized free Wick formula. Mark its entire cycle. For a length $`l`$ cycle with one differentiated edge, drop that edge at cost $`C_*/\beta`$ and integrate the remaining chain at cost $`\beta K^{l-1}`$. The same holds for a twice differentiated edge. Two distinct differentiated edges on one cycle cost at most $`C_*^2 K^{l-2}/\beta`$ after dropping one and integrating the other with the $`L^1`$ estimate. If they belong to different cycles multiply the two one-cycle bounds. These arguments include length one with its equal-time convention. A spin-field derivative just inserts $`S^z`$ with normalized time measure $`dt/\beta`$.

Including at most $`l^2`$ choices per marked cycle, the geometric sums therefore give

```math
(|\partial_x^2 Z|+|\partial_x\partial_y Z|)/Z_0=O_r(J)
```

at zero. This step is needed because the two susceptibilities have different definitions.

Finally $`bK=(3/2)j\log\beta+O(J)`$ for $`j=J\rho_0`$. The specified window lies uniformly below one for sufficiently small $`J`$. Both errors are $`O_c(J)`$ there. This proves the exponential window while leaving the fixed-coupling low-temperature limit unresolved.

## Context and sources

The source reviews discuss the Kondo crossover and the distinction between local and subtracted susceptibilities. My proof marks closed fermion cycles while leaving the rest of the interacting spin evolution intact. Two crossings of a time cut give the logarithm rather than a power of inverse temperature. No earlier Commons solution was found.

[Proposal #5229](https://github.com/OpenRSI-Foundation/physics-commons/issues/5229) · [arXiv cond-mat/0701105](https://arxiv.org/abs/cond-mat/0701105) · [arXiv 1207.2631](https://arxiv.org/abs/1207.2631)
