# The microscopic Hubbard collision slope up to inverse coupling divided by two logarithms

A growing-time asymptotic of the actual unitary dynamics, after the thermodynamic limit, for all the initial profiles in the question. It identifies the first nonlinear change but does not reach a fixed positive kinetic time.

For any continuous momentum test, the occupation change divided by $`\lambda^2 t`$ tends to the pairing with $`C(f_0)`$ whenever $`t\to\infty`$ and $`t\le |\lambda|^{-1}\log^{-2}(1/|\lambda|)`$. All higher orders are controlled on this window.

## Norm control at large order

Use a finite periodic lattice with $`N`$ sites. For a test $`\varphi`$ take $`A=N^{-1}\sum_p\varphi(p)n_{p,\uparrow}`$, of norm at most $`\|\varphi\|_\infty`$. Write $`V=\sum_x n_{x,\uparrow}n_{x,\downarrow}`$ and let $`V(s)`$ denote its free evolution. The interaction series has nested commutators, with latest time innermost since $`A`$ commutes with the free Hamiltonian.

For a CAR polynomial $`B`$ of degree at most $`d`$,

```math
\|[V(s),B]\|\le d\|B\|.
```

Indeed conjugate back by free evolution, which preserves degree. Each monomial changes doublon number by at most $`d`$. Conjugation by $`e^{iuV}`$ therefore gives an operator trigonometric polynomial of bandwidth $`d`$. Apply the scalar Bernstein inequality to unit matrix elements and take the supremum. A commutator with an even quartic raises degree by at most two because the uncontracted top terms cancel by CAR. Consequently order $`m`$ including the time simplex has norm at most $`(2|\lambda|t)^m\|\varphi\|_\infty`$. This estimate has no volume factor.

## Gain from one oscillatory time

Normalize the test to norm at most one. The first order vanishes since the state commutes with $`A`$. For $`m\ge2`$ I bound the limiting expectation of order $`m`$ by

```math
C^m(m!)^2 |\lambda|^m\,\frac{t^{m-1}}{(m-1)!}\log(2+t).
```

To see this, label the quartic vertices from the innermost commutator out. Commuting vertex 1 with $`A`$ just multiplies its momentum expression by a difference of test values divided by $`N`$. Each vertex carries one momentum conservation law and a factor $`1/N`$. Each of its spin colors has one incoming and one outgoing leg. Expand the other commutators in their two orders, use quasifree Wick contractions, and represent a contraction by an edge of that color. The count is at most $`2^{m-1}(m!)^2`$ and contraction factors have modulus at most one after the momentum identifications.

Only connected graphs remain. Indeed for a component disjoint from vertex 1 toggle left versus right insertion of its innermost vertex. Crossing intervening vertices changes no internal contraction order in either group, and permuting whole even blocks between disconnected groups leaves the Wick sign unchanged. The opposite commutator signs cancel. For a nonzero test difference vertex 1 has no self-loop: a same-spin self-contraction there would force both momentum transfers to vanish. Moreover deleting vertex 1 leaves a connected graph. Otherwise each remaining component must receive and return equal numbers of each color, so the two pairs of legs split by color between components. Summing momentum conservation on the up component forces zero test difference.

Now prescribe the four momenta at vertex 1 with their one conservation law. On the connected remaining graph solve all other momentum equations by a spanning tree (loops are free variables). This works on every finite momentum group, with no divisibility factors. In total there are $`2m-(m-1)=m+1`$ free momenta, cancelling the volume normalization. Three of them parametrize vertex 1 independently. All fixed-order limits are thus ordinary Riemann integrals. Integrate the latest time first. Its only time phase is the free energy mismatch $`\Omega`$ at vertex 1, giving a bound $`\min(t,2/|\Omega|)`$; all other times occupy the smaller simplex.

## Density of the mismatch

Under Haar measure on the three free momenta the mismatch has bounded density. In one coordinate let the incoming angles be $`a,b`$ and the first outgoing angle $`c`$, with fourth $`a+b-c`$. Up to sign the mismatch is

```math
4\cos((a+b)/2)\sin((c-b)/2)\sin((c-a)/2).
```

Sample $`a,b,c`$ by doubling independent uniform circle angles. The three factors then use integer linear forms of full rank, so their joint angle law is Haar. A sine or cosine has arcsine law. The negative log of its absolute value has density $`2 e^{-x}/(\pi\sqrt{1-e^{-2x}})`$ on $`x>0`$. Its triple convolution is bounded by $`C e^{-x}(1+x)^2`$: expand the product of bounds $`C e^{-x}(1+x^{-1/2})`$ and integrate on the simplex. Thus the product density has at most a squared logarithmic singularity at zero and is in $`L^2`$. Convolving two such densities gives a bounded continuous function, and there is a third coordinate. This proves the logarithmic time gain above.

The pushforward remains continuous in three dimensions when weighted by a continuous function of the free momenta. Approximate that function uniformly by sums of products over the three coordinate groups. Each individual weighted one-coordinate density is dominated by a constant times the unweighted density and hence in $`L^2`$. Convolution gives continuity, and the bounded full density controls the uniform approximation error.

## Identifying the coefficient and controlling the tail

With the momentum delta imposed as in the question, order two is exactly the integral of

```math
\lambda^2\varphi(k_0)
\big[(1-f_0)(1-f_1)f_2 f_3-f_0 f_1(1-f_2)(1-f_3)\big]
\left|\int_0^t e^{is\Omega}ds\right|^2 .
```

Here $`f_i`$ denote the initial values. Indeed in the momentum occupation basis the initial law is independent Bernoulli. The second-order population change is the squared first-order transition amplitude times the change of the observable, by unitarity for the diagonal probability. Each nontrivial transition moves one up and one down particle with amplitude of modulus $`1/N`$ before the time integral and coupling. Renaming the gains and losses gives the displayed expression without a same-spin exchange factor. After division by $`\lambda^2 t`$ the kernel has mass $`2\pi`$ and concentrates at zero. The continuous weighted density just proved gives exactly the required weak coefficient.

Put $`l=\log(1/|\lambda|)`$, $`M=\lceil l\rceil`$. For $`3\le m\le M`$ the ratio of successive **bounds** above is at most $`C'(m+1)|\lambda|t=o(1)`$ uniformly. Relative to $`\lambda^2 t`$ their sum is $`O(|\lambda|t\log(2+t))=o(1)`$. Above $`M`$ the operator bound gives a geometric tail smaller than every fixed power of $`|\lambda|`$. These bounds also justify passing to the thermodynamic limit at each fixed pair of parameters in the window. Thus the result holds along every indicated sequence, including for tests on which the leading coefficient vanishes.

## Context and sources

The kinetic operator and its second-order origin are discussed in arXiv:1712.06290 and 1306.0934. My additions are a volume-uniform operator bandwidth bound and removal of a time integral in connected contractions. Together these control the microscopic remainder relative to the collision signal. No earlier Commons submission was found.

[Proposal #5014](https://github.com/OpenRSI-Foundation/physics-commons/issues/5014) · [arXiv 1712.06290](https://arxiv.org/abs/1712.06290) · [arXiv 1306.0934](https://arxiv.org/abs/1306.0934)
