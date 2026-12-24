# Ballistic propagation to inverse-square times up to logarithms in the two-dimensional Ando model

A quantitative weak-disorder transport result for the exact matrix hopping and uniform disorder in the question. The time scale diverges as disorder goes to zero. Absolute continuity at a fixed disorder remains open.

On regular clean energy windows the mean squared difference of the random and clean propagators on any fixed packet is $`O(1/\log(1/W))`$ uniformly for $`|t|\le W^{-2}/\log^2(1/W)`$. A spectrally filtered local excitation consequently travels a distance of that order with probability tending to one.

## Regular bands

Write $`H=H_0+V`$, with $`V_x=W\xi_x I_2`$ and iid centered uniforms on $`[-1/2,1/2]`$. Use the exact two bands

```math
e_\pm(p)=\sqrt3(\cos p_1+\cos p_2)\pm(\sin^2p_1+\sin^2p_2)^{1/2}.
```

Fix a compact interval $`I`$ inside the spectrum avoiding crossing energies and critical values of both smooth sheets, with a little room. Such intervals exist by Sard and compactness away from the four crossings. On the inverse image of a neighborhood of $`I`$ speeds have a positive lower bound. Put $`l=\log(1/W)`$, $`\eta=W^2 l^2`$. For large $`l`$,

```math
\sup_{E\in I}\int\|(H_0(p)-E-i\eta)^{-1}\|\,dp/(2\pi)^2\le C_I l .
```

Use finitely many local energy coordinates on the regular compact sheets, integrating $`(u^2+\eta^2)^{-1/2}`$ in the normal coordinate. The complement is bounded. For fixed $`W`$ this also bounds normalized momentum sums on all sufficiently large square tori, with a doubled constant by uniform Riemann convergence.

## A correction for a single Bloch mode

In finite volume take a normalized free plane spinor $`v`$ of energy $`E\in I`$ and momentum $`p`$. Let $`R=(H_0-E-i\eta)^{-1}`$ and $`v_j=(-RV)^jv`$. I claim for $`1\le j\le l`$,

```math
\mathbb E\|v_j\|^2\le (C j W^2 l/\eta)^j.
```

Constants below do not depend on the torus size above the preceding cutoff.

Expand the two momentum paths in the square, traversing the second backwards. There are $`2j`$ disorder transfers along a closed walk based at $`p`$, and $`2j`$ resolvent norms, one at each intermediate momentum with the join counted twice. Internal spin products are bounded by those norms since the disorder is scalar. With $`N`$ sites a Fourier transfer is $`W N^{-1}\sum_x\xi_x e^{ikx}`$. By multilinearity of cumulants and independence, each block of size $`m`$ contributes

```math
W^m N^{1-m}\kappa_m(\xi)\,\mathbf1_{\sum k=0}.
```

The moment is summed over set partitions with no singleton. For $`b`$ blocks the constraints leave $`d=2j-b\ge j`$ free transfers (the walk closure follows from the constraints). In path order choose all transfers except each block's last as free. The last is determined by preceding transfers. The momenta immediately **after** each free step are independent summation coordinates in the counting-measure sense: the triangular change has diagonal one even on a composite torus. None is the terminal position. Each has a resolvent available, including at the join. Thus the prefactor $`N^{-d}`$ gives normalized sums and the absolute integral bound is

```math
(C l)^d \eta^{-(2j-d)}\le(C l/\eta)^j
```

for small $`W`$.

For precision about large orders, $`|\kappa_m|\le m! C^m`$ by analyticity of the log moment generating function near zero. Grouping partitions by the number of blocks, using ordered sizes and dividing by $`b!`$, costs at most $`C^{2j}(2j)!2^{2j}/b!`$. Relative to the case $`b=j`$, the extra $`j!/b!\le j^{j-b}`$ is absorbed by the retained factor $`(Cl\eta)^{j-b}`$ from the integral. The geometric sum is bounded for $`j\le l`$. Finally $`(2j)!/j!\le(2j)^j`$. This proves the claim without treating the uniforms as Gaussian.

## Dynamics and packets

Choose $`m=\lfloor c l\rfloor`$ with fixed $`c`$ so small that $`Cc<1/4`$. Put $`v_*=\sum_{j=0}^m v_j`$. The root mean square difference from $`v`$ is $`O(l^{-1/2})`$ by summing $`\sqrt{C j/l}\,(Cc)^{(j-1)/2}`$. To control the final remainder one needs more than a small geometric constant at this order. Use instead, if necessary, a larger regularization $`\eta=A W^2l^2`$ with fixed $`A`$ large and take $`m=\lfloor l\rfloor`$. All estimates above persist with $`C`$ independent of $`A\ge1`$ once $`W`$ is sufficiently small depending on $`A`$. Choose $`C/A<e^{-8}`$. Now the final vector has root mean square norm $`O(e^{-4l})`$. The exact telescoping identity

```math
(H-E)v_*=i\eta(v_*-v)+Vv_m
```

and Duhamel give

```math
\left(\mathbb E\|(e^{-itH}-e^{-itH_0})v\|^2\right)^{1/2}
\le O(l^{-1/2})(1+|t|\eta)+O(|t|W e^{-4l}).
```

This is $`O(l^{-1/2})`$ on the advertised interval since $`A`$ is fixed.

The expectation of the positive squared difference operator commutes with translations. Distinct momenta thus have zero cross terms **after expectation**. Summing over a packet in the free spectral window costs at most a factor two in squared norm from the two spinors per momentum. Transfer to infinite volume first for smooth Fourier packets supported in the window by sampling on the tori. For fixed $`W,t`$ one can approximate exponentials uniformly on the common bounded spectrum by polynomials, use finite range and local convergence of the sampled packets (including convergence of norms), and then remove the polynomial error. Density gives the estimate on the free spectral subspace. The estimate is uniform over deterministic unit packets.

## Transport consequence

Take $`\psi=f(H_0)\delta_{0,a}`$ nonzero with smooth $`f`$ supported in the interior of $`I`$ and a unit spinor $`a`$. For any positive $`v_0`$ less than the minimum band speed there, the free norm inside $`|x|\le v_0 |t|`$ tends to zero by repeated nonstationary phase, summing over $`O(t^2)`$ sites. Smooth spectral projectors on this support make the spin amplitudes harmless. Also $`\|f(H)-f(H_0)\|=O_f(W)`$ by Fourier inversion and Duhamel. Hence the normalized random filtered excitation has probability mass outside this ball tending to one in expectation and in probability for **any** deterministic $`|t|\to\infty`$ within the window. In particular this gives an inverse-square scale up to logarithms for a spatial second-moment lower bound after taking its square root. No implication at infinite time for fixed $`W`$ follows.

## Context and sources

The model and scaling prediction are as in Evers and Mirlin and the proposal. I give a direct finite-order Bloch-vector correction with an order growing logarithmically, retaining the spin matrices and all non-Gaussian cumulants. No earlier Commons solution was found.

[Proposal #5342](https://github.com/OpenRSI-Foundation/physics-commons/issues/5342) · [arXiv 0707.4378](https://arxiv.org/abs/0707.4378)

## Relation to the scalar weak-disorder theory

Schlag, Shubin and Wolff, *Frequency concentration and localization lengths for the Anderson model at small disorders*, J. Anal. Math. (2002), study scalar lattice eigenfunctions in dimensions one and two. In dimension two their momentum-shell scale is $\lambda^{2-\delta}$. [Chen](https://arxiv.org/abs/math-ph/0305051) obtains a three-dimensional lower localization scale at least of order $\lambda^{-2}/\log(1/\lambda)$ by time-dependent expansions. The [Erdős–Yau weak-coupling limit](https://arxiv.org/abs/math-ph/9901020) identifies kinetic transport at the scattering scale for a continuum random Schrödinger problem.

The argument here retains standard ingredients including momentum conservation at disorder blocks, resolvent regularization, coarea control on regular energies and the unitary residual estimate. Its application is to two dispersive matrix bands in two dimensions with uniform non-Gaussian scalar site disorder. One needs bounds on the spinor products and cumulant partitions for that model. The conclusion is finite-time packet comparison through $W^{-2}/\log^2(1/W)$ on regular windows. This stops short of a kinetic limit and gives no spectral-type conclusion at fixed disorder. These observables differ from eigenfunction concentration, so no improvement of the scalar localization-length estimates is claimed.
