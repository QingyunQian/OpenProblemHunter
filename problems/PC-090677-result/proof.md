# Unit-filling condensation up to inverse coupling to the power 11/10 and a uniform second-order free energy

The actual canonical cubic model at filling one without an occupation cutoff. Joint weak-coupling and large-volume bounds at zero and positive temperatures, short of condensation at fixed coupling in infinite volume.

Write $`g=U/t`$. For $`0\le T\le U`$ and $`L\ge 2\lceil g^{-2/5}\rceil`$ the depletion is at most $`C(g^{6/5}+L^2 g^{11/5})`$. The free energy per site in hopping units after adding 6 is $`g/2-g^2 I/4+O(g^{11/5})`$ with $`I`$ the infinite-lattice inverse dispersion integral. The proof leaves a separate positive low-momentum kinetic term after extracting that coefficient.

## Conventions and theorem

Put $`V=N=L^3`$, $`\tau=T/t`$, $`g=U/t`$, $`0\le\tau\le g`$. Use frequencies in $`[-\pi,\pi)^3`$ and write

```math
e(p)=2\sum_{i=1}^3(1-\cos p_i),\quad
 I=\int_{[-\pi,\pi)^3}{d^3p\over(2\pi)^3 e(p)}.
```

Add $`6N`$ after dividing the Hamiltonian by $`t`$, so the one-particle dispersion is $`e`$. Write $`f`$ for this shifted canonical free energy per site, with the ground energy at zero temperature. All constants below are independent of $`L,\tau,g`$ for sufficiently small $`g>0`$. Put $`l=\lceil g^{-2/5}\rceil`$ and suppose $`L\ge2l`$. For the canonical state set

```math
K=V^{-1}\sum_p e(p)\langle n_p\rangle,\quad
 K_{\rm lo} = V^{-1}\sum_{|p|\le1/(10l)}e(p)\langle n_p\rangle,\quad K_{\rm hi}=K-K_{\rm lo},
```

using Euclidean norm. I prove

```math
f=g/2-g^2 I/4+O(g^{11/5}),\qquad K=O(g^2),\qquad K_{\rm lo}=O(g^{11/5}).
```

The population outside the small ball is thus at most $`Cl^2 g^2`$ as a fraction. Inside, excluding zero, it is at most $`C L^2 g^{11/5}`$ by the spectral gap of the free Laplacian. This gives the depletion claim. For smaller $`L`$, the elementary bound $`K\le Cg`$ from the condensate trial and the entropy bound below gives depletion $`O(L^2 g)`$.

## 1. A common phase test in each box

Partition each coordinate interval into integer lengths between $`l`$ and $`2l`$. In a resulting box $`B`$ use the real orthonormal eigenmodes $`a_j`$ of its internal-edge graph Laplacian (Neumann), with $`a_0`$ constant and eigenvalues $`\lambda_j`$. Let $`Q_B`$ lower the occupation of $`a_0`$ by two with unit coefficient, zero below two. This contraction commutes with all the excited modes. Put $`m_j=\langle a_j^\dagger a_j\rangle`$. In any canonical state,

```math
\begin{aligned}
 \sum_{x\in B}\langle c_x^{\dagger 2}c_x^2\rangle
 &\ge 2\operatorname{Re}\left\langle Q_B^\dagger\sum_j a_j^2\right\rangle-|B|\\
 &\ge 2\langle N_B\rangle-|B|-2-4\sum_{j>0}m_j-2\sum_{j>0}\sqrt{m_j}.
 \end{aligned}
```

Indeed expand the squares of $`c_x^2-Q_B`$ and use the real orthogonal basis. The constant term uses $`\sqrt{n(n-1)}\ge n-1`$. For the rest, Cauchy–Schwarz on $`a_j^\dagger Q_B`$ and $`a_j`$ bounds each overlap by $`\sqrt{(1+m_j)m_j}\le m_j+\sqrt{m_j}`$. In particular no fourth-moment assumption is needed on a site.

Summing excited counts gives at most $`Cl^2 V K`$ by the Neumann gap and dropping interbox edges. The square roots require better control. Translation invariance makes the one-body matrix diagonal in momentum. Split $`m_j=m_{j,<}+m_{j,>}`$ according to the two bands above. For the high part

```math
V^{-1}\sum_{B,j>0}\sqrt{m_{j,>}}\le\sqrt{I_l K_{\rm hi}},\qquad
 I_l=V^{-1}\sum_{B,j>0}\lambda_j^{-1}=I+O(l^{-1}\log l).
```

The energy factor in Cauchy–Schwarz is bounded by the full gradient form on the high part alone. For the trace, the one-dimensional eigenvalues are $`2(1-\cos(\pi j/b))`$, $`0\le j<b`$, for side $`b`$. On the positive octant mesh of widths between $`\pi/(2l)`$ and $`\pi/l`$ the cell at zero costs $`O(1/l)`$ in the integral. Summing first-derivative errors elsewhere costs $`O(l^{-1}\log l)`$ since the gradient is $`O(|p|^{-3})`$. This proves the trace estimate box by box using evenness.

## 2. Retaining low momentum

The corresponding estimate on the low band is

```math
V^{-1}\sum_{B,j>0}\sqrt{m_{j,<}}\le C l^{-1/2}\sqrt{K_{\rm lo}}.
```

For clarity let $`u_j`$ be the normalized real box modes. In one dimension the inner product of a normalized restricted plane wave with mode $`j>0`$ is bounded by $`C |p| b/j^2`$ for $`|p|b\le1/5`$. Apply the internal graph Laplacian to the plane wave. Relative to the bulk eigenvalue $`2(1-\cos p)`$, the two end discrepancies are at most $`|p|/\sqrt b`$ each. The normalized cosine mode has sup norm at most $`\sqrt{2/b}`$ and the eigenvalue separation is at least $`c j^2/b^2`$. This proves the estimate. The constant-mode coefficient is at most one. By products, for a global normalized plane wave $`v_p`$ and nonzero multi-index $`j`$,

```math
|\langle u_j,v_p\rangle|\le C\sqrt{|B|/V}\ l|p|\prod_{i=1}^3(1+j_i)^{-2}.
```

Inserting this in $`m_{j,<}=\sum_{p\ {\rm low}}\langle n_p\rangle|\langle u_j,v_p\rangle|^2`$ gives the bound after taking square roots, summing the three convergent series and using $`|B|\asymp l^3`$. This step prevents the leading ultraviolet energy correction from consuming the low-band estimate.

## 3. Entropy and lower bound

For $`0<d<1`$ and canonical entropy $`S`$ the ideal gas comparison gives

```math
\tau S/V\le dK+C\tau^{5/2}d^{-3/2}.
```

Indeed the zero-mode population is fixed by all other occupations. Bound the ideal partition function by the unrestricted product over nonzero modes, expand its logarithm and use $`V^{-1}\sum_{p\ne0} e^{-s e(p)}\le C s^{-3/2}`$ for $`s>0`$. The latter follows by a Gaussian sum with the origin omitted and $`e(p)\ge c|p|^2`$. At zero temperature simply omit this term.

Take $`d=g^{1/5}`$. Combining the estimates and $`N=V`$ gives

```math
f\ge g/2-Cg^{11/5}+(1-Cg^{1/5})K
       -g\sqrt{I_l K_{\rm hi}}-C g l^{-1/2}\sqrt{K_{\rm lo}}.
```

Here $`gl^{-3}=O(g^{11/5})`$ and $`g l^2=O(g^{1/5})`$. The condensate trial gives $`f\le g/2`$, so first $`K=O(g^2)`$. Completing squares separately, using $`g^2/l=O(g^{12/5})`$ and $`l^{-1}\log l=O(g^{1/5})`$, gives

```math
f\ge g/2-g^2 I/4+\tfrac12 K_{\rm lo}-C g^{11/5}.
```


## 4. Matching canonical trial

Take $`a=g^{1/5}`$. Use all unordered momentum pairs $`\{p,-p\}`$ with $`|p|\ge a`$ and distinct members. For one representative per pair put $`z_p=-g/(2e(p))`$. Independently choose the empty pair or one particle in each member, with amplitudes $`(1,z_p)/\sqrt{1+z_p^2}`$. For every resulting occupation vector put **all remaining particles** in mode zero. The orthogonal sum has norm one and exactly $`V`$ particles since there are at most $`(V-1)/2`$ pairs. The exclusion of higher pair occupancy is just a variational choice.

Use a prime for the sum over all included momenta (both signs). Elementary lattice shell counts give

```math
I' = V^{-1}\sum_p' e(p)^{-1}=I+O(a+L^{-1}\log L),
 \qquad V^{-1}\sum_p'e(p)^{-2}\le C/a .
```

For the first estimate start with all nonzero modes by the mesh argument of Section 1, then remove the ball and at most seven nonzero self-inverse modes. Here $`a L`$ grows. Consequently $`\max |z_p|\le Cg/a^2`$, $`\sum'|z_p|\le CgV`$ and the expected excited count $`M`$ obeys $`\mathbb E M\le C Vg^2/a`$ with $`\mathbb E M^2\le(\mathbb E M)^2+2\mathbb E M`$. The kinetic density is at most $`g^2 I'/4`$.

The contact density in energy units is $`g/(2V^2)`$ times the sum of the expectations of $`b_p^\dagger b_q^\dagger b_r b_s`$ over ordered momentum-conserving quadruples, where $`b_p`$ are global Fourier modes. The all-zero part is at most $`g/2`$. Odd excited degree has zero expectation. Terms with one excitation on each side cost at most $`2g\,\mathbb E M/V`$. The zero-pair transfer terms, including both directions, give

```math
{g\over V^2}\sum_p'
 {z_p\over 1+z_p^2}\,\mathbb E\sqrt{(V-M_p)(V-M_p-1)}
 =-g^2 I'/2+O\big(g^2((1+\mathbb E M)/V+\max z_p^2)\big)
```

where $`M_p`$ counts excitations in the other pairs. This follows by pairing each empty configuration with its occupied partner, using the condensate matrix element shown.

For the purely excited terms, diagonal occupation-preserving choices contribute at most $`2\mathbb E M^2`$ before the prefactor. Every off-diagonal transition between supported configurations has to remove a complete pair and add a complete pair, since occupations are binary and equal within each pair. Each such matrix element after weighting amplitudes is at most $`|z_p z_q|`$ for the two distinct pairs, up to the bounded ordering multiplicity. Thus these terms cost at most $`C g V^{-2}(\mathbb E M^2+(\sum'|z_p|)^2)`$. All stated error costs are $`O(g^{11/5})`$ or smaller. The trial gives $`f\le g/2-g^2 I/4+C g^{11/5}`$, proving all claims by Section 3.

The remaining obstacle is control arbitrarily far below the low-band cutoff at fixed $`g`$. The factor $`L^2`$ in converting its kinetic energy to depletion prevents that passage.

## Context and sources

The [Mott transition analysis](https://arxiv.org/abs/math-ph/0509060) and [recent low-filling work](https://hexagonmath.org/2612.04104v2) concern different regimes. I use a block pair inequality with a common number-lowering test and a fixed-number independent-pair trial state. No Gaussian domination, occupation truncation of the model, or transfer from low filling is assumed.

[Proposal #5289](https://github.com/OpenRSI-Foundation/physics-commons/issues/5289) · [arXiv math-ph/0509060](https://arxiv.org/abs/math-ph/0509060) · [Source 2](https://hexagonmath.org/2612.04104v2)
