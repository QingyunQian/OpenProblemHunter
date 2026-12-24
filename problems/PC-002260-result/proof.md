# Uniform all-later-window equilibration bounds for a local scalar spin current

Determine the size and total-spin scaling for a specified SU(2) quench, local tensor and fixed tolerance under the stated RMS definition.

For every allowed subextensive spin sequence the time is bounded above and below by positive size-independent constants. A strong local exchange fixes a precession frequency. Weak but fixed couplings allow an all-times quadrature bound, without inferring dynamics from an ETH variance.

## Hamiltonian and observable

Use even $`N\ge10`$ on a ring and denote the two-spin swap by $`P_{ij}=2\mathbf S_i\cdot\mathbf S_j+1/2`$. Take the interaction on sites 0 and 1 to be $`H_0=P_{01}/2`$. Take all remaining nearest and all next-nearest swaps with coefficients $`10^{-4}`$ and $`0.63\cdot10^{-4}`$ respectively. This is a frustrated Heisenberg chain with one strong bond. The argument allows arbitrary fixed generic changes of the weak coefficients within magnitude $`10^{-4}`$, so does not rely on exact lattice symmetries. Write $`H=H_0+H_R+V`$ where $`H_R`$ avoids the first three sites and $`V`$ consists of weak bonds touching them. There are at most 12 such terms, so $`\|V\|\le0.0012`$. Both energy scales are fixed as size grows.

Define rank-zero spin tensors

```math
B=(P_{12}-P_{02})/\sqrt3,\quad A=i[H_0,B],\qquad O=i[H,B].
```

These have bounded support. On three-site spin $`3/2`$ the first two vanish. On spin $`1/2`$ they are anticommuting unit Pauli matrices on the multiplicity space. Indeed $`P_{01}`$ conjugates $`B`$ to $`-B`$, and $`3B^2=2-P_{12}P_{02}-P_{02}P_{12}`$ is three times the mixed-symmetry projector since the two three-cycles sum to minus the identity there. Therefore $`i[H_0,A]=-B`$ and for all states $`\langle A\rangle^2+\langle B\rangle^2\le1`$.

## Preparations

Choose the positive A multiplicity vector on local spin $`1/2`$. Choose any one energy multiplet of $`H_R`$ with spin $`s_N+1/2`$, then couple the two magnetic indices by Clebsch-Gordan coefficients to spin $`s_N`$ and magnetic number zero. This is possible for all sufficiently large even sizes since $`s_N=o(N)`$. The result is pure, has vanishing mean spin and spin-density variances bounded by $`s_N(s_N+1)/N^2`$. It is an eigenstate of $`H_R`$, so its energy variance after the quench is bounded by $`(1/2+0.0012)^2`$. One may select the multiplet closest to the sector mean if desired. The local multiplicity preparation is unaffected by magnetic coupling.

## Every later window

Use $`a,b,m`$ for the expectations of $`A,B,O`$ and $`e=0.0024`$. Uniformly in state,

```math
b'=m=a+r,\quad a'=-b+q,\qquad |q|,|r|\le e.
```

In particular $`\bar m=0`$ exactly by boundedness of $`b`$. Since $`a(0)=1`$, all times up to $`0.2`$ have $`m\ge1-0.2(1+e)-e>0.75`$. Thus the window starting at $`0.1`$ fails. Conversely

```math
(ab)'=a^2-b^2+ar+bq.
```

On $`[t,2t]`$ the boundary difference is at most one, and the mean of $`a^2+b^2`$ is at most one. Hence

```math
\frac1t\int_t^{2t}m^2\,du\le \tfrac12+\frac{1}{2t}+3e+e^2.
```

For all $`t\ge10`$ this is strictly below $`0.75^2`$, also proving that the tolerance exceeds the long-time RMS. Therefore $`0.1\le T\le10`$ for every such size and spin. The estimate uses no upper cutoff on observation time. With a strong swap coefficient $`\Omega/2`$ and all weak coefficients scaled proportionally, the times scale as $`1/\Omega`$. The relevant local correlation is the coherence between the singlet and triplet of the strong bond, measured by the two quadratures. A long-time damping rate need not control this particular RMS threshold.

## Context and sources

The non-Abelian ETH setting is discussed in 2306.00054 and 2503.01846. The benchmark here targets the precise all-later-window question via two local quadratures and an exact commutator, including recurrences.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2260) · [arXiv 2306.00054](https://arxiv.org/abs/2306.00054) · [arXiv 2503.01846](https://arxiv.org/abs/2503.01846)
