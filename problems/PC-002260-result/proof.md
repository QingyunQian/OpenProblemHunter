# [PC-2260 · Precession windows and a lower bound below the undamped RMS in an SU(2) chain](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2260)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** A partial result for the specified strong-bond preparation. The tolerance 0.75 exceeds the RMS of an undamped unit-amplitude oscillation. Its bounded time measures precession and does not establish relaxation.

For every allowed size and spin in this preparation, $`0.1\le T_{0.75}\le10`$ even without the weak coupling. At tolerance $`1/2`$, any all-later-window time must exceed $`16\pi`$ for $`\|V\|\le0.0012`$. More generally the lower bound grows at least inversely with weak coupling for every fixed tolerance below $`1/\sqrt 2`$. A separate exact gap-pair envelope gives a sufficient upper test conditional on the actual weighted spectrum.

I withdraw the full solution claim. Whether the smaller tolerance exceeds the long-time fluctuations must be checked separately. The size and total-spin dependence of genuine relaxation in the non-Abelian ETH regime, and the dynamical correlations setting its rate, remain open. The argument does not establish ETH.

## Hamiltonian and observable

Use even $`N\ge10`$ on a ring and denote the two-spin swap by $`P_{ij}=2\mathbf S_i\cdot\mathbf S_j+1/2`$. Take the interaction on sites 0 and 1 to be $`H_0=P_{01}/2`$. Take all remaining nearest and all next-nearest swaps with coefficients $`10^{-4}`$ and $`0.63\cdot10^{-4}`$ respectively. This is a frustrated Heisenberg chain with one strong bond. The argument allows arbitrary fixed generic changes of the weak coefficients within magnitude $`10^{-4}`$, so does not rely on exact lattice symmetries. Write $`H=H_0+H_R+V`$ where $`H_R`$ avoids the first three sites and $`V`$ consists of weak bonds touching them. There are at most 12 such terms, so $`\|V\|\le0.0012`$. Both energy scales are fixed as size grows.

Define rank-zero spin tensors

```math
B=(P_{12}-P_{02})/\sqrt3,\quad A=i[H_0,B],\qquad O=i[H,B].
```

These have bounded support. On three-site spin $`3/2`$ the first two vanish. On spin $`1/2`$ they are anticommuting unit Pauli matrices on the multiplicity space. Indeed $`P_{01}`$ conjugates $`B`$ to $`-B`$, and $`3B^2=2-P_{12}P_{02}-P_{02}P_{12}`$ is three times the mixed-symmetry projector since the two three-cycles sum to minus the identity there. Therefore $`i[H_0,A]=-B`$ and for all states $`\langle A\rangle^2+\langle B\rangle^2\le1`$.

## Preparations

Choose the positive A multiplicity vector on local spin $`1/2`$. Choose any one energy multiplet of $`H_R`$ with spin $`s_N+1/2`$, then couple the two magnetic indices by Clebsch-Gordan coefficients to spin $`s_N`$ and magnetic number zero. This is possible for all sufficiently large even sizes since $`s_N=o(N)`$. The result is pure, has vanishing mean spin and spin-density variances bounded by $`s_N(s_N+1)/N^2`$. It is an eigenstate of $`H_R`$, so its energy variance after the quench is bounded by $`(1/2+0.0012)^2`$. One may select the multiplet closest to the sector mean if desired. The local multiplicity preparation is unaffected by magnetic coupling.

## Precession at tolerance 0.75 on every later window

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

The non-Abelian ETH setting is discussed in 2306.00054 and 2503.01846. The two-quadrature estimate applies to precession even in the absence of damping.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2260) · [arXiv 2306.00054](https://arxiv.org/abs/2306.00054) · [arXiv 2503.01846](https://arxiv.org/abs/2503.01846)

## Additional analysis for the revision

### Removing the weak links

Put $`v=\|V\|`$. For $`v=0`$ one has $`m_0(u)=\cos u`$ because $`a(0)=1`$, $`b(0)=0`$. The exact window RMS is

```math
R_0(t)^2=\frac12+\frac{\sin(4t)-\sin(2t)}{4t}.
```

The long-time RMS is $`1/\sqrt2`$. This control already meets tolerance 0.75 on every window starting at or after 10. The earlier upper bound therefore says nothing about how the weak perturbation damps the signal.

### Below the undamped threshold

Assume the preparation above exists, equivalently for the chosen reservoir spin one needs $`s_N\le (N-4)/2`$ with the stated parity. For the same initial state, Duhamel gives a propagator difference at time $`u`$ of at most $`uv`$ from the decoupled propagator. Thus $`|m(u)-\cos u|\le 2uv+2v`$ since $`\|A\|=\|B\|=1`$ and $`\|O-A\|\le2v`$. Minkowski's inequality in the normalized window measure gives

```math
R(t)\ge R_0(t)-2v(1+\sqrt{7/3}\,t).
```

Consequently every positive integer $`k`$ satisfying

```math
k\pi < [(1/\sqrt2-\delta)/(2v)-1]\sqrt{3/7}
```

gives a failing window at $`t=k\pi`$. By continuity the lower bound on any admissible time is strict. At $`v\le0.0012`$ the choice $`k=16`$ gives $`R(16\pi)>0.5204`$. This is uniform in the allowed $`N,s_N`$. If $`v=0`$, all these windows fail for $`\delta<1/\sqrt2`$. No finite time is implied by this lower bound.

### Which spectral data would give an upper bound?

In the fixed total-spin and magnetic sector use exact energy projectors $`P_E`$. Put $`c_\omega=\sum_{E-F=\omega}\langle\psi|P_E O P_F|\psi\rangle`$, grouping coincident gaps before taking magnitudes. The commutator sets $`c_0=0`$. Then

```math
R(t)^2=\sum_{\omega,\nu}c_\omega\overline{c_\nu}\,K_t(\omega-\nu),\qquad K_t(x)=\frac{e^{2itx}-e^{itx}}{itx},\quad K_t(0)=1.
```

The diagonal sum $`D=\sum|c_\omega|^2`$ is the limiting mean square. For every later window $`t\ge T`$ an upper bound is

```math
D+\sum_{\omega\ne\nu}|c_\omega c_\nu|\min(1,2/(T|\omega-\nu|)).
```

This is a computable monotone test at finite size whenever $`D<\delta^2`$. It discards phase cancellations. A scaling conclusion would require quantitative control of these weighted near-coincidences or of the signed pair sum itself. A variance ansatz for individual matrix elements does not supply that control. The script checks the kernel on a two-frequency signal, separately from the rigorous spin-chain lower bound.

## References

[Problem and definitions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2260) · [Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2260) · [arXiv 2306.00054](https://arxiv.org/abs/2306.00054) · [arXiv 2503.01846](https://arxiv.org/abs/2503.01846)
