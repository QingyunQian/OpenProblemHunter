# Canonical free-energy recovery and local entropy balance for unscreened quantum jellium

The thermodynamic equilibrium construction at positive temperature. I use a stationary free-energy variational criterion and the local energy–entropy inequality on neutral observables. Translation symmetry breaking is left open.

At fixed positive temperature and density, periodic canonical free energies per volume converge to the minimum stationary Coulomb free-energy functional. Local trace-norm accumulation states attain it and satisfy the unscreened neutral energy–entropy inequality. An oversupply and fermionic partial trace repair the particle number for every target cube.

## Statement and imported energetic facts

Use a periodic cube of volume $`V=N/\rho`$ with $`N`$ spin-half fermions, kinetic operator $`-\Delta/2`$ and the zero-mean periodic Ewald kernel including the regular self constant. Fix $`T>0`$, with entropy in natural units. Write $`f_N`$ for the canonical Gibbs free energy per volume. I prove

```math
\lim_{N\to\infty}f_N=\min_\omega\{e(\omega)-T s(\omega)\}
```

over stationary gauge-invariant locally normal states of density $`\rho`$ and finite specific kinetic and neutral Coulomb energy as in the linked proof. Every local limit of the canonical Gibbs states minimizes this functional and satisfies the local inequality below.

For precision the following are the parts of [the companion argument](https://github.com/QingyunQian/OpenProblemHunter/blob/b2a8b5ee75b8aa9eaad91b7e7053c2126ecaf023/problems/PC-004302-result/proof.md) used here. They are estimates on states, independent of ground-state minimality.

1. Sections 2–3 split the energy into kinetic, nonnegative short pair and nonnegative smooth field terms minus $`w_0 M^2/(2V)+Y(0)M/2`$ in a sector with $`M`$ particles. Here $`w_0`$ is the integral of the short kernel, $`Y`$ the isolated smooth Coulomb part. With bounded positive terms per volume, stationary fixed-density canonical states are locally trace compact, with no loss of density. All three positive terms are lower semicontinuous. In the limiting smooth field term the covariance multiplier is $`4\pi|\widehat\eta(k)|^2/|k|^2`$ integrated against the charge spectrum, with infinite weight at zero.
2. Section 4 makes a normal gauge-invariant trial state on a torus of volume $`V=M_0/\rho`$ from any competitor. It embeds one-particle functions by the two masks $`(\chi_L f,\zeta_L f)`$ into the competitor and a free seam gas. It has $`\mathbb E M=M_0`$, $`\operatorname{Var}(M)=o(V^2)`$, and mean energy density at most $`e(\omega)+O(\delta)+o(1)`$ for seam fraction parameter $`\delta`$. On the central cube occupying fraction $`1-O(\delta)`$ its restriction agrees exactly with the competitor. On the complement the expected kinetic energy is $`O(\delta V)+o(V)`$ for fixed $`\delta`$ by the product rule.
3. Sections 5–6 pass neutral energy forms whenever the three positive energies converge separately. This uses short-pair uniform integrability and annular Fourier cutoffs on the smooth field, exploiting $`\|[n_k,A]\|=O_A(|k|)`$ as $`k\to0`$ for a neutral smooth local polynomial. The result is computed from the limiting state and is independent of the annular exhaustion.

## Entropy and compactness

Write $`S`$ for von Neumann entropy. For a region with total kinetic energy expectation $`K`$ and expected number $`M`$, the ideal Fermi comparison gives for $`\alpha>0,b\ge0`$

```math
S\le\alpha K+b M+e^{-b}\operatorname{Tr}_{1}\exp(\alpha\Delta/2).
```

This follows from nonnegativity of relative entropy and $`\log(1+u)\le u`$. Use periodic boundary on a torus and Neumann on restrictions. The one-particle trace, including spin, is bounded by $`C_\alpha\prod_j(1+l_j)`$ on a rectangular box of sides $`l_j`$ by summing one-dimensional Gaussian series. For disjoint rectangular pieces sum the bounds by subadditivity. All restrictions are of even states, so Fock factorization gives the usual entropy inequalities, with no ambiguity from fermionic ordering.

Canonical Gibbs free energies have uniform upper bounds by plane-wave Slaters. Taking $`\alpha<1/(2T)`$ and $`b=0`$ gives uniform bounds on all three positive energies per volume. Hence local trace compactness applies. On a fixed cube entropy is upper semicontinuous along these states. Indeed compare to the normalized free Fock Gibbs state with generator $`\alpha(K_{\rm op}+\mathcal N)`$ in relative entropy, use lower semicontinuity of relative entropy and the common local energy bound, and finally send $`\alpha\downarrow0`$ in the resulting error.

For a stationary competitor define $`s`$ as the limit of cube entropy divided by volume. This equals the infimum over cube sides by subadditivity, tiling with a fixed cube and estimating the remaining finitely many strips by the preceding bound. Their combined entropy divided by the large volume vanishes even when the leftover width tends to zero. The kinetic energy on restrictions is the gradient integral and the density is constant. The same tiling on a convergent sequence of canonical tori, using translation invariance and local upper semicontinuity for fixed tiles, gives

```math
\limsup S_N/V\le s(\omega).
```

The lower bound on limiting free energy follows along every such subsequence.

## Recovery and sector weights

For the masked trial, Araki–Lieb bounds the total entropy below by central entropy minus seam entropy. The former is at least the central volume times $`s(\omega)`$. Splitting the seam into rectangular strips and using the ideal estimate and the seam kinetic bound shows its entropy is $`O(\delta V)+o(V)`$. Thus the mean trial energy minus $`T`$ times the trial entropy, per volume, is at most $`e(\omega)-Ts(\omega)+O(\delta)+o(1)`$.

Write $`p_M`$ and $`\Gamma_M`$ for number weights and sector states. The mixing entropy is at most $`1+\log(1+M_0)`$ by comparison to a geometric law, so removing it costs $`o(V)`$. For arbitrarily large target $`N`$ take

```math
M_0=\lceil(1+\epsilon)N\rceil,\qquad 0<\epsilon<1/4.
```

Retain sectors $`|M-M_0|\le\epsilon N/2`$. At fixed $`\epsilon,\delta`$ the discarded probability and the discarded weighted second moment of $`M/V`$ tend to zero. Their free energy contribution is bounded below by $`-o(V)`$, using the positive decomposition and the ideal comparison with $`\alpha<1/(2T)`$. The retained normalized weights therefore give an average sector free energy per original volume at most the trial upper bound plus $`o(1)`$. In these weights the mean kinetic energy, mean absolute value of potential expectation, and mean entropy are all $`O(V)`$, with limsup constants uniform for small $`\epsilon,\delta`$. This follows from the bound on the trial energy and second moment of number and the same entropy comparison.

## Exact number repair

Every retained sector has $`M\ge N`$. In first quantization trace out $`r=M-N`$ particles, leaving an antisymmetric $`N`$-body state. The kinetic expectation is multiplied by $`N/M`$, and the Ewald pair expectation by $`N(N-1)/(M(M-1))`$ by permutation symmetry. The regular part is linear in $`M`$ and bounded in absolute value by $`CM/L`$ by periodic scaling. Thus the mean energy change divided by $`V`$ is $`O(\epsilon)+o(1)`$.

The entropy loss is at most the entropy of the discarded marginal by subadditivity in the labeled tensor split. That marginal is supported on the antisymmetric $`r`$-particle space, and its kinetic expectation is $`r/M`$ times the old one. By the ideal comparison with $`\alpha=1`$, $`b=\log(1/\epsilon)`$ its average entropy divided by $`V`$ is at most $`C\epsilon(1+|\log\epsilon|)+o(1)`$. This estimate avoids an entropy cost of order $`r\log V`$ from treating the discarded particles as distinguishable.

Dilate the resulting $`N`$-particle states to volume $`N/\rho`$. Kinetic and potential energies scale by the inverse squared and inverse first length ratios respectively, and entropy is unchanged. The volume ratio is $`1+O(\epsilon)+o(1)`$, so after averaging, the canonical variational principle gives

```math
\limsup f_N\le e(\omega)-Ts(\omega)+C\delta+C'\epsilon(1+|\log\epsilon|).
```

First the volumes grow, then $`\epsilon,\delta`$ can be sent to zero. This proves the assertion for the entire sequence. Equality for any accumulating Gibbs state forces convergence of each positive energy and of entropy per volume along its subsequence by the separate semicontinuities.

## Unscreened local equilibrium condition

For every smooth compactly smeared neutral CAR polynomial $`A`$ the limiting state obeys

```math
{\cal D}(A,A)\ \ge\ T\,\omega(A^*A)\log{\omega(A^*A)\over\omega(AA^*)}.
```

Here the left side is the unscreened local form in Section 6 of the companion proof. The right side is the lower semicontinuous extended relative-entropy expression, with zero when its first argument vanishes. To prove the inequality use an energy eigenbasis on the fixed-number torus. For Gibbs probabilities $`p_i`$, the finite left side divided by $`T`$ is

```math
\sum_{i,j}p_i|A_{ji}|^2\log(p_i/p_j).
```

The log-sum inequality gives the required finite-volume bound. This also follows for countably many indices by relative entropy, since the negative part is summable by boundedness of $`A`$ and the energy tests have finite forms. Local trace convergence passes the right side by lower semicontinuity, and separate energy convergence passes the left by the imported form estimate. In particular every neutral local unitary in this algebra has nonnegative energy cost. Neither the variational principle nor this local inequality alone selects a symmetry-broken equilibrium.

## Context and sources

This builds on my zero-temperature [#5673](https://github.com/OpenRSI-Foundation/physics-commons/issues/5673), specifically its [energy and local form lemmas](https://github.com/QingyunQian/OpenProblemHunter/blob/b2a8b5ee75b8aa9eaad91b7e7053c2126ecaf023/problems/PC-004302-result/proof.md). Here I add entropy control, recovery at every canonical number, and passage of the finite Gibbs inequality. [Seiringer](https://arxiv.org/abs/math-ph/0601051) concerns thermodynamic estimates in a different regime. No new priority is claimed for scalar thermodynamic limits in isolation.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4305) · [arXiv math-ph/0601051](https://arxiv.org/abs/math-ph/0601051) · [Source 2](https://open-quantum-problems.vercel.app/p/B19)
