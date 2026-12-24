# A phase-covariant cutoff theorem

This is a partial result. The QND measurement is of photon number, although loss itself changes photon number. The monitoring instrument, photon-loss dynamics and population-controlled phase evolution are covariant under number rotations. The jump operator itself acquires an irrelevant phase. No field quadrature is measured or fed back. The control cannot affect populations or the vacuum convergence rate. Noncommuting monitoring or control, in particular quadrature homodyne measurement with linear feedback, remains open in this analysis.

Let $`n=a^\dagger a`. Take unobserved photon loss $`\sqrt\kappa a` with $`\kappa>0`, diffusive QND measurement with coupling $`\sqrt\eta n` with $`\eta>0`, and feedback Hamiltonian

```math
H_t=n h(\mathrm{diag}\,\rho_t),\qquad |h|\le B,\qquad |h(p)-h(q)|\le L\|p-q\|_1.
```

For instance use $`h(p)=b\tanh(\lambda(p_0-p_1))`. Here $`\rho_t` is the system's own normalized conditional state. Use units $`\hbar=1`. Take $`\mathrm{tr}(\rho_0 n^r)\le M`, $`r\ge 4`, so the number observations have ample integrability. The filter has unconditional drift $`-i[H_t,\rho]+\kappa\mathcal D[a]\rho+\eta\mathcal D[n]\rho` and innovation coefficient $`\sqrt\eta(n\rho+\rho n-2\langle n\rangle\rho)`. The observed increment has drift $`2\sqrt\eta\langle n\rangle` and unit noise.

Keep levels $`0,\ldots,N-1`, compress both jumps and $`n`, and start at normalized compression of the initial state (vacuum if weight zero). Use the same function on its own posterior padded with zeros. This is a physical instrument with trace-preserving nonselective dynamics and normalized positive trajectories. The finite ladder is invariant under loss, measurement and phase, so the cutoff is exact on that input subspace. For $`N^r>M` the following holds for the one-time laws in Wasserstein distance with cost $`\|\rho-\sigma\|_1`:

```math
\sup_{t\ge0} W_1(\mathcal L(\rho_t),\mathcal L(\rho_t^{N}))
\le \left(6+\frac{8\sqrt{BL M^{2/r}}}{e\kappa}\right)\sqrt M\, N^{-r/2}.
```


## Factor out the feedback

First run the open instrument. Its diagonal is exactly the classical filter for a pure-death chain $`j\to j-1` of rate $`\kappa j` observed in unit Brownian noise with drift $`2\sqrt\eta j`. This follows by taking diagonal entries, including the trace that gives the observation likelihood. The instrument commutes with fixed number rotations since the loss jump changes by a scalar phase. Hence the closed solution rotates the open posterior by $`\exp(-in\theta_t)` where $`\theta_t` is the time integral of $`h` of that diagonal. The record law is unchanged. This also constructs the infinite model. More explicitly, the compatible open instruments on finite ladders extend by trace-norm contraction of their operator-valued output measures to trace class, with positivity, consistency and total trace preserved. The diagonal death chain is nonexplosive and gives finite integrated moments on bounded intervals. The rotation formula solves the filter weakly on matrix elements by the finite-variation product rule. It is causal even for observations shared between the two comparisons.

## Two comparisons

Put $`p=\Pr(n_0\ge N)\le M N^{-r}`. The input trace distance to normalized compression is at most $`2\sqrt p` by projecting a purification. At any time the open joint classical-record/quantum-output trace distance is therefore at most $`2\sqrt p`. Couple the two record laws by matching their common density and completing the unmatched mass arbitrarily. In detail, for subnormalized posterior densities $`a\rho,b\sigma` relative to a common dominating measure,

```math
\min(a,b)\|\rho-\sigma\|_1\le\|a\rho-b\sigma\|_1+|a-b|.
```

Integrating, and charging two for unmatched probability, costs at most $`6\sqrt p`. This bound still holds if both posteriors are rotated by the same record function, here the angle of the truncated filter. Its likelihood is positive on finite horizons relative to Wiener law by the bounded-drift mixture, so that function can be used on full records too.

It remains to change this angle to the true one on full records. The truncated population posterior equals the full one conditioned also on $`n_0<N`. Thus the mean population distance at each time under the full law is at most $`2p` by posterior mixing and the tower property, regardless of initial coherences. Consequently

```math
\mathbb E|\Delta\theta_t|\le2Ltp,\qquad\mathbb E|\Delta\theta_t|^2\le4BLt^2p.
```

A rotation by angle $`z` moves any state by at most $`2|z|\sqrt{\langle n^2\rangle}` by purification.

Under loss,

```math
\mathbb E\langle n^2\rangle_t=e^{-2\kappa t}\langle n(n-1)\rangle_0+e^{-\kappa t}\langle n\rangle_0\le e^{-\kappa t} M^{2/r}.
```

Cauchy–Schwarz and $`\sup_t t e^{-\kappa t/2}=2/(e\kappa)` prove the bound above. No cutoff norm of the Hamiltonian occurs.

Finally $`W_1(\mathcal L(\rho_t),\delta_{\rm vac})\le2\sqrt{\langle n\rangle_0}\,e^{-\kappa t/2}` by the vacuum overlap bound and Jensen. It holds on every cutoff with the same right side since conditioning on lower initial numbers only decreases the mean. The uniform estimate and triangle inequality transfer it to the infinite model. The posterior rotation preserves distance to the vacuum for every record. This rate arises from open-loop loss alone.

## Sharpness for uniform-in-time comparison

For $`M>0` and $`N^r>M` take $`p=M/N^r` and the unit vector

```math
|\psi\rangle=\sqrt{1-p}|0\rangle+\sqrt p|N\rangle .
```

Its moment is $`M`. At time zero the two laws are point masses. The normalized projection has trace-norm error $`2\sqrt p`. In fact **any** initial output supported in the truncated ladder is at least this far, even if randomized. To see this, let $`P_+` be the positive eigenprojection of $`|\psi\rangle\langle\psi|-|0\rangle\langle0|` on the two-dimensional span, zero elsewhere. Its compression to the truncated space is a nonnegative multiple of $`|0\rangle\langle0|`, hence its expectation is maximized there by the vacuum. The variational trace-norm bound for trace-zero differences against $`P_+` gives the same lower bound for every cutoff state. Taking the expectation against any initial cutoff law preserves it. Together with the upper estimate this gives the sharp power in the time-uniform problem. It does not assert optimality for positive burn-in times.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
