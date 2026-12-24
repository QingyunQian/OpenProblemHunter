# A normalized backward effect is a filter with adjointed couplings

Take elapsed time $`s=t_1-t`, using backward record increments in the convention of the question. Normalize the nonzero terminal effect to a density matrix. We obtain covariance convergence in record $`L^1` and in probability, also in mean square with fourth moments. For each order $`m\ge3` the mean goes to zero, and the record variance goes to zero with the moments needed for that variance.

## The record law matters

Write the forward generator with Hamiltonian $`H` and linear Lindblad operators $`L_j`, incorporating measurement phases and splitting loss ports so the measured operators $`C_k` are among these jumps. Under a unitary change or isometric splitting of bath labels the dissipator sum is unchanged. In elapsed time the unnormalized adjoint linear equation uses drift $`\mathcal L^*` and noise maps $`C_k^\dagger E+E C_k`. Put $`c_j I=[L_j,L_j^\dagger]`, scalar by the canonical commutation relations. The exact identity is

```math
\mathcal L^*(E)=i[H,E]+\sum_j\mathcal D[L_j^\dagger](E)+(\sum_j c_j)E.
```

Indeed the two anticommutators differ by half the anticommutator with the scalar commutator. It holds on the oscillator polynomial core, or weakly in the Weyl equations for the given linear Gaussian evolution. Multiplying the unnormalized effect by $`\exp(-s\sum_j c_j)` therefore produces the linear filtering equation of the Gaussian system $`(-H,L_j^\dagger)` with monitored ports $`C_k^\dagger`. This multiplication leaves all normalized expectations unchanged. Equivalently, the drift and field matrices of the compensated equation define a finite-mode linear input-output system, so no normalized stationary trace on the infinite-dimensional identity is involved.

Its physical observation drift is exactly $`\langle C_k+C_k^\dagger\rangle_E`. The prescribed independent innovations thus give this filter's physical law, not a postulated forward experiment conditioned on an external terminal outcome. The Riccati and error drift hypotheses are precisely those for this compensated filter because its normalized Gaussian trajectories coincide. The following regression argument, also used for PC-14612, now applies.

## A single-quadrature regression lemma

Use elapsed time $`s`, a fixed real direction $`u`, canonical vector $`R_s` and the complete commuting homodyne record $`Y_{[0,s]}`. All probabilities in the argument are physical probabilities for the filter being studied. Use a **reference** vacuum input to compute a deterministic-gain Gaussian observer, and run its linear estimator $`\widehat r_s` on whatever record is supplied. Write $`V_s` for its conditional covariance, and let $`\Phi_s` be the homogeneous propagator of its closed estimation-error drift. We need $`V_s\to V_\infty` and $`\Phi_s\to0`. The Riccati convergence and Hurwitz assumption in the question imply these properties. In particular the coefficients of the drift converge, and the Lyapunov quadratic form for the limiting matrix gives exponential contraction after a finite time.

Consider the hypothetical final quadrature measurement and form the commuting scalar residual

```math
Z_s=u^T(R_s-\widehat r_s(Y)).
```

Only **one** final quadrature at a time is used. No joint probability on noncommuting system coordinates is assumed. Two linear Gaussian identities are important.

1. For initial coherent displacement $`a`, the conditional law of $`Z_s` is normal with mean $`u^T\Phi_s a` and variance $`u^TV_s u`, independent of record values.
2. Without conditioning, as a Heisenberg operator $`Z_s=u^T\Phi_s R_0+N_s` where $`N_s` acts on input fields alone and has a Gaussian distribution independent of the initial system, with bounded variance for large $`s`.

Indeed, write the linear input-output equations in real coordinates as $`dR=A R\,ds+dB`, $`dY=C R\,ds+dD` with deterministic offsets suppressed. Linear Lindblad couplings yield Gaussian field noises, possibly correlated. The Gaussian reference mean obeys $`d\widehat r=A\widehat r\,ds+K_s(dY-C\widehat r\,ds)` with the deterministic Riccati gain including those correlations. Subtracting the same observer initialized at $`a` gives drift $`A-K_s C` for the difference, proving 1 by Gaussian filtering. Subtracting the observer from the linear operator equation gives this same drift and field noise $`dB-K_s dD`, proving 2. Its field variance is $`u^TV_su` minus the initial vacuum contribution and hence bounded. Offsets cancel. This uses the standard linear equations in [the Gaussian retrodiction paper](https://arxiv.org/abs/2309.03507).

### Removing Gaussianity without dividing by rare likelihoods

For any initial density matrix $`\rho`, let $`P_{\rho,s}` be the joint law of record and residual, $`p_{\rho,s}` its record marginal, and $`g_s` the centered normal of variance $`u^TV_s u`. For nonzero $`u` with positive limiting variance, claim

```math
\|P_{\rho,s}-p_{\rho,s}\otimes g_s\|_{\rm TV}\longrightarrow0.
```

For coherent inputs this follows by 1 and translation continuity of normal densities. It extends by linearity to real finite linear combinations of coherent projectors, without requiring positive coefficients. Their span is trace-norm dense in self-adjoint trace class. Indeed a bounded annihilator has zero coherent diagonal. Multiplying by the exponential of the squared amplitude norm and taking mixed derivatives in complex amplitudes and conjugates at zero recovers every Fock matrix element. Use trace duality and Hahn–Banach. Both terms in the difference are contractions from trace norm to variation norm, since the observer is a fixed record postprocessing and the joint experiment is a POVM. Approximation therefore works uniformly in time. This step does not suppose a positive coherent-state representation.

For every bounded test of the residual the conditional expectation consequently approaches its Gaussian expectation in record $`L^1`, by testing the signed difference against the sign of the conditional discrepancy times that bounded test. For polynomial moments of degree up to $`r`, assume finite initial absolute quadrature moments through $`r` (in particular a finite energy moment of order $`r/2` suffices for even $`r`). The residual powers through degree $`r` are uniformly integrable by 2. To spell this out, for $`r\ge1` the $`r`-th absolute moment of the initial part goes to zero by the quadrature moment bound in bounded directions and $`\Phi_s\to0`. For even $`r` the directional moment is a continuous homogeneous polynomial, and one may also assume directly $`\sup_{\|v\|=1}\langle|v^TR_0|^r\rangle<\infty`. The Gaussian part has uniformly bounded moments of every order. This gives vanishing tails in the large-time limit, enough for truncating the tests.

In detail, for every $`1\le j\le r`, the conditional $`j`-th moment converges in record $`L^{r/j}` to the corresponding centered Gaussian moment. For bounded truncations upgrade $`L^1` by boundedness. For the tails apply conditional Jensen before taking expectation to bound the $`r/j` power of the norm by the unconditional tail of $`|Z_s|^r`. The Gaussian comparator obeys the same tail estimate.

### Passing to cumulants

The conditional cumulant of order $`m` is a finite polynomial in moments with total weighted degree $`m`, giving convergence in $`L^{r/m}` by Hölder. For $`m\ge2` translating by the record-dependent observer does not change it. Thus at order two the limit is $`u^TV_\infty u`, and at every higher order it is zero. Polarization with finitely many directions recovers each symmetrically ordered tensor component since the directional characteristic function is the restriction of the Weyl characteristic function.

For means take $`r=m`. For variances take $`r=2m`, giving convergence in mean square, hence vanishing variance. As usual a variance assertion needs the corresponding integrability. No rate uniform over arbitrary initial densities, or almost-sure convergence over a continuum of elapsed times, is required by this argument.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
