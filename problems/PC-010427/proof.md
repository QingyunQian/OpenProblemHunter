# Resolving slow coherent exchange with independently propagated columns

## What data suffice

Choose an invariant finite band of an isolated Hamiltonian, or a specified finite molecular discretization. Include the components accessed by the observable. Choose an orthonormal basis $e_{b\mu}$ adapted to basins $b$, with all retained intra-basin channels $\mu$. When identical nuclei are present first work in the desired symmetry species, using symmetry-projected basin states and orthonormalizing their Gram matrix on its support. A basin and a permuted copy need not give independent states.

For every basis input propagate for the same short time $T$ and retain the **complex overlaps** with the basis, in one common phase convention. The matrix $U$ of columns is the short propagator. Probabilities alone lose the answer. A frame of starting columns $X$ works too: with outputs $Y$ use $YX^+$ on the retained space, provided $X$ has full row rank. The inverse smallest singular value then multiplies the data error. No long-time samples are needed as input.

For $\rho$ and observable $A$ in the band the sampled correlation is
$$
C_j=\operatorname{Tr}(\rho U^{-j} A U^j A).
$$
Inserting basin resolutions in both powers sums the two ordered histories, with products of channel matrices between successive visited basins. For example a return through a basin contributes $U_{ab}U_{ba}$ coherently with $U_{aa}^2$. Equivalently, eliminating the other channels $Q$ about a selected subspace $P$ gives
$$
P(1-zU)^{-1}P=[1-zU_{PP}-z^2 U_{PQ}(1-zU_{QQ})^{-1}U_{QP}]^{-1}
$$
on $P$ for $|z|<1$. This Schur complement retains returns of all durations. The retained space is the whole discretized system before this elimination. This costs more starting states than line fitting and makes no assumption of Markovian basin dynamics.

Known energy width less than $2\pi/T$ with a specified log branch allows recovery also between sample times. For unaliased frequency differences it suffices that the width be less than $\pi/T$. An overall energy offset is immaterial. For stationary $\rho$ with populations $p_a$ in a joint eigenbasis, use the peak-normalized Fejér spectrum
$$
S_M(\omega)=\sum_{a,b}p_a |A_{ab}|^2
\left|\frac1M\sum_{j=0}^{M-1}\exp[-ijT(E_b-E_a-\omega)]\right|^2 .
$$
This equals the triangular-window transform of $C_j$ for $|j|<M$. The first zero is $2\pi/(MT)$. The same triangular sum works directly for a prepared nonstationary state with the corresponding two-sided correlations.

## Accuracy condition

For a unitary estimate $\tilde U$ within $\eta$ of $U$ in operator norm, telescoping gives
$$
|\tilde C_j-C_j|\le\|A\|^2(2|j|\eta+\|\tilde\rho-\rho\|_1).
$$
The triangular weights total one after normalization, so the same bound with $|j|$ replaced by $M$ controls the spectral error uniformly. A polar correction to noisy data at distance $\xi<1$ gives $\eta\le2\xi$ by singular-value bounds. A neglected channel with repeated leakage must be included in this budget, not simply thrown away as a short-time correction. More precisely if $J$ is the band isometry into a larger calculation, use $\|U_{\rm full}J-J\tilde U\|$ for the one-step error and include the defect of intertwining the observable on both insertions. For preparations supported on the band, the latter costs at most $2\|A_{\rm full}J-JA\|$ for contractions, by the triangle inequality. Thus short runs do not evade precision or dimension costs.

## Two internal rotors with slow chaotic passages

For an explicit isolated example take two scaled internal torsion coordinates on the rectangular torus $[0,2)\times[0,1)$, free kinetic energy between hard steric exclusions of radius $0.46$ at $(0,0)$ and $(1,0)$ with periodic images. This idealized two-conformation model is a periodic dispersing Sinai billiard. The obstacles are separate, smooth and strictly convex. The standard dispersing billiard chaos result applies, allowing infinite horizon (see [Hyperbolic billiards and statistical physics](https://people.cas.uab.edu/~mosya/papers/ICM.pdf)). The two chambers have $x$ between consecutive integers. The full openings at each end of a chamber total $0.16$ in length per chamber, compared with curved reflecting perimeter $2\pi(0.46)$. In isotropic fixed-speed Liouville flux the crossing-to-collision ratio is therefore $0.16/(2\pi\,0.46)$, about one passage per eighteen collisions. This geometric count does not require exponential residence times.

Quantize by a cell-centered periodic grid with $2N$ by $N$ points, exterior of the disks, and a five-point Dirichlet kinetic operator $H=4I-\mathrm{adjacency}$ in grid kinetic energy units. Use $\hbar=1$, Gibbs preparation $\beta=2$ with subsequent isolated evolution and the sign $A=+1,-1$ on the two chambers. This measures the slow conformational part of the torsional spectrum. The demonstration tests the finite Hamiltonian on each grid separately. Grid units change with spacing and these data do not imply identical continuum splittings.

Use all position starts with $T=1/4$. Independently apply the degree-20 exponential polynomial to each starting vector for $K=H-4I$. The vectorized implementation shares the sparse stencil, without using any other starting column in the recurrence. Since $\|KT\|\le1$ the omitted series norm is at most $(22/21)/21!$. The reconstruction receives the columns alone, the branch and the observable. The real symmetric $K$ lets us recover energies via $\arcsin$ of the symmetrized negative imaginary part of the columns, divided by $T$. The spectrum of $KT$ lies inside $[-1,1]\subset(-\pi/2,\pi/2)$. All positive and negative gaps are unaliased. The reference uses separate direct diagonalization of $K$ and its exact long-time phases in floating point, evaluating the time sum analytically by the sine ratio. No reference eigenpair is used to choose a reconstruction basis.

| $N$ | states | exchange splitting | squared matrix element | peak bin at $M=2^{26}$ | reference left, peak, right |
|---|---|---|---|---|---|
|20|264|$8.54073\,10^{-6}$|0.9999957|23|0.005049, 0.086075, 0.002310|
|28|520|$8.09985\,10^{-7}$|0.9999996|2|0.012125, 0.047897, 0.005687|

The large off-diagonal sign matrix element means the two states can be superposed into opposite chamber packets. Their slow line is directly associated with exchange. At $M=32768$ the first zero $0.000767$ does **not** resolve it. At $M=2^{26}$ the first zero is $3.7451\,10^{-7}$, and the comparison covers every bin from 0 through 28. The maximum absolute discrepancy there was below $2\,10^{-6}$ for both grids. For the coarser study all 40 spectral samples, nine complex time samples and all energies agreed to below $10^{-8}$ absolute error. The [program](verify.py) checks these statements and the [output](trace/check.txt) includes the slow-frequency data. These are numerical checks, not interval enclosures.

## Interpretation

The guarantee comes from informational completeness across initial conditions with a branch and an error budget. No acceleration in total work is claimed. Large molecular bands may make the required channel count prohibitive. The example is an isolated hard-core internal-rotor model, not experimental spectroscopy. Compare the [molecular chaos review](https://pmc.ncbi.nlm.nih.gov/articles/PMC9857761/), [cross-correlation filter diagonalization](https://doi.org/10.1021/acs.jpca.3c00576) and [open-system transfer tensors](https://arxiv.org/abs/1307.7743).
