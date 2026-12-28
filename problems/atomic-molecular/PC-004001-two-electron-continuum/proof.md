# Two-electron surface elimination with an active-pair beryllium example

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This is a reduced-channel R-matrix with time dependence. I give the matching construction for a residual ion with a finite state basis and demonstrate it with a frozen Be $1s^2$ core. The output is a finite-pulse double-continuum yield and energy partition. It is not a converged all-electron cross section.

## Interface rule

Use residual states $a$ and products of two radial grids and one-electron spin-angular channels outside a sphere. Antisymmetrize the two labels with the spin sign. With orthonormalized radial functions, partition the grid into inner–inner, inner–outer and outer–outer sectors and keep the two traces $r_1=b$ and $r_2=b$ including the corner once. In an angular or molecular expansion the potential matrices are the angular and core-state integrals of the ion field, electron repulsion, and applied field. Use a common core orthogonalization on both sides. Nonlocal exchange retained across a seam must be included in the elimination or represented by extra low-rank trace variables. The demonstration uses local radial operators in each partial wave.

For a midpoint step let $D=1+i\Delta t H/2$, $y=(x_{\rm old}+x_{\rm new})/2$. For the homogeneous problem $Dy=x_{\rm old}$. Denote the trace by $b$ and disconnected open sectors by $i$. Eliminate
$$
 (D_{bb}-\sum_i D_{bi}D_{ii}^{-1}D_{ib}) y_b
 =x_b-\sum_iD_{bi}D_{ii}^{-1}x_i,\qquad
 y_i=D_{ii}^{-1}(x_i-D_{ib}y_b).
$$
This inverse trace operator is the discrete time-step R matrix. Equivalently sum the fluxes of the two Dirichlet-to-Neumann maps including their source terms. An Hermitian sector Hamiltonian makes each eliminated matrix invertible. The update $2y-x$ is unitary. At a cut the inside probability change is $2\Delta t\,{\rm Im}(y_{\rm in}^\dagger H_{\rm in,out}y_{\rm out})$, exactly opposite the outside change.

To avoid a dense two-dimensional interface split off the local channel mixing in symmetric half steps. For the two commuting radial kinetic plus central field terms take separate Cayley steps. Each has the above two-sided trace elimination along one grid direction, simultaneously for all spectator radii. The tensor corner is updated once in each successive direction. This second-order splitting retains correlation in the double exterior. On $n$ points per radius and $c$ channels the split step costs $O(c n^2)$ for these sweep solves and $O(c^2 n^2)$ for precomputed local blocks. The same rule permits a noncentral molecular field in the local blocks. A dense inner CI basis instead needs its own sector resolvent. No molecular calculation is claimed here.

## Minimal correlated atom

Use atomic units, lengths in bohr, spin singlet. For reduced radial functions take $h_s=-\partial_r^2/2-2(1-e^{-b_s r})/r$ and $h_p=-\partial_r^2/2+1/r^2-2/r-b_p e^{-r}$. They are effective valence channels. Refit the two lowest ionic eigenvalues on each mesh to $(-146882.84 + l\,31933.128)/219474.63$ Hartree from the Be II limit and degeneracy-weighted $2p$ centroid in inverse centimeters. Fit no double-ionization data. The potentials do not implement explicit exchange with individual core electrons.

Write $x=r_</r_>$ and $U=J/r_>$, $J=1$ unless testing the independent-particle control. For total orbital zero use normalized angular functions proportional to $1,\sqrt3\,\hat r_1\cdot\hat r_2$ relative to the product uniform angular measure. The two radial coefficient matrices $s,p$ are symmetric. The Coulomb block is
$$ U\begin{pmatrix}1&x/\sqrt3\\x/\sqrt3&1+2x^2/5\end{pmatrix} .$$
This follows by averaging $P_l(\hat r_1\cdot\hat r_2)$ with these polynomials. Obtain the correlated lowest Ritz vector in a 24-bohr inner box by Lanczos iteration with a residual check. The $p p$ weight on the fine mesh is 0.11338.

For the outgoing dipole sector use $\sqrt3\cos\theta_2$ and its exchange with radial coefficients $X/\sqrt2$ and $X^t/\sqrt2$. Thus the norm is $\|X\|_F^2$. Projecting the same repulsion gives $U(X+xX^t/3)$. The mixing exponential is exact because transposition is an involution commuting with symmetric multiplication. The pulse uses positive frequency $\omega=2$, amplitude envelope $\sin^2(\pi t/20)$ on $[0,20]$. In linear response the source divided by $\sqrt2$ is
$$
 -i e^{-i(E_g+\omega)t}\sin^2(\pi t/20)
 (r_2s/\sqrt3+r_1p/3).
$$
Both dipole factors follow by integrating the angular polynomials. Add half source impulses on the two sides of the homogeneous step. The script stores $X/\sqrt2$ and restores the factor two in the probability.

## Observable and checks

Project both radial indices onto positive-energy box eigenstates of their respective ionic channels. If $Z$ is that coefficient matrix in the stored normalization, report the yield per incident photon fluence as $2(2\pi\alpha\omega)\|Z\|^2/(3\cdot20/8)$ in atomic area units, then multiply by 28.00285 for Mb. This uses the complex positive-frequency field of unit amplitude, integrated squared envelope $3\cdot20/8$ and central-frequency fluence. Also restrict to $1/4<E_s/(E_s+E_p)<3/4$ for the middle-sharing bin. Positive channel energies at finite time are a diagnostic of breakup. Long-range three-body Coulomb propagation can still redistribute energy.

| Mesh | Step | Outer radius | Seam | Total at 60 (Mb) | Middle (Mb) |
|---:|---:|---:|---:|---:|---:|
|.40|.20|120|10|.003537|.001634|
|.40|.10|120|14|.003566|.001649|
|.30|.10|132|12|.003333|.001512|
|.25|.10|130|14|.003236|.001461|

On the last mesh the total at times 40 and 50 was .003239 and .003237. The middle bin drifts from .001502 at 40. At 60 the independent diagnostic with both electrons beyond 24 bohr gives .003604 Mb, sensitive to slow and excited bound channels. These differences limit the significant figures. The tests include post-pulse norm conservation and changing the Schur seam for the same radial operator. Suppressing $J$ in preparation and propagation gives a positive-energy double yield below $10^{-18}$ Mb as a one-photon independent-electron check. No claim is made for untested angular channels or asymptotic spectral precision.
