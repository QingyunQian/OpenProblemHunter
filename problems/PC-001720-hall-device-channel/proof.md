# A device-level error channel for disordered Ising anyons

Consider a dilute Moore–Read-type device with four computational Ising anyons and fixed computational parity. Compute error **after undoing the intended braid**. The following is a calibratable effective theory. Spatial samples or a specified disorder ensemble and kinetic prefactors are required. Two bulk gaps alone cannot determine a number in inverse seconds.

## Charged process

Map localized wells to positions $r_i$ with measured energies $E_i$ including pinning, gates and drift. For ensemble predictions one definite prescription is a grid of candidate wells with spacing set by the measured site density, and Gaussian site potentials of variance $W^2$ and covariance $W^2 e^{-r^2/(2\ell^2)}$, added to a charged gap per excitation $\Delta_c/2$. Include Coulomb costs in the configuration energy if measured. Hold the disorder fixed during one run. Occupation configurations $s$ include stored positions, thermally created pairs and an absorbing failure label for loss of computational anyons. Specify permitted hops between empty and occupied wells, and pair creation and fusion on neighboring wells. Use the rates
$$w_{s\to s'}=\nu_{ss'}\exp(-2d_{ss'}/\xi_c)
\min[1,\exp(-(E_{s'}-E_s)/k_BT)].$$
Use symmetric attempts and distances for inverse transitions, with the actual travel distance for hops. These have local detailed balance on reversible edges. Include long hops: the competition of distance and activation gives variable-range transport, without imposing a single activation gap. Determine $\nu,\xi_c$ from trapping dwell times and distance-dependent hopping or conductivity, independently of qubit decay. A time-dependent gate potential realizes a specified commanded trajectory.

Keep fusion space with the positions. A created pair enters the vacuum channel by isometry. Each oriented crossing in a projected path acts by $\exp(\pm\pi\gamma_i\gamma_j/4)$ in the convention $\{\gamma_i,\gamma_j\}=2\delta_{ij}$ with a fixed ordering and consistent Majorana relabeling. Draw paths from measured corridors, subdividing at crossings. Fusion resolves the two parity projectors of $i\gamma_i\gamma_j$, tracing out the pair and sending unhandled residual charge to the loss flag. For a nonvacuum fusion with a different measured energy cost use a separate outgoing rate and jump projector. These are physical assumptions about fusion and leakage. For parity-dependent rates the escape term below is the corresponding anticommutator. Residual mobile pairs at readout can conservatively be counted as failures if the readout rejects them.

## Neutral motion and hybridization

Build a real antisymmetric Majorana coupling matrix $A$ in energy units with neutral localized dimers of splittings $\Delta_n(r)$, tunnel entries $t_0 e^{-d/\xi_n}\cos(k_F d+\phi)$ on measured bonds, and direct overlaps on the stored sites. Calibrate signs, phases and $\xi_n$ by local spectroscopy or specify their ensemble, including charged-neutral correlations. Use $H=i\gamma^TA\gamma/4$. Splitting into retained $c$ and eliminated $b$ modes gives the static effective matrix
$$A_{\rm eff}=A_{cc}-A_{cb}A_{bb}^{-1}A_{bc}.$$
This follows by solving the zero-frequency bath row. If $iA_{bb}$ has gap $g$ and $|E|<g$, the self-energy change in norm is at most $\|A_{cb}\|^2 |E|/[g(g-|E|)]$ by the resolvent identity. Retain near-resonant modes explicitly or use the full matrix, avoiding static elimination in a neutral metal. The matrix follows the actual disordered positions between crossings.

## Observable and prediction

Propagate the unnormalized conditional density matrices by
$$\dot\rho_s=-i[H_s,\rho_s]/\hbar+
\sum_{u,a}L_{su,a}\rho_uL_{su,a}^\dagger-
\tfrac12\sum_{v,a}\{L_{vs,a}^\dagger L_{vs,a},\rho_s\}.$$
Here the maps above times square-root rates give the jump matrices. Total trace including loss is conserved. This equation follows by retaining zero or one event per infinitesimal interval. Include programmed braid unitaries in chronological order. A finite graph gives a finite linear ODE. For piecewise constant controls multiply matrix exponentials. Refinement error on a fixed history of controls is bounded in trace norm on states by the integral of the generator difference in induced Hermitian trace norm, by variation of constants and contractivity.

Start with a maximally entangled computational qubit and reference. Trace unobserved modes, keep leakage orthogonal, undo the intended braid and compute $p=1-\langle\Phi|\rho_{\rm out}|\Phi\rangle$. Report $p$ per operation and $p(t)/t$ for a stated idle interval, or a specified parity decay rate from the measured observable's leading contributing eigenvalue of the static generator. A coherent splitting cannot generally be assigned a constant stochastic rate. Disorder averages are taken **after** propagation.

For example if two statistically independent paths produce completed logical Z windings with Poisson rates $r_i$ (a thinning limit for rare pair launches), $r=\sum r_i$, and the splitting Hamiltonian is $\hbar\omega Z/2$, then $X$ contrast is $e^{-2rt}\cos(\omega t)$ and entanglement error is half one minus this contrast. For general paths the winding probabilities entering thinning can be obtained by solving the absorbing-chain backward equation with a crossing-parity label: boundary values one at odd winding and zero at even fusion, interior weighted mean over the next hop. Require finite return times short compared with the interlaunch time, else use the full equation. Temperature variation changes the envelope while a static splitting shifts the fringes. These predictions can be tested by varying dwell and braid duration at the same gate settings. If observed transport is coherent, strongly non-Markovian or densely many-body the hopping closure needs revision.

## Check

The example evaluates a three-corridor random walk between even and odd fusion endpoints and compares Poisson parity summation with the closed form. Inputs are illustrative.
