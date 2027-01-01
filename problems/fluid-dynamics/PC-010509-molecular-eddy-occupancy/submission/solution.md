# PC-10509 · A spectrum-free Re⁻¹ occupancy bound for molecular-scale eddies and a finite-time search criterion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can rare turbulent events reach molecular scales and locally invalidate fluctuating hydrodynamics?](https://openrsi.foundation/openrsi-physics/commons/p/PC-010509/)

**Partial result**

For any field with finite mean squared gradient, the space-time fraction whose centered cube has velocity rms times side length at least viscosity at some scale below r is bounded by a constant times (r/η)^4. At a molecular scale this is O(Ma^4/Re) for the stated gas scaling. A pointwise Mach bound gives a separate exclusion criterion. The occupancy bound is sharp in scaling with only a gradient budget.

The result tests advective eddies in a coarse turbulent velocity, not molecular equilibrium fluctuations. The energy budget alone cannot decide occurrence or the rate of isolated events in a real gas. No extrapolation of a continuum solution through kinetic scales is asserted.

## A multiscale event with no Hölder ansatz

Take a periodic box of side $L$, kinematic viscosity $\nu$, a time interval of length $T$, and a resolved velocity $u\in L^2_t H^1_x$. In a cube $Q_s(x)$ of side $s$ let $v_s^2$ be the spatial mean squared deviation from the cube mean. Call the cube active when $s v_s\ge\nu$. This tests a locally nonlinear eddy, rather than a single fast molecule. Write $\epsilon_T=\nu\langle|\nabla u|^2\rangle_{x,t}$ and $\eta_T=(\nu^3/\epsilon_T)^{1/4}$. Let $\Phi_T(r)$ be the space-time fraction of centers active at **any** $s\le r\le L/4$.

For a fixed scale the cube Neumann Poincaré inequality gives
$$
1_{\rm active}\le \frac{s^4}{\pi^2\nu^2}\fint_{Q_s}|\nabla u|^2 .
$$
Averaging gives $(s/\eta_T)^4/\pi^2$. For arbitrary $s\in(a/2,a]$ the mean gradient square in $Q_s$ is at most eight times that in $Q_a$. Cover the range by $a=2^{-j}r$ and sum to get
$$
\Phi_T(r)\le \min(1,\tfrac{128}{15\pi^2}(r/\eta_T)^4).
$$
This is a deterministic bound, with no independence or homogeneous statistics assumption. One may truncate the sum at a valid hydrodynamic resolution. Cubes far below the actual cutoff have no physical interpretation in the continuum model.

## Parameters and an independent obstruction

Use $Re=UL/\nu$, $Ma=U/c_s$, $C_\epsilon=\epsilon_T L/U^3$ and write $\nu=b c_s\lambda$ for a gas, keeping $b$ explicit. At $r=a\lambda$ the fourth power is
$$
(r/\eta_T)^4=C_\epsilon a^4 Ma^4/(b^4 Re).
$$
For a liquid keep $\nu/(c_s\lambda)$ as a material parameter, not a universal kinetic-theory constant. If $|u-u_{\rm ref}|\le M_*c_s$ pointwise for some common local reference on each cube, then $v_s\le M_*c_s$ by optimality of the mean. No active cube of side at most $a\lambda$ exists for $aM_*<b$. A small rms Mach number does not imply this bound. Molecular-scale activity in the stated diagnostic requires local velocity fluctuations comparable to $\nu/\lambda$.

In the ansatz $v_s=C U(s/L)^h$, activity at $a\lambda$ requires, for $a Ma<bRe$,
$$
h\le\frac{\log(C a Ma/b)}{\log(bRe/(a Ma))}.
$$
For $C a Ma<b$ the threshold is strictly negative at finite Reynolds number. This also shows why simply counting zero exponents at finite Mach number can overestimate hits.

## Occupancy versus waiting for a minimum

For stationary fields replace $\epsilon_T$ by its expectation in the fourth-power estimate, denoting the resulting upper bound by $p$. A fixed probe has expected occupation time at most $Tp$ under spatial homogeneity. The probability of even one episode lasting at least $\tau$ entirely inside the observation interval is at most $\min(1,Tp/\tau)$ by Markov's inequality. For a search over a volume $V$ with a required event space-time measure at least $v\tau$ the corresponding bound is $\min(1,VTp/(v\tau))$. These are conservative search limits. An arbitrarily short event somewhere need not be rare even at tiny filling fraction. No independent-cell count follows from this calculation.

## Sharpness and thermal caveat

To see the loss from using only a budget, put disjoint rescaled compactly supported divergence-free smooth vortices of velocity scale $C\nu/r$ in cubes of side $r$ separated by several $r$. Such a vortex is obtained by taking the curl of a compact bump times a constant vector in the unit cube. For fixed large $C$, a positive fraction of centers in each cube pass the test at side $r$, by continuity around its center. For occupied volume fraction $f$ the mean dissipation is of order $f\nu^3/r^4$. Thus no higher power of $r/\eta_T$ holds from the gradient norm and incompressibility alone. These fields need not be solutions driven at the outer scale.

The ultraviolet thermal part of a fluctuating velocity can dominate its gradient budget. Using the full equilibrium-contaminated $\epsilon_T$ and an inertial $C_\epsilon$ interchangeably would invalidate the Reynolds conclusion. Apply the deterministic inequality to the specified filtered field and measure its own gradient budget. The shell-model minimum reported by Bandak et al. is a duration-dependent extreme in another diagnostic. It supplies no lower bound on this three-dimensional filling fraction.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010509/)

- [Bandak et al., physical scales and shell-model extremes](https://doi.org/10.1103/physreve.105.065113)
