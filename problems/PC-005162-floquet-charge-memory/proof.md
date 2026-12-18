# Charge relaxation without a single-exponential assumption

Take a finite lattice of $V$ sites, period $T$, isolated propagator $U(t)$ and bounded local couplings $g\sum_j S_j\otimes B_j$ to a centered mixing thermal reservoir. Use a factorized initial state. Here are a controlled weak-coupling prescription, a scalar memory reduction and a size-uniform sufficient test. A number for the lifetime cannot follow from the isolated lifetime alone.

## Inputs to the map

Use the periodic weak-coupling (Floquet–Davies) limit with integrable, sufficiently rapidly decaying correlations, the usual reservoir clustering for the weak-coupling limit (for example a mixing Gaussian bath with rapidly decaying correlations), and fixed finite system and drive. Expand
$$U^\dagger(t)S_jU(t)=\sum_\nu e^{-i\nu t}A_{j\nu}.$$
Include **all** drive sidebands of quasienergy differences, summing amplitudes at identical frequencies first. Write $G_{ij}(\nu)=\int_{\mathbb R}e^{i\nu t}\langle B_i(t) B_j\rangle_\beta dt$ for Hermitian couplings. The second-order time-ordered contraction gives the one-sided transform. The secular average of $e^{i(\nu-\mu)t}$ leaves equal frequencies. The Hermitian part of the one-sided matrix doubled gives $G$, its anti-Hermitian part divided by $i$ gives $K$. Thus use
$$D\rho=-i[\sum K_{ij}(\nu) A_{i\nu}^\dagger A_{j\nu},\rho]+\sum G_{ij}(\nu)(A_{j\nu}\rho A_{i\nu}^\dagger-\{A_{i\nu}^\dagger A_{j\nu},\rho\}/2).$$
The sums include frequency and both indices. Positivity and KMS give positive rates and $G_{ij}(-\nu)=e^{-\beta\nu}G_{ji}(\nu)$. The map is $M=\mathrm{Ad}_{U(T)}e^{g^2TD}$ since the frequency blocks commute as superoperators with one-period conjugation. Then $q_n=\mathrm{tr}(Q M^n\rho_0)/V+o(1)$ on bounded $g^2nT$ intervals as $g\to0$. This uses the standard weak-coupling theorem, not secularization across unresolved gaps at fixed $g$ in the thermodynamic limit. Below, infinite-time claims refer to the limiting kinetic map.

## Scalar law

On trace-zero matrices write $\ell X=\mathrm{tr}(QX)/V$, choose a preparation tangent $R$ with $\ell R=1$, and $J=1-R\ell$. Compare two initial states. Set $x_n=\ell M^n\delta\rho$, $y_0=J\delta\rho$, $a=\ell MR$, $b=\ell MJ$, $c=JMR$, $E=JMJ$ on the hidden space. Elimination gives
$$x_{n+1}=a x_n+bE^n y_0+\sum_{j=0}^{n-1} bE^{n-1-j}c\,x_j.$$
One comparison state can be a fixed point. This formula also holds at $g=0$, retaining isolated prethermal dephasing exactly. With $y_0=0$ the generating function is $x_0/(1-za-z^2b(I-zE)^{-1}c)$. Compare its visible poles with the isolated response, rather than adding inverse lifetimes. In particular if $\|E^j\|\le C r^j$, $r<1$, and $|a|+C\|b\|\|c\|/(1-r)<1$, continuity gives an exponential majorant by inserting a weight $s^n$ with $s>1$ sufficiently close to one. Uniform constants and bounded initial data suffice uniformly in size. These sufficient conditions need not hold for an isolated finite unitary.

A more directly usable dominance certificate avoids a hidden-space gap. Let $O=Q/V-q_*I$ and suppose the adjoints satisfy
$$\|\mathrm{Ad}_{U(T)}^*O-O\|\le d,\qquad \|D^*O+\gamma O\|\le e,\quad\gamma>0.$$
With $r_b=e^{-g^2T\gamma}$, unital contractivity and Duhamel give
$$|q_n-q_* - r_b^n(q_0-q_*)|\le(1-r_b^n)[d/(1-r_b)+e/\gamma]$$
for the map. Thus for order-one excursions $d\ll 1-r_b$, $e\ll\gamma$ certify bath domination, including micromotion through $D$. A cruder isolated-dominance check up to $n$ periods follows by telescoping, $|q_n-q_n^{\rm iso}|\le ng^2T\max_{j<n}\|D^*(\mathrm{Ad}_{U(T)}^*)^j O\|$. These are sufficient bounds. The scalar law covers the intermediate case.

## Memory

For a finite CPTP map peripheral eigenvalues are semisimple by power boundedness. The steady difference averaged over periods is $\ell P_1\delta\rho$ for the spectral projection at one. For a period-one limit also require $\ell P_\lambda\delta\rho=0$ for every other peripheral eigenvalue. These tests are necessary and sufficient. Nonzero persistent oscillations are a separate possibility. A primitive map erases memory. A symmetry sector conserved by every jump, Lamb shift and Floquet unitary retains its weight, which affects the final charge if the stationary sectors have different densities. Closing gaps require checking the order of limits.

For example take any local driven interacting spin Hamiltonian commuting at all times with total excitation number. Independent flat symmetric spin-flip rates can be replaced in the following simple example by local dephasers $Z_j$ and number-conserving dynamics. Then the charge is exactly fixed even at finite microscopic coupling. For a relaxing example take independent spins with diagonal periodic splitting and independent transverse couplings. Fourier weights of the accumulated phase give downward and upward rates $d_b=\sum_m|c_m|^2G(\nu_m)$ and $u_b=\sum_m|c_m|^2G(-\nu_m)$ respectively (use lowering frequencies). Then $q_*=u_b/(d_b+u_b)$ and $\gamma=d_b+u_b$ are exact for excitation density in the kinetic map. The script checks sideband balance and the scalar recursion on a three-state kernel with a hidden mode.
