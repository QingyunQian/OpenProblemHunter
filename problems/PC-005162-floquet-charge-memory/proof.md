# Charge relaxation without a single-exponential assumption

**Partial result.** At fixed finite volume in the Floquet weak-coupling limit the scalar memory kernel is determined by the secular map. For a longitudinally driven nearest-neighbor Ising chain with independent transverse reservoirs I obtain explicit Floquet sideband-weighted rates ($r_\pm, r_0$) and an engineered smooth bath envelope realizing Glauber's kinetic-Ising solvability condition $r_+ + r_- = 2r_0$ (R. J. Glauber, *J. Math. Phys.* 4, 294 (1963)), yielding a length-independent decay rate at the kinetic-map level (and a quantitative closure-error bound $e \le |\gamma - 2r_0|$ away from exact matching).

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

## An interacting coefficient calculation

Consider a periodic chain of $V\ge4$ spins with
$$
 H(t)=-J\sum_j Z_j Z_{j+1}-h\cos(\Omega t)\sum_j Z_j,\qquad Q=\sum_j Z_j .
$$
Use $X_j$ couplings to independent identical reservoirs. In the conventions above choose a smooth positive spectrum $G(\nu)=g_0 e^{-(\nu/\Lambda)^2}/(1+e^{-\beta\nu})$ with finite positive parameters, so detailed balance holds. A flip of spin $s=\pm1$ with neighboring sum $k$ releases static energy $-2Jsk$. In the interaction picture its phase is $\exp[i(2Jsk\,t+2sh\sin(\Omega t)/\Omega)]$. Here $sk$ denotes the product $s k$. The Fourier coefficients of the second exponential have squared modulus $p_m=J_m(2h/\Omega)^2$ with $J_m$ the Bessel functions, $p_m=p_{-m}$ and $\sum p_m=1$. Thus define the three kinetic rates
$$
 r_\pm=\sum_m p_m G(\pm 4J+m\Omega),\qquad
 r_0=\sum_m p_m G(m\Omega).
$$
For $sk=2,0,-2$ use $r_-,r_0,r_+$ respectively. Even if frequencies coincide, each frequency component at a given site maps distinct input configurations to distinct output configurations by the same flip, with configuration-dependent amplitudes. Its adjoint products with a diagonal observable are diagonal. The Lamb shift is diagonal too. Thus the classical population equation is exact for diagonal observables even from a coherent initial state.

Put $\gamma=r_++r_-$ and $\delta=r_+-r_-$. In the kinetic generator
$$
 D^*Z_j=-\gamma Z_j+\tfrac{\delta}{2}(Z_{j-1}+Z_{j+1})
   +(\gamma-2r_0)Z_j\,\mathbf 1_{Z_{j-1}+Z_{j+1}=0}
$$
follows by evaluating $-2s$ times the flip rate on each neighbor configuration. The resulting density equation is
$$
 D^*(Q/V)=-2r_-(Q/V)+(\gamma-2r_0)\frac1V\sum_j Z_j\,\mathbf1_{Z_{j-1}+Z_{j+1}=0}.
$$
In particular $e\le|\gamma-2r_0|$ in the dominance bound (with decay coefficient $2r_-$ and $d=0$). Note that the exact closure condition—flip rates affine in $sk$, i.e. $\gamma = r_+ + r_- = 2r_0$, producing closed linear equations for the single-spin magnetizations and a length-independent decay rate—is the classical solvability condition of Glauber's kinetic Ising chain (R. J. Glauber, *Time-Dependent Statistics of the Ising Model*, *J. Math. Phys.* 4, 294–307 (1963), DOI: 10.1063/1.1703954). What is new in this example is not the exact solvability itself, but rather the Floquet sideband-weighted rates $r_\pm, r_0$ and the engineered smooth bath envelope below that realize Glauber's condition (together with the quantitative error bound $e \le |\gamma - 2r_0|$ when it is only approximately met). To realize exact closure choose instead a spectrum $G(\nu)=g_0 F(\nu)/(1+e^{-\beta\nu})$ with a smooth even compactly supported nonnegative envelope. Choose nonresonant $0<4J<\Omega/2$. On the three sideband progressions set $F(m\Omega)=F(m\Omega\pm4J)=f_m=f_{-m}$, with $f_m=0$ outside a finite interval. This is realized by disjoint smooth bumps around these finitely many frequencies. Then $\gamma=g_0\sum p_m f_m=2r_0$ exactly, so
$$
 q_n=e^{-2g^2 nT r_-}q_0 .
$$
This is independent of size and holds also for correlated initial states in the limiting map. The visible coefficient is $a=\exp(-2g^2 T r_-)$ and $b=0$ for any preparation tangent. If $r_->0$ there is no persistent magnetization difference. A purely longitudinal bath instead conserves it. Neither example has isolated heating. An estimate of the weak-coupling error uniform in the unresolved quasienergies of a noncommuting prethermal chain would be additional work.
