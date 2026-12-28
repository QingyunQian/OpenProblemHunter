# Stationary branch counting and differential acceleration in linearized vacuum gravity

The additions are the explicit branchwise counting diagnostic and differential acceleration response under the stated exclusions. They test this model only.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9774#issuecomment-8113063235) identifies [Anastopoulos and Hu](https://arxiv.org/abs/1305.5231) on constraints, transverse-traceless modes and energy-basis decoherence, [Oniga and Wang](https://arxiv.org/abs/1511.06678) and [their emission analysis](https://arxiv.org/abs/1612.01097) for the bath dynamics, and [Parikh, Wilczek and Zahariade](https://arxiv.org/abs/2010.08205) on detector noise.

Choose the low-energy Einstein theory about Minkowski space, nonrelativistic matter, no incoming gravitons, and regular finite stress sources. Work to Newtonian order for the constrained field and leading radiative order for fluctuations. This is a negative result for this particular theory. It supplies a calculable noise kernel but **no spontaneous mass-density collapse**. In particular there is no free rate to choose below an exclusion curve.

## Solve the constraints before assigning noise

For a conserved source including its supports, the weak-field scalar constraint is $\nabla^2\Phi=4\pi G\hat\rho$. With decaying boundary conditions its solution gives the matter Hamiltonian
$$
 H_N=-{G\over2}\int {:\hat\rho(x)\hat\rho(y):\over |x-y|}\,d^3x\,d^3y
$$
up to self-energy conventions. This is an operator interaction. The constrained potential carries no independent vacuum oscillators. On two stationary rigid density eigenbranches it supplies different *phases*. The kernel of an independent stochastic Newtonian potential in this reduction is zero for all positions and frequencies. Source fluctuations of the constrained metric are not an additional independent bath.

Use unit-norm transverse traceless polarization tensors and $P_{ij}=\delta_{ij}-\hat k_i\hat k_j$,
$$
 \Lambda_{ij,kl}=(P_{ik}P_{jl}+P_{il}P_{jk}-P_{ij}P_{kl})/2.
$$
In SI units the free TT action has coefficient $c^2/(64\pi G)$ multiplying $\int(\dot h_{ij}^2-c^2|\nabla h_{ij}|^2)\,dt\,d^3x$. Each polarization thus has oscillator mass density $c^2/(32\pi G)$. With interaction $-\int h_{ij}T^{ij}/2$ the ordered vacuum kernel is
$$
 C^>_{ij,kl}(r,t)=
 {16\pi G\hbar\over c^2}
 \int {d^3k\over(2\pi)^3}\,
 {\Lambda_{ij,kl}\over\omega_k}e^{ik\cdot r-i\omega_k t},\qquad
 \omega_k=c|k|.
$$
This distribution is evaluated on source form factors in the validity band of the effective theory. In the convention $\int dt\,e^{i\omega t}$ its support is only $\omega=+c|k|$. The reverse order has the opposite support. The symmetric correlator is their average. The commutator, or equivalently retarded response, must accompany this symmetric noise. Neither a spatial Newton kernel times white time noise nor an imaginary metric perturbation has appeared. The coupling is to stress, suppressed for slowly moving masses. Stress conservation also gives $\int T^{ij}d^3x=\tfrac12\partial_t^2\int \rho x_i x_j\,d^3x$ in the nonrelativistic long-wavelength limit by two integrations by parts.

## Dynamics and test on individual realizations

For commuting prescribed branch histories the radiation evolves into coherent states. For a branch difference $\delta T$, the visibility multiplier in modulus is exactly
$$
 \exp\left[-{1\over8\hbar^2}\int d^4x\,d^4y\,
 \delta T^{ij}(x) C^{\rm sym}_{ij,kl}(x-y)\delta T^{kl}(y)\right],
 \qquad d^4x=dt\,d^3x .
$$
This follows by displacing each oscillator by its source Fourier integral times $i/(2\hbar)$ times the zero-point amplitude, then taking the vacuum overlap. Equivalently average the relative phase $\int\xi_{ij}\delta T^{ij}/(2\hbar)$ of a real centered Gaussian with covariance $C^{\rm sym}$. Every such phase realization preserves both populations. Deterministic response phases must still be included in the influence functional. The representation of the visibility alone is not a classical replacement for the quantum bath. Transient emission during splitting and recombination is allowed. An eternal stationary source supplies no nonzero-frequency on-shell radiation.

For general bound matter there is a useful explicit stochastic dynamics in the weak-coupling secular limit. Expand $T^{ij}(x)$ into lowering components $T^{ij}(x,\omega)$ with $[H_{\rm mat}+H_N,T(\omega)]=-\hbar\omega T(\omega)$. For each positive Bohr frequency factor the positive quadratic form with kernel
$$
 {\widetilde C^>_{ij,kl}(x-y,\omega)\over4\hbar^2}
$$
on those components. If the matrix in a basis of Hermitian system couplings is $V^\dagger V$, the jump operators are $L_\alpha=\sum_b V_{\alpha b}T_b(\omega)$. This is obtained by second-order emission into the vacuum, inserting intermediate one-graviton states and integrating the oscillation over time. At zero frequency the regular-source spectral weight vanishes as $|\omega|$ or faster. There are no raising operators. Between counts the normalized stochastic state obeys
$$
 \dot\psi=\left[-iH_{\rm ren}/\hbar-\tfrac12\sum_\alpha
 (L_\alpha^\dagger L_\alpha-\|L_\alpha\psi\|^2)\right]\psi .
$$
With probability $\|L_\alpha\psi\|^2dt$ replace it by $L_\alpha\psi/\|L_\alpha\psi\|$. Expanding the two outcomes gives the usual dissipator with these same $L_\alpha$. The Hermitian shift in $H_{\rm ren}$ includes the principal-value response with physical masses renormalized. Graviton counting is a conditional representation, not a measurement postulated by Einstein gravity.

As a countertest take two separated, degenerate, stationary rigid ground configurations in disjoint traps with tunnelling switched off, with supports at equilibrium and no lower energy transition. The jump intensities are zero on their span. No branch selection occurs even when their mass difference field is macroscopic. Common coherent radiation from accelerated constituents can have an intensity quadratic in their number, but that effect vanishes in this static test. It therefore cannot provide CSL amplification. Nor does a different choice of bath measurement constitute an objective Born-rule reduction law. At the order tested, the full matter-plus-field evolution remains unitary.

## Comparison in the observables that are actually bounded

* **Spontaneous X-rays.** For matter in a stationary ground state, producing an X-ray plus any outgoing gravitons needs positive energy. The absorption kernel at negative argument is zero. More directly, the inclusive energy delta has no support for $E_f-E_i+\hbar\omega_X+\sum\hbar\omega_g>0$ with $E_f\ge E_i$. Thus the extra steady excitation rate from collapse is zero in the [XENONnT search](https://doi.org/10.1103/2jm3-4976) as well as outside its band. Ordinary relaxation, external driving and transients are different sources. Using the symmetric vacuum spectrum alone in a classical radiation formula would predict a spurious excitation.
* **Heating.** The same jump equation gives $\dot E_{\rm diss}=-\sum_\alpha\hbar\omega_\alpha E\|L_\alpha\psi\|^2\le0$. There is no positive diffusion heating of an undriven ground-state oscillator.
* **Relative acceleration.** Even allowing symmetric vacuum fluctuations in a readout, contract the TT kernel along a baseline of length $d$. The projector contraction with $n_i n_j$ is at most one. Integrating the shell gives a positive-frequency ordered strain spectrum at most $16G\hbar\omega/c^5$. The one-sided symmetric density per Hz has that same upper bound at $\omega=2\pi f$ (the factor of two cancels symmetrization). The long-wavelength tidal transfer has magnitude $d\omega^2/2$. Therefore
$$
 \sqrt{S_a(f)}\le 2d\sqrt{G\hbar/c^5}\,(2\pi f)^{5/2}.
$$
For $d\le1$ m and $f\le20$ mHz this is less than $10^{-43}$ m s$^{-2}/\sqrt{\rm Hz}$, even using $\sqrt{G\hbar/c^5}<10^{-43}$ s and $2\pi f<0.13$ s$^{-1}$. Compare the femtometre acceleration scale of [LISA Pathfinder](https://doi.org/10.1103/PhysRevLett.116.231101) and its [use for collapse tests](https://arxiv.org/abs/1606.03637). No conversion to an equivalent white CSL strength is needed.

Thus the specified vacuum theory is compatible with these null tests precisely while failing to produce the desired collapse. This does not constrain independent stochastic gravity postulates. [Anastopoulos and Hu](https://arxiv.org/abs/1305.5231) already derived a weak-gravity decoherence master equation. [Complex-metric models](https://doi.org/10.1103/PhysRevD.96.104013) involve additional assumptions. The point here is the joint branch, trajectory, spectral-support and differential-force test in one fixed convention.
