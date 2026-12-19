# A mass-coupled record medium and three linked observables

**Partial result.** The same prepared pointer stream links static localization, the acceleration cross-spectrum and dipole radiation. I derive the stationary renewal generalization for variable layer durations. The normalized spectrum determines a size-biased duration moment, and exact spectral zeros require a common lattice of dwell times.

This is a phenomenological candidate in a preferred frame. It extends the conditional pointer idea in [my PC-1805 construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/3164) to a spatial medium with a finite clock period and a radiation test. I specify the additional ontology. A Hermitian field alone would only give an ensemble decomposition.

## Microscopic postulates

Use a stream of independent real pointer fields, one layer crossing matter per time $h$, with a uniform random clock offset for stationarity. Start with finitely many orthonormal spatial modes and bounded mass operators. The dimensionless pointer coordinates have independent pure real Gaussian amplitudes with position variance one and conjugate momentum variance $1/4$, $[y,p]=i$. Neglect pointer dispersion during transit. In the interaction region use the Hamiltonian
$$H_{\rm int}=\hbar(2\sqrt{\gamma h}/h)\int A(x)p(x)d^3x,\quad
A(x)=\sum_j(m_j/m_0)g_r(x-X_j),$$
where $g_r=(\pi r^2)^{-3/4}\exp[-|x|^2/(2r^2)]$. Integrals denote the mode pairing. This constant pulse acts for one transit. The medium has a fixed spatial response length $r$ and gain $2\sqrt{\gamma h}$. Outgoing records never return. A prepared stream supplies energy. The model does not assert a Lorentz-invariant vacuum bath.

Postulate actual outgoing record coordinates with quantum-equilibrium transport. Specifically while a layer interacts, evolve its coordinates by the continuity current of the vector-valued wave $\Psi(y)$ divided by $\|\Psi(y)\|^2$. For the pulse this velocity in mode $j$ is $(2\sqrt{\gamma h}/h)\Psi^\dagger A_j\Psi/\|\Psi\|^2$. The continuity equation follows from the translation generator; a matter Hamiltonian acts pointwise and cancels in the density derivative. Thus initial equilibrium gives the squared-norm law at exit. Take the matter wave conditional on these actual frozen coordinates, normalized. This is the physical individual state in this theory. The enlarged wave remains linear. Irreversible records and this extra configuration postulate give individual outcomes without a laboratory observer.

## Reduction

For frozen mass configurations the unnormalized conditional operator is exactly
$$M_y=(2\pi)^{-n/4}\exp[-\|y-2\sqrt{\gamma h}A\|^2/4].$$
Component likelihoods are Gaussian. For distinct static profiles repeated likelihood ratios separate almost surely by their positive relative entropies. The joint record density is the mixture with initial squared branch weights, giving Born probabilities including unresolved degeneracy classes. The exact ensemble coherence decay rate between profiles is $\gamma\|\Delta A\|^2/2$ by Gaussian overlap.

With bounded free matter dynamics, replacing simultaneous evolution by a split pulse and free step has mean norm error $O(h^{3/2})$ on a fresh Gaussian layer by the commutator bound (one factor $h$, one $\sqrt h$, finite pointer momentum moment). It vanishes cumulatively on finite horizons. Factoring out the reference Gaussian gives the unnormalized increment $\exp(\sqrt\gamma A\cdot y\sqrt h-\gamma A^2h)$ where $A^2$ denotes the sum of squares. Under the physical law $y\sqrt h$ has conditional mean $2\sqrt\gamma\langle A\rangle h$ and covariance $hI+O(h^2)$. Center it to form innovations. Expanding and normalizing through second order gives
$$d\psi=\left[-iHdt/\hbar+\sqrt\gamma\sum_j(A_j-\langle A_j\rangle)dW_j
-{\gamma\over2}\sum_j(A_j-\langle A_j\rangle)^2dt\right]\psi.$$
Gaussian third absolute moments give $O(h^{3/2})$ weak step remainders. On a finite-dimensional unit sphere the smooth normalized coefficients give a unique diffusion, so generator convergence with vanishing large jumps yields this limit. The real amplitude multiplier corresponds to an anti-Hermitian Hamiltonian term. Spatial sums converge for fixed finite particle number by the square-integrable response and its derivatives. No simultaneous interacting relativistic continuum limit is assumed.

## Predictions at finite transit time

1. For one mass separated by $d$, $\Gamma(d)=\gamma(m/m_0)^2[1-C(d)]$, $C(d)=e^{-d^2/(4r^2)}$. Extended bodies use the full squared profile difference.
2. For ensemble mechanics one can integrate in the **momentum** basis, since pointer momenta commute with the pulse and all matter operators. The equivalent classical potential per mass is a stationary mixture of box-held processes (Gaussian conditional on the clock) with covariance $(\hbar/m_0)^2\gamma C(d)(1-|t|/h)_+/h$. The triangular factor is the probability two times share a layer, divided by $h$. This force representation concerns unconditioned observables. It is distinct from the conditioned position-record innovations. For two nearly fixed point masses the two-sided angular-frequency acceleration cross-spectrum is
$$S_{ij}(\omega,d)={\hbar^2\gamma\over m_0^2}
\left({\delta_{ij}\over2r^2}-{d_i d_j\over4r^4}\right) C(d)\,\mathrm{sinc}^2(\omega h/2).$$
It follows by differentiating in the two positions. Multiply by both masses for force. In particular $S_{ii}(0,0)=\hbar^2\Gamma''(0)/m^2$ for one component without summation.
3. For a freely responding isolated charge $q$ the leading nonrelativistic dipole emission into vacuum per **positive** angular frequency is
$$dP/d\omega={q^2\over6\pi^2\epsilon_0 c^3}\sum_i S_{ii}(\omega,0).$$
This uses Larmor power and the two-sided convention $\langle a^2\rangle=\int S\,d\omega/(2\pi)$. Equivalently a prescribed linear force drives radiation modes into coherent states with this classical excess energy. Use wavelengths long compared with the wavepacket, negligible recoil and displacements small compared with $r$ during force sampling. Divide by $\hbar\omega$ for photon rate. Binding requires a susceptibility, and neutral composites require charge interference. Do not extrapolate white noise to unlimited frequency.

Spatial saturation fixes $r$ and $\gamma$ at known mass. Force correlations predict a longitudinal sign reversal at $\sqrt2r$ and the same spectral zeros as radiation at $2\pi n/h$ for positive integers in the applicable band. Comparing shielded separated devices, neutral masses and free charges tests these relations against independent apparatus backgrounds. The theory predicts the functional forms and cross-normalization from microscopic parameters, not their numerical values from gravity. The script checks overlap, force curvature and finite-band spectral shape.

## Prior ingredients and a finite-clock test

Sequential Gaussian meters follow [Caves and Milburn](https://doi.org/10.1103/PhysRevA.36.5543). Conditioning on actual bath variables has a precedent in [Gambetta and Wiseman](https://doi.org/10.1103/PhysRevA.68.062104). Multiplying white-noise emission by the temporal spectrum is already in [Bassi et al., Eq. (227)](https://arxiv.org/pdf/1204.4325). I use all three ingredients. The gain, response profile and source of prepared layers remain postulates.

To see which joint predictions survive clock disorder, take iid positive durations $H$ independent of the meters with finite mean, bounded away from zero. Use a stationary renewal clock and set each layer's integrated gain to $2\sqrt{\gamma H}$. For frozen profiles every completed layer contributes log coherence loss $\gamma H\|\Delta A\|^2/2$ so the long-time rate conditional on a typical clock is unchanged (endpoint durations divided by elapsed time vanish almost surely). An observation time samples the length-biased law $H\,dP/EH$, with uniform phase. For the potential covariance this cancels the $1/H$ pulse variance. Distinct layers are uncorrelated. The temporal factor and its Fourier transform become
$$K(t)=\frac{E[(1-|t|/H)_+]}{EH},\qquad
F(\omega)=\frac{E[H\,\mathrm{sinc}^2(\omega H/2)]}{EH}.$$
In particular $F(0)=1$. The integrated triangle has area $H$, justifying the exchange. At any nonzero frequency a zero occurs iff $H$ belongs almost surely to $(2\pi/|\omega|)\mathbb N$. For finite third moment, $F''(0)=-E[H^3]/(6EH)$ by the second time moment of the triangles. Thus $-6F''(0)\ge (EH)^2$, with equality only for a fixed clock.

In the common point-particle, free-response band, both $m^2S_{ii}(\omega,0)/(\hbar^2\Gamma''(0))$ and $2\pi^2\epsilon_0 c^3 m^2(dP/d\omega)/(q^2\hbar^2\Gamma''(0))$ must equal $F(\omega)$ for the same test mass and nonzero charge. This eliminates the free amplitude. Timing dispersion can fill the sharp zeros while leaving static localization and the lateral sign test intact. Agreement alone would not establish a universal collapse mechanism.
