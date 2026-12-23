# Conditional localization in an engineered gravitational output model

## Revised result

The model postulates reduction by measuring the gravitational quadrature at phase arg[-i/(γ+iΩ)] with the Born law. Its engineered nonlocal kinetic term gives equal bare frequencies and uniform damping is imposed. The Diósi–Penrose coefficient requires γ=Ω, so ζ=Q=1/√2 and G=G₀/2. Neither the instrument nor this tuning follows from Einstein or closed unitary dynamics.

### Cost of the record and its phase dependence

The poles give natural frequency $\sqrt{\Omega^2+\gamma^2}$, damping ratio $\zeta=\gamma/\sqrt{\Omega^2+\gamma^2}$ and $Q=1/(2\zeta)$. The bare annihilator is used even with the source present. Thus the zero-frequency symmetrized noise below is nonzero whereas the absorptive response vanishes at zero frequency. This violates equilibrium zero-temperature fluctuation-dissipation for that response. Counting bare quanta gives outgoing power $2\gamma\hbar\Omega\sum_j|\alpha^s_j(\infty)|^2=\gamma(r^s,\mathcal K r^s)$, linear in $\Omega$ in the proposed fixed-ratio limit. This is a singular energy budget. Damping the displaced $d_j=b_j+g_j r_j/\Omega$ instead relaxes to its vacuum and leaves no stationary output signal.

Let $z_j^s=\sqrt{2\gamma}\,e^{-i\varphi}\alpha_j^s$. Relative to the vacuum Gaussian for $dY$, the coherent increment wavefunction multiplies the branch amplitude by

$$
\exp\{z\,dY-(z^2+|z|^2)dt/2\}.
$$

This follows by expanding the coherent ket in number states and summing the Hermite generating function. Its squared modulus is $\exp(m\,dY-m^2dt/2)$ with $m=2\Re z$. Its phase is $\Im z(dY-\Re z\,dt)$, producing relative kicks during transients even at the aligned phase. Rotation by $\Delta\varphi$ changes the limiting information rate to $8\Gamma\cos^2\Delta\varphi$. At quadrature offset $\pi/2$ only exponentially decaying drift differences remain, so the finite log odds have a finite random limit for nonzero priors. There is no almost-sure selection.

In a periodic box, distinct profiles must differ by more than a constant because the zero mode is absent. Equal total mass ensures this for distinct profiles. In the continuum a finite signed mass measure has Fourier amplitude bounded by its total variation. The spectral integral of the positive kernel is $\mathcal K(0)=G/(2\ell)$, hence the energy is at most $\mathcal K(0)\|r\|_{\rm TV}^2$. Indeed the contributions from $|k|<a$ and $|k|>b$ are respectively $O(a)$ and $O(b^{-3})$. The same bounds hold uniformly for the nonzero lattice sums by grouping integer radii into shells with $O(j^2)$ sites and including the volume element. On compact annuli the Fourier transform is continuous, so Riemann sums converge (periodize fixed sources). Thus on finite times the drifts are square-summable in space-time since $|1-e^{-(\gamma+i\Omega)t}|\le2$. The noise integrals converge in mean square by Itô isometry, and their drift parts by Cauchy–Schwarz. The same estimates on cross terms give convergence of the Gaussian likelihood laws, without claiming convergence of unweighted white noise in mode norm.

The existence question admits a model-dependent affirmative answer if the gravitational dynamics may include an objective classical output. I give such dynamics. Its independent inputs are a gradient field energy, canonical quantization, vacuum amplitude damping, and a law making one outgoing gravitational quadrature classical. The last postulate is essential. A closed unitary potential with no primitive record would give no objective branch selection by this argument.

## Gravitational sector specified independently of the two branches

Use a real orthonormal mode basis in a box, omitting the constant potential, first at finite cutoff. Write $\Phi,\Pi$ for the canonical gravitational potential and momentum. Specify the free field by

$$
H_g=\tfrac12(\Phi,A\Phi)+\tfrac{\Omega^2}{2}(\Pi,A^{-1}\Pi),\qquad
A=\frac{(-\nabla^2)(1-\ell^2\nabla^2)^2}{4\pi G_0},
\qquad \Omega,\ell,G_0>0 .
$$

The static energy is the integral of $|\nabla\Phi|^2+2\ell^2|\nabla^2\Phi|^2+\ell^4|\nabla\nabla^2\Phi|^2$ divided by $8\pi G_0$. This is a particular second-gradient potential theory. The kinetic term gives the same free resonance to each mode. Couple matter by the ordinary potential energy $(\hat\rho,\Phi)$, where $\hat\rho$ is the unsmeared mass density. Canonical quantization fixes

$$
\Phi_j=\hbar g_j(b_j+b_j^\dagger),\qquad
g_j^2=\Omega/(2\hbar A_j).
$$

Postulate vacuum amplitude damping with output operators $L_j=\sqrt{2\gamma}\, b_j$, $\gamma>0$. The free response has poles at $\pm\Omega-i\gamma$. The field law declares one commuting real quadrature of each outgoing increment to be an actual classical gravitational variable, also in empty space. Equivalently after each time increment couple each mode to a fresh vacuum oscillator by a passive mixer of transmissivity $e^{-2\gamma dt}$, assign its outgoing quadrature a definite value with the Born density, and update by its quadrature Kraus operator. The real phase convention is the same for all modes, chosen along $-i/(\gamma+i\Omega)$. This instrument defines a normalized CP dynamics with a record even for an isolated laboratory. It is applied to gravity, with no direct stochastic term acting on matter. No apparatus or observer is required in this model.

## Solve for the force and fluctuations

For a stationary classical test density $r$ the mode equation for the mean is

$$
\dot\alpha_j=-(\gamma+i\Omega)\alpha_j-i g_j r_j.
$$

The steady field is $-\mathcal K r$, where

$$
\mathcal K_j=\frac{2\hbar\Omega g_j^2}{\gamma^2+\Omega^2},\quad
\mathcal K(k)=\frac{4\pi G}{k^2(1+\ell^2 k^2)^2},\qquad
G=G_0\Omega^2/(\gamma^2+\Omega^2).
$$

Thus $G,\ell$ can in principle be determined by static force measurements, and $\gamma/\Omega$ by free ringdown, all without a superposition experiment. The vacuum symmetrized connected correlation of the potential is

$$
C_j(t)=\hbar^2g_j^2 e^{-\gamma|t|}\cos(\Omega t),\qquad
\int_{\mathbb R} C_j(t)\,dt=\hbar(\gamma/\Omega)\mathcal K_j .
$$

This follows by propagating a vacuum fluctuation with the homogeneous damped equation, since future vacuum inputs have zero correlation with the initial mode. The output construction fixes its noise strength. In particular the spatial noise was not assigned a Newton covariance in the gravitational bath.

Partial fractions in $k^2$ give

$$
\mathcal K(R)=G\frac{1-(1+R/(2\ell))e^{-R/\ell}}{R},\qquad
\mathcal K(0)=G/(2\ell).
$$

The high-momentum tail is $O(k^{-6})$ and the low-momentum singularity is locally integrable in three dimensions. Quadratic forms for finite point measures therefore converge in the continuum limit, even with two extra powers of momentum. Force measurements that exclude this short-range law would exclude this model with that $\ell$.

## Actual selection and the numerical coefficient

Let the branches be orthogonal stationary common density eigenstates with eigenvalues $r^1,r^2$, without transitions. Start the field in vacuum. In branch $s$ both the field and successive outputs are coherent by forced linear evolution and passive mixing, with

$$
\alpha^s_j(t)=\frac{-i g_j r^s_j}{\gamma+i\Omega}(1-e^{-(\gamma+i\Omega)t}).
$$

Thus the record has the exact mixture law with initial branch probabilities $p_s$ and independent unit-variance Wiener increments about drifts

$$
dY_j=m^s_j(t)dt+dW_j,\qquad
m^s_j(t)=2\sqrt{2\gamma}\,\mathrm{Re}(e^{-i\varphi}\alpha^s_j(t)).
$$

Here $\varphi=\arg[-i/(\gamma+i\Omega)]$. Orthogonality removes cross terms in the record law. In each individual realization the squared branch weights are the normalized likelihoods

$$
p_s\exp\left[\sum_j\int m^s_j\,dY_j-\tfrac12\sum_j\int (m^s_j)^2dt\right].
$$

Under component 1 the log odds in its favor equal the initial log odds plus $I(t)/2$ plus a time-changed Brownian motion of variance $I(t)=\int_0^t\sum_j(m_j^1-m_j^2)^2dt'$. Under component 2 the sign of the drift reverses. For profiles distinct modulo the omitted constant mode at the stated phase $I$ grows linearly, so the actual state tends almost surely to one branch with the initial Born probabilities. This proves more than loss of interference.

For comparison, tracing the outputs and the internal coherent states multiplies the off-diagonal magnitude by exactly

$$
\exp[-\tfrac12\|\Delta\alpha(t)\|^2-\gamma\int_0^t\|\Delta\alpha(t')\|^2dt'] .
$$

This follows by multiplying coherent-state overlaps, with emitted amplitude $\sqrt{2\gamma}\alpha\,\sqrt{dt}$. Consequently the long-time exponential decay rate and information rate are

$$
\Gamma=\gamma\sum_j\frac{g_j^2(\Delta r_j)^2}{\gamma^2+\Omega^2}
=\frac{\gamma}{\Omega}\frac{(\Delta r,\mathcal K\Delta r)}{2\hbar},
\qquad \lim I(t)/t=8\Gamma .
$$

On slow timescales a white potential representing the dephasing has covariance $\hbar(\gamma/\Omega)\mathcal K\,\delta(t-t')$. The normalized record produces localization. A random Hamiltonian with this covariance alone would only randomize phases.

The balanced ringdown law $\gamma=\Omega$ therefore gives the regularized Diósi–Penrose coefficient. More generally the dynamics predicts a **measurable multiplicative departure**. For one point mass moved through distance $R$, $\Gamma=(\gamma/\Omega)m^2[\mathcal K(0)-\mathcal K(R)]/\hbar$. For a formal Markovian limit of the record and dephasing only take $\gamma,\Omega$ to infinity at fixed ratio, $G,\ell$ fixed. The initial overlap exponent is $O(\Omega^{-1})$ and the integrated transient is $O(\Omega^{-1})$ at fixed positive time. At finite bandwidth the displayed transient formula is the prediction.

Related work includes [gradient gravity](https://arxiv.org/abs/2009.09846), [DP regularization](https://arxiv.org/abs/1408.6460), [least decoherence](https://arxiv.org/abs/1706.01856) and [homodyne filtering](https://arxiv.org/abs/2601.17384). The independent ingredient here is a dynamical susceptibility fixing both the static force and the noise, including the loss-ratio test. Ordinary Newtonian gravity by itself supplies neither the irreversible record law nor a specific value of $\ell$ or the loss ratio. No relativistic completion or experimental viability is assumed.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
