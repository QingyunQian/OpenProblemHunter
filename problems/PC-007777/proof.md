# Conditional rate turnover under fixed-rms colored forcing with unmatched friction

Fixing the force variance while changing its memory also changes the integrated strength. At fixed intensity F²τ, the stationary noise spectrum is proportional to 1/(1+ω²τ²), decreasing at each nonzero frequency. With the linear response held fixed this removes the variance enhancement on increasing τ. The example turnover depends on the fixed-rms protocol. Restoring matching thermal friction at the same temperature restores the equilibrium covariance and gives k/k₀ = 1 in the crossing formula. The waiting-time scan is a reparametrization through the assumed clock, without a second microscopic determination of the force.

I answer the possibility question by specifying a nonequilibrium force model and a ground-state reaction law. The result is conditional on the electronic force being present. The strength needed and the bright fraction matter substantially. This is not a prediction that a particular material actually realizes an electronic glass.

## Electronic preparation

A simple cluster model for a frustrated orbital force is a collection of antiferromagnetic Ising triangles. Its low-energy states have one frustrated bond and a net sign $\pm1$. Take a symmetric population of metastable orientations. Allow a cluster to renew into one of the six orientations uniformly at instantaneous rate
$$
\lambda(t)=[\tau_0(1+(t_w+t)/T_a)]^{-1}.
$$
The waiting time since preparation is $t_w$ when observation starts. This is a phenomenological aging clock, not a microscopic theory of glass formation. Equivalently use symmetric stationary clusters in logarithmic time. The probability of no renewal from $s$ to $t$ is $[(T_a+t_w+s)/(T_a+t_w+t)]^{T_a/\tau_0}$. Conditional on any renewal the expected sign product vanishes. Thus this probability is the unequal-time force correlation in units of its variance. Couple the normalized sum of many independent domain signs to the collective nuclear coordinate, with force rms $F$. The Gaussian limit has exactly the representation
$$
dz=-\lambda(t)z\,dt+\sqrt{2\lambda(t)}dW_e,\qquad z(0)\sim N(0,1).
$$
This follows by the multivariate central limit theorem and matching the covariance, or from convergence of the compensated renewal martingales with vanishing jumps. The force is $Fz$. We use the active excess force of a relaxing preparation over a finite window, neglecting backaction on a large reservoir. A thermal electronic bath at equilibrium would require its own matched friction. Adding that would change this result.

## Response and reaction

Set the bare vibration and cavity frequencies, temperature in energy units, and mass to one. Let $x,q$ be the normalized bright and cavity coordinates with potential $[x^2+(q-gx)^2]/2$. Use ordinary Langevin damping $\gamma,\kappa$ and independent thermal forces of intensity $2\gamma,2\kappa$. The bright equation has the additional electronic force. For a locally fixed memory $\tau$ its contribution to the bright spectrum is exactly
$$
{2F^2\tau\over1+\omega^2\tau^2}
\left|1+g^2-\omega^2-i\gamma\omega-
{g^2\over1-\omega^2-i\kappa\omega}\right|^{-2}.
$$
The electronic spectrum at each nonzero frequency peaks at $\omega\tau=1$. White thermal and leakage force contributions in the same transfer function have numerators $2\gamma$ and $2\kappa g^2/|1-\omega^2-i\kappa\omega|^2$. The electronic force at fixed rms has vanishing integrated oscillator response for fast renewal. For slow renewal it contributes static displacement variance $F^2$ and zero velocity variance. A resonant peak must beat both limits.

Let the reacting coordinate be $X=\sqrt f\,x+\sqrt{1-f}\,x_d$ with independent unit thermal dark oscillator $x_d$. A tagged molecule in a uniform ensemble has $f=1/N$. Each positive passage at $b=\sqrt{2B}$ reacts with small probability $p$ on the ground electronic surface. For any finite interval the coefficient of $p$ in the reaction probability is the expected number of positive crossings (dominated convergence applied to $1-(1-p)^n$). This defines a weak-transmission rate without treating every excursion as an irreversible event. For $V=\operatorname{var}X,H=\operatorname{var}\dot X,R=\operatorname{cov}(X,\dot X)$, the exact rate to this order is
$$
k(t)/p={e^{-B/V}\over\sqrt{2\pi V}}
[s\,\varphi(u/s)+u\,\Phi(u/s)],\quad
u=bR/V,\qquad s^2=H-R^2/V .
$$
Indeed the passage flux is the density at $b$ times the conditional positive velocity mean. $\varphi,\Phi$ are the standard normal density and CDF. This formula retains the nonstationary position–velocity covariance. The equilibrium reference is $k_0/p=e^{-B}/(2\pi)$ independently of the two damping strengths. The prediction for $f\ll1$ is diluted because the three covariance corrections all carry $f$.

## Numerical test

With state $(x,\dot x,q,\dot q,z)$ the linear drift $M$ and driving covariance $D$ are given in `parts`. Solve $MC+CM^T+D=0$ for fixed memory, or $\dot C=MC+CM^T+D$ for the aging experiment starting with the vibration and cavity thermal and independent of $z$. Take $g=0.35,\gamma=0.04,B=8$. The following are sampled model predictions at $F=0.25$. Peak locations are numerical one-variable optimizations in log memory.

|leakage|memory near peak|$k/k_0$ bright|$k/k_0$ at $f=0.01$|
|---|---|---|---|
|0.02|1.099|15.78|1.043|
|0.08|1.145|5.689|1.022|
|0.32|1.237|3.006|1.013|

At leakage 0.08 the fast and slow limits give ratios 1 and approximately 1.55. Continuity and the interior value establish a turnover without assuming uniqueness of its maximum. The bright displacement variance at memory 1.145 consists of 0.341 from molecular thermal noise, 0.659 from leakage and 0.280 from electronic noise. At fixed clock the latter scales exactly as $F^2$. At the same leakage the bright peak ratios at $F=0.10,0.40$ are 1.41 and 27.61. These are genuine changes in the weak reaction coefficient. They do not establish a large effect on a single molecule of a macroscopic uniform ensemble.

Finally set $T_a=1000,\tau_0=0.2,\kappa=0.08,F=0.25,f=1$ and read at time 160. For ages $0,1000,5000,20000,100000$ the instantaneous ratios are $2.29,3.64,5.68,3.25,1.87$. These use the time-dependent covariance directly. A continuous age scan therefore has a maximum away from both ends of this interval. The second integration tolerance changes covariance by less than $4\cdot10^{-10}$ in Frobenius norm. The model predicts a waiting-time dependence at fixed ordinary bath and leakage. At very slow electronic clocks the mechanism reduces to a static fluctuation, not a large resonant drive.

The meaning of noise-assisted resonance here is a maximum of the undriven rate as the memory changes. The model contains no imposed periodic signal. It gives a parameter threshold test rather than a measured value for the electronic force. For comparison see [the proposal](https://doi.org/10.1021/acs.chemrev.4c00711) and [bath-induced rate turnover](https://arxiv.org/abs/2411.07616).
