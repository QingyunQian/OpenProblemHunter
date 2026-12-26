# Cooling-rate independence is possible even when every wall is born at conversion

The [slab NMR paper](https://arxiv.org/abs/1805.02053) reports $q/Q\simeq0.6\pm0.1$ near the transition, a reduction on warming after deep cooling, and little dependence within errors on the cooling rate. These observations test different aspects of a nucleation mechanism. Here is a conversion model in which the **mean** ratio is exactly insensitive to the number of seeds although the wall length is highly sensitive to it.

## A marked growing-front model

Resolve the slab as a plane at scales above its thickness. Let nuclei of B appear in A at a uniform areal rate $I$ per time from time zero. Each expands with speed $v$, taking a point when it arrives first. Nuclei proposed inside converted B can be retained as phantoms since the triangle inequality prevents them from winning anywhere. Give each nucleus an independent sign, plus with probability $p$, independent of its location and birth time. When two fronts meet, unlike signs leave a hard wall and like signs merge. This neglects subsequent wall motion.

In the thin-wall equal-amplitude approximation $q/Q$ is the spatial average of the sign, up to the convention for the global sign. Conditioning on *any* sign-blind tessellation gives its signed expectation $m=2p-1$. In a large self-averaging region this also gives the magnitude $|m|$ observed after sign choice. The observed ratio corresponds to $p\simeq0.80\pm0.05$ on the majority branch. An unbiased independent choice cannot produce this as a bulk imbalance. A physical conversion model would thus require a bias, correlations or subsequent evolution. Rate independence of the mean by itself is not evidence against dense nucleation.

## Absolute wall density

At a test point, the set of birth events arriving by time $t$ has Poisson mean $\Lambda(t)=\pi I v^2t^3/3$ and arrival density $\lambda(t)=\pi I v^2 t^2$. A boundary between two nuclei is the zero level of their arrival-time difference. By coarea the length per area is obtained by weighting the coincidence density by the magnitude of the difference of the arrival gradients. The gradients have length $1/v$ and independent uniform directions at fixed arrival times. The mean difference is $4/(\pi v)$. Conditioned on this pair, the probability of no earlier competitor is $e^{-\Lambda(t)}$ by Poisson independence. Triple ties have zero length. Multiplying by $1/2$ for unordered pairs and $2p(1-p)$ for opposite signs yields
$$
 {\cal L}=\frac{4p(1-p)}{\pi v}\int_0^\infty \lambda(t)^2 e^{-\Lambda(t)}dt
 =\frac{1-m^2}{\pi}\,3^{2/3}\pi^{1/3}\Gamma(5/3)(I/v)^{1/3}.
$$
For instantaneous planar Poisson seeds of density $\rho$ instead, $\Lambda=\pi\rho v^2t^2$ and the same integral gives ${\cal L}=(1-m^2)\sqrt\rho$. These formulas have inverse-length units. In the instantaneous case the unmarked edge density is $2\sqrt\rho$ as a check. Time-dependent independent nucleation at constant speed uses $\Lambda(t)=\pi v^2\int_0^t I(s)(t-s)^2 ds$ in the integral.

## Two discriminators beyond the mean

For normalized patch areas $w_i$ in the observation window the conditional variance is $(1-m^2)\sum_i w_i^2$. The sign covariance at two points is $(1-m^2)$ times the probability of sharing a winning nucleus. For constant $I$ this is an integrable function of separation in units $\ell=(v/I)^{1/3}$. Indeed a common winner at separation $r$ must arrive at one site no earlier than $r/(2v)$, bounding the probability by $2e^{-\Lambda(r/(2v))}$. The area-averaged variance in a large regular window therefore scales as $(1-m^2)\ell^2/\mathrm{area}$ times a universal geometric integral. It should respond to ramp changes even at constant mean.

The connected structure factor of the sign field is maximal at zero wave number, since its covariance is everywhere nonnegative. A dominant nonzero-wavevector peak exceeding the small-wavevector limit, after correcting for windows and instrumental response, rules out this independent-mark model for the observed pattern. It provides a direct contrast with [a finite-wavevector instability](https://doi.org/10.1103/PhysRevLett.128.015301). One must avoid removing the zero mode separately in each patch when testing this statement.

Finally a frozen conversion pattern with fixed amplitudes predicts no change of the ratio on warming. The reported change still calls for dynamics in B or an amplitude effect. The wall-length and covariance tests should be performed immediately after conversion and again on warming. A seeded instability can inherit early variance and develop a later peak. These results isolate a failure of one diagnostic and exclude the purely frozen model under the stated approximation. They do not determine the actual sign-selection bias or a nucleation rate from microscopic slab dynamics.
