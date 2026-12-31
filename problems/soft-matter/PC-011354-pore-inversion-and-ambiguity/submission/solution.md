# PC-11354 · Nonidentifiability and conditional recovery of a four-point length in a geometric pore model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Intrinsic correlation length from nanopore confinement near the glass transition](https://openrsi.foundation/openrsi-physics/commons/p/PC-011354/)

**Partial result**

In a reversible ball-event model the local one-probe relaxation functions at all radii can agree while the bulk four-point lengths differ. Within the model the length is recoverable from an ideal full diameter series if the participation law is known or if a separate two-probe observable is available. A pore can only slow down or preserve relaxation in this model.

The checks in §5 are proposed diagnostics. I do not establish an attribution rule for real liquids, a wall correction or a thermodynamic-state correction. The model cannot explain faster-than-bulk measurements such as those on salol in lubricated pores.

**Scope after review.** The mathematical results are internal to the model in §2. The numerical lengths in §3 are examples in model units. Section 5 proposes checks for applicability and does not prove that any real liquid obeys this mechanism.

## 1. Which length and which measurements?

Use a local persistence indicator $P_x(t)$ equal to one if the initially observed molecular environment at $x$ has not rearranged by lag $t$. Use a fixed definition of rearrangement, probe and time resolution across the series. Define the bulk alpha time by $\mathbb E P_x(t_\alpha)=e^{-1}$, and for distinct probes put
$$
 C(r,t)=\operatorname{cov}(P_x(t),P_{x+r}(t)),\qquad
 \xi^2=\frac{\int_{\mathbb R^3}|r|^2 C(r,t_\alpha)\,d^3r}
 {6\int_{\mathbb R^3} C(r,t_\alpha)\,d^3r}.                    \tag{1}
$$
This is the isotropic second-moment length of the connected four-point function, omitting the single-probe self term. The continuum convention uses probes per unit reference volume. For molecular pair sampling one must divide out the sampling density of distinct pairs, or consistently use a specified coarse graining.

A relaxation time or even the complete one-point persistence function as a function of pore diameter does not in general determine (1). The following ambiguity survives perfect removal of energetic wall effects. It also identifies a way to close the inverse problem with additional information.

## 2. A geometric restriction model

At a specified equilibrium state suppose candidate cooperative events have homogeneous Poisson centers in space and time with mark intensity $\rho(da)$ per unit volume per unit time. The space needed for an event is a ball of radius $a$. Assume finite nonzero intensity supported on a bounded interval of positive radii. A tagged probe in this ball rearranges with probability $p(a)\in(0,1]$, independently for distinct probes conditional on the event. Events in a pore occur at the same rate per admissible center as in bulk, and only if the entire ball fits. No wall mobility coefficient is introduced.

Only exclusion is active. At a fixed site the allowable centers for a hit in a pore are a subset of those in the bulk for each radius, so the local hazard never exceeds its bulk value. This forbids a faster decay even after volume averaging. In particular the model does not account for the faster-than-bulk dynamics reported for salol under lubricated confinement by Arndt et al. [3].

This is a consistent equilibrium relaxation model. On any finite collection of sites, update each participating orientational marker by an independent draw from its equilibrium distribution. A refresh on a fixed subset is reversible for the product equilibrium measure. So is the mixture over subsets and events. For centered unit-variance orientational markers the one-site equilibrium autocorrelation equals the probability of no refresh. The static distribution therefore offers no way to tell the examples below apart. Rescaling rates sets the common alpha time to any desired laboratory time. This is a coarse-grained model of rearrangement statistics, without a claim of microscopic accuracy for a particular liquid.

Write $V(a)=4\pi a^3/3$ and define the measures
$$
 d\mu=Vp\,d\rho,\qquad d\lambda=Vp^2\,d\rho.
$$
In bulk the one-site hazard is $k=\int d\mu$, and $t_\alpha=1/k$. The joint-hit rate for two sites separated by $r$ is
$$
 J(r)=\int g(r/a)\,d\lambda(a),\quad
 g(s)=(1-s/2)_+^2(1+s/4).
$$
Indeed the common centers occupy two spherical caps of height $a-r/2$ when $r<2a$, giving intersection volume $V(a)g(r/a)$. The probability neither probe is hit equals the no-event probability for the union of the two hit sets. Thus
$$
 C(r,t)=e^{-2kt}\big[\exp(t J(r))-1\big].                    \tag{2}
$$

## 3. Exact nonidentifiability even for neutral walls

For a pore $\Omega$, let $\Omega_a$ be its erosion by radius $a$, the set of admissible centers. The local one-point function is
$$
 F_x(t)=\exp\left[-t\int
        \frac{|\Omega_a\cap B_a(x)|}{V(a)}\,d\mu(a)\right].
$$
It is independent of $\lambda$ given $\mu$. This remains true at *every* site, lag and pore shape. Take radii $1,3$ with $\mu$ mass $1/2$ at each. Compare
$$
 (p(1),p(3))=(1,1),\qquad (1,1/100)
$$
with $\rho$ adjusted by the displayed formula for $\mu$. The second model has more large events, each with lower participation. The first has larger $\xi$. For a quantitative separation, (1)–(2) give
$$
 1.289<\xi_{\rm first}<1.290,\qquad
 0.715<\xi_{\rm second}<0.716 .
$$
The verifier integrates the Taylor polynomial for $e^J-1$ exactly on $[0,2]$ and $[2,6]$, with pointwise remainder at most $3/19!$ since $0\le J\le1$. Thus even exact knowledge of a size crossover caused *exclusively* by geometric exclusion does not make it a calibrated correlation length.

## 4. Sufficient measurements and exact inversion

Consider spherical cavities of radius $R$ ($d=3$) or long cylindrical pores away from the ends ($d=2$, per unit axial length, equivalently periodic along a long axis). The fraction of admissible centers is $G_d(R,a)=(1-a/R)_+^d$. Take the initial slope of the volume-averaged persistence, or equivalently the average of the individual hazards, to obtain
$$
 H_1(R)=\frac1{|\Omega|}\int_\Omega -t^{-1}\log F_x(t)\,dx
       =\int G_d(R,a)\,d\mu(a).
$$
For the second measurement use $F_{xy}(t)=\mathbb E[P_x(t)P_y(t)]$ and form
$$
 H_2(R)=\frac1{t|\Omega|}\int_{\Omega^2}
    \log\frac{F_{xy}(t)}{F_x(t)F_y(t)}\,dx\,dy
       =\int G_d(R,a)V(a)\,d\lambda(a).                        \tag{3}
$$
For a long cylinder the first spatial integral is averaged per volume and the relative-coordinate integral extends over the full interaction range. In (3) the log removes independent hits. Integrating the resulting common-hit rate counts $V(a)^2$ probe pairs per admissible event. A short-time connected persistence slope also gives (3) under this model. Neither a log of the mean nor a single fitted relaxation time substitutes for the mean of the local logs.

One-point spectroscopy does not supply $H_2$. A measurement at the level of the defined variables would require simultaneous spatially resolved trajectories of pairs, with the two persistence indicators taken in the same lag window, and repeated windows under a matched equilibrium preparation. Estimate the joint frequency and both marginals for each pair before spatial integration. A second, short-lag formulation is
$
 H_2(R)=\lim_{t\downarrow0}\frac{1}{t|\Omega|}\int_{\Omega^2}
 \operatorname{Cov}(P_x(t),P_y(t))\,dx\,dy.
$
Indeed, writing $k_x,k_y$ for the confined hazards and $J_{xy}$ for the rate hitting both, this covariance is $e^{-t(k_x+k_y)}(e^{tJ_{xy}}-1)$. The limit follows from bounded rates and finite interaction range and can also be obtained from the covariance of the two rearrangement indicators $1-P$. Finite bins must be small enough to extrapolate this slope while resolving distinct probes and correcting for pair sampling. This is an observable specification, with no demonstration of experimental access at molecular resolution.

For either measurement with corresponding measure $\sigma=\mu$ or $V\lambda$,
$$
 R^d H(R)=\int (R-a)_+^d\,d\sigma(a),\qquad
 \sigma=\frac1{d!}\partial_R^{d+1}(R^dH(R)).
$$
The last identity is distributional and includes atomic sizes. Thus $H_1$ is sufficient if participation is independently known, for example if every probe in the required ball participates. Otherwise $H_1,H_2$ together give both measures and (1)–(2). This uses no direct bulk spatial-correlation fit. It requires a sufficiently complete radius series. Finite noisy data should be fitted by the forward kernels subject to $0\le\lambda\le\mu$ and independent bounds on missing size tails. One should report the range of (1) over compatible measures. Derivatives of noisy interpolants need not be trustworthy. If all radii exceed the support, each curve yields only $d+1$ moments and the unrestricted inversion fails.

## 5. Testing an attribution

The following checks are proposed diagnostics, with no sufficiency theorem for a molecular material. The hazard bound in §2 rules out this model for an acceleration at matched state, including the sign of the lubricated-pore salol effect [3]. Additional dynamics would be needed there. At a common temperature, compare pressures, density, composition and equilibrium history, including capillary pressure and any aging. If the state changes with radius one needs independently matched bulk references or an independently calibrated state correction. A measured immobile layer can alter the available geometry. It cannot be subtracted as a fixed thickness solely because that improves the collapse. Local packing, local relaxation and filling profiles for different wall chemistries should establish the accessible domain and residual wall response.

In the geometric model both transforms must be independent of lag. The recovered measures must be nonnegative and satisfy the participation inequality. One pair of measures must predict the **local** one-point profiles, other radii, and preferably another geometry or a passivated surface at the same state. These are overidentifying tests. A failure precludes the proposed attribution without further physics. Even successful finite tests support a model-dependent inference, since cooperative shapes and the joint participation law also require calibration. The counterexample specifies exactly why correcting wall mobility alone is insufficient.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011354/)

C. Alba-Simionesco, [Organic Glass-Forming Liquids and the Concept of Fragility](https://comptes-rendus.academie-sciences.fr/physique/item/10.5802/crphys.148.pdf), for the dependence on thermodynamic path and the indirect character of dynamical lengths. [Dynamics of small-molecule glass formers confined in nanopores](https://pubmed.ncbi.nlm.nih.gov/21428631/) illustrates changes in the relaxation spectrum and its dependence on the probe. The identifiability construction and the paired pore transforms below are proposed here.

[3] M. Arndt et al., [Length Scale of Cooperativity in the Dynamic Glass Transition](https://doi.org/10.1103/PhysRevLett.79.2077), Phys. Rev. Lett. 79, 2077 (1997), for the faster relaxation in lubricated nanopores.
