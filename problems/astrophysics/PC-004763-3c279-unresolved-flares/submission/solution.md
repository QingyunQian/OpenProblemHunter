# PC-4763 · Can 3C 279 require a persistent gamma-ray emitter? An event-level test against unresolved flares

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physical existence and separability of a distinct quiescent gamma-ray background in flat-spectrum radio quasars](https://openrsi.foundation/openrsi-physics/commons/p/PC-004763/)

**Full solution**

No distinct persistent component is required in a manner robust to the unspecified faint-flare law. At the published 3C 279 quiescent flux scale, every persistent-spectrum fit has an exact flare-only counterpart even with distinct individual spectra. For independent Poisson flare arrivals I give a finite-exposure bound on every test and an energy-resolved discriminator with a sharp dependence on flare granularity.

This resolves the requirement and robust separability question negatively over the class in the statement. It cannot decide whether there is in fact such an emitter. This is a theorem applying to every realization of the specified LAT observation, without an event-file refit. Fixed extrapolations of the flare law or independent lower limits on single-event fluence are stronger hypotheses.

## Target and comparison

Consider 3C 279 over 2008 August 4 through 2018 January 30, in the 100 MeV to 316 GeV analysis of Meyer et al. Their Table 3 gives a quiescent background estimate of $3.23\times10^{-7}\ {\rm cm}^{-2}{\rm s}^{-1}$. Take this as the test scale $F_*$ and allow $0<F\le F_*$. Nothing assumes it is a physical lower bound on instantaneous flux. The result also holds outside this range.

Write the incident source signal as $A(t,E)+Fq(E)$, with $\int q\,dE=1$ over the band. Here $A$ is a common flare process with tails, including any already modeled unresolved component. For example, the added component could be strictly steady and softer than the bright flares, with photon index 2.8 versus 2.1. These indices specify a test pair, not fitted parameters. Compare to the same flare family with $F=0$ in the persistent term. The unresolved end of the flare distribution is nuisance information. We first hold all its parameters fixed, then test whether the discriminant survives varying this unmeasured end while preserving the common population.

Let $R(dx\mid t,E)$ be the response measure on recorded events, including time, reconstructed energy, direction and class, with the exposure, livetime and cuts of the observation. Allow gaps and varying effective area. The source position is fixed. Conditionally on emission histories the photon list is Poisson with intensity
$$\Lambda(dx)=D(dx)+\int R(dx\mid t,E)[A(t,E)+Fq(E)]\,dt\,dE,$$
with common sky and instrument backgrounds $D$. Ancillary nuisance variables can be conditioned on. The same detector processing may then be applied to both lists.

At fixed flare law the new count mean in any cell $C$ increases by $F Q_C$, where $Q_C=\int R(C\mid t,E)q(E)\,dt\,dE$. A soft and a hard cell in a common time interval give a simple spectral contrast. If the common flare mean after background removal has soft-to-hard ratio $r$, then $N_S-rN_H$, corrected for background, shifts in mean by $F(Q_S-rQ_H)$. For a distinct folded color this is nonzero. Using the full event likelihood can do better than this contrast. Here is the result of varying the faint distribution even for that strongest comparison.

## An exact test at the measured flux scale

Use a stationary renewal sequence of times $T_i$ with random spacings in $[d,2d]$, for example with a uniform spacing law and the equilibrium origin. Let $u_i$ be the triangular pulse of height one at $T_i$ and zero outside $[T_{i-1},T_{i+1}]$, linear on both halves. At every time the two adjacent pulses sum to one. Smooth all pulses by convolution with a common nonnegative unit-integral causal decay profile, for instance an exponential. Write the result as $h_i$. They still sum to one, have peak at most one and area at most $2d$, and now have overlapping tails. Equivalently, at each step one schedules the next interval length before transferring the power between two zones.

On each pulse use $L$ pairs of transient emitters, each pair with spectra $q(1\pm z_{i\ell})$, where $|z_{i\ell}|<1$ and $\int qz_{i\ell}\,dE=0$. One can take a randomly signed nonzero multiple of a centered soft-band indicator. Every individual flare then differs spectrally from the hypothesized steady source. Give each emitter flux $Fh_i/(2L)$. Even at the published upper test scale the peak of each is at most $3.23\times10^{-7}/(2L)$ in the flux units above and the fluence is at most $F_*d/L$. For any positive peak or fluence cutoff choose a finite $L$ large enough. The total radiated energy per unit time stays finite. There is no individual persistent radiator in this additional population.

Pointwise in time and energy the sum of this population is $Fq(E)$. This gives the following evaluation, valid for the actual data as well as simulated lists. For every persistent fit, including its chosen $A,D,R,F,q$, the log likelihood **difference is exactly zero** against its paired flare-only fit. Both the integrated intensity and every point intensity agree. Marginalization over the identical common process and over the renewal and spectral marks preserves equality. In particular maximizing over the augmented flare-only nuisance class does at least as well as any fit with the steady term, for every possible realization. If the classes also allow the steady amplitude to vanish and the same added transient population, the two likelihood suprema coincide. This argument requires no estimate of the number of source photons in the published data.

The equality also handles a time-dependent component $P(t,E)$ with bounded band-integrated flux. Replace $Fq(E)$ in the pulse construction by $P(t,E)$, using identical spectra within a pair or centering each mark against the instantaneous spectrum. The peak and area bounds use the flux supremum. Conditioning on a component history and then averaging permits a stochastic component as well, when the faint population can share its modulation.

This degenerate example has tightly coordinated emission. It distinguishes a physical emitter from a time-independent aggregate. If such coordination is regarded as a background by definition, the next comparison removes it.

## Independent subthreshold flares

Use a Poisson process of new flare times $u$ on the whole time axis with rate $\lambda$. Each contributes $(F/\lambda)h(t-u)q(E)$, with bounded, nonnegative unit-area flare shape $h$ having finite duration or decaying tails. Independent spectral marks with mean $q$ work as well. Let $\nu(du)$ denote the parent intensity, including marks, and $k_u(dx)$ the folded event measure of one parent. Write $m_u=k_u(\mathcal X)$ for its expected count. The mean measure of the new events is precisely $M=\int k_u\,d\nu=FQ$, including edge effects from parents before the observation. Put $N=M(\mathcal X)$.

Poisson marking splits parents into independent groups by their detected multiplicity. Parents yielding one photon give a Poisson list of intensity $\int e^{-m_u}k_u\,d\nu$. Share this list with the steady model. Complete the steady list by an independent Poisson remainder of mean $\int m_u(1-e^{-m_u})d\nu$. Complete the flare list with the multiple-photon parents, whose mean number is $\int[1-(1+m_u)e^{-m_u}]d\nu$. The union bound on encountering either remainder gives
$$d_{\rm TV}\le \tfrac32\int m_u^2d\nu\le\tfrac32 N\sup_u m_u.$$
The inequalities use $1-e^{-m}\le m$ and the Poisson second factorial moment. The common photons can be shared conditionally throughout. For a maximal accepted effective area $a_{\max}$ the last supremum is bounded by $a_{\max}F/\lambda$. Thus for the specified observation any test of size 5% against all flare-only alternatives has power at most 6% against the persistent model as soon as the allowed nuisance class includes a rate with $\lambda\ge150 N a_{\max}F$. This is a sufficient rate bound, not an inferred rate for 3C 279. A flux threshold $b$ can simultaneously be respected by requiring $\lambda>F\|h\|_\infty/b$. Actual detections can fluctuate above a nominal cutoff. Running the identical detection algorithm, including Bayesian blocks, masking, upper limits or a scan over colors, cannot enlarge total variation. This last statement concerns the joint output including selection flags, not a conditional distribution given a rare selected subsample.

## What the two colors can still test

With matched mean, disjoint soft and hard cells have extra covariance
$$\Delta{\rm Cov}(N_S,N_H)=\int k_u(S) k_u(H)\,d\nu.$$
This follows by conditioning on the parents. It is zero for an independent steady contribution and positive for independent broadband flares falling in both cells. It scales as $1/\lambda$ at fixed shape and total flux. A useful converse is obtained if physics bounds the effective number of parents. Suppose $K=\nu\{m_u>0\}<\infty$ for the cells in question, now using $m_u=k_u(S)+k_u(H)$, and each nonzero parent has folded soft fraction in $[\eta,1-\eta]$, $0<\eta\le1/2$. Then the excess is at least
$$\eta(1-\eta)(M(S)+M(H))^2/K$$
by Cauchy–Schwarz. Equality is possible with identical detected fluences and endpoint colors. For infinite tails one needs an effective exposure window and a bound on the mean omitted, using the retained mean in the inequality. A calibrated upper limit on excess covariance below this floor would reject that restricted flare explanation. Common-process covariance, exposure variation and background have to be accounted for before interpreting such a limit.

With no such restriction the infimum is zero, and the exact correlated construction defeats even full spectral timing. The same construction extends to any additional band if the allowed transient spectra and lags can replicate the joint mean profile. External constraints excluding those marks could restore discrimination. Thus 3C 279 does not require a **distinct physical** quiescent component robustly over the flare laws left open here. A preference under fixed priors, or the actual physical existence of a steady emitter, is a different inference.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004763/)

- [Official PC-004763 statement and source notes](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/238.json).
- [Meyer et al., Sec. 2.1 and Table 3](https://arxiv.org/pdf/1902.02291), [Pacciani on temporal clustering](https://arxiv.org/abs/2104.01265) and [flare luminosities and durations](https://arxiv.org/abs/2507.03494).
- [Malyshev and Hogg on faint-source photon statistics](https://arxiv.org/abs/1104.0010).

## Prior work on this problem

Meyer et al. estimate a quiescent level for 3C 279. Pacciani studies flare populations and incompleteness. Multiphoton statistics for unresolved sky sources are established. I compare entire marked arrival laws at one variable source, exhibit a pathwise equal-likelihood construction and bound finite-sample discrimination for independent subthreshold events. The issue search returned a source-note challenge for this ID and no earlier solution.
