# Suppressed occupation and almost certain detection can coexist

**Computational prediction for PC-15837.** A coherent packet does spread away from the complex-unstable fixed point. A substantial part of its weight can remain concentrated long after the matched classical ensemble has spread. The suppression of *late occupation* depends strongly and nonmonotonically on the Planck cell. An experiment that asks whether the particle has *ever reached* the exterior by looking after each kick gives a strikingly different result.

For example, take $`K_1=.29`$, $`h=1/198`$. In the interval of kicks 16385 to 32768 the exterior contains **1.749%** of the closed quantum probability, compared with **11.680%** classically. Yet the cumulative quantum detection probability by the end of this interval is **99.994%**, compared with a classical first-visit probability of **77.734%**. The distinction persists beyond the initial transient. In a separate set of twelve finite-dimensional systems I prove that the infinite-time closed means are small and strictly positive and the eventual monitored detection probabilities are exactly one.

The effective-flux law with a locally uniform density fails a quantitative test. I also test geometrically defined one-step fluxes obtained entirely from the classical dynamics. The result limits which barriers can explain the observations. I have no evidence here for an identified cantorus of the type in the motivating map.

![Closed exterior occupation, cumulative detection, late-time windows and the flux test](transport.svg)

[Data](tables/comparison.csv) · [Longer times](tables/longtime.csv) · [Initial spreading proof](early.md) · [Quantum infinite time](spectrum.md) · [Classical infinite time](classical_limit.md) · [Flux test](flux.md) · [Reproduction](reproduction.md)

## 1. Choices that fix the experiment

Let $`k=K_1`$, $`K=K_2=.1`$, with $`k=.28,.29`$. Center the coordinates at the fixed point, $`x=q_1-1/2`$, $`y=q_2-1/2`$, reducing all four variables to $`[-1/2,1/2)`$. Use the exterior

```math
E=\{|x|>1/4\ \text{and}\ |y|>1/4\}
```

with no momentum restriction, following the escape statistics of [Stöber and Bäcker](https://arxiv.org/abs/2009.00970), Eq. (26) and Fig. 11. A second detector uses **either** angle outside this interval. A core detector uses both absolute values at most $`1/8`$.

### Quantization and ordering

The map is free motion with kinetic energy $`(p_1^2-p_2^2)/2`$, then a kick with potential

```math
V(x,y)=\frac{-k\cos(2\pi x)-.1\cos(2\pi y)+.1\cos(2\pi(x+y))}{(2\pi)^2}.
```

Indeed the new position is $`(x+p_1,y-p_2)`$ and minus the gradient there gives the two specified momentum increments. In particular the two momentum kicks have the **same** sign for the coupling.

Take $`h=1/N`$, $`\hbar=1/(2\pi N)`$. The Hilbert space has dimension $`N^2`$ and phase volume per state $`h^2`$. On the position grid $`q_i=(j_i+\theta_i)/N`$ the one-step unitary is

```math
U=e^{-2\pi i N V}\,\mathcal F^{-1}
    \operatorname{diag}\left[e^{i\pi N(p_2^2-p_1^2)}\right]\mathcal F ,
 \qquad p_i=\ell_i/N.
```

$`\mathcal F`$ is the discrete Fourier transform with negative exponent. The $`\ell_i`$ are signed representatives modulo $`N`$. For even $`N`$ this phase is periodic in each frequency. The grid-origin phases cancel across the diagonal free multiplier. Unless indicated $`\theta=(0,0)`$. All $`N=2\bmod 4`$, so the centered detector has exactly $`N^2/4`$ sites and no sites on its boundary.

### A packet adapted to the collision

Use rotated canonical pairs

```math
(u,v)=\frac{1}{\sqrt2}(x+y,x-y),\qquad
 (m,n)=\frac{1}{\sqrt2}(p_1+p_2,p_1-p_2).
```

At $`k=.30`$ the linearized equations are $`v'=v+m,\ m'=m-.1v'`$ and $`u'=u+n,\ n'=n-.1u'-.2v'`$. The pair $`v,m`$ commutes and drives the other pair. At the two chosen strengths, the logarithms of the expanding multiplier moduli are respectively $`0.071549`$ and $`0.050615`$ per step. The [initial-spreading proof](early.md) derives the spectrum.

Set $`s=(4\pi N)^{-1/2}`$, $`b=.9`$, $`a=\sqrt{10}/b`$. Use the normalized, sampled periodization in $`x,y`$ of

```math
\exp\{-\pi N[(u/a)^2+(v/b)^2+2i(.05uv)]\}.
```

This squeezes the two driving coordinates together. The choice $`ab=\sqrt{10}`$ balances the scales of $`m+.05v`$ and $`\sqrt{.1}v`$ in the linear step at collision. On the cover, multiplying the Gaussian by the chirp realizes the momentum shear $`(-.05v,-.05u)`$. The exact positive Wigner density there is obtained with independent standard normal $`g_i`$ by

```math
u=as g_1,\quad v=bs g_2,\quad
 m=(s/a)g_3-.05v,\quad n=(s/b)g_4-.05u.
```

This follows by Fourier transforming the product of the amplitudes at opposite offsets around $`(u,v)`$. I use this ensemble transformed back and wrapped on the classical torus. This matches the covering packet, including its covariance. It does not interpret a discrete torus Wigner function as an everywhere positive density. The numerical quantum image sum includes shifts through four cells in either direction, pruning images by a Gaussian envelope of $`e^{-60}`$. The separate spectral bounds treat the exact periodization.

A fixed tiny cube would be a poor comparator. At $`N=42`$ the quantum packet already has $`0.01282`$ exterior mass at time zero. At $`N=98`$ it has $`0.0002163`$ and $`0.886`$ in the core. At $`N=198`$ these are $`2.27\cdot10^{-7}`$ and $`0.976`$. All first visits below start at kick 1. As a control I also sample the classical cube with half-width $`10^{-4}`$ in all four coordinates. Through 262144 kicks all 4096 trajectories at $`k=.28`$ have visited $`E`$, while at $`k=.29`$ none of the 4096 have. The small-cube transport time can be much longer than that of a finite-width quantum-scale ensemble.

## 2. Two different observables

With $`P_E`$ the position projector and $`Q_E=I-P_E`$, define

```math
Q_{l,r}=\frac1{r-l}\sum_{t=l+1}^r\|P_E U^t\psi_0\|^2,\quad
 C_{l,r}=\mathbb E\frac1{r-l}\sum_{t=l+1}^r{\bf1}_E(F^t Z),\quad
 R=Q_{l,r}/C_{l,r}.
```

These are late occupations. In a second experiment a perfect detector acts after every kick. Its cumulative detection probability is

```math
H_q(r)=1-\|(Q_E U)^r\psi_0\|^2,\qquad
 H_c(r)=\Pr\{F^t Z\in E\text{ for some }1\le t\le r\}.
```

The quantum formula follows by iterating the unnormalized surviving amplitude. Its successive losses add to the detection probability. Summing the closed occupations would count returns, and projection changes the state. There is no unique unmeasured quantum trajectory with an ordinary joint probability of all visits.

### Short time

There is a controlled interval of true quantum spreading. For any fixed $`\epsilon\in(0,1/4)`$, any $`t\to\infty`$ with $`t\le(1/4-\epsilon)\log N/\log\rho`$, and multiplier modulus $`\rho>1`$, both position laws leave any fixed multiple of their initial width, yet their escape probabilities to the fixed $`E`$ tend to zero. The comparison is to the same expanding Gaussian on scale $`s\rho^t`$. The [proof](early.md) uses the exact free-step intertwining under periodization and a quartic phase error with accumulated norm $`O(\rho^{4t}/N)`$. Thus a long-lived concentrated component does not imply absence of initial instability.

### Late windows

Here is a selection from the [full grid](tables/comparison.csv). Time averages use $`l=16384`$, $`r=32768`$, with 16384 independent classical starts per grid. Both experiments use every kick. The last column pair gives cumulative probabilities through $`r`$.

| $`k`$ | $`N`$ | $`C`$ | $`Q`$ | $`R`$ | $`H_c`$ | $`H_q`$ |
|---:|---:|---:|---:|---:|---:|---:|
| .28 | 70 | .152154 | .069776 | .459 | .968262 | 1.000000 |
| .28 | 98 | .147281 | .070949 | .482 | .950439 | .999968 |
| .28 | 126 | .142547 | .025113 | .176 | .926880 | .999998 |
| .28 | 198 | .134473 | .097706 | .727 | .881775 | .999979 |
| .28 | 250 | .128803 | .108898 | .845 | .848389 | .999923 |
| .28 | 350 | .122848 | .027531 | .224 | .810181 | .999978 |
| .29 | 70 | .147936 | .031182 | .211 | .947571 | 1.000000 |
| .29 | 98 | .140257 | .094513 | .674 | .915527 | .999958 |
| .29 | 126 | .133582 | .021132 | .158 | .878174 | .999996 |
| .29 | 198 | .116796 | .017493 | .150 | .777344 | .999943 |
| .29 | 250 | .108577 | .072202 | .665 | .723694 | .999341 |
| .29 | 350 | .090279 | .037206 | .412 | .604187 | .999926 |

Values printed as one here are rounded. Across all 18 sizes for each strength, the upper endpoint for $`R`$ falls below one in all 18 cases for $`.28`$ and 15 cases for $`.29`$. For $`.29,N=630`$ the ordering actually **reverses** ($`R=1.333`$, interval $`[1.1348,1.5831]`$ rounded outwards). At 882 and 1250 the intervals include one. At $`N=1250`$ the two strengths give $`(Q,C)=(.073031,.126977)`$ and $`(.030863,.028015)`$ respectively. Thus suppression is common but not universal. The cumulative quantum detection exceeds the upper classical first-visit endpoint at all 36 points, even at $`.29,N=1250`$, where the two point estimates are only .42990 and .19342.

Comparing adjacent windows also matters. In the [extended experiment](tables/pair.csv) at $`k=.29`$ with fresh classical starts, when the upper endpoint doubles from 32768 to 65536, 131072 and 262144, the $`N=198`$ quantum sequence is $`.01749,.01764,.01757,.01763`$. Its classical counterpart is $`.11820,.12577,.13913,.15605`$. At $`N=98`$ the corresponding final pair is $`.09507`$ versus $`.18304`$. So a flat quantum signal alone would be poor justification for replacing $`R`$ by its infinite-time limit.

The [eight grid offsets](tables/twist.csv) change the main closed occupations by less than .00018 in absolute value at the four control sizes $`70,126,250,350`$ and both strengths. In the [24 width and displacement controls](tables/packet.csv) all point ratios are below one, from .225 to .872 after rounding, and 23 upper endpoints are below one. At the four control sizes the last windows ending at 262144 still give ratios between .119 and .637. These checks address grid, preparation and observation time separately.

## 3. Is the whole packet spreading?

A small reading at one detector could simply mean transport to a different region. For this reason I measured in addition the circular spread

```math
D_4(t)=\frac14\sum_{\xi=x,y,p_1,p_2}\langle\sin^2(\pi \xi)\rangle_t,
 \qquad D_p(t)=\langle\sin^2(\pi p_2)\rangle_t.
```

Both vanish at the fixed point and have uniform value $`1/2`$. The quantum expectations are sums of single-coordinate expectations taken in position and Fourier space. There is no simultaneous sharp measurement of $`q,p`$ in this definition.

For each of the six cases below I used **every** time step and fresh ensembles of 32768 classical points. The columns are block averages over the same late window. The labels C and Q distinguish classical and quantum values.

| $`k`$ | $`N`$ | $`D_4`$ C | $`D_4`$ Q | $`D_p`$ C | $`D_p`$ Q |
|---:|---:|---:|---:|---:|---:|
| .28 | 98 | .27451 | .14598 | .19181 | .07345 |
| .28 | 126 | .26728 | .09081 | .18572 | .03352 |
| .28 | 198 | .25189 | .18089 | .17413 | .09286 |
| .29 | 98 | .26466 | .19830 | .18593 | .11356 |
| .29 | 126 | .25310 | .08823 | .17678 | .03072 |
| .29 | 198 | .22237 | .09887 | .15386 | .02774 |

All twelve gaps are positive after simultaneous sampling allowances. The smallest remaining gap exceeds .054. In particular at $`.29,198`$ the initial $`D_4`$ values are .0140 and .0140, the first 64-step means are .0474 and .0756, and the 257–1024 means are .1838 and .1005. The quantum mean then stays between .0988 and .0992 in each of the four remaining blocks, while the classical mean continues to increase. The initial quantum expansion can even be faster. Later the relative arrest is visible in the bulk as well as the wings.

The conclusion survives Husimi resolution. In one degree of freedom let $`g`$ be the normalized sampled periodization of $`\exp(-\pi j^2/N)`$ in grid units. The translates and phase shifts of $`g`$, with projector weights $`1/N`$, form a covariant phase-space measurement. Summing the shifts uses Fourier orthogonality and gives the position marginal convolved with $`|g|^2`$. Similarly the momentum marginal is convolved with $`|\mathcal F g|^2=|g|^2`$ by Poisson summation in unitary normalization. Use the product measurement in two degrees. The first circular moments therefore have common attenuation $`\gamma=\sum_j |g_j|^2\cos(2\pi j/N)>0`$ (here .984 to .993). Either spread becomes $`(1-\gamma)/2+\gamma D`$. Applying the same marginal smoothing to the classical density preserves each ordering. [Spreading data](tables/spreading.csv) include these values.

## 4. Infinite time and persistent memory

Finite-dimensional closed evolution can recur. For a long-time probability I therefore use a Cesàro average. I obtained the following **validated means** for the exact centered packet on the centered grid. The columns are rounded, with the actual enclosing endpoints in [cert2.dat](cert2.dat). The final two columns give the largest initial probability on any one eigenmode.

| $`N`$ | mean .28 | mean .29 | largest weight .28 | largest weight .29 |
|---:|---:|---:|---:|---:|
| 42 | .052438 | .081654 | .65124 | .59766 |
| 54 | .047491 | .071122 | .61153 | .51573 |
| 70 | .068914 | .031202 | .44129 | .45547 |
| 90 | .062382 | .037191 | .40475 | .69345 |
| 98 | .070964 | .094906 | .59174 | .37415 |
| 126 | .0250905 | .0210963 | .77924 | .77871 |

The largest absolute discrepancy from the primary quantum time windows is below .000863. For example, for $`N=126,k=.29`$ the infinite mean lies in $`[.0210962708,.0210962731]`$. The most heavily occupied mode itself carries only about .007659 exterior mass, with initial weight above .77870. Trapping by a few modes can strongly affect the dynamics.

The [computer-assisted proof](spectrum.md) uses 160-bit balls for the transcendental inputs and an integer residual check for each eigenpair in the inversion-even sector. Disjoint disks account for the entire sector and prove simplicity there. Every eigenvector has positive exterior mass. As a result the survival contraction has spectral radius strictly below one. **Eventual monitored detection is certain** at every one of the twelve entries, for any even packet. No uniform-in-$`N`$ escape rate follows. This is also why an assertion of permanent isolation would go too far.

### Comparison to classical infinite-time occupation

The [classical argument](classical_limit.md) gives a rigorous inequality for the smooth map itself. A concave minorant bounds the product of the two invariant projections (initial density and detector), allowing a lower bound from *finite* orbit integrals. I estimate these integrals with packet-centered segments of up to $`2^{24}`$ steps and separate uniform starts. One implementation acts by an exactly reversible permutation of fine cells. I repeat it at a coarser precision and with direct floating trajectories. The [results](tables/limits.csv) put the 48-bit statistical lower endpoints above the quantum upper bounds in all twelve cases at the longest horizon. The smallest margin exceeds .02819, at $`k=.29,N=98`$ (lower endpoint .123101, quantum upper bound rounded up .094907). The sign is also positive in all twelve comparisons at $`2^{22}`$ with each of the three numerical implementations. This is evidence for suppression of the infinite mean. The inequality is exact, whereas the reported classical estimates depend on numerical segment evaluation. The sampling budget does not cover the difference between the fine reversible map and the smooth map.

### Independent return test

The [memory test](memory.md) compares normalized self-overlaps on a different basis. On the quantum side a single certified eigenmode weight gives a lower bound for the infinite-time return fidelity. On the classical side, projection onto invariant functions cannot increase the $`L^2`$ norm of a finite time average. This leads to an upper bound using random lags no larger than 2047. In this additional test each sampled observation is bounded with Arb for the **smooth** dynamics, including input discretization. At $`N=126`$ the classical upper bounds are .395913 and .571220 at the two strengths, versus quantum lower bounds .607216 and .606382, respectively. At $`N=42`$ the pairs are .222403 versus .424107 and .288104 versus .357191. The four comparisons have simultaneous coverage at least .999, assuming independent uniform input bits and correct execution. Thus even the infinite-time return test, which never refers to the exit, finds more memory of the initial state in the quantum evolution.

## 5. A matched intervention on coherence

To probe interference I selected $`N=126`$ after observing clean suppression. With probability $`\nu`$ after each kick add a random displacement by one momentum lattice site, with equal chances of either sign in either coordinate. With probability $`1-\nu`$ do nothing. Use the same displacement sequence in both experiments. In the quantum simulation the operation is a linear phase ramp in position. The channel averaged over a single fresh impulse multiplies position matrix elements by

```math
1-\nu+\tfrac{\nu}{2}[\cos(2\pi\Delta x)+\cos(2\pi\Delta y)].
```

For the tested probabilities this contracts every off-diagonal element strictly. Moreover the free kernel has constant modulus $`1/N`$ in two dimensions. Hence the only peripheral eigenoperators of the noisy channel including the unitary step are multiples of the identity. Indeed equality of Hilbert-Schmidt norms forces the unitary output to be diagonal. The eigenoperator is then diagonal too. But the new diagonal of a diagonal input is its spatial mean by flatness, proving the claim. Contractivity excludes Jordan growth on the unit circle. Thus the ensemble channel tends to the maximally mixed state for fixed $`N`$, whose exit weight is $`1/4`$.

The finite-time test subtracts the change in **classical** transport induced by the very same kicks. Write $`X=(Q_\nu-Q_0)-(C_\nu-C_0)`$ for the decrease in the signed deficit, using steps 4097 to 8192. Use 192 independent random schedules and 128 paired classical starts per schedule, reusing draws between strengths and noise levels. For this experiment $`C_0`$ uses these paired starts. All four tests were fixed before drawing these schedules.

| $`k`$ | $`\nu`$ | clean $`C_0`$ | clean $`Q_0`$ | perturbed $`C_\nu`$ | perturbed $`Q_\nu`$ | mean $`X`$ | SE |
|---:|---:|---:|---:|---:|---:|---:|---:|
| .28 | 1/256 | .134382 | .025131 | .191003 | .183223 | .101471 | .000564 |
| .28 | 1/16 | .134382 | .025131 | .239582 | .239578 | .109247 | .000487 |
| .29 | 1/256 | .126536 | .021142 | .188989 | .181543 | .097948 | .000534 |
| .29 | 1/16 | .126536 | .021142 | .239404 | .239126 | .105117 | .000535 |

Under $`\mathbb E X\le0`$, the product over schedules of $`1+.9X/(1+Q_0)`$ is nonnegative and has expectation at most one because $`X\ge-1-Q_0`$. All four log products exceed 15.89, above $`\log 400`$, giving family error at most .01 by Markov's inequality and a union bound under the sampling model. This supports coherence-sensitive confinement. The perturbation also alters the unitary spectrum and heats the classical ensemble. It cannot by itself single out diffusive dynamical localization over other coherent effects such as unusually large overlaps on special modes.

## 6. Flux scaling

[Stöber, Bäcker and Ketzmerick](https://arxiv.org/abs/2308.01162) use a late transmitted weight relative to a classical chaotic measure and a length from the central momentum intensity in a map with a known partial barrier. Here I keep the matched classical normalizer and test that prescription as a hypothesis. Average the quantum $`p_2`$ probabilities over the late window at stride eight and fit $`\log I(p_2)`$ against $`|p_2|`$ with an intercept on $`|p_2|\le.075`$. The negative reciprocal slope defines $`\lambda`$ in torus units. I repeat with .05, .10 and also use the participation width $`1/(N\sum I^2)`$. Widths can depend on the fitting interval and a central decay is insufficient to establish exponential tails. I report the fits, $`R^2`$ values and controls. In the worked pair the main lengths are .041174 and .018472 (fit $`R^2=.923,.898`$). Sampling every step gives .041168 and .018474.

The [derivation and direct classical flux calculation](flux.md) give three tests.

1. Even allowing the simultaneous classical sampling intervals, the $`.29`$ observations at $`N=98`$ and $`198`$ require effective fluxes differing by a factor of at least 31.38 under the proposed law. The lengths differ by only a factor of 2.23. With $`\Phi_{\rm eff}=\lambda\Phi_{\rm local}`$ the best possible maximum absolute error in $`R`$ is at least .2915 on this pair. The bound is .2637 even with independent choices in each length's fit range.
2. [The model comparison](tables/models.csv) also tests arbitrary nondecreasing effective flux as a function of the measured width. This allows a very nonuniform density inside a nested aperture. For $`N\ge90`$ the interval-robust lower bounds on maximum absolute ratio error with the .075 fit are .3143 and .1513, rounded down, for $`.28`$ and $`.29`$. With participation width they are .2625 and .1513. The witnesses for the .075 fit are respectively $`(98,1250)`$ and $`(630,250)`$. These bounds concern an ordered aperture family. They need no parametric fit to a flux profile.
3. For a direct, untuned geometrical test, define $`B_m`$ by avoiding $`E`$ for steps $`-m`$ through $`m`$. Measure the one-step Liouville outflux through the boundary of this set within the length strip. An inverse first-return identity permits a test of **every common integer depth**. On the same two grids the absolute error in at least one ratio is at least .0464 even if each strip width can range independently from .01 to .10.

These checks reject simple transfer of the scaling rule. A substantially different proposed barrier would require an independent geometrical identification and flux measurement. Fitting a new effective flux to each measured occupation has no predictive content.

## 7. Reliability and scope

For each classical occupation I treat one initial point and its entire orbit as one draw $`X\in[0,1]`$. If its mean is $`p`$, convexity gives $`\mathbb E e^{uX}\le 1-p+pe^u`$. The binary Chernoff argument then gives simultaneous two-sided intervals by keeping $`p`$ such that

```math
M\,D_{\rm KL}(\mathrm{Bern}(\bar X)\Vert\mathrm{Bern}(p))\le\log(2B/\alpha)
```

for $`M`$ independent draws and at most $`B`$ means. I use $`\alpha=.005`$ for each of the following families separately.

| Family | $`B`$ |
|---|---:|
| Classical detectors, initial conditions and first visits | 4096 |
| Inverse-map cumulative flux bins | 235496 |
| Full-step bulk spreads | 256 |
| Finite-segment lower bound for the infinite mean | 1024 |

A union bound gives joint coverage at least .99 for the primary classical and flux families, conditional on the sampling and numerical model. For a ratio I use the upper classical endpoint in the denominator for its lower bound and conversely. The large family allowances include post hoc comparisons. The memory and impulse tests have their own separate error budgets. No independence of successive time samples, or of different summaries of the same orbit, is assumed.

The [verification notes](reproduction.md) separate sampling error, numerical checks and validated claims. Repeating the classical calculation in extended precision with 4096 starts at sizes $`70,126,250,350,630`$ changes the estimated late occupation by at most .00184 and the cumulative hit fraction by at most .01014. The respective confidence intervals overlap. The largest change between the two latest adjacent time blocks in the full grid is .02704 or less for quantum and .00566 or less for classical occupation. Three **early** 64-step rows have an unbounded upper ratio endpoint after outward rounding. No late comparison depends on those rows. Direct dense chirp propagation, separate FFT orderings, exact map sign checks and the independent spectral validation provide checks on the quantum computations. Numerical agreement does not give a uniform long-orbit error guarantee.

In summary, the answer depends on the observable. The closed packet can retain substantial memory and spread much less than its classical counterpart. In the monitored system, repeated coherent leakage can lead to almost certain detection. These conclusions cover the specified preparations, cells and observation protocols. They give no infinite-volume localization theorem in the joint limits of $`k\uparrow.3`$, $`h\downarrow0`$ and time tending to infinity.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
