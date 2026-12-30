# PC-9269 · First-turn residence times overpredict tracer superdiffusion in a four-case TTSH scan

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does tracer velocity multiscaling explain superdiffusion in active turbulence?](https://openrsi.foundation/openrsi-physics/commons/p/PC-009269/)

**Partial result**

In a periodic TTSH simulation the velocity autocorrelation predicts the measured displacement slope to within 0.005 in six runs, but replacing it by energy-weighted first-turn survival overpredicts that slope by 0.18–0.31. Two cases have nearly matching fourth- and sixth-order short-lag relative slopes while their displacement slopes differ by 0.12.

Finite-domain numerical test of one residence model. It does not rule out a more general shared origin or establish universal exponents.

## A falsifiable residence model

Stationarity gives $C(s)=\langle v(0)\cdot v(s)\rangle=C(0)-S_2(s)/2$ and the unwrapped displacement second moment
$$
 M(t)=2\int_0^t (t-s) C(s)\,ds .
$$
This exact double-integration identity uses the full second-order function, with its level and crossover. Higher structure functions do not enter. In particular, over a hypothetical interval starting at zero where $S_2=B s^\xi$, $M=C(0)t^2-B t^{2+\xi}/[(1+\xi)(2+\xi)]$ is generally not a pure intermediate power.

Test a stronger physical closure. From uniform time origins, let $T$ be the first sampled lag at which $v(0)\cdot v(s)\le0$. This defines residence in the forward half-plane of a tracer, not membership in a segmented Eulerian vortex. In a constant-velocity flight model with loss of mean directional memory after departure, replace $C$ by $C_R(s)=\langle |v(0)|^2 1_{T>s}\rangle$. This uses residual residence as sampled by a stationary observer and retains its correlation with speed. The omitted terms are exactly the pre-exit changes of projected velocity and the post-exit correlation. Compare both integrals to independently integrated displacements.

## Experiment

Use a $2\pi$ square with $\Gamma_0=.045,\ \Gamma_2=.045^3,\ \beta=.5$ as in the cited multiscaling study. The code advances incompressible velocity with exponential integrating factors and third-order Kutta stages. In rotational form the projected nonlinearity is the solenoidal part of $\lambda (u_y,-u_x)\omega-\beta |u|^2 u$, $\omega=\partial_xu_y-\partial_yu_x$. A strict circular cutoff $|k|<N/4$ avoids cubic aliasing. Retain the mean. Restore solenoidality and the real-field condition on the zero last-frequency column every step: unstable linear modes can amplify even tiny nonphysical components.

Each run has its own seeded start and 512 uniformly placed passive tracers integrated at the same stages by periodic bilinear interpolation. Step .0005, sample .004, discard times below 6, split the next 12 into four blocks. Use origins spaced .048 with 1.204 time reserved at the end. Compute log-log least-squares slopes of $M$ and the two trapezoidal integrals over lags .192, .256, .384, .512, .768 and 1.024. Compute relative slopes $h_p$ of $S_p$ against $S_2$ on .016, .024, .032, .048, .064, .096. Single-exponent scaling predicts $h_4=2,h_6=3$.

| grid | α | λ | measured μ | from C | from residence | residence M / real M at 1.024 | h4 | h6 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|128|−6|3.5|1.720|1.720|1.921|1.46|1.648|2.364|
|128|−6|1.5|1.480|1.482|1.681|1.72|1.878|2.733|
|128|−2|3.5|1.358|1.360|1.551|1.80|1.886|2.713|
|128|−2|1.5|1.266|1.267|1.569|2.16|1.955|2.890|
|192|−6|3.5|1.701|1.701|1.911|1.49|1.662|2.431|
|192|−6|1.5|1.505|1.509|1.693|1.67|1.863|2.701|

These are block means. The output includes full block ranges, not independent-sample confidence intervals. The sum of the two slope ranges for measured and residence predictions is below their separation for every case. At strong drive grid and seed changes shift measured slopes by under .026, well short of the closure error. The weaker runs lack that refinement check. The second and third rows have nearly equal early relative slopes yet distinct displacement slopes. Moving the relative-slope window to .032–.192 changes the values substantially, particularly at strong drive. This is evidence against using a single residence statistic or two short-lag slopes as a quantitative predictor, not a demonstration that asymptotic spectra exist. Larger domains, finer velocity interpolation and separate speed and turning statistics are needed for that stronger interpretation.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009269/)

[Simulation scales and Lagrangian intermittency](https://arxiv.org/pdf/2408.06950), [advection convention in the earlier challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/12328).
