# PC-10223 · Rate-dependent gain for near-synchronous first spikes through passive dendrites

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10223) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12122#issuecomment-8175915466) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/23d629cbd5edeb2d762d78c507a7ab192a25b8df/problems/biophysics/PC-010223-passive-dendrite)

## Experiment and fixed marginal comparison

Use a brief input packet in $[0,w]$, $w=.01$ in the time units below, and observe through time 25. At rest all dynamic variables are zero. There are twelve afferents. For stimulus $x=\pm1$ each has conditional Poisson rate $(1+.12x+.7Z_i)/(12w)$ during the packet, zero thereafter. Use either independent fair signs or a common fair sign. Refresh the signs independently for each trial. This finite-correlation pulse protocol keeps each input law fixed. The variance of total count conditional on stimulus is $1+.12x+.49/12$ under independence and $1+.12x+.49$ under sharing. Sharing therefore hurts pooled input discrimination.

The soma fires at one, resets, and is absolutely refractory through the rest of the recording. Thus a count is Bernoulli. This short-trial design isolates first-spike conversion. For comparison instantaneous somatic jumps of size $1/6.5$ with somatic leak time at least one always need exactly seven arrivals, since $6/6.5<1$ and $7e^{-.01}/6.5>1$. The corresponding gain factor is 1.697. Below I also calibrate a passive reference by matching that same threshold count.

## The integration rule

Each input spike adds one to $P$. Until a somatic spike, dynamics are
$$
 \dot P=-P/t,\qquad \dot I=5(P-I)/t,
$$
$$
 \dot V_d=I-V_d/d+g(V_s-V_d),\qquad
 \dot V_s=-V_s/s+g(V_d-V_s).
$$
The positive times $t/5,t$ govern rise and decay. Unit capacitances, dendritic and somatic leak times $d,s$ and a reciprocal axial conductance $g$ specify current and voltage integration. The default current shape has the same peak when stretched and area $t$. A control injects $I/t$ instead to fix charge.

Let $h$ be the unit somatic impulse response. In Laplace variable $z$, with $a=1/d+g,\ b=1/s+g$, it is
$$
 \widetilde h(z)=\frac{(5/t)g}{(z+1/t)(z+5/t)[(z+a)(z+b)-g^2]} .
$$
All four rates are positive since $ab>g^2$. Thus $h$ is a positive multiple of a convolution of four one-sided decaying exponentials and is log-concave (convolution preserves log-concavity). It is analytic on positive times, vanishes at both ends and has a unique maximum at $z_*$ in the time domain. Write $H=h(z_*)$ and $B=\min(h(z_*-w/2),h(z_*+w/2))$. The rule for an integer $m$ is
$$
 (m-1)H<1\le mB,\qquad w<z_*<25-w .
$$
Then **every** arrangement of $m$ arrivals fires by $z_*+w/2$, because every response at that time is at least $B$. Fewer cannot fire at any point. The unreset trajectory suffices to decide the first crossing. For fixed charge divide $H,B$ by $t$. This criterion works for a finite-width packet and avoids time-stepping errors. It is sufficient, not exhaustive in the thin transition bands between integer regions.

## Converting threshold into discrimination

With $a=1$ for sharing and $a=12$ for independence, the success probability is
$$
 p_x^{(a)}=\sum_{j=0}^a\binom aj2^{-a}\Pr\{\mathrm{Pois}(1+.12x+.7(2j/a-1))\ge m\}.
$$
With every input rate multiplied by $u>0$, multiply the Poisson means by $u$ too. The discrimination is $D_a=(p_+^{(a)}-p_-^{(a)})/\sqrt{\sum_x p_x^{(a)}(1-p_x^{(a)})/2}$. Multiplying counts by a common rate factor cancels. The ratio $D_1/D_{12}$ is .700, .849, 1.077, 1.361 and 1.697 for orders 3 through 7 respectively. Both the probability law and the threshold reduction matter. An increase in firing probability is not the same statistic.

|$t,d,s,g$|$H$|$B$|order|gain|fixed-charge order|
|---|---:|---:|---:|---:|---:|
|1,1,1,3|.151971|.151969|7|1.697|7|
|1,1,3,3|.197004|.197002|6|1.361|6|
|1,3,3,1|.236104|.236103|5|1.077|5|
|1,3,3,3|.269995|.269993|4|.849|4|
|.6,3,3,3|.187537|.187536|6|1.361|4|
|1.6,3,3,3|.363646|.363645|3|.700|5|

In this near-synchronous regime every reported sign change comes from **response size** through the integer threshold count. The experiment cannot isolate kinetics at matched peak. With $d=s=3,g=3$, stretching a fixed-peak synaptic current moves the gain from positive to negative, while the charge-controlled comparison from $.6$ to $1.6$ goes the other way. The $t=1$ cases eliminate any difference between charge conventions.

There must also be a point of equality. For example continuously vary $g$ from one to three with $t=1,d=s=3$. Here the axial kernel is $(e^{-u/3}-e^{-(1/3+2g)u})/2$ at delay $u$, so the unit response is bounded above by $1/2$ by the unit charge. For fixed earlier arrival times and at least two distinct input times, the maximum response after the last input, whenever it is a new maximum, increases strictly as that input is shifted **earlier** toward the others. Indeed the last impulse has positive derivative there, since at its own peak all previous responses are strictly decreasing. More explicitly at any candidate interior maximizing time the sum of derivatives vanishes and the newest response is still rising, by unimodality. All peaks are inside the recording window along this path. For example the four factors have rates at least $1/3$, so the convolution can be written as $u^3$ times a positive mixture of exponentials of rate at least $1/3$ by scaling the time simplex. Thus $h'<0$ beyond time 9. The level-one maximum therefore has probability zero under continuous arrival times, by conditioning successively on the last arrival (a previous exact maximum has probability zero by induction). Equivalently each maximizing contact has nonzero derivative with respect to the final arrival time and is isolated as a level contact in that coordinate. Continuity of the probabilities and the opposite endpoint signs give a crossing.

## Limits and reproduction

The verifier brackets the impulse maximum using its derivative from the matrix exponential, tests both inequalities with margin $10^{-6}$ for both normalizations at 40 parameter combinations and evaluates the Poisson tails. Numerical checks are double precision. In this model the comparison is about passive dendrites, finite packets and a refractory first spike. It is not an inference about active sodium spikes or sustained firing. Absolute discrimination at high threshold can be low despite a large relative gain.

## Rate and instantaneous controls

At $t=1,d=s=3$, $g=1$ gives order 5 and $g=3$ gives order 4. Instantaneous jumps of size $1/4.5$ and $1/3.5$ at somatic leak time at least one give these same orders since $m e^{-.01}>m-.5$ for either $m$. The Bernoulli laws then agree for **every** rate. The input mean-count separation is proportional to $u$ and the excess variance from common signs grows as $u^2$, so input sharing remains detrimental.

|order|$u=.5$|$.75$|1|1.25|2|3|observed crossing|
|---:|---:|---:|---:|---:|---:|---:|---:|
|3|.818|.755|.700|.652|.553|.546|none|
|4|1.016|.928|.849|.777|.595|.433|.54447|
|5|1.285|1.177|1.077|.986|.751|.509|1.20978|
|6|1.608|1.481|1.361|1.250|.964|.666|1.89694|
|7|1.983|1.836|1.697|1.566|1.224|.867|2.59480|

Entries are shared/independent discrimination. I scanned 221 equally spaced multipliers from .25 through 3 and refined sign-changing brackets by Brent's method. At the sampled points below the first order-4 crossing both orders 4 and 5 improve. Between their crossings only order 5 improves. Above the order-5 crossing both deteriorate. Crossings are numerical, with no uniqueness claim between scan points. A sustained drive at comparable kinetic times and repeated reset could behave differently.


## Scope of the conclusion

First-spike discrimination only. This is a response-size effect in narrow packets. It does not separate temporal filtering at matched peak or predict repeated firing under sustained input.

[Sources and reproduction](README.md)
