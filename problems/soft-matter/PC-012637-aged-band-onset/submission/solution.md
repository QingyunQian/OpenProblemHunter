# PC-12637 · A paired aging model with a shear-rate jump at matched excess creep stress

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Preparation-dependent ductile and brittle yielding under constant shear stress](https://openrsi.foundation/openrsi-physics/commons/p/PC-012637/)

**Full solution**

In a viscoelastic model with physical waiting after rejuvenation I obtain gradual homogeneous yielding in the young sample and an abrupt localized rate-startup stress drop in the aged one. At equal excess over the actual creep thresholds the same preparations switch from smooth uniform flow to decelerating creep followed by a 41-fold mean rate jump in a 2 percent layer. The jump contrast and delay can both grow without bound.

This answers the model option. The layer is selected by a small imperfection in exhaustion strain. The model predicts neither the spontaneous band width nor the behavior of a particular laboratory paste. The band under stress control eventually spreads.

## A constitutive example with one preparation knob

In a planar gap take two regions occupying fractions $f=0.02$ and $1-f$, with the same uniform stress $\sigma$ by force balance. The total strain in each is $\sigma/G+e_i$, with $G=10$ and $e_i$ the plastic strain since loading. Units of stress and time set the baseline flow threshold and viscosity to one. Only positive monotone loading is needed. The preparation is shear rejuvenation followed by rest time $t_w$. At rest let stored elastic strain relax as $\dot\epsilon_{\rm el}=-\epsilon_{\rm el}/t_r$ at fixed total strain, and let an aged fraction grow as $a=\min(t_w/t_a,1)$, $t_a\gg t_r$. Use a stress-free release before the hold. Both specimens start loading with zero elastic strain and $e_i=0$. Compare immediate loading and $t_w\ge t_a$. These are ordinary waits, with no manipulation of a glass ensemble.

Adopt the limit of negligible new aging during the loaded test. The load-bearing structure established at rest hardens, then exhausts at a local strain $d_i$, with $d_1=1,d_2=1.02$, fixed in both protocols. Its remaining fraction is $a_i=a\,1_{\{e_i<d_i\}}$. Specify
$$
Y_i=1+2a_i\min(e_i,1),\qquad
\dot e_i=[1+(1-a)\min(e_i,1)](\sigma-Y_i)_+ .
$$
Here the mobility reflects the initial preparation during this first loading, while the aged contribution to resistance is destroyed irreversibly at exhaustion. This ideal sharp strain softening is a constitutive assumption. It prescribes neither a stress drop nor a macroscopic jump time. Plastic work is nonnegative and the elastic energy stays continuous through exhaustion. No opening or slip at a wall is used.

## Constant stress

Apart from the initial elastic step the measured rate is $f\dot e_1+(1-f)\dot e_2$. The threshold, defined as the infimum applied stress for positive sustained flow from the specified preparation, is
$$
\sigma_y(a)=1+2a .
$$
For $a>0$ at or below the peak the common strain cannot pass the first exhaustion point. At equality it only approaches one asymptotically. Above the peak both layers pass it in finite time and maintain flow. For $a=0$ the result is immediate. This is a start-from-rest threshold, distinct from the dynamic threshold after breakdown.

Use $\sigma=1+2a+\Delta$, $\Delta>0$. When young the common strain satisfies $1+e=\exp(\Delta t)$ until $e=1$ and the rate then stays at $2\Delta$. The transient is spatially uniform and continuous. When old the common plastic rate until first exhaustion is
$$
(2+\Delta)e^{-2t},\qquad t_*=\tfrac12\log[(2+\Delta)/\Delta].
$$
At this time layer 1 loses resistance while layer 2 is on its plateau. The mean rate jumps from $\Delta$ to $\Delta+2f$. The narrow layer carries fraction $f(2+\Delta)/(\Delta+2f)$ of the plastic rate. Layer 2 stays slow for another $0.02/\Delta$, then joins the flow. With $\Delta=10^{-3}$ the jump factor is 41, the fast layer carries over 97 percent of the rate and the localized interval lasts 20 time units. As $\Delta$ decreases the primary delay diverges logarithmically and the band interval diverges inversely. The matched control removes the trivial effect of measuring closer to one sample's threshold.

## Fixed-rate startup under the same law

Impose $R=0.01$ and use
$$
\dot\sigma=G[R-f\dot e_1-(1-f)\dot e_2].
$$
Loading is elastic up to $\sigma=1$. In the young case both layers remain identical with no resistance loss. Once above one, $\sigma-1$ stays in $[0,R]$ by the inward vector field. Any elastic overshoot is therefore at most $R$ and there is no rate discontinuity.

For the aged sample before $e=1$ set $w=\sigma-1-2e$. From the start of plastic flow $w'=GR-(G+2)w$, $w(0)=0$ in the shifted clock. Thus the common strain reaches one in finite time, with stress $3+w$ where $0<w<GR/(G+2)=1/120$. Just after this crossing, as long as $\sigma\ge3$ and the bulk has not exhausted,
$$
\dot\sigma\le G(R-2f)=-0.3 .
$$
Reaching three takes at most $(1/120)/0.3<0.028$, during which the bulk gains at most $0.028/120<0.02$ strain. This proves the assumed ordering without extrapolating past a possible second breakdown. Thereafter the thick layer arrests and
$$
\sigma(t)=1+R/f+(3-1-R/f)e^{-Gf(t-t_3)}
$$
where $t_3$ is the downward crossing of three. The final stress is 1.5. Half this drop takes applied strain $R\log2/(Gf)<0.035$ after a plastic loading strain of one. The narrow layer carries all stationary deformation.

## Scope and falsifiable features

The preparation switch is a competition between age-dependent stored resistance and the unloading capacity of a small flowing layer. The inequality $R<2f$ and the explicit strain margin above control arrest. At fixed stress the bulk cannot unload, so it eventually catches up. Removing the imperfection makes the symmetric deterministic trajectory break down everywhere at once. This control distinguishes rate acceleration from localization. Varying excess stress tests both the delay and the duration, while varying rate tests whether the band can unload its surroundings. The result establishes possibility for the model permitted in the question.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-012637/)

- [Creep and preparation motivation](https://arxiv.org/abs/2312.14278)
- [Different preparation protocol for comparison](https://arxiv.org/abs/2501.17952)
