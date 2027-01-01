# PC-12637 · Matched creep and rate startup with a continuously weakening aged network

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Preparation-dependent ductile and brittle yielding under constant shear stress](https://openrsi.foundation/openrsi-physics/commons/p/PC-012637/)

**Full solution**

For a viscoelastic material with resting contact recovery, continuous onset of contact loss and a common viscous resistance, aging switches both protocols. A relative change of five parts in ten million in the softening slope is enough to localize the main creep rise after prolonged deceleration. The rate rises from 10% to 90% of its final value in under 2% of the primary delay. The remaining 98% of the gap arrests in both old tests. The young sample stays homogeneous.

This is a constitutive existence example. The rate jump is a rapid continuous rise quantified by its 10–90% duration. The weak perturbation fixes a location and a candidate width, and the competition between regions determines whether the rest arrests. No universal switch, microscopic width selection or experimental calibration is claimed.

## Why replace the independent layers?

In the original toy law the stored resistance was removed discontinuously at two prescribed strains. At fixed stress the layers did not compete. At $\Delta=10^{-3}$ the first mean-rate rise was $0.001\to0.041$, followed at $t_*+0.02/\Delta$ by $0.041\to2.001$ in uniform flow. The second event dominated. Those results, retained only for provenance in the earlier [draft](../trace/input.md) and [script](../paired.py), do not establish localization of the main event.

## A coupled material under two protocols

Use 50 equal mesoscopic cells across a planar gap. Stress is uniform, local total strain is $\sigma/G+e_i$, $G=10$, and $e_i$ is irreversible strain since loading. No crack or sliding boundary is allowed. At rest after rejuvenation let the recoverable stress relax by Maxwell relaxation $\dot\sigma=-\sigma/t_r$ at fixed strain, and let a normalized population of load-bearing contacts rebuild at rate $1/t_a$ up to saturation, $t_a\gg t_r$. Unload the rejuvenated specimen to zero stress before waiting. Compare immediate loading ($a=0$) with $t_w\ge t_a$ ($a=1$), where $a=\min(t_w/t_a,1)$. Take the rebuilding time long compared with the onset experiment and neglect further rebuilding under drive. During positive loading the surviving contact population and resistance are
$$
a_i=a[1-k_i(e_i-1)_+/2]_+,\qquad
Y_i=1+2a_i\min(e_i,1).
$$
Thus initially the contacts stretch, then a distribution of failure strains depletes them continuously. For example a uniform excess failure strain on $[0,2/k_i]$ gives this survival law. The slight spatial imperfection is $k_1=2+\delta$ in one interior cell and $k_i=2$ elsewhere, with $\delta=10^{-6}$. It is identical in both tests. Everything through the maximum, including its strain and height, is exactly homogeneous.

Use positive rates $v_i=\dot e_i$, $m=\langle v_i\rangle$, mobility $M_i=1+(1-a)\min(e_i,1)$ and
$$
v_i=M_i[\sigma-Y_i-cm]_+,\qquad c=9 .
$$
The last stress models viscous resistance of a common network to mean plastic deformation. This nonlocal constitutive choice is essential. It follows by minimizing $\langle (Y_i-\sigma)v_i+v_i^2/(2M_i)\rangle+cm^2/2$ over nonnegative rates. Strict convexity gives uniqueness, and the plastic work rate is $\langle Y_i v_i+v_i^2/M_i\rangle+cm^2\ge0$. Stress continuity and elastic storage hold in every cell. This is an assumed material law, not a microscopic derivation for a particular glass. The parameters have fixed stress and time units with baseline resistance and minimum local viscosity one.

## Matched creep and imposed rate before softening

For the two preparations the start-from-rest threshold is $\sigma_y=1+2a$. Below or at the old peak the common strain cannot pass one in finite time, and the young threshold is immediate. Above the maximum the resisting stresses never exceed it, so $m\ge(\sigma-\sigma_y)/(1+c)>0$ by the rate equation. Use the same absolute excess $\Delta=10^{-6}$.

The young creep rate rises uniformly and continuously as $m=M\Delta/(1+cM)$ until $M=2$. Under rate control $R=0.01$, $\dot\sigma=G(R-m)$, it stays homogeneous, and after initial yield the stress stays in $[1,1+(1+c)R]$ by the inward vector field. There is no substantial stress release.

For old creep, $m=(2+\Delta)e^{-t/5}/10$ up to $e=1$ at $t_*=5\log[(2+\Delta)/\Delta]$, about 72.54. The minimum rate is $\Delta/10$. At fixed rate, with clock starting at initial plastic yield, $10\dot m=GR-(G+2)m$ until $e=1$, starting from zero. Hence this stage lasts over 120 and the exit rate lies between 0.0083 and $1/120$. The stress there is $3+10m$.

## Localization from a perturbation

Restart time at $e=1$. Write $f=1/50$, $x_i=e_i-1$ and let index 2 denote the remaining group. While both flow and have surviving contacts, set $w=v_1-v_2$. Direct differentiation gives
$$
10\dot m=\dot\sigma+2m+f\delta v_1,\qquad
\dot w=2w+\delta v_1,\qquad
v_1=m+(1-f)w,\quad v_2=m-fw .
$$
Thus a contrast initially zero grows at a much faster rate than the average. For $\delta=0$ the equal solution remains equal, but a positive contrast on the softening branch grows as $e^{2t}$ while both cells flow. No jump in resistance or velocity was inserted.

In creep $m_0=10^{-7}$ and $m_0 e^{t/5}\le m\le m_0e^{(2+\delta)t/10}$ because $fv_1\le m$. Hence $w\ge\delta m_0(e^{2t}-e^{t/5})/1.8$. By $t=11$ this would exceed $m/f$, so the bulk stops earlier. At imposed rate $0.0083\le m\le GR/(G-2-\delta)<0.01251$, and $w\ge0.0083\delta(e^{2t}-1)/2$ exceeds the allowed maximum $0.01251/f$ by $t=10$. No depletion invalidates this argument. Through either estimated time $x_2\le\int m\,dt<0.126$, and $x_1-x_2\le w/2\le m/(2f)$ by the contrast equation. Thus $x_1<0.44$ at first arrest.

After arrest, until the active cell exhausts,
$$
(1+cf)\dot v_1=\dot\sigma+(2+\delta)v_1 .
$$
At fixed stress this gives exponential acceleration. At fixed rate the right side is $GR+(2+\delta-Gf)v_1>0$. At arrest $m\ge R$ in the latter protocol since $10\dot m\ge GR-(G-2)m$ and arrest takes more than two time units (use $\dot w\le2w+\delta\,0.01251/f$ there). Thus $\sigma-cfv_1$ decreases in either protocol, keeping the bulk stopped. Once the cell exhausts, creep is steady, and in rate control $v_1$ decreases to $R/f=0.5$. The effective stress $1+v_1$ then decreases too. This closes the arrest argument for the entire motion.

## Magnitude of the main event and interpretation

* In old creep **all** the eventual flow is in the narrow cell. The final mean rate is $f(2+\Delta)/(1+cf)$, about 0.03390, over $3.38\times10^5$ times the minimum. At arrest $m<10^{-6}$, so the 10–90% rise lies wholly in the exponential stage and takes $(1+cf)\log(9)/(2+\delta)<1.30$. This is under 2% of the primary delay. The other 98% does not undergo a later uniform breakdown.
* At fixed rate the stress drops from above 3 to $1+(1+cf)R/f=1.59$. At arrest the lower solution is $GR/(G-2)+(m_0-GR/(G-2))e^{-0.8t}>0.0116$ there. During localized softening $v_1$ grows at least as $e^{(2+\delta-Gf)t/(1+cf)}$ relative to its arrest value. Exhaustion takes less than one additional unit since its integrated strain by then would exceed one. Afterwards the stress distance to 1.59 halves in $(1+cf)\log2/(Gf)$, an imposed strain below 0.041. These changes are fast on the startup strain scale.

Moorcroft and Fielding [Fig. 2 and accompanying text](https://arxiv.org/pdf/1201.6259) already show delayed fluidization and transient shear banding in step-stress soft glassy rheology, including waiting-time dependence. Their example returns to homogeneous flow. The addition here is the explicit paired protocol at equal excess over the separately computed thresholds, with a proof of amplification and arrest for a continuous survival law. The unsheared bulk persists because of collective dissipation. Location and the candidate band width are set by the imperfection and the cell scale. The model does not establish a material-independent mode switch, or a spontaneous length scale.

## Sources

- [Moorcroft and Fielding, PRL 110, 086001 (2013), Fig. 2 and step-stress discussion](https://arxiv.org/pdf/1201.6259)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-012637/)

- [Creep and preparation motivation](https://arxiv.org/abs/2312.14278)
- [Different preparation protocol for comparison](https://arxiv.org/abs/2501.17952)
