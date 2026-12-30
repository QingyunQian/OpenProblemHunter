# PC-15421 · Conditional heat and tidal-action bounds for two lunar starts

**Partial result.** Model-conditional bounds only. The reviewed observations do not select either initial semimajor axis.

Prior studies supply disk decoupling, direct-impact alternatives, conditional fossil-figure distances and inclination evolution. The result quantifies the inverse-action degeneracy, resolution threshold, torque reaction on tilt and separated integrated heat predictions under explicitly varied parameters. I add an interval-resolution condition allowing separate model uncertainties.

## Bound and scope

Write $x=a/R$ with $R$ the mean Earth radius. For a fluid satellite assembled outside the conventional Roche limit, followed by monotone expansion,
\[
 2.9\lesssim x_0\le x_F ,
\]
where $x_F$ is the earliest independently established radius on the subsequent track. The lunar fossil figure is a possible record. In the low-eccentricity instantaneous-freezing calculations of [Downey et al., Fig. 6](https://arxiv.org/pdf/2209.00935) its model upper edge is about 16, and in their slow-recession branch about 12. **Neither conditional bound excludes 10**. They discuss substantially different figure inversions too. The record dates acquisition of strength, which need not coincide with birth.

Here I quantify how to distinguish the starts. A single time-stamped radial record allows a degeneracy in the tidal lag. The total mechanical energy lost before that record can instead be bounded independently of the lag. Inclination and accessibility of evection supply further constraints. The intervals below are conditional physical bounds, without assigning formation probabilities.

## Disk and intact-satellite alternatives

[The hot-disk calculation](https://arxiv.org/pdf/1607.02132) estimates magnetic decoupling near $10R$ for a vapor disk with aspect ratio near one half. It uses a characteristic ring angular momentum and describes cooled vapor as the raw material for assembly. What matters is angular momentum retained per unit satellite mass. In the test-particle limit with specific angular momentum $j$,
\[
 x_0(1-e_0^2)={j^2\over GMR}.
\]
For gas at $10R$ moving at fraction $\lambda$ of Keplerian speed, the circularization radius at fixed $j$ is $10\lambda^2 R$. The near-Roche alternative needs $\lambda=\sqrt{0.3}$ instead of unity. For example, radial force balance with pressure slope $q=-d\ln p/d\ln r$, $p/\rho=c_s^2$ and $h=c_s/v_K$ gives $\lambda^2=1-qh^2$. At $h=1/2$, slopes 2 and 2.8 give radii 5 and 3. This illustrates sensitivity to support. The pressure slope is not measured, and angular momentum can be redistributed by transport and winds. If ballistic release would give a disruptive pericenter, the dissipation and circularization must occur while material is still supported or before assembly. A ten-radius gas disk is insufficient evidence of a ten-radius satellite.

For an intact satellite the relevant survival coordinate is pericenter $x_0(1-e_0)$. Requiring fluid survival exterior to the Roche limit throughout gives $x_0\gtrsim2.9/(1-e_0)$. Transient passages and finite strength call for separate disruption tests. [Kegerreis et al.](https://arxiv.org/pdf/2210.01814) obtain an example with 0.69 lunar masses and nearly circular pericenter 7.1, demonstrating an intermediate possibility. If tides first circularize at nearly constant orbital angular momentum, the subsequent bound applies to $x_0(1-e_0^2)$. One cannot apply the monotone circular bound to all eccentric capture scenarios.

## A dated record and the exact tidal action

Use the weak-friction equilibrium tide raised on Earth. Take a circular prograde equatorial orbit for the radial calculation. Fix the masses, radius, Earth's inertia $C=cMR^2$ and total spin-plus-orbit angular momentum $L$ until the record. Neglect lunar spin, disk torque, solar leakage and changing figure energy in this baseline. Write $\mu=Mm/(M+m)$ and
\[
 H=\mu\sqrt{G(M+m)Rx},\qquad n=\sqrt{G(M+m)/(Rx)^3},\qquad
 \Omega=(L-H)/C,\qquad K=3Gm^2/R .
\]
The small-lag axial torque gives
\[
 H'(x)\dot x=K x^{-6} b(t)(\Omega-n),\qquad b=k_{2,E}\Delta t_E .
\]
Use SI values $G=6.67430\,10^{-11}$, $M=5.9722\,10^{24}$ kg, $m=7.342\,10^{22}$ kg and $R=6.371\,10^6$ m. Adopt nominal present-scale $L=3.45\,10^{34}$ kg m²/s, $c=0.331$, and sensitivity intervals $L/10^{34}=3.2$–$3.7$ in SI and $c=0.31$–$0.38$. These are test ranges. A high-angular-momentum impact followed by substantial leakage is a different branch. Nominal Earth days at 3 and 10 are 4.978 and 6.123 h versus orbital periods 7.260 and 44.184 h. Throughout the sensitivity box $\Omega/n$ is smallest at 2.9 for the lowest $L$ and highest $c$. Its derivative in $x$ has the sign of $3L/2-2H>0$ up to 16. Even this minimum is super-synchronous.

For a record after elapsed time $T$ at $X$,
\[
 \mathcal A(x_0,X)=\int_{x_0}^{X}{H'(x)x^6\over K(\Omega-n)}\,dx
 =\int_0^T b(t)\,dt .
\]
This action is strictly decreasing in the start radius. Given an independent interval for the right side, invert its endpoints in reverse order and intersect with the stable range. Without that information every allowed $x_0<X$ has a positive constant effective lag $\mathcal A/T$ in this equation. Apply any independent physical limits on lag, heating and other elements afterward. Any common subsequent radial evolution can be attached because $H$ and $\Omega$ at $X$ are identical. This proves radial non-identifiability even with a perfectly known later tidal history. Earlier heating histories need not be identical.

These nominal effective lags use a common illustrative age of 50 Myr, not an inferred lunar date. They scale as $50\,{\rm Myr}/T$. The verifier checks the quadrature by integrating the differential equation forward for each pair.

|$X$|$b$ from 3 (s)|$b$ from 10 (s)|Precision threshold|$i_F/i_0$ from 3|$i_F/i_0$ from 10|
|---:|---:|---:|---:|---:|---:|
|12|0.04496|0.03124|18.00%|0.626|0.970|
|13|0.07615|0.06243|9.90%|0.619|0.958|
|16|0.30316|0.28944|2.31%|0.603|0.935|

At 12 both lags fall within the weak-dissipation range discussed by Downey et al. This checks the required action without fitting their full thermal model. For fractional half-width $p$ on each required action the two intervals are disjoint exactly when
\[
 p<{\mathcal A(3,10)\over\mathcal A(3,X)+\mathcal A(10,X)}.
\]
This gives the precision column holding other inputs fixed. The contrast decreases at larger radii as most of the integral is accumulated near the outer endpoint.

## A lag-independent discriminator

The baseline mechanical energy is
\[
 E(x)=-{GMm\over 2Rx}+{(L-H)^2\over2C},\qquad E'(x)=(n-\Omega)H'(x).
\]
The integrated tidal heat released before $X$ is therefore
\[
 Q(x_0,X)=E(x_0)-E(X)=\int_{x_0}^{X}(\Omega-n)H'\,dx .
\]
It is strictly decreasing in the start radius and increasing in the endpoint. Thus a measured heat range supplies an invertible extra constraint. For **any common endpoint** beyond 10 in this super-synchronous branch, the extra heat from the near start is $Q(3,10)=1.13563\,10^{30}$ J nominally. This is equivalent to 1.41 W/m² spread over Earth for 50 Myr. It is neither the total surface heat flow nor a heat input to the Moon.

For a figure established anywhere in the illustrative interval $12\le X\le16$, permit the entire sensitivity box above. The integrand increases with $L$ and decreases with $c$. Thus extrema occur at opposite corners. The disjoint ranges in units of $10^{30}$ J are

|Start|Minimum heat|Maximum heat|
|---:|---:|---:|
|3|0.97784|2.31464|
|10|0.20049|0.89080|

The gap is $8.70\,10^{28}$ J. This separates the two specified starts on a continuous parameter range. Twelve is not a hard lower limit on freezing. An earlier freeze, appreciable mass transfer, changing $C$, eccentricity tides, work by a disk or solar torques require a new budget. In particular varying $C$ adds $-\Omega^2 dC/2$ to the mechanical energy differential at fixed spin angular momentum. That term must not be counted as tidal heat. [Thermal and atmospheric models](https://arxiv.org/pdf/2511.00952) illustrate why cooling duration alone does not measure integrated tidal power. The supplied record contains no separate calorimeter precise enough to use this gap as an exclusion.

## Inclination, resonances and geochemistry

For the tilt columns of the table retain a small mutual inclination $i$ between Earth spin and orbit unit vectors $s,l$. The circular orbit average gives the dissipative torque
\[
 {\bf T}=K b x^{-6}\{\Omega s/2+(\Omega\cos i/2-n)l\}.
\]
Indeed average the relative angular velocity projected perpendicular to the instantaneous radius, using $\langle\hat r\hat r\rangle=({\bf1}-ll^T)/2$. Differentiating $s\cdot l$ with $\dot{\bf H}={\bf T}$ and $\dot{\bf S}=-{\bf T}$ retains the reaction on Earth's spin. To linear order in inclination one obtains
\[
 {d\ln i\over dx}=-{H'\over\Omega-n}
 \left[{\Omega\over2H}-{\Omega/2-n\over L-H}\right].
\]
The lag cancels again. The close start retains about 0.645 times the inclination of the far start for the same small birth tilt and a common record. Conversely different birth tilts yield the same record. Today's ecliptic inclination cannot simply be inserted as $i_F$. The Laplace plane changes, and lunar obliquity tides, ocean freezing and late excitation matter. [Downey et al.](https://arxiv.org/pdf/2209.00935) show how an early excitation may be erased and a later one survive.

A securely recorded **early** resonance passage would be more selective. In the leading equatorial quadrupole approximation the apsidal rate is $3J_2 n/(2x^2)$ from the difference of circular and radial epicyclic frequencies in the potential $-GM[1+J_2(R/r)^2/2]/r$. Take $J_2=k_f\Omega^2R^3/(3GM)$ and equate the rate to the annual angular frequency for nominal evection. The rate decreases monotonically along the outward branch. With $k_f=0.94$ the root is 4.61. Varying $k_f$ from 0.8 to 1.1 and using the same $L,c$ box gives 3.90–5.22 by monotonicity. Thus 3 crosses this location while 10 skips it. A secure signature of this passage would bound the start from above at about 5.22 under those assumptions. Crossing need not give capture. Solar contributions, eccentricity and angular momentum loss alter the evolution, as emphasized by [Ward, Canup and Rufu](https://arxiv.org/abs/2005.00587). Neither the present inclination alone nor failure to detect a relic establishes passage or nonpassage.

[Madeira et al.](https://arxiv.org/pdf/2412.01361) model loss of Na and K from a molten satellite at 3–9 radii and several temperatures. This provides a possible record of proximity, but the prediction depends on exposure time, temperature and reaccretion. A demonstrated requirement that the **assembled** Moon occupy a close orbit during loss would upper-bound a monotone birth radius. A successful close model without ruling out inherited depletion or alternative loss conditions cannot furnish that requirement. Their sampled range itself stops short of 10.

**Conclusion.** An early-figure, outward fluid branch constrains formation to a few through roughly a dozen to sixteen Earth radii depending on the figure solution. Both candidate starts pass the basic orbital tests. The heat intervals, action precision and resonance location quantify independent discriminants. The evidence reviewed here does not select a unique initial semimajor axis independent of formation and tidal history.

## Resolution required of a further observation

Let the two admissible heat sets at fixed record radius be contained in $[a,b]$ and $[c,d]$, $b<c$. With absolute observational uncertainty $\epsilon$ and additional bounded modeling errors $\delta_1,\delta_2$, no measurement can support both if $2\epsilon+\delta_1+\delta_2<c-b$. This follows by intersecting the two dilated intervals. If the sets fill the intervals the strict threshold is sharp, since at equality the two expanded endpoints coincide. The comparison requires a common definition of cumulative heat and the same dated endpoint. A present-day flux cannot replace that integral. I have no observation meeting these conditions, so neither start is excluded.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015421/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14170#issuecomment-8210006648) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/2562f72e16a0c9bd8953ceced31416d08be4f192/problems/astrophysics/PC-015421-first-lunar-orbit) · [Sources and checks](README.md)
