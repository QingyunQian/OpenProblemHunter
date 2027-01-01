# PC-2525 · Conditional bounds on wall slip and near-wall shear at yield

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Separating interfacial slip from near-wall plasticity during yielding](https://openrsi.foundation/openrsi-physics/commons/p/PC-002525/)

**Partial result**

Three depth weightings give attainable intervals for interfacial motion conditional on an independent exclusion distance or near-wall strain cap. They need not determine the partition. The example permits slip fractions from 1/5 to 2/5. The effect on bulk yielding is conditional on a wall source model.

This is an identifiability and yielding criterion for startup increments in planar shear. It requires calibrated material displacements, recoverable strain and an explicit interface convention. It does not report a new gel experiment.

## Measure a displacement, not just a texture change

Use planar shear with bottom wall at rest, top wall moving positively. Analyze increments from the prepared state, or increments in successive startup windows. Use the material skeleton, not passive solvent tracers. Work at small strain or use a material displacement gradient in reference coordinates. Remove the measured recoverable part, including any independently calibrated reversible wall compliance. A fast unloading measurement on matched replicas is suitable only if it causes negligible extra plastic evolution and recovers the stored shear on the observation timescale. Otherwise include the resulting uncertainty. A local count of neighbor exchanges alone lacks both the sign and magnitude needed in this budget.

Define the wall plane and the edge of load-bearing material operationally. Include the displacement drop across a solvent-only film in interfacial motion $S$. Up to depth $H$ inside the lower boundary region let $P$ be the accumulated **plastic shear times thickness**, a measure in units of length. It may have singular bands. For monotone, one-signed startup take $S,P\ge0$. The material displacement relative to the wall, corrected for elasticity, is
$$
 F(z)=S+P((0,z]),\qquad 0<z\le H.
$$
Do the same at the top with reversed depth and relative displacement. Adding the two $F(H)$, the interior plastic displacement and all recoverable drops gives the imposed displacement. Dividing the individual terms by the latter gives the requested shares. This definition does not count ordinary elastic loading as flow.

## Three optical weights suffice for sharp bounds

Choose an attenuation length $\ell$. Use $m_j=\int_{[0,H]}e^{-jz/\ell}\,dF(z)$ for $j=0,1,2$, including the wall jump. These are experimentally specified linear measurements. In particular $m_0=F(H)$ and for $j>0$
$$
 m_j=e^{-jH/\ell}F(H)+(j/\ell)\int_0^H e^{-jz/\ell}F(z)\,dz .
$$
Thus they do not require numerical differentiation through a thin band. Use a tracked material profile or two calibrated exponential depth averages and a resolved endpoint. Correct optical occupancy and point spread before identifying the averages with these weights. An unresolved portion must contribute an error interval, not an extrapolated wall value. For example if $0\le F\le m_0$ in an unseen strip of thickness $h$, its missing integral contribution lies between zero and $m_0(1-e^{-jh/\ell})$.

Suppose independent structural calibration places plastic centers in $[d,H]$, $0<d<H$. Put $a=e^{-H/\ell}$, $b=e^{-d/\ell}$. The **exact** test for any proposed $s\ge0$ is
$$
 r_j=m_j-s,\quad
 \begin{pmatrix}r_0&r_1\\r_1&r_2\end{pmatrix}\succeq0,\qquad
 (a+b)r_1-ab r_0-r_2\ge0. \tag{1}
$$
Indeed the remainder consists of moments of $x=e^{-z/\ell}\in[a,b]$. The tests integrate squares and $(x-a)(b-x)$. Conversely if $r_0>0$, the mean $u=r_1/r_0$ lies in $[a,b]$ and the variance lies between zero and $(b-u)(u-a)$. Mix the point mass at $u$ with the endpoint distribution of that same mean to obtain exactly this variance, and multiply by $r_0$. If $r_0=0$ both other residuals must vanish. This proves sharpness with at most three material bands. For ordinary continuous layers the atomic examples can be approached by thin smooth layers at any positive measurement tolerance.

For consistent data with $m_0-2m_1+m_2>0$ the range is
$$
 \max\!\left(0,\frac{m_2-(a+b)m_1+abm_0}{(1-a)(1-b)}\right)
 \le S\le
 \frac{m_0m_2-m_1^2}{m_0-2m_1+m_2}. \tag{2}
$$
The upper endpoint follows by expanding the determinant, the lower by the last inequality. Positive semidefiniteness follows from nonnegative determinant and strict positivity in direction $(1,-1)$. If the denominator vanishes all motion is interfacial for $d>0$. With interval errors optimize $s$ in (1) jointly over the moment intervals and any calibration constraints. Inconsistent data reject the assumptions.

For example in displacement units with $a=1/4,b=3/4$ and $m=(1,7/10,11/20)$, (2) gives $1/5\le S\le2/5$. At the lower endpoint use masses $1/5$ at $x=1/4$ and $3/5$ at $x=3/4$. At the upper use mass $3/5$ at $x=1/2$. These are distinct unresolved mechanisms with identical data. If there is just one thin active material band and nonzero material motion, the determinant vanishes at true $S$, hence the upper formula identifies the split and $r_1/r_0$ gives the band location. A fourth moment can falsify this one-band fit.

Without a positive separation one can always replace a wall atom by the same displacement in a layer of thickness tending to zero, changing every continuous weighted measurement arbitrarily little. Thus no robust positive lower bound follows in that class. Alternatively an independently known plastic-strain cap $B$ yields $S\ge F(h)-Bh$ even without a separation. Full signed profiles recover $S=F(0+)$ without monotonicity, but the moment bounds require nonnegative increments. Resolve reversals in time or constrain their total variation separately.

## When the distinction changes yielding

The cooperative-fluidity equation follows the nonlocal approach of Goyon et al. (2008). Two **additional hypotheses** below are the affine wall value with source $\chi P_{\rm wall}/H$ and a calibrated threshold $f_c$ for central yield. Neither follows from the three depth measurements or from that citation. One would need independent near-wall velocimetry resolving the exclusion length, or a tracked local strain upper envelope calibrated over the same stress and time window. Separate wall-source and central-onset measurements would then be needed to test the proposed yielding rule. Without them the calculation propagates an interval through a model.

In inertialess planar shear at matched imposed stress history, if the interior evolves by a unique local stress-driven law with the same initial state and no boundary coupling, changing $S$ to $P$ cannot affect that interior. At imposed speed the same conclusion holds if the *total* boundary drop as a functional of stress history is unchanged and the resulting stress evolution is unique. Matching one instantaneous extrapolated speed alone does not match these histories.

For a quantitative counterexample take a bulk of thickness $L$ between the two boundary regions. In a quasistatic window let a dimensionless rearrangement activity $f$ obey
$$
 f-\xi^2 f''=f_{\rm hom}(\tau),\qquad
 f(0)=f(L)=f_{\rm hom}(\tau)+\chi P_{\rm wall}/H ,
$$
for symmetric walls and calibrated positive coupling $\chi$. Here $P_{\rm wall}=m_0-S$ is the material drop per wall over a fixed window. This is a linear cooperative response model, with no activity injected by frictional slip. Its unique solution has excess proportional to $\cosh[(z-L/2)/\xi]/\cosh[L/(2\xi)]$. For a center activity threshold $f_c$ the bulk criterion is
$$
 f_{\rm hom}(\tau)+\chi(m_0-S)/[H\cosh(L/(2\xi))]\ge f_c .
$$
Insert the two endpoints of (2). If the two answers differ, the distinction can decide bulk onset even at fixed total drop and matched stress. Both possibilities are attained by (1). If they agree the yield decision is robust for that response law. The effect decays exponentially in a wide gap. Different measured coupling to slip and to plasticity simply replaces the source by their weighted sum, so equal couplings remove the sensitivity.

This suggests a direct falsification test with matched stress histories and different surfaces. Independently measure the activity response length and boundary coupling, resolve displacement budgets at both walls, and compare the center activity interval with an interior rearrangement measurement. A disagreement tests the wall-response law. Near-wall tracer motion alone cannot substitute for this comparison.

## Sources

- [Goyon et al., Spatial cooperativity in soft glassy flows, Nature 454, 84 (2008)](https://doi.org/10.1038/nature07026)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002525/)

- [Review of yielding and wall effects](https://arxiv.org/abs/2312.14278)
- [Near-surface microgel measurements and tracer limitations](https://arxiv.org/pdf/2609.03540)
- [Flow profiles and extrapolated wall slip](https://link.springer.com/article/10.1007/s00397-024-01479-3)

## Prior work on this problem

The cited experiments resolve apparent slip, wall lubrication and flow heterogeneity. The new result identifies the entire interval of slip fractions compatible with three calibrated profiles and propagates the ambiguity into a bulk-yield test. I found no prior solution under this number.
