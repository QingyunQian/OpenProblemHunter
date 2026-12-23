# Sharp single-phonon floor for two independently tunable inefficient settings

## Revised result

The increment over balanced HBT calibration is an explicit tight floor and finite-support attainment at zero for arbitrary independent miss probabilities 0 < a < b < 1. An off-balanced example gives 0.80. The readout and Gaussian ceiling are established results, and the experiment remains open.

### Prior bounds and the independent-settings case

[Zhang et al.](https://doi.org/10.1103/PhysRevA.80.043807) and [Fiurášek, Lachman and Filip, Eq. 1](https://arxiv.org/abs/2107.09380) use attenuation and no-click data. [Fiurášek, Eqs. 3 and 26](https://arxiv.org/abs/2503.17480v2) provides the tunable formulation and unit-efficiency comparison. [Sekatski et al., Sections 3.1.1, 3.2 and Appendix D](https://arxiv.org/abs/2112.11370v2) already obtain the balanced floor. On $b=(1+a)/2$ the formula below specializes to that result. In particular at $a=0,b=1/2$ the limit is $\max(0,4B-3A-1)$. The earlier 0.87 example is on this balanced line. Appendix D Eq. 70 also uses the asymmetric HBT event counts, subtracting the coincidence probability times the two-photon single-to-coincidence response ratio from the corresponding single-click probability and dividing by its one-photon response. One takes the stronger arm. That experiment can use a third independent statistic. We optimize only over the two supplied moments and do not claim to dominate a three-statistic bound. [Bemani et al., Eq. 9, Table 1 and Supplement III](https://doi.org/10.1038/s41534-025-01077-y) supply the optical readout and a 0.4779 benchmark. The exact Gaussian ceiling below is also in [Chabaud et al., Section III.2](https://doi.org/10.1103/PRXQuantum.2.020333).

Take $a=1/5,b=7/10$, hence $b\ne(1+a)/2$. With probabilities $(1,8,1)/10$ on $0,1,2$, the data are $A=33/125,B=709/1000$. Then $h=17/32,d=1/8$ and the witness gives $4/5$. The displayed population attains it. At the same settings a half mixture of 0 and 3 has $(A,B)=(63/125,1343/2000)$ and certifies a realizable zero minimum. These examples require no upper cutoff promise on the competing states.

## Two moments

Use a fixed herald before independent setting choice and a calibrated loss-only swap into an on/off detector. Write $0<a<b<1$ for the two total miss probabilities per phonon. Correct known independent dark probabilities by dividing the no-click rates by the corresponding no-dark probabilities. The resulting data are $A=\sum p_n a^n,B=\sum p_n b^n$ regardless of number coherences. Define $h=(1-b^2)/(1-a^2)$ and $d=b-1+h(1-a)>0$. Then

$$\min p_1=\max(0,(B-1+h(1-A))/d).$$

To prove this, plot $v_n=(a^n,b^n)$ on the strictly concave graph $y=x^{\log b/\log a}$. The chord from $v_0$ to $v_2$ has $v_1$ strictly above and every other point on or below its line. This proves necessity. When the score is positive, the data lie in the triangle of $v_0,v_1,v_2$ because the two consecutive chords through $v_1$ are supporting lines. Barycentric weights attain equality. Otherwise eliminate $v_1$ as follows. If its weight is positive, group all remaining points into their conditional mean. The segment from that mean to $v_1$ crosses the chord line within the chord itself by the same supporting inequalities. Replace that crossing by a mixture of $v_0,v_2$. The data are a mixture of the crossing and the conditional mean. This proof allows unbounded support and never assigns probability to infinite occupation.

## Simultaneous Gaussian test

A normalized pure one-mode Gaussian in Bargmann form has analytic function $C\exp(uz+vz^2/2)$, $|v|=r<1$. Gaussian integration against $e^{-|z|^2}d^2z/\pi$ gives

$$|C|^2=\sqrt{1-r^2}\exp[-(|u|^2+\Re(\bar v u^2))/(1-r^2)].$$

Thus $p_1=|Cu|^2\le\sqrt{1-r^2}(1+r)/e$ by optimizing $|u|^2$. The maximum at $r=1/2$ is $3\sqrt3/(4e)$. Mixed Gaussian states are random displacements of a pure Gaussian, as seen by scaling their covariance to determinant $\hbar^2/4$ and adding the remaining positive covariance as classical noise. Convexity extends the ceiling to all mixtures.

For $a=.2,b=.6$ and populations $(.08,.87,.05)$ the exact floor is .87. With simultaneous absolute errors .003 per corrected rate, use lower $B$ and upper $A$ to retain a floor above .83. Efficiency uncertainty requires the infimum over the calibrated $a,b$ region. For example one may prespecify .8 as an occupation threshold in addition to the Gaussian test. A herald protocol which also needs a minimum success probability must report that rate separately.

## Sources

[Physics Commons PC-14191](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14191) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/4836638b38cae1f5a3b3a03133e96dcbc83e678f/data/commons/p/709.json)

Background abstract — Levitodynamics: Levitation and control of microscopic objects in vacuum (https://arxiv.org/abs/2111.05215)

[[Challenge] PC-14191: Nonzero target population and quantum non-Gaussianity allow arbitrarily low Fock fidelity](https://github.com/OpenRSI-Foundation/physics-commons/issues/4724)
