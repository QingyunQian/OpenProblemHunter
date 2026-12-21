# Sharp single-phonon floor from two inefficient no-click settings without a cutoff

Certifying high target-state population and exclusion of every Gaussian mixture on the same herald ensemble.

Two calibrated nonunit-efficiency vacuum tests give an exact minimum possible single-phonon occupation for every feasible pair of noiseless rates. I combine this with a Gaussian ceiling and finite error margins. State preparation and experimental validation remain open.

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
