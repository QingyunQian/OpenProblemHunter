# Retention of the original paired signal on a one-dimensional pinned strand

Partial one-dimensional pinned-strand calculation. The erasure factors apply only to the paired original-state difference for shared drive, frozen geometry and a reset rate proportional to segment length.

## Revision and scope

### A surviving structural record

Let $R$ be the fraction of surviving anchors on $m$ independent gaps. Even when the paired write signal vanishes, $\widehat A=1-R$ has expectation $A$ and variance $A(1-A)/m$ across preparations. Indeed the survival indicators remain independent Bernoulli variables of parameter $1-A$. The chance of an absolute error exceeding $u$ is at most $2e^{-2mu^2}$ by Hoeffding. This readout is unaffected by the shared drive or resets specified below. Thus the model itself rules out interpreting loss of that paired signal as erasure of all amplitude information.

A segment rate $s\lambda$ follows only from independent equal-rate attempts and a single hit resetting the whole segment. Arrhenius temperature dependence would require a common activation barrier and attempt rate. A boundary-only rate $2\lambda$ would instead leave the size distribution of the surviving carriers unchanged. Multidimensional load paths and evolving anchors also need separate dynamics. No such geometry or barrier distribution is inferred from a measured material.

Qingyun Qian and Huai-Ming Yu

## A preparation and an observable

Consider a mesoscopic strand of a soft gel. There are many shear-transformation sites along a line. Between successive sites put independent anchors to the load-bearing frame with rupture strains uniform on [0,1]. On the conditioning excursion to amplitude A each weaker anchor fails. Sites between surviving anchors then move cooperatively. Take intact anchors to carry parallel frame stiffness k each, so unloading stiffness per original gap is $k(1-A)$ almost surely in the infinite line. Define yield by vanishing frame stiffness and unbounded cooperative slip, at $A=1$. The result below is from below yield. This is a one-dimensional loss-of-pinning model. At a finite length L there are typically only $L(1-A)$ anchors, cutting off the large lengths.

In the write stage let each resulting segment trap one independent local bistability with upper and lower thresholds $u,-v$, u and v independent uniform on [0,1]. Initial state is off. On a cycle from 0 through $+B,-B$ back to 0, set on if $B\ge u$ on ascent and set off if $B\ge v$ on descent. Thresholds, segment sizes and subsequent drive are mutually independent. Repeating B=A writes precisely $u\le A<v$ at zero strain. The cycle map is idempotent. We take a separation of time scales in which structure is conditioned during writing and surviving anchors are locked during retention and the first probe. In particular a larger probe can switch zones but does not change the domain map. This assumption can be tested by tracking boundaries.

A probe starts from zero, sweeping upward on a fresh copy. Count switched sites, attributing simultaneous neighboring switches to one event. Compare to a reference on the **same** domains, reset off after writing. The reference minus trained count per site for a probe reaching b is

$$R_0(b)=(1-A)\min(b,A),\qquad 0\le b\le1.$$

The left-minus-right slope at A is $1-A$. A positive-sweep readout thus has an amplitude kink even though a full training loop repeats perfectly. One may also see the kink in the trained count $b-R_0(b)$ alone.

## Two sources of fluctuations

Evolve both copies for n intervening cycles with the same independent amplitudes B, common to all segments on a line, continuous CDF F (also allow no drive). Once per cycle each site independently supplies Poisson reset attempts of mean $\lambda$. The first attempt anywhere in a segment resets that bistability in both copies. For activated noise one may use $\lambda=\lambda_0 P\exp(-E/k_BT)$ at period P. The paired protocol measures retention of the original write rather than subsequent rewriting. A reset coupled across copies is a device for measuring the expectation difference. For a domain of size s the probability of no reset is $z^s$, $z=\exp(-n\lambda)$.

A difference can persist only from $u\le A<v$. It survives an additional drive cycle exactly if $B<u$, since either threshold being visited makes the output independent of the earlier state. Thus the drive factor is $F(u)^n$. Conditioned on an actual common history it is instead the indicator that the largest amplitude was below u. An ensemble of independent drive histories is required for the CDF prediction.

For a set U of probe thresholds let $K_r(U)$ be the probability that a site and the site r gaps to its right belong to the **same** rearrangement carrying the write in U. This uses event membership, not raw covariance of two probe counts. A segment of size s has density $(1-A)^2 A^{s-1}$ per site and contains $(s-r)_+$ eligible starting positions. Consequently

$$K_r(U)=(1-A)\int_{U\cap[0,A]} F(u)^n\,du
\sum_{s>r}(s-r)(1-A)^2 A^{s-1} z^s
=(1-A)\int_{U\cap[0,A]} F(u)^n\,du\,\frac{(1-A)^2z(Az)^r}{(1-Az)^2}.$$

Taking $U=[0,b]$ and $r=0$ gives the surviving readout. Its cusp magnitude and spatial length are

$$J_n=(1-A)F(A)^n\frac{(1-A)^2z}{(1-Az)^2},\qquad
\xi_n^{-1}=-\log A+n\lambda.$$

The length is defined where the signal is nonzero. For pure drive noise attenuation is independent of segment size. A uniform drive on $[0,D]$ leaves the cusp intact when $D<A$, even though smaller thresholds may already be lost. For $D>A$ the cusp decays as $(A/D)^n$. Thermal resets select against long domains. Before erasure $\xi_0\sim(1-A)^{-1}$ while the kink vanishes. At small $n\lambda$ and $1-A$ the thermal fraction is asymptotic to $[(1-A)/(1-A+n\lambda)]^2$. Even weak site noise has a large effect near yield. If resets instead arrive once per whole segment at a length-independent rate the length is unchanged. This control isolates the microscopic assumption.

## Direct simulation

Sample every anchor on lines of 12,000 sites, close the last segment at the free end and apply three training loops. The exact expectation is for an infinite line. Use the bin $(A-.08,A]$ to avoid numerical differentiation and the adjacent right bin as a zero control. The simulation evolves the two Boolean states and counts both sites and within-event pairs. For the uniform drive the integral uses the primitive $D^{-n}\min(b,D)^{n+1}/(n+1)+(b-D)_+$, replaced by b for zero drive. Use 180 lines per condition at .60 and .85 and 1080 at .95. At .95 the rare bin needed additional sampling following a pilot. The test thresholds in code are numerical tolerances, not confidence bounds.

|A=.95|predicted site fraction|measured|predicted distance-5 ratio|measured|
|---|---:|---:|---:|---:|
|fresh|.004000|.004136|.7738|.7734|
|six cycles, thermal .012|.000692|.000657|.5398|.5336|
|six cycles, uniform drive to .97|.002753|.002741|.7738|.7729|
|both, drive to .83|.000692|.000683|.5398|.5382|

This comparison resolves the carrier length separately from the total count. A common random drive can correlate arbitrarily distant **different** events. Such correlations cannot be used by themselves as this carrier length. A real material with evolving boundaries, interacting domains or sliding yield at finite anchor density would require different segment and survival kernels.

## Sources

- [PC-2527](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2527)
- [Hysterons and glassy memory](https://doi.org/10.1126/sciadv.abg7133)
- [Gel correlations and cyclic shear](https://arxiv.org/abs/2312.14278), [microscopic yielding](https://arxiv.org/abs/2606.13484), [random drive in gels](https://arxiv.org/abs/2609.40010)
