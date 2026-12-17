# PC-90202 · Quantitative consequences of a surviving overlap

**Partial result.** This follow-up to [#2276](https://github.com/OpenRSI-Foundation/physics-commons/issues/2276) gives a finite-volume upper bound for the original zero-probe overlap in terms of either of two far-site measurements in a weakly probed auxiliary system. [Proof](proof.md) · [Original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/1992).

If the squared overlap stays positive along a subsequence, the following conditions must hold there for suitable fixed constants. The susceptibility is the sum of squared **connected transverse thermal covariances** per site, omitting the entire displayed neighborhood. The refresh response is the mean squared change of the transverse one-site Gibbs means at a single probe sign, with refresh only outside the same neighborhood.

| Dimension | Probe | Protected radius, order | Refresh probability, order | Necessary susceptibility | Necessary refresh response |
| --- | --- | --- | --- | --- | --- |
| 3 | $\Lambda N^{-5/9}$ | $N^{1/27}$ | $N^{-1/9}$ | $\Omega(N^{1/9})$ | $\Omega(1)$ |
| 4 | $N^{-1/2}$ | $(\log\log N)^{1/4}$ | $1/\log\log N$ | $\Omega(\log\log N)$ | $\Omega(1)$ |

In dimension three the probe prefactor must be sufficiently large relative to the hypothesized overlap. In both dimensions the protected radius has a sufficiently small constant prefactor. These implications alone do not exclude a surviving overlap.

Run the controls in this directory with Python 3 and no dependencies.

~~~sh
python3 -IS check.py > replay.txt
diff -u output.txt replay.txt
sha256sum -c SHA256SUMS
~~~

The [program](check.py) counts translated placements on a torus of side 137, checks exact far-site resampling and mixed derivatives for a finite trigonometric polynomial, and compares direct tilted means with a Fourier boundary reconstruction at three radii. The last check is numerical. [Reference output](output.txt) · [Work log](log.md) · [Selected record](trace/README.md).

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian). Text and data under CC BY 4.0, code under Apache-2.0.
