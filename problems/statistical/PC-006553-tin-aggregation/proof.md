# PC-6553 · Tin coalescence in a row fails a two-dimensional orientation test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6553) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12094#issuecomment-8175695664) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/a71629de6da07f0ec2179e7a4c1b4d59d3a70573/problems/statistical/PC-006553-tin-aggregation)

Consider a strand of $N$ contiguous equal-area tin filaments in the film, with mobile transverse boundaries and pinned ends. One cycle is a fixed annealing interval. Each surviving internal boundary disappears independently with probability $1-p$, equivalent to a constant hazard per boundary. The area of the resulting cross section is the sum of the constituent areas. Sample **one aggregate per count**, pooling many strands. This is a one-dimensional limiting model for serial neighbours. A row is not established as the geometry of a deposited film. The two-dimensional countertests below directly challenge its applicability.

## Counts and cycles

With $m=N-1$, $q=p^i$, the surviving count is $n_i=1+\mathrm{Bin}(m,q)$. Thus
$$
 k_i=\frac{1+mq/p}{1+mq},\qquad
 \beta_i=(p^{-1}-1)\sqrt{mq/(1-q)} .
$$
For $q\ll1\ll mq$, the former tends to $1/p$ but the latter decreases by a factor asymptotic to $\sqrt p$ each cycle. The log count variance is asymptotic to $(1-q)/(mq)$, and that of the log ratio is $(1-p)/(mq)$ to leading order. For the latter subtract twice the covariance, using $\mathrm{Cov}(n_i,n_{i-1})=mq(1-q/p)$. The expansions follow by Taylor expansion about each mean on relative error below one half. On the lower complement a log error costs at most the log of the mean since counts are positive, and on the upper complement use $\log(1+x)\le x$ and binomial exponential tails. Thus no growing interval of cycles with fixed $p<1$ has both constant $\beta_i$ and constant per-step dispersion.

If a cycle instead has a shared random retention probability $P$ (a fluctuating anneal), the unconditional variance becomes
$$
 m\bar p^i+m(m-1)(E P^2)^i-m^2\bar p^{2i}
$$
for iid cycles. In the many-survivor limit for each fixed cycle the log-step variance now tends to $\mathrm{Var}(\log P)$ for $P$ bounded away from zero. Yet at large cycle index after this limit $\beta_i$ falls as $(\bar p^{-1}-1)[(E P^2/\bar p^2)^i-1]^{-1/2}$. The simulation includes equiprobable 0.4 and 0.6.

## Classical size law and an internal check

The count-pooled row size law is classical random chain fragmentation. See Montroll and Simha, J. Chem. Phys. 8, 721 (1940), and [Matsoukas, Eq. (12)](https://arxiv.org/pdf/2007.01178#page=3). The comparisons below use [Oudat et al., Fig. 4, Table I and Eq. (5)](https://arxiv.org/abs/1806.03515).

Conditional on $n$ fragments the surviving $n-1$ boundaries form a uniform subset. All positive compositions of $N$ into $n$ sizes are equiprobable. A uniformly chosen fragment exceeds $j$ with probability $\binom{N-j-1}{n-1}/\binom{N-1}{n-1}$ by subtracting $j$ from that fragment. Weight the binomial law by $n/E n$ for count pooling, then sum. This gives the result below independently of the run-start derivation. The increment here is the cycle-wise dispersion test, the random-environment distinction and comparison with an alternative dynamics and geometry.


Write $\ell$ for aggregate length in original filaments, $X=X_0\sqrt\ell$ for area-equivalent diameter. For integer $0\le j<N$,
$$
 \Pr(\ell>j)=\frac{[1+(N-j-1)q](1-q)^j}{1+(N-1)q}.
$$
There are $N-j$ possible run starts. The first is certain to start, the others require a surviving boundary, and all require $j$ following boundaries to have vanished. Divide expected counts by expected total aggregate count. The tail is zero for $j\ge N$. Differencing gives the full log-diameter dispersion with no fitted parameter.

If $q\to0$, $Nq\to\infty$, then $\sqrt q X/X_0$ has limiting tail $e^{-x^2}$ for $x>0$, so $\mathrm{Var}(\log X)\to\pi^2/24$ by the second log moment of a unit exponential. Log moments converge by the exponential upper tail and the lower-tail estimate $\Pr(q\ell\le y)\le y(1+1/(Nq))$ from the same formula.

In 96 independent rows of 8193 filaments at $p=1/2$, cycle 8, the predicted probability of area above 1024 filaments was 0.015970. Direct boundary kinetics gave 0.015987, versus 0.055878 for a lognormal matched to the exact log moments. At cycle 2 the corresponding values at 16 filaments were 0.010003, 0.009853 and 0.016595. These are internal implementation checks of the same law. Weighting runs by area instead would change the law.

## A competing coalescence rule in a film plane

Tile a periodic array with hexagonal grains. Their centers have six neighbours (triangular lattice). Equal grain area means diameter is proportional to the square root of area in grains. Test a single cycle with a common marginal probability 1/2 of opening any interface.

* Open each interface independently.
* Give each grain a fair binary orientation class. Eliminate all boundaries between like classes. On a triangle the three boundaries are now jointly dependent. This alternative is motivated by the reported role of similar orientation, with no claim that two equiprobable classes fit the actual texture.

The second rule does not use independent removal. Pool all connected components by count over 48 independent arrays of each size. Standard errors delete a whole array at a time. With $256^2$ grains this gives

|rule|mean largest area fraction|SD of log diameter|fraction with area >16|
|---|---:|---:|---:|
|1D row, infinite length|0|.28784|.00001526|
|2D independent|.97875 ± .00010|.22317 ± .00088|.000892 ± .000024|
|2D orientation|.3654 ± .0034|.5890 ± .0014|.07560 ± .00060|

The largest component is a single count even when it takes nearly all the area. At sizes 64 and 128 the independent rule already gives .979 and .979 by area. The orientation rule gives .421 and .392, indicating significant size dependence. Neither two-dimensional control reproduces the row prediction for both dispersion and tail. In particular an independent-interface explanation at this opening probability would have to explain why a system-sized connected domain fails to represent a single whisker.

## Comparison with the electroplated film fits

Oudat et al. report the electroplated whisker column WEP with scale 1.27 micrometres and dispersion parameter .38. I compare **shapes** on a common median scale. This uses reported fit summaries, not individual diameters or a refit to the raw bars. For transparency the ordinary lognormal sensitivity below uses .38 both as a log standard deviation and, separately, as a log variance. For Eq. (5), use their lower scale .05 micrometres and endpoints of the reported range of $\alpha$. With $y=\log(X/.05)$ normalize the log-density proportional to $\exp[-(y-b)^2/(4\alpha y)]$ on $y>0$. Choose $b$ separately by median matching to 1.27. Thus these are explicitly calibrated comparisons, not recovered WEP-specific fit parameters.

|model|log SD|tail at 1.5 medians|2 medians|2.5 medians|
|---|---:|---:|---:|---:|
|row many-survivor limit|.641|.2102|.0625|.01314|
|ordinary, log SD .38|.380|.1430|.0341|.00795|
|ordinary, log variance .38|.616|.2553|.1304|.06858|
|modified, $\alpha=.10$|.854|.3210|.2220|.16231|
|modified, $\alpha=.15$|1.076|.3537|.2681|.21305|

The row survival at median multiple $r$ is $2^{-r^2}$. Even in the sensitivity case with similar log dispersion the large-size tail is quite different. Eq. (5) has power-law survival asymptotically since the log-density exponent is $-y/(4\alpha)+O(1)$. Neither the histogram nor this comparison establishes an asymptotic tail from a finite sample. A physical model would also need a measured distribution of grain areas and a rule selecting which connected domains nucleate whiskers.


## Scope of the conclusion

The row law is a limiting model. Alternative planar kinetics and reported electroplated-film fit shapes challenge its applicability. These results do not identify the physical aggregation process or the experimental asymptotic tail.

[Sources and reproduction](README.md)
