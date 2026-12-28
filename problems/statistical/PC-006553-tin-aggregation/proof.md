# A boundary-survival law for tin filaments separates count dispersion from diameter dispersion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Consider a strand of $N$ contiguous equal-area tin filaments in the film, with mobile transverse boundaries and pinned ends. One cycle is a fixed annealing interval. Each surviving internal boundary disappears independently with probability $1-p$, equivalent to a constant hazard per boundary. The area of the resulting cross section is the sum of the constituent areas. Sample **one aggregate per count**, pooling many strands. This local model is appropriate for serially adjacent columnar filaments. It does not assume uniform pairing across the film.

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

## Size tail and kinetic test

Write $\ell$ for aggregate length in original filaments, $X=X_0\sqrt\ell$ for area-equivalent diameter. For integer $0\le j<N$,
$$
 \Pr(\ell>j)=\frac{[1+(N-j-1)q](1-q)^j}{1+(N-1)q}.
$$
There are $N-j$ possible run starts. The first is certain to start, the others require a surviving boundary, and all require $j$ following boundaries to have vanished. Divide expected counts by expected total aggregate count. The tail is zero for $j\ge N$. Differencing gives the full log-diameter dispersion with no fitted parameter.

If $q\to0$, $Nq\to\infty$, then $\sqrt q X/X_0$ has limiting tail $e^{-x^2}$ for $x>0$, so $\mathrm{Var}(\log X)\to\pi^2/24$ by the second log moment of a unit exponential. Log moments converge by the exponential upper tail and the lower-tail estimate $\Pr(q\ell\le y)\le y(1+1/(Nq))$ from the same formula.

In 96 independent rows of 8193 filaments at $p=1/2$, cycle 8, the predicted probability of area above 1024 filaments was 0.015970. Direct boundary kinetics gave 0.015987, versus 0.055878 for a lognormal matched to the exact log moments. At cycle 2 the corresponding values at 16 filaments were 0.010003, 0.009853 and 0.016595. These are kinetic tests. Weighting runs by area instead would change the law.
