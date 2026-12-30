# PC-15917 · Spectrum-dependent attainment of a binned H1 information supremum

**Partial result.** The flat projection conclusion concerns maximizing sequences for the specified spectrum only. No experimental optimum, near-optimality exclusion or finite efficiency gap from the figure is claimed.

Brenner et al. measured projections and Bialek posed the optimization. I add the independent-sample counterexample suggested in review and a lagged-information diagnostic, and withdraw extrapolation to measured near-optimal shapes.

For the explicitly specified Gaussian stimuli and binned spike model below, **there is no maximizing response**, even among measurable functions. The supremum is 178.84 bits/s for the reference rates. All maximizing sequences become two-level in value, yet every fixed-resolution projection of their normalized rates tends to one. This is a statement about a limit in the constructed model. The distinction between values and resolved shape matters. A rapid alternation of high and low rates can approach the supremum while a single sharp threshold generally cannot.

## A model fixed independently of the test curves

Use bins of $\Delta=2$ ms, a binary output $Y_n$, independent draws given the full stimulus, and
$$
 \Pr(Y_n=1\mid s)=p(X_n),\qquad 0\le p\le b,\qquad E p=q,\qquad F=p/\Delta.
$$
Here $X_n$ comprises the two filtered values, and $F$ is the firing drive in spikes/s. There is no between-bin history kernel. Conditional variance is fixed at $p(1-p)$, with no fitted noise function. [Adaptation and Information Transmission in Fly Motion Detection](https://journals.physiology.org/doi/abs/10.1152/jn.00440.2007?doi=10.1152%2Fjn.00440.2007) uses the one-spike description for 2 ms H1 windows given the refractory period. Conditional independence across bins is the model assumption, which would miss refractoriness extending across a bin edge. Use the approximately 70 spikes/s in [Bialek, Sec. 3 and Fig. 19](https://arxiv.org/pdf/2401.15538), hence $q=0.14$. Take 300 spikes/s ($b=0.60$) as a representative attainable peak from the separate [natural motion experiments, Fig. 2](https://journals.physiology.org/doi/abs/10.1152/jn.00308.2005), where some peaks even exceed this value. This is a chosen operating limit, not a universal saturation value. We vary it from 250 to the bin ceiling of 500. None of the parameters is fitted to the shape tested below.

The lecture notes give 2 ms stimulus correlation time. The underlying [Neuron paper, p. 698, Figs. 5–6](https://www.princeton.edu/~wbialek/our_papers/brenner%2Bal_00a.pdf) says **10 ms** for the fast ensembles. Use both times $\tau$, defined here by the integral of the normalized correlation from zero to infinity. Take a centered stationary Gaussian velocity with
$$
 \mathrm{Cov}(s(t),s(0))=\sigma^2\sum_{j\ge1}2^{-j} e^{-a_j|t|},
 \quad d_j=1+\pi^{-j},\quad a_j=d_j\,\frac{\sum_{k\ge1}2^{-k}/d_k}{\tau}.
$$
This is an explicit narrow mixture of exponential correlations, realizable as a sum of independent Ornstein–Uhlenbeck processes. Take $\sigma=18,36,90,180$ deg/s. This specifies a Brenner-type ensemble, without claiming the exact laboratory spectrum. The small spread of decay rates is useful mathematically. It gives a nonattainment theorem, while the rate supremum below needs only a positive Gaussian innovation. The rates are rationally independent since a finite rational relation would give a polynomial relation for $\pi$.

Hold fixed any two linearly independent finite filters of the sampled stimulus. Thus the results apply to arbitrary finite tabulations of the measured filters and do not need their entries re-estimated. For numeric illustration take a 25-bin trailing mean and its backward difference divided by $\Delta$, with any common fixed latency. Multiplying by the inverse feature covariance square root gives standard bivariate Gaussian $X_n$ without changing the class of functions. The measured projections are always taken in the original feature directions, normalized by their own rms.

## Supremum for the entire train

Write $h$ for binary entropy in bits, and $\bar H$ for discrete entropy rate per bin. By stationarity and conditional independence,
$$
 \Delta\,{\cal I}=\bar H(Y)-E h(p(X))\ \le\ h(q)-(q/b)h(b).
$$
The same rate follows using input and output blocks of equal length since the finite filter prehistory affects only a bounded number of bins. The bound uses the entropy of a single output and the chord of the concave function $h$ between 0 and $b$. Equality requires iid outputs and $p\in\{0,b\}$ almost surely. For an optimizing sequence the two gaps separately vanish, so probability mass on every closed subinterval of $(0,b)$ tends to zero.

Let $Z_n$ be the normalized first feature. For integer $f$ use
$$
 p_f=b\,{\bf1}\{\{f Z_n\}<w_f\},
$$
where braces inside the inequality denote fractional part. Choose the unique $w_f$ giving mean $q$ using the continuous positive wrapped normal density. Conditional on the sampled velocity past before the newest sample entering $Z_n$, the feature is Gaussian with variance at least $v_0>0$. Indeed even revealing the component processes up to the previous sample leaves the latest independent innovations. For the rectangular mean one may take $v_0=(1-e^{-2\Delta\inf_j a_j})/\mathrm{Var}(\sum_{i=1}^{25}s_i/\sigma)$. For a delayed first filter choose a direction containing the most recent nonzero coefficient across the pair, or translate both filters and choose that feature. Then the earlier outputs use only past samples and independent randomization.

The wrapped density differs uniformly from one by at most $2r/(1-r)$ with $r=e^{-2\pi^2f^2v_0}$, by the normal characteristic function and the geometric series. Thus $w_f\to q/b$ and the conditional spike probability given any output past differs from $q$ by at most $4br/(1-r)$. For that bound $\delta\le1/2$ the entropy gap per bin is at most $h(\delta)\le\delta\log_2(e/\delta)$. The conditional entropy chord is exact. This proves the stated **rate** supremum despite temporal correlations. It also exhibits rescaled near-optimal maps for every variance.

## Why no fixed map attains it

We prove a property of this specific ensemble. No nonconstant square-integrable function $g(X_n)$ has zero covariance with itself at every sufficiently large integer lag.

Write $X_n=\sum_{l=0}^L c_l s_{n-l}/\sigma$ after whitening, with $c_l$ two-vectors spanning the plane. For $k>L$ the cross-covariance $R_k=E[X_0X_k^\top]$ has the form
$$
 R_k=\sum_j2^{-j}e^{-a_j k\Delta}u_j v_j^\top,\qquad
 u_j=\sum_l c_l e^{-a_j l\Delta},\quad v_j=\sum_l c_l e^{a_j l\Delta}.
$$
Center $g$. In the orthonormal Gaussian chaos expansion let $T_r$ denote its symmetric coefficient tensors, normalized so $\sum_{r\ge1}\|T_r\|^2=E g^2$. The lag covariance is
$$
 \sum_{r\ge1}\langle T_r,R_k^{\otimes r} T_r\rangle .
$$
For polynomials this follows by expanding the expectation of the product of the two Wick exponentials $\exp(t^\top X-|t|^2/2)$, which equals $\exp(t^\top R_k s)$ with $s$ the second generating variable. Extension follows by Gaussian polynomial density and Cauchy–Schwarz.

Choose $k_0>L$ so that the sum of norms of the rank-one terms of $R_{k_0}$ is less than one, possible since the rates are bounded above and away from zero. Expand all tensor products. Absolute summability at $k_0$ follows by bounding the contribution of order $r$ by $\|T_r\|^2$ times that norm sum to power $r$. At lags $k_0+n$ the result is thus the $n$th moment of a finite signed measure on $[0,1]$. Each ordered tuple contributes the coefficient at $k_0$ times a point mass at $\exp[-\Delta\sum a_j]$ with rates counted with multiplicity.

If the covariances vanish for all these lags, the measure is zero by polynomial approximation. For each $r,j$, rational independence isolates the atom with $r$ occurrences of $a_j$ from every other multiset. Its coefficient gives
$$
 T_r[u_j,\ldots,u_j]\,T_r[v_j,\ldots,v_j]=0.
$$
For nonzero $T_r$ the associated homogeneous polynomial on the plane vanishes on only finitely many directions. Each of $u_j,v_j$ lies on any given line for at most finitely many $j$, since evaluation by a nonzero linear functional gives a nonzero polynomial in $e^{\mp a_j\Delta}$ by spanning. This contradiction forces every $T_r$ to vanish. The property follows.

An iid output requires zero lag covariances of $p(X)$ by conditional independence. Hence $p=q$ almost everywhere, impossible for the two-level condition with $0<q<b$. This rules out an optimizer.

## A quantitative shape prediction even without attainment

Along any maximizing sequence $p_i$, $\bar H(Y_i)\to h(q)$. At every fixed positive lag the mutual information of the two output bits is bounded by this vanishing entropy gap. Hence their covariance tends to zero. From any subsequence extract a weak $L^2$ limit of $p_i$. For each sufficiently large lag, the lag conditional expectation operator is compact. Indeed it is block diagonal on the finite-dimensional Gaussian chaoses with block norms at most $\|R_k\|^r$, tending to zero since $\|R_k\|<1$. The lag covariance quadratic form therefore passes to the weak limit. By the property just proved this limit is the constant $q$. Thus the whole sequence converges weakly to $q$. In particular **on every fixed positive-probability bin** in either normalized projection, or in the full plane, the normalized average response tends to one. This statement applies to all optimizing sequences, including ones quite different from the stripes above.

### Comparison with data

I used Fig. 6b,d of the Neuron paper, also reproduced in the lecture notes. They show projections averaged over the other feature, not the full joint table. Agreement in the plane would require agreement on these projections. The four standard deviations share one plotting area. I bound the union of the plotted traces instead of assigning overlapping symbols to individual flies or treating connected lines as independent trials.

On the 1200 by 961 pixel second stencil of page 4, the normalized abscissa runs from approximately pixel 733 to 1151 for $[-3,3]$. The unit-rate rows and pixels per log decade are $(91,66.5)$ in panel b and $(689,166.5)$ in panel d. The following are extrema of all visible ink in interior vertical strips, expanded by two pixels vertically before converting. The optional PDF argument reproduces the measurements.

| Projection | Horizontal pixels | Approx. rms units | Nonbackground rows | Relative rate envelope | Optimizing limit |
|---|---:|---:|---:|---:|---:|
| velocity | 838–886 | −1.49 to −0.80 | 189–317 | 0.00037–0.0361 | 1 |
| velocity | 998–1046 | 0.80 to 1.49 | 56–77 | 1.515–3.601 | 1 |
| derivative | 804–853 | −1.98 to −1.28 | 693–733 | 0.529–0.973 | 1 |

Even allowing rounded envelopes of 0.04 and 1.5 on the two velocity bands gives over 37-fold contrast in the plotted responses, against unity in the optimizing limit. The derivative departure in the third strip is weaker at its upper edge and more sensitive to graphical error. These are display comparisons, not confidence intervals. Interpreting each plotted curve by interpolation over the indicated bands, *any* positive weighting within a band stays within its envelope. The discrepancy in the velocity direction suffices. For example the explicit stripes with 64 periods per rms unit give conditional means about 1.000 and 0.986 on the corresponding rounded negative and positive bands, for either correlation time. The contrast comparison refers only to the asymptotic limit in this model. It supplies no performance gap at a practical tolerance.

The result solves the optimization for the stated spike generation and stimulus class. It does not imply that the cell implements rapid stripes. Additional constraints such as a slope limit, stimulus noise before the nonlinearity, or physiological spike history could change both attainment and the answer. The no-attainment proof uses the spectrum above. We do not assume that the unspecified experimental covariance has precisely that decomposition, or infer raw two-dimensional data or joint sampling errors from the figure.


## Dependence on the input spectrum and a finite-gap diagnostic

The construction of §2 uses infinitely many distinct persistence rates. Remove that structure and take independent Gaussian samples at 2 ms, with features $s_n,s_{n-1}$. Threshold the first at its upper $q/b$ quantile and set the two levels to $0,b$. The output bits are independent by construction and equality holds in the entropy bound. The normalized velocity projection is the indicator of the upper region divided by $q/b$, far from flat. Thus neither nonattainment nor limiting flatness transfers to general experimental stimuli merely from the two filters, the rate limits or a nominal correlation time.

A diagnostic applicable to **any** such binned model uses the pair covariance $c_\ell$ of spikes at lag $\ell>0$. The information gap per bin is at least
$$
 I(Y_0;Y_\ell)+E[h(p)-p h(b)/b]
 \ \ge\ 8c_\ell^2/\ln 2+E[h(p)-p h(b)/b].
$$
The first inequality follows by conditioning the output entropy on one past bit. For the second, the four probabilities of the joint pair differ from their product values by $(c_\ell,-c_\ell,-c_\ell,c_\ell)$, so total variation is $2|c_\ell|$ and Pinsker gives the stated constant. This can exclude a proposed accuracy using measured lag statistics. The plotted projections alone provide neither this covariance nor the full conditional entropy. I make no inference about a 96%-efficient threshold, or about how close a response constrained by the experimental projections can come to the supremum. The experimental spectrum and full response map remain to be supplied.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015917/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14230#issuecomment-8210519978) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/20ab83d344796341961db44c921d22f465fabfec/problems/biophysics/PC-015917-h1-information-supremum) · [Sources and checks](README.md)
