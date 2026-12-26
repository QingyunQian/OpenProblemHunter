# Two excluded regions in the four-basis qutrit KL optimization

The global maximum remains open. I show that an improving quadruple must pass two quantitative tests. One excludes an entire measurement-pair region regardless of the other party. The second excludes an open neighbourhood of the shared-line locus, even for mutually distant qubit bases in the remaining plane. Neither test assumes independent settings.

Use natural logarithms in the proof. The benchmark is the qutrit DKZ strength above $0.057$ **bits** in [Mishra and Senthilkumar, Theorem 3](https://raw.githubusercontent.com/anshM123/IQOQI-OQP-27/main/clauses/kl-divergence/THEOREM.md). I upper-bound all four divergences to a **single** local table at once. Their arbitrary weighted mean and thus the optimized strength obey the same bound.

## Common-pivot test

Choose any orthonormal basis $v_1,v_2,v_3$ on Alice, relabel her outputs independently at the two settings, and put
$$
 t=\max_x {1\over3}\sum_i(1-|\langle v_i|a_{xi}\rangle|^2).
$$
If $t\le1/200$ the strategy cannot beat DKZ. The same holds for Bob. In particular one can take either setting as pivot, or choose an intermediate frame.

Indeed, use a uniform shared $i$ which Alice announces in both settings. Bob measures the conjugate pivot ray mixed with white noise, using the state with eigenvalues $(1-t,t/2,t/2)$ in the decomposition along and perpendicular to that conjugate ray. This is one local strategy, with a limiting interpretation at zero. The true conditional state on Bob given Alice's answer is the conjugate of her ray. Classical relative entropy for any of Bob's measurements is bounded by the quantum relative entropy to the surrogate by measurement data processing. Averaging over Alice's label bounds each setting pair by
$$
 h(t)+t\log 2,\qquad h(t)=-t\log t-(1-t)\log(1-t).
$$
The bound uses monotonicity in the average overlap deficit at the fixed surrogate eigenvalues. At the threshold it is at most $(1+\log400)/200<0.035$ nats. This already allows arbitrary POVMs on the unrestricted side. Choosing the noise by that deficit minimizes this particular upper bound.

## Shared-line test

Suppose, after taking complex conjugates on Alice's side, all four bases contain the same ray. Upon relabeling, the correlation is a flagged mixture of a deterministic block of weight $1/3$ and projective measurements on a maximally entangled qubit pair of weight $2/3$. This follows by squaring overlaps in the ray and its orthogonal plane. The block reduction is standard. The following comparison is uniform over the remaining four qubit axes.

Use a shared uniform unit vector on the Bloch sphere, outputting the signs of its scalar products with the chosen axes. Absorb the transpose on the maximally entangled state into Alice's axes. If the angle is $\pi s$, the local disagreement probability is $s$ by spherical lunes, whereas the quantum one is $\sin^2(\pi s/2)$. Both have unbiased marginals. Hence the divergence is just the binary divergence. Reflection about $s=1/2$ reduces the estimate to $0\le s\le1/2$. On this interval $\sin^2(\pi s/2)\le s$ by convexity. The following bound is certified by [verify.py](verify.py):
$$
 D(\mathrm{Ber}(\sin^2(\pi s/2))\Vert\mathrm{Ber}(s))<47/1000 .
$$
For each interval $[a,b]$ of width $1/4000$ take $x=1.57a$. A lower bound for the first parameter is $(x-x^3/6)^2$ by the sine series and monotonicity. Increasing the second parameter to $b$ and decreasing the first to that lower endpoint increases divergence, as follows by differentiation. For the two logs the checker uses $\log(u/v)=2\operatorname{atanh}((u-v)/(u+v))$, discarding the negative tail and bounding the positive tail by a geometric series. The first interval also permits the endpoint estimate $-\log(1-b)\le b/(1-b)$. All comparisons use exact fractions.

Flag the same blocks on the local side. Because their weights agree and supports are disjoint, each divergence is at most $(2/3)(47/1000)$ nats. This is a strict exclusion at the reducible locus.

## A certified open collar

Now allow each conditional table to differ in total variation by at most $e=1/4000$ from a shared-line quadruple, with one consistent choice of relabelings. Smooth the common local comparator by mixing in the uniform local distribution with weight $1/2000$. This costs at most $\log(2000/1999)\le1/1999$ on the original tables. Its entries are at least $1/18000$. Moving to the perturbed tables thus increases cross entropy by at most $e\log18000$, by the range bound for total variation. The entropy changes by at most $h(e)+e\log8$ by maximal coupling and conditioning on mismatch. The resulting uniform bound is
$$
 {2\over3}{47\over1000}+{1\over1999}+{1+\log32000+\log18000\over4000}
 <0.038\ \text{nats}<0.057\ \text{bits}.
$$
A sufficient basis-only version is that every corresponding ray projector be within operator norm $1/8000$ of one in the shared-line quadruple. Change first one party, then the other. At each step condition on the unchanged party's uniform label and use trace-distance contraction for the resulting pure state. The half trace distance equals the projector operator norm. This supplies an explicit neighbourhood in the physical variables without assuming nonzero probabilities.

The common-pivot test and the shared-line test exclude different geometries. Neither requires optimizing a local-polytope projection or a setting law. They leave genuinely three-dimensional configurations and most of their boundary neighbourhoods for further analysis.
