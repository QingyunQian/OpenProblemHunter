# A smooth-map test of persistent memory

This supplementary test asks a different question from a projected exit probability. How much of the initial state survives in the time-averaged return? The comparison is between two normalized self-overlaps. On the quantum side use

```math
M_q=\lim_{T\to\infty}\frac1T\sum_{t=0}^{T-1}
 |\langle\psi_0,U^t\psi_0\rangle|^2.
```

On the classical side use the same wrapped density $`\rho`$ as in the [main answer](proof.md),

```math
M_c=\lim_{T\to\infty}\frac1T\sum_{t=0}^{T-1}
 \frac{\int \rho(z)\rho(F^tz)\,d\mu(z)}{\int \rho^2\,d\mu}.
```

Both instantaneous scores are one at time zero. The Hilbert-Schmidt overlap of pure-state density operators gives the first score. The normalized $`L^2`$ overlap of phase densities gives its classical analog. The two expressions make separate definitions. In particular, they require no identification of a discrete Wigner function with a classical probability.

The following comparison is for the **continuous** classical map, with no grid permutation and no precision assumption on long individual chaotic trajectories. Randomized interval integration gives a sampling error probability. The statement is conditional on independent uniform input bits and correct software and arithmetic.

## Quantum lower bound

In the notation of [the spectral proof](spectrum.md), the mean is $`\sum_j w_j^2`$, hence at least $`w_*^2`$ for the largest spectral weight $`w_*`$. Even at an individual time, the triangle inequality bounds the fidelity below by $`(2w_*-1)_+^2`$. In particular at $`N=126`$ this is greater than .31 at both strengths. Thus the return need never go below a sizable floor, despite the absence of a dark state.

## Classical upper bound

Use the Koopman operator $`Vf=f\circ F`$ on the smooth torus map, $`P`$ its invariant projection and $`A_T=\sum_{t=0}^{T-1}V^t/T`$. Use $`g`$ for just the central copy of the covering Gaussian on the unit cube, as in [the occupation bound](classical_limit.md). By positivity of the other images and the Gaussian integral on the cover,

```math
\|\rho\|_2^2 \ge \int_{\mathbb R^4} g_{\rm cover}^2=N^2 .
```

By the mean ergodic theorem and $`P A_T=P`$,

```math
M_c^{1/2}=\frac{\|P\rho\|_2}{\|\rho\|_2}
 \le\frac{\|A_T g\|_2+\|\rho-g\|_2}{N}. \tag{1}
```


To bound the second term, the squared covering density divided by $`N^2`$ is itself Gaussian with half the original covariance. Its largest coordinate variance is at most $`4/(15N)`$, by substituting $`a,b`$ in the initial sampling rule. In fact the position variances are $`(a^2+b^2)/(16\pi N)`$ and the momentum variances are $`(a^{-2}+b^{-2}+.05^2(a^2+b^2))/(16\pi N)`$. Group translated cells in shells with maximum absolute integer shift $`j`$. There are $`64j^3+16j`$ such cells, and entering their union requires at least one absolute coordinate at least $`j-1/2`$. By the triangle inequality, Cauchy-Schwarz within each shell, and the one-dimensional Gaussian tail bound,

```math
\frac{\|\rho-g\|_2}{N}\le\sum_{j=1}^\infty
 \sqrt{8(64j^3+16j)}\,e^{-15N(j-1/2)^2/16}<.002
```

for $`N\ge42`$. The first term is below .0014 and successive ratios are below $`3e^{-78}`$.

Choose $`T=2048`$. Expand the squared norm of $`A_Tg`$. By invariance and symmetry of the real autocorrelation, for $`I,J`$ independent uniform integers in $`[0,T)`$ and $`Z`$ distributed as the covering Gaussian, independent of them,

```math
\frac{\|A_T g\|_2^2}{N^2}=4\,\mathbb E Y,\qquad
 Y={\bf1}_{Z\ {\rm in\ cube}}\,
 \frac{g(F^{|I-J|}Z)}{4N^2}\in[0,1].
```

For clarity, the lag probabilities are $`1/T`$ at zero and $`2(T-j)/T^2`$ at $`1\le j<T`$. The indicator is essential since $`g`$ retains just one copy. In contrast to a finite-time plateau assumption, (1) is an upper bound at **every** finite choice of $`T`$.

## Verified quadrature observations and confidence calculation

I chose the smallest and largest certified sizes and both $`k`$ values for this test. After a lower-precision pilot with shorter lags, I fixed $`T`$, the error budget and the sample size, then generated [a new set of public random draws](draws.bin) with `os.urandom`. The four cases share the same 8192 rows. There is no assumption of independence across cases.

Each row contains two little-endian 16-bit integers, reduced modulo 2048, and four independent 2560-bit prefixes specifying dyadic intervals in $`[0,1]`$. [memory.py](memory.py) encloses every completion of the prefixes, including the normal transform by Box–Muller. It iterates the smooth map on the covering space. Integer changes of representative would only change the lifted final point by an integer vector because the drift is an integer shear and the kick is periodic. It therefore suffices to reduce the final point. Use Arb with a precision depending on the lag. An ambiguity in the chart, a logarithm at zero, or an unresolved required value costs the maximal score one. Otherwise the upper endpoint is rounded up in units of $`10^{-10}`$ and capped at one. The [score files](return126-290.dat) store lag and upper score. Their full recomputation needs only the input draws and solver code.

Let $`Y_i^+`$ be those outward scores and $`\mu_0=\mathbb E Y`$. Then

```math
\mathbb E\prod_i(1+\mu_0-Y_i^+)\le1.
```

Indeed the terms are independent across rows, nonnegative and have expectations at most one. The product is increasing in the proposed mean. Find $`b`$ with $`\prod_i(1+b-Y_i^+)\ge4000`$. Even a data-chosen such $`b`$ can be below or equal to $`\mu_0`$ only on the event that the product at the true mean reaches 4000. Markov's inequality and a union bound over the four cases give simultaneous confidence at least .999. [memory_check.py](memory_check.py) uses a floating computation to propose $`b`$, then verifies the comparison by an **exact integer product**. It rounds $`2\sqrt b`$ upwards on a $`10^{-8}`$ grid. By (1) the resulting upper bound on $`M_c`$ is that rounded quantity plus .002, squared. The final strict comparison to the quantum lower bound uses integers.

Here are the results with the final bounds rounded outwards. All four comparisons are strict. No observation required the worst-case upper score of one.

| $`N`$ | $`k`$ | proposed $`b`$ | $`M_c`$ at most | $`M_q`$ at least |
|---:|---:|---:|---:|---:|
| 42 | .28 | .05513 | .222403 | .424107 |
| 42 | .29 | .07149 | .288104 | .357191 |
| 126 | .28 | .09835 | .395913 | .607216 |
| 126 | .29 | .14205 | .571220 | .606382 |

See [full precision comparisons](tables/memory.csv) and [reproduction instructions](reproduction.md). The gaps compare one-sided bounds on the long-time returns.

The comparison concerns normalized phase-space memory. A large overlap with the packet is distinct from survival under repeated measurements. The probabilistic certificate above also does not eliminate the separate long-time numerical uncertainties in the comparison of **exterior occupation**.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
