# A fitted roll-off need not be a relaxation pole

For the **central fitted curve** of [PVLAS, Eq. (209)](https://arxiv.org/abs/2005.12913), on $1\le f\le200$ Hz, the following two statements hold together.

* A positive mixture of eight relaxations, with **no** corner between 8 and 24 Hz, approximates the amplitude spectral density to within 0.5% everywhere on this interval.
* Even allowing all positive relaxation rates, no positive mixture matches this fitted curve exactly. The relative power error must reach at least 0.798% at one of seven frequencies.

This distinction matters for identifiability. The fitted curve itself has structure incompatible with exact reversible overdamped relaxation, yet an extremely close alternative lacks its nominal pole. These are deterministic bounds on the fit, not a statistical rejection or refit of the raw data.

## Model and constructive upper certificate

Measure amplitude in $10^{-18}$ m per square root Hz and take $f$ numerically in Hz. The target **power** spectrum is
$$
S(f)={2.01^2\over f[1+(f/15)^2]}+{0.463^2\over\sqrt f}.
$$
For a stationary reversible overdamped model, the autocovariance of a centered real readout is a positive mixture of decaying exponentials: apply the spectral resolution of its self-adjoint dissipative generator to the readout. Away from DC the power is therefore a positive mixture of Lorentzians. Conversely the following finite spectrum can be realized by independent Ornstein–Uhlenbeck coordinates with rates $2\pi t_j$ and suitable positive variances:
$$
P(f)=\sum_j {w_j\over 1+(f/t_j)^2}.
$$

|$t_j$ in Hz|$w_j$|
|---:|---:|
|0.01059254|4762.33104001696|
|1.05925373|2.28341658742|
|1.12201845|2.82165373499|
|6.30957344|0.48936211147|
|6.68343918|0.39328890005|
|237.13737057|0.01095280423|
|251.18864315|0.00421528464|
|10000|0.00505699503|

The optional `search.py` solves a positive minimax linear program on sampled frequencies, varying the exclusion band. Reproduction of the certificate does not depend on that optimizer. Use the printed coefficients as exact decimals. On $f_i=(i/256)^2$, $256\le i\le3621$, every value is rational and `verify.py` checks $|P/S-1|\le0.0096$. The final knot lies slightly above 200 Hz. One trial cutoff of 0.0095 for this check was too tight: the largest knot error is 0.00951129.

For a sum of positive functions, the second derivative of its logarithm in $s=\log f$ is the weighted mean of component log curvatures plus the weighted variance of their log slopes. Each Lorentzian has slopes in $[-2,0]$ and curvature in $[-1,0]$. For $S$ the slopes are in $[-3,0]$ and the component curvatures are again in $[-1,0]$. Thus $|(\log(P/S))''|<6$. The log mesh width is at most $1/128$. Linear interpolation costs at most $6/(8\cdot128^2)<0.00005$ in log ratio. Applying this multiplicative margin to both knot extremes gives
$$
0.995<\sqrt{P/S}<1.005.
$$
This is a continuum guarantee, including the putative corner.

## Dual certificate for the full positive cone

Put $x=(f/15)^2$ and take square roots of the seven frequencies in Hz numerically as
$$
y=(1.414,1.772,2.555,3.739,5.404,7.650,9.487),\qquad x_j=y_j^4/225.
$$
Let $u=(148.41,0.1913,0.0067)$. Define
$$
c_j={\prod_k(x_j+u_k)^2\over\prod_{l\ne j}(x_l-x_j)}.
$$
Partial fractions give
$$
\sum_j{c_j\over t+x_j}={\prod_k(t-u_k)^2\over\prod_j(t+x_j)}\ge0\quad(t\ge0).
$$
Every positive Lorentzian mixture, written as a positive superposition of these resolvents with $t=(t_{\rm corner}/15)^2$, has $\sum c_jP(y_j^2)\ge0$. A nonnegative white background also satisfies this inequality by taking the large-$t$ limit after multiplication by $t$. In contrast, exact rational arithmetic gives
$$
-{\sum c_j S(y_j^2)\over\sum |c_j| S(y_j^2)}>0.00798 .
$$
A power approximation with uniformly smaller relative error would still have a negative weighted sum. Thus the obstruction is independent of how many rates are used or how broadly distributed they are. The corresponding amplitude lower bound exceeds 0.398% since $(1.00398)^2-1<0.00798$.

## What an experiment could resolve

The review assigns 3.5% uncertainty to the experimental data in the fit discussion. Sub-percent shape differences are small in comparison per measurement, but many independent bins could still resolve them. One should fit both spectra to the original bins using their covariance and the pass-dependent cavity transfer functions. The seven-frequency signed power contrast is a targeted null statistic, with variance $c^T\Sigma c$ for covariance $\Sigma$ of power estimates at those frequencies. A significant negative value would rule out the entire positive relaxation class under the stated response correction. It would not select a microscopic process uniquely.

The example does not identify a coating material that realizes these particular weights, place limits on rates outside the observation band, or prove an error in the experimental correction. Thermal noise with inertia, nonequilibrium driving or a separate measurement transfer function need not lie in this cone. What fails is the inference of a required 15 Hz relaxation from the fitted shape alone at half-percent amplitude tolerance.
