# Late connected dips and equal-depth crossings in 1,000 length-12 disorder samples

For the connected observable use a late reference minimum on 20 ≤ t ≤ 240 and keep the first passage on the entire trace. At that minimum the signed depth is −0.000468 at L = 12. The earlier minimum around time one is excluded from the depth. No fixed factor above five is supported.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9933#issuecomment-8115493646) identified the early dip and seed sensitivity and reported a 530-realization control near 12 and 39.

The question about [the reported size trends](https://doi.org/10.1103/PhysRevB.104.085117) has a normalization issue and a time-scale issue. I test the depth-only explanation in the specified spin chain. I cannot infer the large-size exponents from the accessible sizes.

## A necessary shape variable

For a curve $O$, mean $p\ne0$ and minimum $m<p$, put $F=(O-m)/|p|$, $d=(p-m)/|p|$. The crossing is precisely the first descent of $F$ to $d$. The question's signed depth is $\mathrm{sign}(p)d$. In particular a negative connected plateau makes even the direction of comparisons with positive plateaux problematic. Define $T(u)$ as the first passage of $F$ down to $u$. The log shift caused by changing only depth on a monotone smooth segment is
\[
 \log[T(d)/T(d_0)]=-\int_{\log d_0}^{\log d}
 \frac{dv}{s(T(e^v))},\qquad s(t)=-d\log F/d\log t .
\]
The direct first-passage prescription works through oscillations where the integral can miss jumps. If $d$ stays between positive constants and $s$ remains uniformly bounded below throughout this interval, changing depth cannot create an exponential separation. Conversely an exponentially small IPR depth delays rather than advances passage for the same shape. This test compares effective envelopes, without postulating a factorization of the spectral form factor. It does not change a Hamiltonian.

For example if $O-m\simeq A_L t^{-\nu}$ on the crossing scale then $\log T=(\log A_L-\log |p|-\log d)/\nu$. An exponentially small plateau and an order-one relative depth can give exponential time entirely through the absolute plateau and envelope. The formula is conditional on the tail reaching the crossing. A collapse of dip depths alone cannot test it.

## Exact plateau calculation

Use $Z_i=\pm1$, exchange flip $1/2$, diagonal exchange $Z_i Z_{i+1}/4$, field term $h_i Z_i/2$ with $W=0.5$. In each sample take the three product states nearest the sector trace energy. If $U$ is the real eigenvector matrix, $i$ the initial state and $V=U^{\circ2}$, let $w=V_{i,:}^t$, $f=Vw$. For configuration probabilities the time averages under nonresonant gaps are
\[
 \bar P=f,\quad
 \overline{P P^t}=ff^t+(U\operatorname{diag}(w)U^t)^{\circ2}
   - V\operatorname{diag}(w^2)V^t.
\]
The two phase pairings count the all-equal indices twice, explaining the subtraction. Continuous random fields are taken generic within the zero-magnetization sector. This yields return $f_i$, IPR from the trace, autocorrelation $Z_i\cdot(Z^tf)/L$ (here $Z_i$ denotes the entire initial spin row), and connected correlation by contracting the first moment with mean neighbor products and subtracting the averaged product of local expectations using the second moment. Subtracting the product of averaged magnetizations instead would change the plateau.

## Numerical test

The [updated output](revised.txt) reports 420, 300, 170 and 1000 disorder realizations and 500 paired bootstrap resamples. Three central product states are averaged within each realization before resampling. Use a centered seven-point moving average on the positive log grid with truncated ends, preserving zero time. For return, IPR and spin, use the dip after the initial decay through 240 (minimum of that smoothed trace). For the connected observable the early exchange minimum is distinct, so take the minimum only among smoothed samples in [20,240]. Use this late reference for $m$ even in computing the substituted first crossing. The earlier $F$ can then be negative, and the log identity only applies on strictly positive monotone segments. Each entry gives signed depth / first crossing / first crossing after replacing the magnitude by .1.

|L|return|IPR|spin|connected|
|---|---|---|---|---|
|6|.727 / 1.54 / 1.94|.280 / 1.45 / 2.12|2.40 / 1.66 / 4.23|−.01477 / .677 / .632|
|8|.539 / 2.05 / 4.03|.0893 / 2.78 / 2.74|.981 / 2.22 / 8.29|−.00547 / .554 / .519|
|10|.373 / 4.13 / 4.73|.0182 / 10.41 / 5.46|.546 / 7.02 / 7.81|−.00354 / .482 / .453|
|12|.306 / 6.69 / 12.39|.00626 / 22.26 / 9.11|.327 / 21.78 / 37.06|−.000468 / .439 / .413|

The late connected minima are at 28.28, 113.54, 95.01 and 162.16. Even at 6 the roughly 1.5% depth is much smaller than the early exchange dip. The estimate differs from the review’s below-1% estimate at that size. The late relative depth decreases as the early crossing moves earlier. Keeping an identical monotone transient while decreasing the threshold would instead move its crossing later. For the connected case the first passage belongs to the early transient, so changing the late reference alone does not explain that trend.

The length-12 equalized times have 10–90% bootstrap ranges 12.0–12.8 and 35.5–39.6. Their paired ratio range is 2.83–3.21, compatible in scale with the review’s larger rerun. The previous 52-realization headline is superseded. The IPR shifts in the opposite direction to return. These comparisons concern mean curves and the stipulated substitution only.

The late minimum is selected from noisy values, biasing depth upward, especially for small samples. The bootstrap recalculates that selection and is descriptive. In particular the dip time is much less stable than the return crossing. These systems do not yet reproduce the posited asymptotic ordering. They reject a common normalized transient with depth as its sole control on these sizes. An asymptotic attribution still needs a controlled decay envelope or larger-size separation of the spectral deficit from short-time dynamics, beyond the existing [hole measurements](https://arxiv.org/abs/2401.01401) and [partial-return tests](https://arxiv.org/abs/2505.05572).
