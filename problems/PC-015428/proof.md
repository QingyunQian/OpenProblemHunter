# A depth substitution test and its range of inference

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

The [output](trace/check.txt) includes sample counts, 10–90 percent disorder bootstrap intervals, times of minima and crossings. Use a seven-point moving average on the positive log grid to suppress late noise, the minimum through time 240 and linear interpolation of the crossing. Each entry is signed depth / crossing / crossing if $d$ alone is replaced by 0.1. The last number uses exactly the same $F$.

|L|return|IPR|spin|connected|
|---|---|---|---|---|
|6|.727 / 1.54 / 1.94|.280 / 1.45 / 2.12|2.40 / 1.66 / 4.23|−.403 / .68 / .89|
|8|.556 / 2.06 / 4.01|.091 / 2.78 / 2.75|.944 / 2.22 / 7.85|−1.03 / .55 / .99|
|10|.375 / 4.12 / 4.87|.018 / 8.30 / 5.33|.590 / 7.12 / 8.24|−1.40 / .49 / .98|
|12|.330 / 4.70 / 9.91|.008 / 19.84 / 9.08|.395 / 20.18 / 54.84|−1.86 / .44 / 1.01|

At 12 the spin dip is relatively deeper than return yet its crossing is much later. Even after equalizing depth their times differ by a factor above five for the mean curves. The IPR shift has opposite direction to that for return. Across 6 to 12 the connected crossing moves earlier despite a large growth of the absolute relative depth. Its minimum near time one can reflect local exchange rather than a late spectral hole. For that reason these minima are operational dips, not an identification of the entire deficit with level correlations. The signed definition is retained.

The late minimum is selected from noisy values, biasing depth upward, especially for small samples. The bootstrap recalculates that selection and is descriptive. In particular the dip time is much less stable than the return crossing. These systems do not yet reproduce the posited asymptotic ordering. They reject a common normalized transient with depth as its sole control on these sizes. An asymptotic attribution still needs a controlled decay envelope or larger-size separation of the spectral deficit from short-time dynamics, beyond the existing [hole measurements](https://arxiv.org/abs/2401.01401) and [partial-return tests](https://arxiv.org/abs/2505.05572).
