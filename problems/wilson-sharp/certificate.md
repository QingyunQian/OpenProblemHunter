# A separate rational upper certificate

This calculation gives $J_*<1.0203726701839950670008$. It is independent of the [proposal's numerical witness](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/69ebd4dd758c175cccdfca1662ab0e73c9f5b938/wilson). The exact characterization and attainment proof in [proof.md](proof.md) do not need this calculation.

## Rational spline

[poly.json](poly.json) contains $m,d,S$ and a list $a_0,\ldots,a_{Rmd-1}$. Here $m=40,d=8,S=10^{17},R=18$. Append $a_{Rmd}=0$, use $a_{-j}=a_j$, and take the continuous function $v$ supported on $[-R,R]$ with values $a_j/S$ at $j/(md)$. On each cell $[l/m,(l+1)/m]$ it is the polynomial of degree at most $d$ interpolating all $d+1$ values. In $t=mf-l$ the cardinal basis for node $j/d$ is

$$
 \frac{(-1)^{d-j}}{d!}\binom dj\prod_{i=0,\ i\ne j}^d(dt-i).
$$

The design stage used a projected search starting from a Gaussian. Only the integers in the file enter the claim. The spline is a trial function in the form domain. The sphere projection below is used to enforce the constraints, and Section 2 of the proof identifies the form-domain minimum with the Schwartz minimum.

## Removing first-order loss in radial projection

Use the folded variables of the proof. Let $u$ correspond to $v$, $h=|u|^2$, and let $e_A,e_D$ be the squared pointwise lengths of the folded transforms of $fv$ and $v'$, respectively. Find an upper bound $\delta<1$ on $|h-1|$. Since $h(2-h)=1-(h-1)^2$, the two energies after normalization obey

$$
 E_i(u/|u|)\le\int e_i/h
 \le\frac{\int(2-h)e_i}{1-\delta^2},\quad i=A,D .
$$

In particular this only loses a quadratic term in the defect in replacing the reciprocal by a polynomial, in addition to dropping nonnegative radial derivative terms. The squared area is at most the product of these last two upper bounds times four.

For a real function $g$ among $v,fv,v'$, the squared folded norm has the finite expansion
$c_0^g(x)+2\sum_{j=1}^{R-1}c_j^g(x)\cos(2\pi j y)$,
where $c_j^g(x)=\sum_p g(x+p)g(x+p+2j)$. Consequently the integrand after integrating $(2-h)e_i$ over $y$ is

$$
 (2-c_0^v)c_0^g-2\sum_{j=1}^{R-1}c_j^v c_j^g
$$

with $g=fv$ or $v'$. In cell coordinates the samples are $v_l(t), (l+t)v_l(t)/m, m v_l'(t)$ at indices $l$ in one residue class modulo $m$. Derivatives at knots are interpreted from the chosen cell. Everything integrated over $t$ has degree at most $4d+2=34$ and the measure is $dt/m$.

## Two exact implementations

* [poly.py](poly.py) multiplies power polynomials and integrates their coefficients. To bound the defect on each cell, express the correlations in Bernstein form of degree $2d$. A power $t^i$ has Bernstein coefficients $\binom ji/\binom{2d}i$ for $j\ge i$ and zero otherwise, by the binomial identity. Bernstein basis functions are nonnegative and sum to one. Use the largest absolute coefficient for $c_0^v-1$ plus twice the corresponding bounds for the other correlations, then maximize over cells.
* [audit.py](audit.py) evaluates the cardinal functions and derivatives directly at $k/34$ for $0\le k\le34$ and solves exact quadrature moment equations through degree 34. To bound the norm defect, take the largest sum of absolute Fourier coefficients of the defect at these nodes over all cells. For each fixed $y$ the defect is a polynomial of degree at most 16 in $t$. On the scale $34t$ interpolate at the 17 nodes $0,1,2,3,5,8,11,14,17,20,23,26,29,31,32,33,34$. On each interval $[k/10,(k+1)/10]$ bound every absolute numerator factor in the Lagrange basis by its larger endpoint value, divide by the exact absolute denominator and sum the 17 bounds. The code checks that all 340 sums are below 100. Hence multiplying the sampled bound by 100 suffices.

Both checks use rational arithmetic, compare squared quantities and succeed without a numerical tolerance. No assumption about the accuracy of the search enters either verification.
