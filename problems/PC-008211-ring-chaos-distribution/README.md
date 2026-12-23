# PC-8211 | A convergent distribution formula at finite circumference

Take the allowed **flat** initial condition $`h_0=0`$ and the Itô Cole–Hopf convention $`h=-(\log Z)/a`$, $a=2\lambda$, where $`dZ=\tfrac12 Z_{xx}dt-aZ\,dW`$, $`Z_0=1`$. The convention matters for the deterministic height shift. The following is an exact answer by ordinary finite Gaussian integrals and a certified stopping test, valid for every $`t,a>0`$. It does not require a moment-determinate polymer distribution or a conjectural replica resummation.

Let $`p_u`$ be the unit-circle heat kernel with Fourier coefficients $`\exp(-2\pi^2 j^2u)`$. For $`0<s_1<\cdots<s_n<t`$ set $`s_{n+1}=t`$, $`y_{n+1}=x`$, and

$$
 G_n=\prod_{i=1}^n p_{s_{i+1}-s_i}(y_{i+1}-y_i).
$$

Use a dyadic rectangular grid of $`[0,t]\times\mathbb T`$ with both directions divided into $2^m$ cells. Give every cell $C$ an independent standard normal $`g_C`$. In the following polynomial use tuples of cells in strictly increasing **time bins**:

$$
 P_{N,m}(g)=1+\sum_{n=1}^N(-a)^n
 \sum_{C_1<\ldots<C_n} b_C\prod_i g_{C_i},
\quad
 b_C=\frac{\int_{\prod C_i}G_n\,d^ns\,d^ny}{\sqrt{\prod_i |C_i|}} .
$$

For $`u=e^{-ah_*}`$ the answer is

$$
 \Pr(h(x,t)\le h_*)=\lim_{N,m\to\infty}
 (2\pi)^{-4^m/2}\int_{P_{N,m}\ge u}\exp(-|g|^2/2)\,d^{4^m}g .
$$

The explicit order and cell errors below turn the limit into a distribution evaluation rule. Negative values of an approximating polynomial need no special treatment.

## A scalar error computation

Define $`k(v)=\sum_{j\in\mathbb Z} e^{-4\pi^2 j^2 v}`$ and

$$
 I_n=\int_{\sum v_i<t,\ v_i>0}\prod_i k(v_i)\,d^nv,\qquad
 B_t=\sqrt t+1/(2\sqrt\pi).
$$

One can use the mean square error bound

$$
 E=\sum_{n=1}^N a^{2n}(I_n-\sum_C b_C^2)
  +\sum_{n>N}\frac{(a^2 B_t\sqrt{\pi t})^n}{\Gamma(1+n/2)} .
$$

For $`0<d<u`$ the absolute CDF error is at most

$$
 \frac E{d^2}+\frac{\log((u+d)/(u-d))}{a\sqrt{2\pi t}} .
$$

Indeed Picard iteration of the mild equation gives the ordered Itô integrals of $`G_n`$. Integration over $`y_1,y_2,\ldots`$ in the squared kernel gives $`k(v_i)`$ at each step by Parseval. The gaps $`v_i=s_{i+1}-s_i`$ have the indicated simplex, with no extra factorial. Since $`k(v)\le1+(4\pi v)^{-1/2}\le B_t/\sqrt v`$, the Dirichlet integral gives the gamma bound and proves convergence in mean square. The retained cell products are orthonormal under coupling $`g_C=W(C)/\sqrt{|C|}`$. Their coefficients are precisely the orthogonal projections above. Dyadic projection converges at each order by density of boxes separated in time, since coincidence planes have zero measure and the squared kernels are integrable. Orthogonality proves the error estimate.

The second ingredient is anti-concentration at the **threshold**. Write the noise as its spatial mean Brownian motion $B$ and the independent orthogonal complement. The Itô product rule gives $`Z=e^{-aB_t^{\rm mean}-a^2t/2}\widetilde Z`$ with the same equation driven only by the complement (here $`B_t^{\rm mean}`$ denotes the Brownian value, distinct from the bound $`B_t`$). Thus conditional on the complement, $\log Z$ has Gaussian variance $a^2t$, using the standard positive Cole–Hopf solution. A classification error requires either $`|P-Z|>d`$ or $`Z\in[u-d,u+d]`$. Chebyshev and the Gaussian density bound give the result. No negative moments are needed.

## Effective evaluation and checks

For any requested absolute error first choose $d$ for the logarithmic term, then $N$ for the series tail (two-step ratio $`(a^2B_t\sqrt{\pi t})^2/(1+n/2)`$), and refine $m$ and quadrature until the remaining budget is met. For $`I_n`$, discard gaps below $\eta$ with upper error at most $`n(2B_t\sqrt\eta)(2B_t\sqrt t)^{n-1}`$. For each unnormalized cell integral the omitted part is at most $n\eta t^{n-1}$ since the full spatial integral is one. On retained gaps Fourier tails are bounded by Gaussian tails. For the final Gaussian integral cut off a cube by a union bound and subdivide using polynomial interval bounds and Gaussian box masses. Ambiguous boxes have limiting mass zero for $N,m\ge1$ since the polynomial has a nonzero linear part. These steps terminate for fixed positive inputs and tolerance, albeit with very high cost.

As $a\downarrow0$, $`(1-Z)/a`$ converges in mean square to the first heat convolution, so $h$ converges in law to the Edwards–Wilkinson Gaussian of variance $`I_1`$. The discrete Fourier sum retains the zero mode and every winding contribution at finite coupling. Brownian scaling also identifies the same law with $1/a$ times the unit-noise-coefficient Cole–Hopf height on circumference $a^2$ at time $a^4t$ and position $a^2 x$ (using coefficient $-1$ in the multiplicative equation). This gives a finite-parameter crossover formula, without asserting a new convergence theorem for the singular fixed-point limit.

Background and distinct limiting regimes: [finite-volume KPZ](https://arxiv.org/abs/2401.15016), [periodic KPZ review](https://arxiv.org/abs/2408.14174), [interval cumulants](https://arxiv.org/abs/2504.18292), [periodic fixed point](https://arxiv.org/abs/2603.01964).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
