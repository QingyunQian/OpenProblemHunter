# A sharp stretching bound on temperature-jump attempt times with heterogeneous barriers

The fixed-initial-structure diagnostic. I separate the bias from heterogeneous activated channels from a true change in attempt frequency. The equilibrium RFOT intercept by itself cannot be used in this inequality.

For a frozen Arrhenius mixture, the tangent intercept time at the $`1/e`$ relaxation point is at least the local stretching exponent times the shortest microscopic time. The bound is sharp. An exact relative entropy identity and a complementary upper bound constrain a rate-weighted activation entropy from a temperature jump and the relaxation shape.

## What can be inferred

Write $`\beta=1/(k_B T_{\rm final})`$. At one fixed initial preparation suppose the normalized persistence is

```math
S(t,\beta)=\int e^{-t\nu e^{-\beta E}}\,dP(E,\nu).
```

The distribution of barriers $`E\ge0`$ and frequencies $`\nu>0`$ is the same throughout the jump protocol, with arbitrary correlations. Take finite first moments of $`E`$ and $`|\log(\nu t_v)|`$ for a reference time $`t_v`$. Choose the time $`\tau`$ at which $`S=e^{-1}`$. Use the local shape and intercept

```math
a=-\partial_{\log t}\log S\big|_{\tau},\qquad
b=\log(\tau/t_v)-\beta\,\frac{d\log\tau}{d\beta}.
```

The first is also the logarithmic slope of $`-\log S`$ there, equal to the stretching exponent for a stretched exponential. The tangent time is $`t_v e^b`$.

Let $`Y=\tau\nu e^{-\beta E}`$ and define probabilities $`dQ=e^{1-Y}dP`$, $`dW=Y\,dQ/a`$. Indeed $`a=\mathbb E_Q Y`$ and $`a\le1`$ by Jensen since $`\mathbb E_Q e^Y=e`$. Implicit differentiation, justified by boundedness of $`Y e^{-Y}`$ and the moment assumptions, gives

```math
\frac{d\log\tau}{d\beta}=\mathbb E_W E,\qquad
b+\mathbb E_W\log(\nu t_v)=\mathbb E_W\log Y=\log a+D(W\Vert Q).
```

So heterogeneity has a one-sided limit on how far it can depress the apparent attempt time. In particular $`t_v e^b\ge a/\nu_{\max}`$ for bounded frequencies. The weights here select channels losing persistence at the observation time. They do not in general count molecular populations equally.

## Upper bound and sharpness

Put $`h(y)=(e^y-1)/y`$, strictly increasing and convex for $`y>0`$ by its integral over exponentials. Then $`\mathbb E_W h(Y)=(e-1)/a`$. If $`h(u)=(e-1)/a`$, Jensen twice gives

```math
\log a-b\le\mathbb E_W\log(\nu t_v)\le\log u-b .
```

Both endpoints are optimal given the shape alone. For $`0<a<1`$, choose $`Q`$ on two values $`0<l<a<H`$, with upper mass $`(a-l)/(H-l)`$ and exponential moment $`e`$. For fixed $`l`$ the moment increases continuously from $`e^a`$ to infinity as $`H`$ increases, by strict convexity. As $`l\to0`$ the upper point tends to $`u`$ and $`W`$ concentrates there, with the low contribution vanishing as $`l\log l`$. As $`l\to a`$ the upper point diverges and its contribution to $`\mathbb E_W\log Y`$ goes to zero since its $`Q`$ mass is at most $`e^{1-H}`$. These are realizable examples: set $`dP=e^{Y-1}dQ`$, fix a common frequency, choose $`\tau\nu\ge H`$ and take $`E=\beta^{-1}\log(\tau\nu/Y)`$ at the reference positive $`\beta`$. At $`a=1`$ equality follows by strict Jensen.

## A ten-decade test and a finite-step version

If $`t_v=10^{-13}`$ s and a **jump** returns $`10^{-23}`$ s, then even $`a=0.1`$ forces $`\mathbb E_W S_a/k_B\ge9\log 10`$ under $`\nu=t_v^{-1}\exp(S_a/k_B)`$. With no positive activation entropies one would need $`a\le10^{-10}`$. Conversely a jump intercept near $`t_v`$ with $`a=1/2`$ implies an upper bound $`\log u<\log 3`$ when $`b=0`$. This is a conditional experimental comparison, not a statement that the quoted equilibrium fits already establish either case.

A secant through two positive inverse temperatures has intercept equal to a tangent intercept somewhere between them. Apply Rolle's theorem to the difference of the log-time curve and its secant divided by $`\beta`$. Therefore a **uniform** lower bound on $`a`$ and common upper bound on frequencies still give the lower time bound for the secant. Deterministic log-time errors $`\delta_1,\delta_2`$ cost at most $`(\beta_2\delta_1+\beta_1\delta_2)/(\beta_2-\beta_1)`$ in its log intercept for $`\beta_2>\beta_1`$. Near-coincident jumps need corresponding precision.

Finally the equilibrium formula with free amplitude has the exact invariance $`t_{\rm fit}\mapsto e^c t_{\rm fit}`$, $`A(T)\mapsto A(T)-cT s_c(T)^\alpha`$. It even preserves positivity for a shift to a microscopic time if all fitted times exceed it and the starting fit is exact. Thus a molecular conclusion requires independent data or a restriction on the amplitude. The bounds above quantify what the proposed independent measurement would resolve.

## Context and sources

The source proposes reheating as an independent test and discusses the short extrapolated times. The new result bounds the heterogeneity correction using a measurable slope, without a single-barrier fit. No earlier Commons solution was located.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3054) · [arXiv 2610.36071](https://arxiv.org/abs/2610.36071)
