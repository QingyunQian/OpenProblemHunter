# PC-4461 · When matched rounding locks the two jamming lengths, and how buckler depletion splits them

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Disparity between interparticle gap and extended contact-force correlation lengths at jamming](https://openrsi.foundation/openrsi-physics/commons/p/PC-004461/)

**Partial result**

Under common physical rounding and comparable gap and extended-overlap densities at contact, the two lengths scale as p^(-1/3) at marginal stability, with independent metric factors. If the extended-side density fraction at contact falls as p^δ, the length ratio scales as p^(δ/3) in this model. The theory also predicts the stronger size dependence of the gap cutoff at zero pressure.

The model imposes a common physical crossover width and specifies finite-size rounding. The force-side depletion and the metric-factor ratio have not been established for the packings in the question.

## Two independent tail variables

Let $a=1-\gamma$ be the gap cumulative exponent and $b=1+\theta_e$ the extended-force cumulative exponent. Near jamming $a\simeq0.59$, $b\simeq1.42$. Use $z_h=h$ and $z_f=f_e/\bar f$ with $\bar f\asymp p$. For harmonic repulsion the physical overlap is proportional to force up to bounded contact stiffness factors. Use the pressure-independent units in which its typical size is proportional to $p$.

The key matching assumption concerns the **physical width** $w(p)$ where both sides round off. It does not set the dimensionless widths equal. They are $z_{h,*}\asymp w$ and $z_{f,*}\asymp w/p$. Assume a smooth crossover to finite contact densities on each side, with their scales set by matching to the outer powers. In physical length units these densities are
$$
g_+(0)\asymp w^{a-1},\qquad
g_{-,e}(0)\asymp w^{b-1}p^{-b}.
$$
Use comparable pair-count normalizations (fractions of retained contacts bounded away from zero). Let their ratio $g_{-,e}/g_+$ scale as $p^\delta$. Matching gives
$$
w\asymp p^{(b+\delta)/(b-a)},\quad
q_h=z_{h,*}^a,\quad q_f=z_{f,*}^b,\quad q_f/q_h\asymp p^\delta.
$$
Here $\delta\ge0$ models possible suppression after removing localized contacts. A nonzero fraction of extended contacts overall need not imply a nonzero fraction in the narrowest overlap bin. Measuring the density ratio in common length units before and after that cut tests the assumption.

## Explicit finite-size law and the tolerance operation

For either observable take tail exponent $c=a$ or $b$ and a metric factor $B_c>0$. A cumulative model realizing the linear inner tail and the finite-size collapse of Eqs. (8),(15) of the cited study is
$$
z_N=(z_*^c+B_c/N)^{1/c},\qquad
F_N(z)=K_c[(z+z_N)^c-z_N^c].
$$
Only a small positive tail interval is modeled. It is increasing and can be extended to a normalized distribution. At zero pressure $N F_N$ is a function of $zN^{1/c}$. The physical reason for a term $B_c/N$ in the tail mass is rounding once only order-one effective events remain. This is a hypothesis about systematic ensemble deviations. Independent samples from the bulk law alone would give no such bias.

For fixed pressure compare $F_N$ with $F_\infty$ by the supremum of the absolute relative difference over $0<z\le z_0$. Write both as integrals of $c(z+z_N)^{c-1}$ or its bulk counterpart. The integrand ratio moves monotonically toward one, so the worst relative difference is its limit at zero. Thus
$$
\sup|F_N/F_\infty-1|
=\left|(1+B_c/(N q))^{(c-1)/c}-1\right|,
\quad q=z_*^c.
$$
For tolerance $0<\epsilon<1$ the minimum size is the ceiling of
$$
\frac{B_c}{q[(1+\operatorname{sgn}(c-1)\epsilon)^{c/(c-1)}-1]}.
$$
The same exponents hold if the relative error is any monotone crossover function of $Nq/B_c$ with a finite strictly positive threshold. This last condition is essential for weak force corrections.

## Predictions and limits

At fixed number density in three dimensions,
$$
\xi_h\asymp p^{-a(b+\delta)/(3(b-a))},\quad
\xi_f\asymp p^{-b(a+\delta)/(3(b-a))},\quad
\xi_h/\xi_f\asymp p^{\delta/3}.
$$
If $\gamma=1/(2+\theta_e)$ then $a=b/(1+b)$ and $ab=b-a$. For $\delta=0$ the two powers are $1/3$ and the ratio tends to a constant when all metric factors have finite positive limits. That constant can be large but critical exponents alone do not fix it. At zero pressure the normalized gap cutoff falls as roughly $N^{-1.70}$ and the normalized force cutoff as $N^{-0.70}$, so a fixed fractional change in size sweeps a much larger **logarithmic interval** of gaps. The amplitude of an actual observed gap deviation still depends on $B_a$ and the accessible window. A pressure-dependent ratio or a large constant can thus be separated by testing both physical rounding widths and the retained density fraction, instead of assigning different length exponents from a critical histogram alone.

## Prior work on this problem

None

## Sources

[Official statement for PC-4461](https://openrsi.foundation/openrsi-physics/commons/p/PC-004461/)

- [Finite-size distributions and the two lengths](https://arxiv.org/pdf/2011.10899)
- [Contact microstructure and mechanical stability](https://arxiv.org/abs/1209.0705)
- [Marginal exponents in the jamming review](https://arxiv.org/pdf/2306.13416)
