# PC-8641 · Conditional reconnection bias under two loop-chopping laws

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8641) · [Earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/20f40be27ab858351c34b090a3dff583ae510578/problems/cosmology/PC-008641-loop-spectrum) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12054#issuecomment-8175257111)

**Partial result.** Under c = 0.23 p^(1/3) the five-frequency F-only inverse-probability bias falls from 15.15 to 7.50 across the specified range. With the square-root law it falls from 1.58 to 1.53. At p = .007 the default three-species best rescaling error changes from 2.57 to 1.82 at 24 harmonics.

The factor above 2.47 with the harmonic remainder applies only at the stated default heavy-species inputs and cube-root law. A change of sign of the bias is parameter dependent.

## Model and energy bookkeeping

Use $c=1$, $t_0=4.35\times 10^{17}$ s, $t_e=1.6\times 10^{12}$ s, $a_0=1$ and $H_0=2/(3t_0)$. Set $a=(t/t_0)^{2/3}$ after equality and $a=(t_e/t_0)^{2/3}\sqrt{t/t_e}$ before equality. For each network define $x_i=L_i/t$, $\rho_i=\mu_i/L_i^2$, $g_i=G\mu_i$, $h=Ht$. With a prime denoting differentiation in log time the velocity-dependent one-scale model is
$$
 x_i'=x_i[h(1+v_i^2)-1]+C_i/2,\qquad
 v_i'=(1-v_i^2)[k(v_i)/x_i-2hv_i],
$$
$$
 k(v)=\frac{2\sqrt2}{\pi}(1-v^2)(1+2\sqrt2 v^3)\frac{1-8v^6}{1+8v^6},
\quad C_i=0.23p_i^{1/3}v_i+
 \eta x_i\sum_{j\ne i}P_{ij}\frac{\sqrt{v_i^2+v_j^2}}{x_j}.
$$
The first term is the usual phenomenological chopping prescription. The second is a sensitivity experiment. Encounters with species $j$ remove a fraction of long-string length per unit time at rate $\eta P_{ij} v_{ij}/L_j$, with the rms relative speed shown. All energy removed goes into loops of the losing species. The loss rate per volume is exactly $\mu_i C_i/L_i^3$ by differentiation of $\rho_i$. There is no energy assigned twice to a third junction product. This closure omits junction creation, binding feedback and small-loop losses.

Use radiation scaling as initial data. For $\eta=0$ solve $k(v)(1-v^2)=0.23p^{1/3}v^2$, $x=k(v)/v$. For nonzero $\eta$ relax the radiation equations to a fixed point and check the residual. Continue the matter-era equations from equality to today with Radau integration. Radiation scaling is an assumption. A slowly equilibrating network can have a different spectrum.

* **F** has only the fundamental, $p_F=p$, birth length $\alpha t_b$ with $\alpha=0.1$. The gauge reference is F at $p=1$.
* **Size** changes only the birth length, to $\alpha=0.1x_{\rm rad}(p)/x_{\rm rad}(1)$. The same loss produces more, shorter loops.
* **Multi** uses three independent scaling populations with tensions $g_F(1,10,\sqrt{101})$, self-probabilities $(p,0.3,0.2)$ and $\alpha_i=0.1$.
* **Cross** adds encounters to Multi, with $\eta=0.1$ and symmetric entries $P_{12}=0.1$, $P_{13}=0.05$, $P_{23}=0.2$. The illustration varies only $p_F$ and does not impose a microscopic relation between tension and probability.

## Spectrum and a check without time integration

The number produced per physical volume and birth time is $Q_i(t_b)/(\alpha_i t_b^4)$, where $Q_i=C_i/x_i^3$. Put $\gamma_i=50g_i$, $K_i=\alpha_i+\gamma_i$. A loop shrinking at rate $\gamma_i$ has length $\ell=K_i t_b-\gamma_i t$. The length Jacobian and dilution give
$$
 n_i(\ell,t)=\mathbf1_{0<t_b\le t}
 \frac{Q_i(t_b)}{\alpha_i K_i t_b^4}\left[\frac{a(t_b)}{a(t)}\right]^3,\quad
 t_b=\frac{\ell+\gamma_i t}{K_i}.
$$
Harmonic $j$ is observed at $f=2j a(t)/\ell$. Conversion to log frequency contributes $\ell$, and redshift contributes $a^4$. Thus
$$
 \Omega(f)=\frac{8\pi}{3H_0^2}\sum_i g_i^2\sum_{j\ge1}\Gamma_j
 \int a^4 \ell\, n_i(\ell,t)\,dt,\qquad
 \Gamma_j\propto j^{-4/3},\quad \sum_j\Gamma_j=50 .
$$

For the first 24 harmonics in F, even at 1 nHz the latest birth time is at most $(48\times10^9+\gamma_F t_0)/K_F<t_e$. All other frequencies in the band give a smaller bound. Hence the entire enhancement $E=\Omega/\Omega_{\rm gauge}$ in this truncation is exactly
$$
 E=\frac{Q_p}{Q_1}=p^{-2/3}
 \frac{(1-v_p^2)^3/v_p^2}{(1-v_1^2)^3/v_1^2}.
$$
Indeed $x=0.23p^{1/3}v/(1-v^2)$ at scaling. This explains why dropping the velocity correction changes the normalization, even in the case that admits a pure rescaling. The leading small-$p$ scaling was already in the literature.

| $p$ | F enhancement | $(1/p)/E$ in F | $(1/p)/E$ in Size, 10 nHz |
|---:|---:|---:|---:|
|0.001|65.99|15.15|44.29|
|0.002|42.24|11.84|30.91|
|0.003|32.59|10.23|25.02|
|0.004|27.13|9.21|21.52|
|0.005|23.55|8.49|19.13|
|0.006|20.99|7.94|17.38|
|0.007|19.04|7.50|16.02|

## Controlling the harmonic tail

The table above uses 24 harmonics with renormalized total power. Going to 96 changes the enhancement by as much as 6 percent at the sampled endpoints in Multi. I therefore also use $\Gamma_j=50j^{-4/3}/\zeta(4/3)$, retain 512 harmonics and bound the positive remainder. For a given species let $Q_*$ be the maximum of the interpolated table including radiation scaling. The cosmology implies $a_b^3\le (t_b^2+\sqrt{t_e}t_b^{3/2})/t_0^2$. Use $t_b\ge\ell/K$ to obtain
$$
 a^4\ell n\le \frac{Q_*}{\alpha K t_0^2}
 \left[K^2\frac f{2j}+\sqrt{t_e}K^{5/2}
       \left(\frac f{2j}\right)^{3/2}a^{-1/2}\right].
$$
After multiplication by $j^{-4/3}$ the two sums over $j>J$ are bounded using $(3/4)J^{-4/3}$ and $(6/11)J^{-11/6}$ respectively. The inequality survives positive quadrature. Divide the lower numerator by the upper denominator, and conversely for the upper ratio. These are analytic **tail** bounds for the numerical time grid, not interval enclosures of ODE or floating-point errors.

| $p$ | Network | $E(1\ {\rm nHz})$ | $E(100\ {\rm nHz})$ |
|---:|:---|---:|---:|
|0.001|F|65.98–66.00|65.97–66.01|
|0.001|Size|22.57–22.58|22.57–22.59|
|0.001|Multi|242.74–242.77|78.87–79.01|
|0.001|Cross|123.17–123.19|60.54–60.62|
|0.007|F|19.03–19.05|19.03–19.05|
|0.007|Size|8.91–8.92|8.91–8.93|
|0.007|Multi|195.80–195.82|31.93–32.05|
|0.007|Cross|108.91–108.92|22.27–22.34|

For any constant multiplier $A>0$, the largest factor error is at least $\max(E_{\max}/A,A/E_{\min})$, minimized by the geometric mean. Thus even allowing an arbitrary effective probability, the factor cannot be below $\sqrt{195.80/32.05}>2.47$ in Multi at $p=0.007$. In Cross it is above 2.20. The fixed $1/p=142.86$ lies between the two Multi values, so its bias changes sign. The underlying reason is that the heavier populations have different shrinkage lengths and a different spectral turnover. In Multi their absolute contribution stays fixed while $p_F$ changes.

The program uses positive trapezoidal weights at 4001 log times from $10^{-5}$ s to today, with 2049 log-time samples for matter-era production and a constant radiation continuation. Emission at earlier times is kinematically forbidden here since $2a/f>\alpha t$ at the lower limit and $a/t$ increases to the past. Checks include the analytic F ratio, time-grid refinement and a repeat of the large-cutoff shape test. See checks.md for all five frequencies and convergence data. The systematic uncertainty from the production law, expansion history, scaling initial conditions and species content is separate. No PTA likelihood has been refitted.


## Dependence on chopping and heavy species

[Avgoustidis and Shellard](https://arxiv.org/abs/astro-ph/0512582) · [Sakellariadou](https://arxiv.org/abs/hep-th/0410234) · [Discussion of alternative laws, footnote 3](https://arxiv.org/abs/2503.10361)

The choice $c_i=0.23p_i^\nu$ is phenomenological. In the small-chopping radiation fixed point $v\to1/\sqrt2$, $x=cv/(1-v^2)$ and $\rho\propto x^{-2}\sim p^{-2\nu}$. This translates the approximate density exponent 0.6 in the expanding-network study into a chopping exponent near 0.3, conventionally approximated by $1/3$. The flat-space scaling length proportional to $\sqrt p$ motivates $1/2$. Neither fixes a universal law for junctions. At fixed loop-size parameter the loss source $cv/x^3$ also scales as $p^{-2\nu}$, so the ratio of $1/p$ to the F-only enhancement scales as $p^{2\nu-1}$ on the radiation plateau.

The script switches the exponent in both initialization and evolution for **each** species. At 24 harmonics the F-only ratios for $p=.001,.007$ change from 15.154, 7.503 to 1.583, 1.531. The table below gives the best constant factor error at .007. Set tensions proportional to $(1,1/g_s,\sqrt{1+g_s^{-2}})$ and multiply all off-diagonal probabilities by $a$. The omitted default values are $g_s=.1$, $(P_{22},P_{33})=(.3,.2)$, $\eta=0$ and $a=1$.

| Variation | $\nu=1/3$ | $\nu=1/2$ |
|---|---:|---:|
|default|2.572|1.820|
|$g_s=.04$|3.935|2.683|
|$g_s=.3$|1.458|1.199|
|$g_s=.5$|1.194|1.078|
|both self probabilities 1|2.035|1.327|
|both self probabilities .1|2.931|2.309|
|$\eta=.1$|2.275|1.399|
|$\eta=.2$|2.004|1.174|
|$\eta=.1$, $a=.5$|2.423|1.587|
|$\eta=.1$, $a=1.5$|2.133|1.269|

The sign switch requires $\min E<1/p<\max E$. For example $g_s=.5$ gives maximum enhancement 36.36 or 119.83, below 142.86 for either exponent. The scan values use the five frequencies and 24 harmonics only. The infinite-harmonic bound above applies to the original examples only. The last column in the raw scan flags the switch. This test varies encounter leakage, without tracking the population of produced junctions.


[Reproduction](checks.md) · [References](sources.md)
