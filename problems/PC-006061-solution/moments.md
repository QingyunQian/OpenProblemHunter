# Where the variance calibration comes from

The velocity-kick distribution has a logarithmic second moment. For the [specific finite-impact disk and exit rule](proof.md), one can calculate both its finite outer part and an inner correction for recoil and rejection. I derive the limit for the **matched model** and test it against direct three-body integrations. This is more restrictive than a general diffusion calculation. For prior work on a Coulomb logarithm with a finite remainder and on the role of strong deflections see [Evolution of Binaries Under Stochastic Perturbations, especially Eqs. (139)–(143) and footnote 7](https://arxiv.org/pdf/2607.12011). The finite disk, the conditional single-encounter observable and the rejection correction below matter for the comparison with the fitted distribution.

Write $`B=B_*`$ and retain $`U,\eta,\ell,c,D`$ from the main analysis. The prediction for the **raw second moment** of $`X`$ on surviving exits is

```math
M_2^{\rm match}=\frac{\tfrac43\log(1/\ell)+C(B)+H(D)}
 {B^2[1-R_+(1/2)]},
```


```math
C(B)=\frac43\log2-\frac{16}9
 -\int_0^1(1+q^2)\operatorname{atanh}\frac{1-q^2}{4B^2}\,dq,
```


```math
H(D)=4\int_0^D \left[
 \frac12\int_{-1}^{T(K)}(t+K/2)^2dt-\frac13\right]\frac{dK}{K},\qquad
 T(K)=\operatorname{clip}_{[-1,1]}\frac{1-K^2}{2K}.
```

Here $`R_+`$ is the inner area in [Section 3](proof.md). In particular $`H(D)=D^2/2`$ up to $`D=\sqrt2-1`$. Beyond $`D=1+\sqrt2`$ all the additional impacts at the largest kick lengths disrupt, so

```math
H(D)=H(1+\sqrt2)-\tfrac43\log[D/(1+\sqrt2)].
```

Thus the large logarithm in the retained numerator crosses over to $`\tfrac43\log(1/c)`$ plus constants when the disruption scale takes over. A variance-based fit can widen while central quantiles of $`X`$ remain almost unchanged.

## Finite outer part

In the frozen plane write $`z=b_x+i b_y`$, $`l=\sqrt{1-q^2}`$, $`a=l/2`$, $`f(z)=1/(z-a)-1/(z+a)`$. The transverse kick is $`\overline f`$. Averaging the linear work squared over $`\phi`$ gives

```math
\frac{(1+q^2)|f|^2-l^2\,\mathrm{Re}(f^2)}{4}.
```

Exclude disks of radius $`\delta`$ at $`a`$ and $`-a`$. At fixed $`l>0`$,

```math
\int_{\rm remaining}|f|^2\,d^2z=
 4\pi[\log(l/\delta)-\operatorname{atanh}(a^2/B^2)]+o(1),\qquad
 \int_{\rm remaining}f^2\,d^2z=2\pi+o(1).
```

To verify the first expression, integrate the Dirichlet energy of $`h=\log|z-a|-\log|z+a|`$ on the punctured plane. Its squared gradient is $`|f|^2`$. The boundary term $`h\,\partial_n h`$ on each inner circle integrates to $`2\pi\log(l/\delta)+o(1)`$ and the outer boundary at infinity contributes zero. Outside $`B`$, expand $`f=2\sum_{j\ge0}a^{2j+1}z^{-2j-2}`$. Angular orthogonality yields $`4\pi\sum_{j\ge0}(a^2/B^2)^{2j+1}/(2j+1)`$. This is exactly the term to subtract.

For the second integral use the boundary integral $`(2i)^{-1}\oint \bar z f^2 dz`$. On $`|z|=B`$ the substitution $`\bar z=B^2/z`$ gives zero by the Laurent expansion. On the small circles $`\bar z=\pm a+\delta^2/(z\mp a)`$. The residue of the constant part times $`f^2`$ at each center is $`-1`$. Each clockwise circle therefore contributes $`\pi+o(1)`$.

The limit can be averaged over the orientation. For $`l>4\delta`$, rescaling the plane by $`l`$ gives uniform vanishing errors for $`\delta/l\to0`$ bounded by a constant times $`(\delta/l)(1+|\log(\delta/l)|)`$ from the small-circle evaluations. For $`l\le4\delta`$ the orientation probability is $`O(\delta^2)`$, and $`|f|^2\le2(|z-a|^{-2}+|z+a|^{-2})`$ bounds the exterior integral by $`O(1+|\log\delta|)`$. The corresponding small-$`l`$ log terms are integrable. Thus

```math
B^2\mathbb E[X_0^2\,\mathbf1_{\{\min |z\pm a|\ge\delta\}}]
 =\tfrac43\log(1/\delta)+C(B)+o(1),
```

where $`\int_0^1(1+q^2)\log l\,dq=\tfrac43\log2-\tfrac{13}{9}`$ and $`\int_0^1 l^2/2\,dq=1/3`$. A cutoff in spatial distance is essential to this particular finite constant.

## Matching to the inner part

Use the single-hit law for $`s<\delta`$ in local impact distance, with $`\max(c,\ell)\ll\delta\ll1`$, and the outer formula above elsewhere. In this model the two local disks have combined radial weight $`4s\,ds/B^2`$. Equivalently $`K`$ ranges from $`K_\delta=c/\sqrt{\ell^2+\delta^2}`$ to $`D`$ with weight $`4c^2\,dK/(B^2 K^3)`$. After multiplying by $`X^2=(K/c)^2(t+K/2)^2`$ and rejecting outcomes with $`e\ge1/2`$, the inner term in $`B^2`$ times the unnormalized moment equals

```math
\tfrac43\log(D/K_\delta)+H(D)-H(K_\delta)
 =\tfrac43\log(\delta/\ell)+H(D)+o(1).
```

This proves cancellation of the intermediate radius. Within this matching prescription the inner rejection area is $`R_+(1/2)`$ once $`K_\delta<\sqrt2-1`$. Normalizing by the surviving weight gives the claimed formula to additive $`o(1)`$. Whether one excludes overlapping local disks in orientation sets with $`l=O(\delta)`$ does not change the result if, for example, $`\delta=\max(c,\ell)^{1/2}`$, since the retained inner moment in those directions is bounded by a constant times $`1+\log(\delta/\max(c,\ell))`$ after truncating at $`K\le 1+\sqrt2`$. Indeed the projected work is bounded by $`K+K^2/2`$ before normalization by $`c`$ and the area scales as stated. Any $`O(\delta^4)`$ overlap correction to the total mass also vanishes after multiplication by the retained logarithm.

This calculation uses the locally translated incoming impact measure and the leading isotropic cosine distribution of the main analysis. The exact, finite-speed CDF there requires the Jacobi flow. A proof of uniform integrability through exceptional multi-hit Newtonian trajectories would be needed to transfer the full constant as a theorem to that flow. The comparison here is numerical.

## Test on the Newtonian flow

![Survival law, transfer moments and Student fit comparison](flyby.svg)

The five rows give a million proposals in total. The first three are the same samples as in [the main comparison](proof.md). The last two test the higher speed $`U=100`$ with two very different mass ratios. The raw moment estimator uses the same normalized importance weights on survivors as the probabilities. Its reported sampling error uses $`X^2`$ in place of the event indicator in Section 4 of that comparison. `Log only` gives $`4\log(1/\ell)/(3 B^2)`$, omitting finite terms. No empirical variance enters the matched prediction.

The slowest case shows a finite-speed discrepancy of about 3.3 sampling standard errors despite only 1.6% relative error. All four faster cases are within 1.6 sampling standard errors. At $`U=100`$, $`\eta=1/98`$, the maximum single kick has $`D=4`$. In units of the second moment the outer and inner corrections are about $`-1.056`$ and $`-2.348`$, bringing 13.175 down to 9.771 compared to $`9.778\pm0.048`$ from integration. The observed disruption probability is $`(1.323\pm0.019)\times10^{-7}`$ versus $`1.336\times10^{-7}`$ predicted. Even a small rejection probability can matter for the second moment.

For the core, compare the observed medians of $`|X|`$, 0.657 and 0.654 in the final two rows. The second moments are 12.05 and 9.78. This explains why a common fixed Student shape, scaled by variance, does not give a stable prediction of the bulk. Conversely, fixing its scale by the median cannot recover the moving cutoff.

[The moment code](moments.py) checks the finite outer integral in two forms and the inner correction against direct angular quadrature. [The figure script](figure.py) regenerates the SVG from [output.txt](output.txt) using `python3 -IB figure.py`. The error bars in the upper plot are pointwise Monte Carlo diagnostics and the curves connect the tested thresholds.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
