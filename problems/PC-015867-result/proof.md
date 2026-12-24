# Sharp mixed-state visibility disk from the two rotated Gaussian marginals

Extension (i) in the four-packet slit space, allowing arbitrary mixtures and phases. I give the exact high-precision region and uniform finite-precision control with a specified fringe extraction.

For each one-particle visibility $`V_i`$, $`V_i^2+D^2\le1`$ in the sharp-packet limit, and every point of this quarter disk is realized even with $`V_1=V_2`$. The difference of the two rotated contrasts equals the smaller singular value of the equatorial correlation matrix. The deficit separates into a spectral weight and an axis mismatch.

## From observable fringes to coefficients

Use the source's Gaussian packets in momentum space with common squared envelope proportional to $`\exp(-|k|^2/(2a))`$. Label their centers in position by $`r_b=((-1)^{b_1}h_1,(-1)^{b_2}h_2)`$, $`b\in\{00,01,10,11\}`$, $`h_i>0`$. An arbitrary density matrix on these packets gives the far-field density proportional to

```math
e^{-|k|^2/(2a)}\sum_{bc} M_{bc} e^{i k\cdot(r_b-r_c)}
```

for a positive semidefinite $`M`$ of trace one, with conjugation of $`M`$ allowed to fix the Fourier convention. This parameterizes all mixtures even at finite $`a`$ by the synthesis map from the four labels, followed by normalization. At finite $`a`$ the trace-one convention for coefficients need not itself normalize the physical density.

For a unit direction $`u`$, integrate along $`u^\perp`$ at fixed $`s=u\cdot k`$ and divide by the common one-dimensional Gaussian. Each term becomes

```math
M_{bc}e^{is u\cdot(r_b-r_c)} e^{-a(u^\perp\cdot(r_b-r_c))^2/2}
```

up to an overall scale irrelevant to fringe contrast. Take contrast as range divided by sum of extrema on one period of the surviving harmonic of this envelope-divided marginal. The limiting result also holds on any larger interval. This is direct marginalization, without subtraction of products of intensities.

Along the coordinate axes the limiting contrasts are

```math
V_1=2|M_{00,10}+M_{01,11}|,\qquad V_2=2|M_{00,01}+M_{10,11}|.
```

Along $`u_\pm=(h_1,\pm h_2)/\sqrt{h_1^2+h_2^2}`$ only one off-diagonal pair and its reverse survive in each direction. Thus $`V_+=2|M_{00,11}|`$, $`V_-=2|M_{01,10}|`$, $`D=|V_+-V_-|`$.

Quantitatively put $`b=2h_1h_2/\sqrt{h_1^2+h_2^2}`$. Every discarded frequency has perpendicular magnitude at least $`b`$. The uniform error after removing the common scale is at most $`\epsilon=3e^{-ab^2/2}`$ since $`\sum_{i\ne j}|M_{ij}|\le3`$ by positivity. Each extremum changes by at most $`\epsilon`$, so each contrast differs by at most $`2\epsilon/(1-\epsilon)`$ for $`\epsilon<1`$, and $`D`$ by at most twice this. In particular the squared disk bound can be exceeded by at most $`12\epsilon/(1-\epsilon)`$ for this extraction. This estimate is uniform in $`M`$, even for a sequence of mixtures.

## Exact region and deficit

Form the real two-by-two matrix $`T`$ of correlations of $`X,Y`$ on the two labels in $`M`$. Independent rephasings of the labels are equatorial rotations and can make both opposite-corner entries real and nonnegative. In that gauge $`T`$ is diagonal with entries $`V_++V_-`$ and $`V_--V_+`$. Thus $`D=\sigma_{\min}(T)`$ in any gauge.

Take $`u`$ along the first equatorial Bloch vector (arbitrary if zero), and $`v`$ a perpendicular unit vector in that plane. Put $`q=|T^T v|`$ and $`w=T^T v/q`$ when nonzero, otherwise any equatorial unit vector. Then $`A=\sigma_u\otimes I`$ and $`B=\sigma_v\otimes\sigma_w`$ are anticommuting involutions of means $`V_1,q`$. Consequently $`r=\sqrt{V_1^2+q^2}\le1`$ by testing the unit combination parallel to the means. For $`r>0`$ let $`p_-`$ be the weight in the negative eigenspace of $`(V_1 A+qB)/r`$. Then

```math
1-V_1^2-D^2=4p_-(1-p_-)+(q^2-\sigma_{\min}(T)^2).
```

For $`r=0`$ take $`p_-=1/2`$. This proves the claim and characterizes saturation. The second marginal follows by exchange, so the same bound holds for any intermediate mean of the two visibilities.

To realize a boundary point use the pure coefficient vector $`(c,s,s,c)/\sqrt2`$ with $`c=\cos t,s=\sin t`$, $`0\le t\le\pi/4`$. This gives $`(V_1,V_2,D)=(\sin2t,\sin2t,\cos2t)`$. Mixing the label state with $`I/4`$ scales all three by the same factor. This fills the disk. Purity alone does not determine the deficit, since the pure label $`00`$ also gives the origin.

## Context and sources

I use the rotated marginals and absolute contrast difference of Georgiev, Bello, Carmi and Cohen, including their Eq. (21). The extension below acts on arbitrary positive slit coefficient matrices. No preceding Commons answer was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15867) · [arXiv 2012.12338](https://arxiv.org/abs/2012.12338)
