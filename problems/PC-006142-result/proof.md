# Every periodic local limit must attain the bulk ionic infimum, excluding rock salt

A necessary condition for the precise subsequential crystallization criterion in the question. This rules out a specific candidate even as a locally observed phase occupying a vanishing fraction of the sample. Existence of a periodic limit is open.

Every rank-three periodic translated local limit of exact minimizers is neutral per cell and its periodic energy per ion equals the free-space thermodynamic infimum. In particular no rock-salt lattice at any admissible spacing can occur. The proof uses a uniform electrostatic potential estimate and independent deletion with a smooth profile.

## Normalization and a uniform bound

Work in units $`a=q=1`$. Write $`E_N`$ for the infimum with $`N`$ ions of each sign. Placing clusters far apart gives subadditivity. Smear each sign $`s_i`$ by the uniform probability density on a ball of radius $`1/4`$. Distinct balls interact exactly as their centers, and positivity of field energy gives a linear lower bound after subtracting the fixed self energy $`d`$ per ion. Thus $`e_*=\lim E_N/(2N)=\inf_N E_N/(2N)`$ exists.

For every finite minimizer the smeared potential $`V`$ vanishing at infinity has a uniform absolute bound. Indeed sending one ion to infinity gives

```math
s_i V(x_i)\le 6 ,
```

using the ball's central potential $`3/(2r)=6`$ at radius $`r=1/4`$.

To prove the bound let $`M=\sup|V|`$. A positive maximum is in a positive ball and a negative minimum in a negative ball by the maximum principle, including the adjacent harmonic region. In a radius-four neighborhood of that ball's center remove the contributions of all centers within five. These contributions are bounded in absolute value by a universal constant $`C`$ by packing. The remaining harmonic function has gradient at most $`M+C`$ on the radius-$`1/4`$ ball by differentiating the ball average of radius three (surface to volume ratio one). Thus $`M\le6+2C+(M+C)/4`$. This also gives uniform local gradient bounds by the same decomposition.

Take any translated and rotated locally convergent sequence with nonempty periodic limit. Passing to a further subsequence gives locally uniform convergence of potentials to a bounded solution of $`-\Delta V=4\pi\rho`$ for the limiting smeared signed density. Testing against $`\chi(x/R)`$ with smooth compactly supported $`\chi`$ bounds the pairing by $`O(R)`$. A periodic density of nonzero mean would give order $`R^3`$ for positive integral, proving neutrality. The bounded solution is the periodic mean-zero potential $`V_0`$ plus a constant by Liouville. Existence of $`V_0`$ follows by solving on the cell torus.

## Localizing the energy without a charged sharp cut

Write $`\lambda`$ for the total number density and define

```math
e_{\rm per}=\frac{\langle|\nabla V_0|^2\rangle}{8\pi\lambda}-d,
```

where brackets denote spatial cell average. By the mean value property this is also half the ion average of sign times the potential with that ion's own free-space field subtracted, evaluated at its center.

Choose smooth $`0\le w\le1`$ of compact support, $`w_R(x)=w(x/R)`$. Independently select each ion with probability $`w_R(x_i)`$. The expected internal pair energy of selected ions on the periodic configuration is

```math
\lambda e_{\rm per} R^3\int w^2+o(R^3).
```

Here are details since the Coulomb interaction need not be absolutely summable. The smeared density weighted by the center probabilities differs from $`w_R\rho`$ by a term of Coulomb norm $`O(R^{1/2})`$ or smaller. In fact the difference on each ball is a zero-mean dipole to first order **for the radial profile**, plus $`O(R^{-2})`$ by Taylor. The zero-mean part paired with a test function is bounded by $`O(R^{1/2})\|\nabla u\|_2`$ by subtracting its ball average, Poincaré and summing disjoint balls. The remainder has $`L^{6/5}`$ norm $`O(R^{1/2})`$ and the same bound by Sobolev. This is the dual homogeneous gradient norm, equivalent by Poisson's equation to the field norm.

Furthermore $`-\Delta(w_R V_0)-4\pi w_R\rho=-2\,\mathrm{div}(V_0\nabla w_R)+V_0\Delta w_R`$, also of dual norm $`O(R^{1/2})`$ by the same estimates. Hence the weighted field is $`w_R\nabla V_0+O_{L^2}(R^{1/2})`$. Squaring, averaging and subtracting $`d\sum w_R(x_i)^2`$ proves the formula. The square on the self term is essential for the expected **pair** energy.

The expected selected sign imbalance in absolute value is $`o(R^3)`$ by neutrality and variance at most the number of eligible sites. In isolation one may add the missing opposite signs at infinity. The definition of $`e_*`$ therefore bounds the expected internal energy below by $`e_*`$ times the expected selected count plus an $`o(R^3)`$ error. It follows that

```math
e_{\rm per}\int w^2\ge e_*\int w .
```

This direction holds for every neutral periodic admissible competitor.

For the other direction select ions in the actual finite minimizer at fixed $`R`$. Remove them and replace the removed subset far away by an optimal neutral cluster of the matched pairs and the excess signs mutually far apart. The energy incident to the removed subset, counting each bond once, is at most $`E_{\min(N_+,N_-)}`$ where $`N_\pm`$ are selected counts. Its expectation is precisely

```math
\sum_i w_R(x_i)s_i V_{\rm other}(x_i)
-\sum_{i<j} w_R(x_i)w_R(x_j)s_i s_j/|x_i-x_j|.
```

First pass to the local limit at fixed $`R`$. The first term converges because the full potentials converge and we remove the known central self potential. The selection law also converges, by continuity and bounded local count. Now let $`R`$ grow. The extra potential constant contributes only $`o(R^3)`$ by neutrality. The first term is $`2\lambda e_{\rm per} R^3\int w+o(R^3)`$. The expected replacement energy is $`\lambda e_*R^3\int w+o(R^3)`$ by the imbalance estimate and thermodynamic limit (split counts at a fixed large cutoff). Thus

```math
e_{\rm per}\left(2\int w-\int w^2\right)\le e_*\int w.
```

Finally choose smooth profiles tending to the indicator of a unit ball. Both comparisons give equality. There was no interchange of the system-size and window limits.

## Concrete exclusion

For completeness the attached rational calculation separates the two familiar candidate energies. In unit cubic coordinates use alternating signs on the integer lattice for NaCl and opposite signs on the integer and body-center cosets for CsCl. The positive-site regular potential in these coordinates is

```math
-2+\sum_{x\ne0}s_x\,\operatorname{erfc}(\sqrt\pi|x|)/|x|
+\sum_{k\ne0} c_k e^{-\pi|k|^2}/(\pi |k|^2).
```

The first reciprocal set is the all-half-integer shift with coefficient one. The second is the integer lattice with coefficient two at odd coordinate sum and zero otherwise. This follows by splitting $`1/r=\int_0^\infty t^{-1/2}e^{-\pi t r^2}dt`$ at one and Fourier expanding the periodized Gaussian below one, subtracting the origin contribution two. Neutrality removes the zero frequency. This is the periodic Green solution, since its Fourier multiplier is $`1/(\pi |k|^2)`$ before regularization. The two signs have opposite regular potentials by translation. For CsCl multiply by $`\sqrt3/2`$ to set nearest distance one. The energy per ion is half the resulting potential.

The check keeps radii strictly below three. In shell $`j\le r<j+1`$ each sum is bounded by $`2(4j+5)^3 e^{-3j^2}/(3j^2)`$ using the half mesh and the Gaussian tail bound for erfc. Summing from three gives less than $`10^{-7}`$ for both combined. The code approximates $`\pi`$ by a rational within $`2\cdot10^{-60}`$ via the alternating Machin series and roots by integer flooring within $`10^{-40}`$. Each exponential Taylor remainder through degree 150 is bounded by the next absolute term, also after integration for erfc. Argument error is negligible by the derivative bound one for the decaying exponential and $`\pi r^2>0.7`$ for nonzero retained radii. Thus the positive Madelung magnitudes lie respectively in $`(1.7474,1.7477)`$ and $`(1.7625,1.7629)`$. Dilating rock salt only raises its negative energy. Even the contact version therefore fails the necessary comparison with the body-centered competitor.

## Context and sources

The crystallization review gives the context. The numerical ordering of the Madelung constants is classical. The point here is to justify a comparison for arbitrary local limits without assuming anything about the distant boundary, polarization or the fraction crystallized. No prior Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6142) · [arXiv 1504.01153](https://arxiv.org/abs/1504.01153)
