# PC-2999 | Comparing a stripped fixed-transfer arc with an AdS bound through the finite term

**Result.** At first order in a common weak tree coupling, for the same improved moment and the conventions below, the transfer threshold is $`E=3/(2R)`$ through the constant under the logarithm. There is a computable mismatch at the next order. The finite-term comparison of *inequalities* needs more UV control than the comparison of pole integrals. We give an explicit sufficient tail estimate and a proof that does not assume positivity of a hard-cutoff kernel. In the general detector scaling theory only the leading logarithm has this accuracy.

## Inputs and precision

Use the massless limit (fixed light AdS dimension), subtract known additional light exchanges, and write the contact terms as $`g_2(s^2+t^2+u^2)+g_3stu`$. Thus $`\hat c_{2,0}=2g_2`$. Let $M$ be the same gap scale in both functionals, defined in physical units. Take the tree coefficient first, counting $GM^2$, $`g_2M^4`$, $`g_3M^6`$ and the other scattering couplings at the same small order. In particular, stripping by the virtual factor of [Bellazzini et al., (7.2)](https://arxiv.org/pdf/2512.13780) leaves the tree coefficient unchanged. The factor begins at order $G$ and multiplies a connected amplitude already of first order. The lower endpoint of the **smearing** is a separate part of the resolution prescription.

Use [Caron-Huot et al., (5.52)–(5.64)](https://arxiv.org/pdf/2106.10274) as input, including their assumptions on the gap, heavy functional positivity and EFT tails. Their effective cutoff and rounded AdS bound are prior results. Choose their improved fixed-transfer sum rule on both sides, with $`p=\nu/(MR)`$ in AdS and $p=\sqrt{-u}/M$ in flat space. Use the fixed-transfer stripped dispersion relation, permuting identical legs. At tree order improvements are the same linear combinations of higher arcs as for the unstripped tree coefficient. We assume these convergent improvements and the twice-subtracted dispersion at each nonzero transfer, or equivalently on every interval bounded away from zero. We do **not** equate a fixed-transfer functional to the separately optimized fully crossing-symmetric arc (7.3) of Bellazzini et al.

Put $`h=3/(2MR)`$ and $e=E/M$. In units $8\pi G/M^2$, write $`b=2g_2M^2/(8\pi G)`$ and $`d=g_3M^4/(8\pi G)`$. The light integrands before smearing are

$$
 (p^2+h^2)^{-1}+b+d p^2 \quad (0<p<1),\qquad
 p^{-2}+b+d p^2 \quad (e<p<1).
$$

For the former keep an additive remainder $`\delta_R`$ in the dimensionless integrated arc. This includes curvature mixing in the definition of $`g_2`$. For example with fixed light dimension, a matched derivative expansion analytic in curvature and uniformly bounded integrated corrections of order $`(MR)^{-2}`$, $`\delta_R=O((MR)^{-2})`$. A term bounded by $`C(MR)^{-2}/(p^2+h^2)`$ instead costs $`O((MR)^{-2}\log(MR))`$. A shift in the gap convention must also be propagated. The calculation below does not set an unknown curvature Wilson coefficient to zero.

## Why the flat inequality can retain the constant

Here are sufficient additional assumptions for a tree UV regime. Specify them on the *improved* arc in the above units. Use full-interval positivity (5.53) for each heavy state, with finite sums or convergent integrals below every finite energy. Above $s=M^2\exp Y$, suppose the integrated UV tail at fixed $`0<p<p_0`$ has form

$$
 T_Y(p)=\frac{r(p)}{p^2}\exp[-Y\beta(p)]+D_Y(p),\quad
 |r(p)-1|\le C p^2,\quad c p^2\le\beta(p)\le C p^2,\quad
 |D_Y(p)|\le C\exp(-cY).
$$

Take $`p_0`$ small enough that $f,r\ge0$ there, and suppose $`\int_{p_0}^1|fT_Y|\,dp\le C\exp(-cY)`$. This is an integrated Regge hypothesis. For instance a leading density $`r\beta\exp(-y\beta)/p^2`$ per $`dy=d\log(s/M^2)`$ plus an exponentially integrable remainder gives it directly. It allows the nonuniform forward limit producing the pole. Meromorphy alone is not used to infer these estimates.

Let $`L_Y`$ be the UV part below that energy. The dispersion relation gives $`L_Y=1/p^2+b+dp^2-T_Y`$. Since $`1-\exp(-x)\le x`$ for $x\ge0$, on $`0<p<e<p_0`$,

$$
 |L_Y|\le C'(1+|b|+|d|+Y).
$$

Now $`\int_0^1 f L_Y\ge0`$ by full-interval positivity, while $`\int_e^1 fT_Y\ge-C\exp(-cY)`$. Subtract the missing low-energy interval from the first inequality using $`|f|\le C'p`$. Taking $`Y=2\log(1/e)/c`$ gives

$$
 \int_e^1 f(p)(p^{-2}+b+dp^2)\,dp
 \ge -O\big(e^2[1+|b|+|d|+\log(1/e)]\big).                    \tag{1}
$$

This split avoids extending the integral of the **whole** UV spectrum down to zero. The latter integral diverges. Nor is the transform with a sharp cutoff positive state by state, see (5.59) of the AdS paper. Equation (1) resolves precisely that sign problem under the stated tail condition.

## Matching and the first power correction

Choose (5.55), $`f=p(1-p)^2(1310+1540p-10318p^2-4697p^3+15680p^4)`$. Write $f=ap+kp^2+\cdots$ with $a=1310,k=-1080$. Direct integration gives

$$
 A=\int_0^1f=\frac{557}{15},\qquad \int_0^1p^2f=0,\qquad
 C_f=\int_0^1\frac{f-ap}{p^2}\,dp=-\frac{33101}{15}.
$$

At a finite lower endpoint the first two moments shift by $`O(e^2)`$ and $`O(e^4)`$ respectively. For the poles,

$$
 I_R=a\log(1/h)+C_f-\tfrac{\pi}{2}k h+O(h^2\log(1/h)),\qquad
 I_E=a\log(1/e)+C_f-k e+O(e^2).
$$

Indeed the linear monomial gives $`a\log(\sqrt{1+h^2}/h)`$, the quadratic gives $`k[1-h\arctan(1/h)]`$, and the remaining numerator is bounded by a constant times $p^3$. Its difference from the zero-mass finite part costs at most a constant times $`h^2\int_0^1 p\,dp/(p^2+h^2)`$.

Consequently both lower bounds on $`g_2`$ have the form

$$
 -\frac{8\pi G}{M^2}\frac{a}{2A}
 \left[\log\!\left(\frac{\exp(C_f/a)}{x}\right)
          -\frac{k}{a}\gamma x\right]
$$

up to absolute errors in units $8\pi G/M^2$ of order $`x^2\log(1/x)`$ for bounded contact ratios, plus $`O(|\delta_R|)`$ on the AdS side. Here $`(x,\gamma)=(h,\pi/2)`$ or $`(e,1)`$. The prefactor $`a/(2A)=17.63913824\ldots`$ multiplies $`\log(0.1236878322\,MR)`$ or $`\log(0.1855317482\,M/E)`$ at constant accuracy. Thus matching at $e=h$ is unique among constant rescalings. The difference $`I_R-I_E=k(1-\pi/2)h+O(h^2\log(1/h))`$ survives. If curvature errors are smaller than $h$, the next matching choice is $`e=h+(k/a)(\pi/2-1)h^2+O(h^3\log(1/h))`$ for these pole moments. [Exact rational moments and numerical checks](check.py) reproduce the constants.

More generally multiplying the flat integrand by a smooth resolution profile $`W(p/e)`$ in place of the step adds $`a\int_0^\infty[W(t)-{\bf1}_{t>1}]\,dt/t=aJ`$ at constant order for an absolutely integrable difference in this measure. This follows by dominated convergence with bounded $`f(p)/p`$. The pole matching becomes $`E=3\exp(J)/(2R)`$. A changed profile also needs its own UV sign estimate. Changing the normalized slope $a/A$ changes even the logarithmic coefficient and no constant scale shift repairs that.

## Limits

For $g=GM^2$ and $`L=\log(M/E)`$ the log-enhanced gravitational correction to $`M^4 g_2`$ can be of order $g^2 L^2$, see (7.4) of the stripped-amplitude paper. To resolve an order-$`g`$ constant in a joint limit one needs $gL^2\ll1$ and comparable control of other loop effects, or the sequential tree limit used here. In the general detector scaling with $gL$ held fixed, an allowed order-$`g`$ error in positivity alone shifts that constant arbitrarily. Consequently neither a universal finite conversion from just the low-energy Lagrangian nor a matching of all resummed optimal bounds follows. The explicit UV estimate, common functional and precision of the tree limit are essential to the finite-term statement.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
