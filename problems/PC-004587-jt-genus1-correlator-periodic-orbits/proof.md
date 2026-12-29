# PC-4587 · Support and rank obstructions to the two-temperature JT genus-one coefficient

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4587) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12252#issuecomment-8178076457) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/ac2a3df25e5c23a1bf1c386d8b32a85a0d3539cf/problems/PC-004587-jt-genus1-correlator-periodic-orbits)

## Which part of the orbit problem is constrained?

[Section VII of arXiv:2410.02270](https://arxiv.org/abs/2410.02270) already discusses all-genus agreement in the universal regime. Sections VII–VIII leave room for further work combining encounters with coarse graining. The question here concerns the full two-temperature orientable coefficient. We impose no particular encounter prescription. We ask what a connected, weighted **pair** of orbit lengths must supply if it reproduces this coefficient. A subleading coefficient may be signed even if the full covariance is positive.

## Target and normalization

With $\rho_0(E) = \frac{\sinh(2\pi\sqrt{E})}{4\pi^2}$ and $Z_{0,2}^{\mathrm{JT}}(\beta_1, \beta_2) = \frac{\sqrt{\beta_1\beta_2}}{2\pi(\beta_1+\beta_2)}$, the Saad–Shenker–Stanford (`arXiv:1903.11115`) conventions used here are $\gamma = \frac{1}{2}$, $\alpha = 1$, with spectral curve $y_{\mathrm{JT}}(z) = \frac{\sin(2\pi z)}{4\pi}$. Under the geodesic length rescaling $b_i = 2 l_i$,
$$b_i\,db_i\,Z_{\mathrm{Sch}}^{\mathrm{trumpet, SSS}}(\beta_i, b_i) = (4 l_i\,dl_i)\,\frac{e^{-l_i^2/\beta_i}}{2\sqrt{\pi\beta_i}} = 2\, l_i\,dl_i\,Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta_i, l_i).$$
Therefore:
- **Double trumpet ($g=0, n=2$):**
  $$Z_{0,2}^{\mathrm{JT}}(\beta_1, \beta_2) = \int_0^\infty l\,dl\,Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta_1, l)\,Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta_2, l) = \frac{\sqrt{\beta_1\beta_2}}{2\pi(\beta_1 + \beta_2)}. \tag{1.8}$$
- **Genus-one tadpole ($g=1, n=1$):** Using $\widetilde{V}_{1,1}(b) = \frac{1}{48}(b^2 + 4\pi^2)$,
  $$Z_{1,1}^{\mathrm{JT}}(\beta) = \int_0^\infty b\,db\,\widetilde{V}_{1,1}(b)\,\frac{e^{-b^2/(4\beta)}}{\sqrt{4\pi\beta}} = \frac{\beta^{3/2}}{12\sqrt{\pi}} + \frac{\pi^{3/2}\beta^{1/2}}{12}. \tag{1.9}$$
- **Genus-one two-boundary amplitude ($g=1, n=2$):** Using the exact Weil–Petersson volume $V_{1,2}(b_1, b_2) = \frac{1}{192}(4\pi^2 + b_1^2 + b_2^2)(12\pi^2 + b_1^2 + b_2^2)$, the rescaled geodesic-length kernel is
  $$\widetilde{V}_{1,2}(l_1, l_2) \equiv 4\,V_{1,2}(2l_1, 2l_2) = \frac{1}{3}\big(\pi^2 + l_1^2 + l_2^2\big)\big(3\pi^2 + l_1^2 + l_2^2\big) = \frac{1}{3}(l_1^2 + l_2^2)^2 + \frac{4\pi^2}{3}(l_1^2 + l_2^2) + \pi^4, \tag{1.10}$$
  and exact Gaussian integration gives:
  $$Z_{1,2}^{\mathrm{JT}}(\beta_1, \beta_2) = \int_0^\infty l_1\,dl_1 \int_0^\infty l_2\,dl_2\,\widetilde{V}_{1,2}(l_1, l_2)\,Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta_1, l_1)\,Z_{\mathrm{Sch}}^{\mathrm{t}}(\beta_2, l_2) = \frac{\sqrt{\beta_1\beta_2}}{12\pi}\Big[2\big(\beta_1^2 + \beta_1\beta_2 + \beta_2^2\big) + 4\pi^2(\beta_1 + \beta_2) + 3\pi^4\Big]. \tag{1.11}$$


## A support obstruction for two-length constructions

Consider the following class. Absorb all stability factors, twists, repetitions, subtractions and smoothing in a temperature-independent coefficient distribution $K$ on $x=l_1^2,\ y=l_2^2\ge0$. Require exponential damping $e^{-a(x+y)}K$ to be tempered for every $a>0$. This allows locally finite measures of subexponential growth in squared lengths and finite derivatives. Suppose the extracted genus coefficient has the form
$$
 Z(\beta_1,\beta_2)=\frac{\langle K,e^{-x/\beta_1-y/\beta_2}\rangle}{\pi\sqrt{\beta_1\beta_2}}.
$$
For a scaling limit, $K$ is the limiting coefficient after subtraction of lower orders, with convergence against compact tests and damped exponentials assumed. No claim is made that any particular orbit expansion has this limit.

**Theorem.** Equality with (1.11) throughout any open rectangle of positive temperatures holds exactly when the limiting distribution is
$$
 K_{\rm JT}=\tfrac1{12}(\pi^2+x+y)(3\pi^2+x+y)\,dx\,dy .
$$
Indeed $l\,dl=dx/2$, which gives sufficiency by (1.10). Put $s_i=1/\beta_i$. The double Laplace transform of the difference is holomorphic in the right half-planes by exponential damping. Apply the identity theorem in each variable in turn. Its values at $s_j=a+i\xi_j$ give the Fourier transform of the damped distribution, so injectivity proves necessity.

Consequently the following classes fail, even with signed weights.

* Every coefficient supported on a closed subset missing an open patch in the positive quadrant. For example a fixed band about the diagonal, or any locally finite collection of repetition rays leaving such a patch, cannot work. The same applies to a family of shrinking correlation bands whose rescaled subtracted distributions converge as specified above. Tests supported away from the diagonal eventually give zero. Multiplying by an arbitrarily large entropy factor does not change that support conclusion.
* Every sum of at most two separated channels $a_j(x)b_j(y)$, even after a limit with convergence of the three-by-three temperature samples below. This second obstruction does not require the support hypothesis. Divide the target by $\sqrt{\beta_1\beta_2}/(12\pi)$. The coefficient matrix in the basis $1,\beta,\beta^2$ is
$$
 C=\begin{pmatrix}3\pi^4&4\pi^2&2\\4\pi^2&2&0\\2&0&0\end{pmatrix},\qquad\det C=-8.
$$
At three distinct positive temperatures the sampled determinant equals $-8$ times the squared Vandermonde. Rank two cannot attain this even in the limit. In addition a standalone positive semidefinite covariance cannot be the genus coefficient because the determinant is negative. A signed perturbation of a positive covariance need not satisfy this restriction.
* For a purely diagonal **measure** the rescaled data $\pi\sqrt{\beta_1\beta_2}\, Z$ depend only on $s_1+s_2$. Thus the two pairs $(1,1)$ and $(2,2/3)$ give an explicit error floor. At least one error in these rescaled data is at least half the nonzero target difference printed by the check. In contrast the same diagnostic applied to the double trumpet yields $1/[2(s_1+s_2)]$, consistent with a diagonal measure.

All tests concern finite positive temperatures after taking the required coefficient limit. A fixed-manifold high-temperature argument would probe lengths below the systole and is unnecessary. Neither a vanishing one-boundary correction nor the leading late-time result determines this two-point kernel. Long-range correlations, temperature-dependent filters, a signed rank-three completion and schemes without the assumed limiting kernel are outside the exclusions. No small-momentum use of a bulk form factor, finite-temperature crossover prediction or encounter pole extrapolation is made.


## Scope of the conclusion

Necessary conditions for the orientable two-boundary coefficient beyond the universal regime. Whether a single manifold can produce the required nonlocal signed correction remains open. Universal-regime agreement is credited to Sec. VII of the source paper.

[Sources and reproduction](README.md)
