# PC-11320 · A flux-independent recoil test separating the two neutrino–electron coupling regions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Resolving the vector-axial neutral-current coupling degeneracy with neutrino-electron elastic scattering](https://openrsi.foundation/openrsi-physics/commons/p/PC-011320/)

**Partial result**

Two reflected recoil windows at an argon-37 neutrino source give disjoint asymmetry ranges for the two reported coupling rectangles. I give a sufficient accuracy criterion on the full folded yields, including momentum-dependent corrections, and a conditional count test independent of source normalization.

This is a proposed experiment and an analytic separation theorem, without new event data. The correction tolerance is a requirement to verify with calibrated templates. Neither the statistical precision nor detector performance is asserted to have been achieved, and no conclusion about the branch realized in nature is drawn.

## Observable and conventions

Use a short-baseline electron-neutrino source with the $^{37}$Ar electron-capture lines near 811 and 813 keV. Their proximity permits the **same physical recoil cuts** for both lines. Consider elastic events only. The analysis below assumes a pure incident electron flavor or a constrained contamination included in the error budget.

Let $v=\tilde g_V^{\nu e}(M_Z)$ and $a=g_A^{\nu e}$. Define
$$d(T)=\delta\tilde g_{V,\mathrm{SM}}(-2m_e T)+
\frac{\sqrt2\pi\alpha}{3G_F}\langle r^2_{\nu_e}\rangle_{\mathrm{SM}}F_{\nu_e}(-2m_eT),$$
using the spacelike convention for the form factor. The vector and axial couplings on the electron line are $V=1+v+d(T)$ and $A=1+a$. In particular the charged current cancels from $D=V-A$ but contributes **two** units to $L=V+A$. Only the two neutral-current parameters are varied. The radiative functions are not interchanged between the two branches.

For the analytic reference shape set $d_0=-0.0043$, the difference between the quoted low-energy electron value $0.9524$ and $1-0.0433$. Below I give a criterion on the exact spectra relative to that reference. Denote $D_0/L_0$ by $u$. Let $T_*=0.618$ MeV, $y=T/T_*$, $\alpha_E=T_*/E$, $\beta_E=m_eT_*/(2E^2)$. For both lines the windows
$$W_l=[0.1,0.3],\qquad W_h=[0.7,0.9]$$
in $y$ are contained in the physical interval ending at $2E^2/[(m_e+2E)T_*]$. In the free-electron reference the differential rate divided by its common prefactor and $L_0^2$ is
$$w(y)=1+u^2(1-\alpha_E y)^2-2\beta_Eu y.$$
The last term retains the electron mass. At high energy dropping this term restores a sign ambiguity.

## Uniform separation

Write $l,h$ for means of $w$ on the two windows and $A_b=(l-h)/(l+h)$. The mean difference in $y$ and that in $y^2$ are both $0.6$ by reflection, giving the exact factorization
$$l-h=0.6u\,[2\beta_E+\alpha_E(2-\alpha_E)u].$$
Use $0.23<\beta_E<0.25$ and $0.93<\alpha_E(2-\alpha_E)<1$, which hold throughout the indicated line range. The problem's two enclosing rectangles give
$$
0.25<u<0.36\quad\text{on the SM-like branch},\qquad
-0.39<u<-0.20\quad\text{on the swapped branch}.
$$
These bounds also follow by taking independent extrema of numerator and positive denominator in each rectangle. They do not require the likelihood contours to fill the rectangles.

On the first branch $l-h>0.6(0.25)(0.46+0.93\cdot0.25)$ while $l+h\le2(1+0.36^2)$. This gives $A_b>0.045$. On the second put $s=-u$. Then $h-l\ge0.6s(0.46-s)$, whose minimum over $[0.20,0.39]$ occurs at an endpoint and is at least $0.6\cdot0.39\cdot0.07$. Also $l+h\le2(1+0.39^2+0.5\cdot0.39)$. Hence $A_b<-0.006$. The two-line asymmetry is a convex combination with weights proportional to the sums of line yields. These inequalities hold for arbitrary nonnegative intensities and unknown overall normalization.

## A condition for use with full radiative and detector corrections

For each line use the predicted folded signal in bin $b$,
$$
S_b(E)=\int dT\,\mathcal R_b(T,E)Z_{\rm eff}(T)
\left[L(T)^2+D(T)^2(1-T/E)^2-L(T)D(T)m_e T/E^2\right]+S_b^{\rm extra}(E).
$$
Here the response includes resolution, efficiency and the observed-energy definition. $S_b^{\rm extra}$ stands for the remaining radiative and binding contributions in the same units, including migration by real photons when appropriate. Do not count corrections already included in $d(T)$ again. External background calibration can be used to bound the contamination of these expected counts.

A conservative sufficient condition is that for each branch point and line, after a common positive rescaling, each of the two yields differs from its reference by at most a fraction $\varepsilon=0.015$. The common rescaling may depend on the line. Equivalently the high/low yield ratio relative to reference must lie between $(1-\varepsilon)/(1+\varepsilon)$ and its reciprocal. This is a condition on the differential response. It makes no absolute flux requirement.

There is a direct check on the running component alone. Put $M_{11}=1,M_{22}=(1-T/E)^2,M_{12}=M_{21}=-m_eT/(2E^2)$. The matrix is positive semidefinite up to the endpoint. The coupling shift is $(d-d_0)(1,1)$ with $M$-norm at most $\sqrt2|d-d_0|$. If the reference differential quadratic form is $w L_0^2$, the fractional change is bounded by $2b+b^2$ with $b=\sqrt2|d-d_0|/(|L_0|\sqrt{w})$. The displayed bounds imply $L_0>1.33$ and $w>0.82$ on the bins. The same inequality applied pointwise before binning tests any chosen one-loop implementation. Detector and background effects still need separate bounds or joint folding. A failed tolerance check calls for direct profiling of the exact folded ratios.

## Decision with a controlled sample size

Multiplying the two expected counts by $1+\delta_l,1+\delta_h$ shifts $A_b$ by at most $\varepsilon/(1-\varepsilon)$. Indeed the numerator of the shift after bringing to a common denominator is $2lh(\delta_l-\delta_h)$ and $4lh\le(l+h)^2$. With the stated tolerance the true asymmetries lie above $0.029$ or below $0.010$. Use the threshold $0.020$.

For independent Poisson counts, conditional on their total $N$ the low-bin count is binomial with success probability $(1+A_b)/2$. Test with $(N_l-N_h)/N$ at the stated threshold. In either branch the probability of the wrong assignment at a fixed total is bounded by $\exp[-N(0.009)^2/2]$ by the one-sided Hoeffding bound. Thus $N\ge2\log(1/\gamma)/(0.009)^2$ suffices for error $\gamma$ under the model. This bound is deliberately conservative. It concerns the two reported regions and does not convert their original confidence levels into certainty that the truth belongs to one of them. Use actual nonnegative counts for this bound. Background-subtracted signed counts instead require their joint likelihood.

The shape test therefore separates the reported solutions under an explicit calibration specification, with no charged-lepton collider factorization assumption. A measurement and a demonstration of the systematic precision remain necessary to choose the physical branch.

[Supplementary check](../11320_check.py)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011320/)

- [Official PC-011320 problem](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/566.json).
- [Standard Model Tested with Neutrinos, Eqs. (1)–(4)](https://arxiv.org/pdf/2504.05272).
- [Source line energies in the light sterile neutrino white paper](https://doi.org/10.1088/1361-6471/ad307f).

## Prior work on this problem

The fit of arXiv:2504.05272 supplies the effective-coupling convention and allowed regions. Electron-capture sources are established. I derive a closed two-window separation over both full rectangular envelopes, independent of the intensities of the two argon lines, with an explicit distortion budget. No earlier solution appeared under this question ID.
