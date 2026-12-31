# PC-8647 · A revised critical-string spectrum and a normalization-independent shape test

**Partial result.** A shape diagnostic only. The decomposition into thin-string motion, core motion, bound modes and other sources remains unidentifiable from this test.

I redigitized the black line, optimized the normalization analytically, and withdraw the origin fractions, parameter-free claim and former numerical fits.

## Figure audit

Use [Zhao, Bian and Shu, Fig. 2, page 4](https://arxiv.org/pdf/2507.00685v2#page=4). The script reads the black solid data path from the vector PDF, excluding point markers, legend and axes. In a 576 dpi chart crop offset by (700,2950) pixels the log axes are calibrated by $X=(i-1413)/612$, $Y=-3+(734-j)/365$. Piecewise linear interpolation in X,Y gives the following values.

|k/mₛ|.07|.10|.15|.20|.30|.45|.55|.70|1|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|1000 Ω|.688|.783|1.073|1.324|2.206|2.585|2.188|1.578|.825|

The maximum over the plotted path vertices is near (.349,.00289). The labels for the powers .92 and −1.49 refer to the e=.0005 and e=.05 curves, respectively. Neither slope is assigned to the critical black branch.

## Free normalization

The packaged metric is the RMS of $(\log O_i-\log M_i)/\log O_i$ on the positive observations in the stated units. For $M_i=Cs_i$, differentiation gives the unique optimum $\log C$ as the weighted mean of $\log(O_i/s_i)$ with weights $1/(\log O_i)^2$. The original normalization scan hit its upper endpoint. Applying the formula to the same pure shape yields C=.025506 and discrepancy .20820. The hybrid example keeps the earlier chosen amplitudes .0025 and .004, turnover 8, exponent 2.50, bound-mode strength .55 and width .30. It gives .04946 on the revised data. Offsetting the log-axis origins by all four combinations of ±2 pixels gives .2064–.2101 for the optimized pure shape and .0472–.0517 for the hybrid (rounded out). This is a calibration check, without a statistical error model or complexity penalty.

## Limits

The previous e=.05 exercise also changed the exponent and removed the bound-mode term. I withdraw it as a parameter-transfer test. The historical fit outputs .0438 and .0451 concern the old data and .0766 concerns a separate finite lattice example. None enters the new shape comparison. A spatial mask at the core also contains the stress of translating strings. For two coherent stresses the spectrum contains a cross term as well as two auto terms. Neither a mask fraction nor subtraction from a fitted template measures a physical power partition without extra observables.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008647/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15476#issuecomment-8232580110) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/4c832a8baca302307a02270c469b087f29f87807/problems/cosmology/PC-008647-abelian-higgs-gw-discrepancy) · [Sources and checks](README.md)
