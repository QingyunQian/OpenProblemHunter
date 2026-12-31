# PC-16207 · Catalog bias from the residualized tangent space and reduced projections

**Partial result.** Local least squares and reduced toy waveform projections. The earlier catalog ranking, full-dimensional errors and ghost detection thresholds are withdrawn.

I distinguish assumed prior penalties from measured overlap. I withdraw both isolated-mode thresholds, and label dimension scaling as an untested extrapolation.

## Simultaneous fit

Work in the real noise-whitened inner product. Let A be the fitted bright tangent matrix, B all weak columns jointly, y the modeling error, $P=I-AA^+$ and $W=PB$. Minimizing over the bright coefficients at fixed weak coefficients x leaves $\|Py-Wx\|^2$. The minimum-norm weak solution is $W^+Py$, with information matrix $F=W^TW$. Its squared bias in this metric equals $\|WW^+Py\|^2$. Adding the final squared residual gives $\|Py\|^2$. For overlapping weak blocks this budget cannot be apportioned by summing their separate projections.

There is a sharper completion diagnostic. Let Q project onto the computed weak span. For putative extra columns C, let R project onto the range of $(I-Q)PC$. Since $QR=0$, the extra squared bias is exactly $\|R(I-Q)Py\|^2$. For nonzero Py and reduced fraction κ, the completed fraction squared lies in $[\kappa^2,1]$. Either endpoint is attainable with suitable extra columns if the complementary space is large enough. For every realization the dimension alone cannot decide where it lies.

## Actual projections

From Suite 2B, for redshifted masses $10^5,10^6,10^7$ in solar units, the six-coordinate EMRI factors are (.002131,.002523,.002327) for long inspiral and (.009890,.01093,.01064) near plunge. Suite 2C gives the four-coordinate SOBHB factors for 12, 22 and 35 mHz in rows of increasing mass:

|mass|12|22|35|
|---:|---:|---:|---:|
|1e5|.001356|.0005067|.00006569|
|1e6|.0006897|.0004020|.00009144|
|1e7|1.962e−34|0|0|

The historical multipliers √(14/6) and √(11/4) assume proportional growth of projected power and have no role here. An RMS over phases also cannot specify an individual worst-case bias.

## Prior sensitivity

In the archived Suite 4B, the chosen log volume includes $\rho_{\rm det}^2/2+d\log(\kappa_{\rm ghost}/\rho_{\rm det})$ besides the Fisher normalization. The apparent transition near 16.25 is an assumed criterion. Changing the detection scale changes the prior itself. A predictive odds calculation would fix a normalized prior independently, then evaluate the marginalized likelihood. Suite 4A used overlaps with isolated modes of the true waveform. Those numbers do not test the residual after refitting, so neither the (3,3) nor the (4,4) threshold is retained.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-016207/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14051#issuecomment-8231604465) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/688d4002fa3f01e9c1cad3fa2f90175733782a68/problems/gravitation/PC-016207-lisa-mbhb-residual-contamination) · [Sources and checks](README.md)
