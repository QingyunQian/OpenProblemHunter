# PC-15500 · Relaxation bounds and finite-size stiffness reversals in a localized-mode model

**Partial result.** Finite grids and the static reduction do not establish a microscopic percolation threshold, a local current cap or monotone suppression at fixed mean coupling.

The revised audit checks each printed row instead of relying on suite pass messages. The relaxation identity gives a separate criterion for comparing two systems.

## Which bound survives?

For unit twist write the second variation as \(K+2g^Tx+x^THx\) in relaxed coordinates, using a common normalization. Stability gives \(H\succeq0\), and a finite minimum requires \(g\perp\ker H\). Completing the square then gives
\[
D=K-g^TH^+g,\qquad
D-D_u=(K-K_u)-(g^TH^+g-g_u^TH_u^+g_u).
\]
The first identity bounds the physical stiffness by its own bare value. The second is a necessary and sufficient comparison on stable branches. Equality of the mean interaction does not fix either difference. For a trial relaxation with residual \(r=g+Hx\) its excess energy is exactly \(r^TH^+r\), bounded by \(\|r\|^2/\lambda_{\min}^+(H)\) when a positive eigenvalue exists. A small residual alone becomes uninformative near soft modes.

## Audit of [archived rows](verification_output.txt)

* 4A, L=12, T=0.05. The ratio is 1 at zero disorder, 1.005 at 0.5, and 0.903, 0.739, 0.745, 0.674, 0.686 at 1 through 3 in half steps. No interpolation or significance claim is implied.
* 4B at disorder 2.5. Across the eight entries through T=0.13 the ratio spans 0.661–0.858. At L=10, T=0.16 the numerator 0.08937 exceeds the denominator 0.04721. Each printed cut bound in these two suites exceeds the bare value and cannot diagnose weak-link limitation.
* The Kirchhoff approximation has useful averages in 4A/B but misses 0.0382 with 0.0156 in Suite 1, 0.0169 with 0.0317 in 3B at R=10 and 0.0534 with 0.0446 in 4C. It has no general error guarantee here.
* 6C prescribes inner and outer weights 1 and 0.02 and effective radius 2.2 by hand. At coverage parameter 1.11 relaxation is 54.2%. The gains at 1.48 and 2.08 are 21.46 and 33.73. This describes a crossover of an auxiliary network. It cannot locate a thermodynamic transition or supply Theorem 5.
* For the 48-square grid the core ratios 2.0750 and 2.1804 exceed the continuum disk expression \(2\rho/(\rho+1)\) by 8.94% and 10.11%. The old 2.5% test concerned bulk stiffness alone. The finite-grid cap of two is false. At peak couplings 4.07, 6.09 and 6.21 in Suite 3A the core/background ratios 1.164, 1.083 and 1.085 also refute the proposed sufficient condition for local suppression.

The printed summaries in the old output are superseded by these row-level comparisons.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015500/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14239#issuecomment-8210784573) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/4403abb87a4fd2063d067a4c7a2a623110a249da/problems/condensed-matter/PC-015500-ysyk-localized-boson-stiffness) · [Sources and checks](README.md)
