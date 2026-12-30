# PC-15887 · A conditional EOM subtraction and its sensitivity in radiative leptonic B decay

**Partial result.** An algebraic consistency and sensitivity result. I withdraw the diagrammatic matching claims and all assertions of complete subleading-power coverage or improved theory uncertainty.

The review located the wrong constant in mech_D_E. The audit computes the exact rational difference before expansion and reruns all conditional tables with two photon-energy quadratures. No diagram calculation or Ward-identity verification is represented by these tests.

## Subtraction before expansion

Treat the following bare scalar coefficients as hypotheses only. With $t=\epsilon$ the inputs for the transverse second derivative, leading term and longitudinal equation-of-motion subtraction are
$$
 g=\frac{t^4+2t^3-4t^2-2t+2}{t^2(t-1)(2t-1)},\quad
 p=\frac{t^2+4t-2}{t^2(2t-1)},\quad
 n=\frac{t^2+4t-3}{t(2t-1)}.
$$
Putting the terms over a common denominator cancels the double pole and gives
$$g-p-n=\frac{1-2t^2}{t(1-t)(1-2t)}=\frac1t+3+O(t).$$
The common prefactor is $1-tL_p+O(t^2)$. Thus no common quadratic normalization affects this finite difference. Minimal pole subtraction leaves $3-L_p$. In particular the old implementation differs by six units before multiplication by $\alpha_s C_F/(4\pi)$. As mechanism D enters both form factors equally, this error cancels from their difference at fixed inputs but changes the integrated rate. Explicitly, if both real form factors increase by $d$, the change in their sum of squares is $2d(F_V+F_A)+2d^2$.

## Conditional recalculation

[audit.py](audit.py) checks both exact limits, replaces exactly one occurrence inside the archived numerical function at runtime and prints the entire numerical table for 6 and 12 Gauss nodes in photon energy. **Running the historical verify_all.py by itself still reproduces the superseded sign.** The current numbers come exclusively from [audit.txt](audit.txt). For the exponential input with $\lambda_B=.350$ GeV at $E_\gamma=1.50$ GeV the paired values of $F_V$ are .6163 and .6103 and of $F_A$ .3788 and .4191. The partial branching fractions at the 1.50 GeV cut in units of one millionth at order 12 are

| profile | prior treatment | switched terms | inferred shift in MeV at target 1.5 | at target 1.0 |
|---|---:|---:|---:|---:|
|exponential|1.667|1.715|5.8|8.2|
|local duality|1.632|1.679|5.8|8.3|
|two parameter|1.648|1.696|5.8|8.3|

The three sampled hard-collinear scales give a vector NLP spread .0028 changing to .0170. This widens despite the small net rate change. The comparison controls neither missing diagrams nor factorization error. No independent diagram engine is available. In particular the $\Psi_4$ jet, finite adjoint $\widetilde\Psi_4$ term, kinetic and chromomagnetic insertions and three-particle photon matching are **not** derived. Neither the above algebra nor a numerical scale scan can establish any of those coefficients.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015887/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14232#issuecomment-8210782358) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/816de6d2621eb8c0e907d025dff06e28f270b57c/problems/high-energy/PC-015887-b-gamma-lnu-nlp-oneloop-qcd) · [Sources and checks](README.md)
