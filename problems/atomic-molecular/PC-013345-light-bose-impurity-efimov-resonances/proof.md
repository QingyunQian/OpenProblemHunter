# PC-13345 · Finite-range detuning and linewidth sensitivity for a light Bose impurity

**Partial result.** I withdraw the Suite 5B and 5C survival tables and all confirmed tetramer-width or complete-resolution claims. There is no mixture-specific survival verdict.

I specify the softened Born–Oppenheimer surface and shifts, compare with Blume Table III and separate the Gaussian rotation test from the softened model.

## Suite 3C model

In the Born–Oppenheimer approximation take $\hbar=m_B=1$, $m_B/m_I=133/6$ and $\mu=m_I m_B/(m_I+m_B)$. The effective Hamiltonian for $j=2,3$ heavy bosons after removing their center of mass is
$$
 H_j=-\tfrac12\sum_{i=1}^j\nabla_i^2\big|_{\rm relative}
          - k(\mathbf R)^2/(2\mu).
$$
There is no direct boson–boson interaction ($a_{BB}=0$). The light-particle binding wave number uses the attractive branch of $k-1/a_{IB}=\lambda_{\max}(G(k))$, with zero diagonal and off-diagonal matrix elements $e^{-k d_{il}}/d_{il}$, where $d_{il}=\sqrt{|\mathbf R_i-\mathbf R_l|^2+r_c^2}$. Thus for two centers $k=1/a_{IB}+W(\exp[-d/a_{IB}])/d$ with $W$ the principal Lambert function. For three the characteristic polynomial for $k-1/a_{IB}$ has linear coefficient minus the sum of squares of the three couplings and constant minus twice their product. This specifies the short-distance softening in bo_eps2 and bo_eps3 of verify_all.py. The reduced-mass convention and neglect of nonadiabatic corrections to the light surface are model choices.

$E_d=-1/(2\mu a_{IB}^2)$ and $E_{3,1}$ is the first excited two-boson–impurity trimer energy below $E_d$. Suite 3C uses seven heavy hyperspherical channels. The energy $E_{\rm bare}$ is the selected closed-channel eigenvalue below $E_{3,1}$ before coupling to the deep channel. $E_r$ is the real part of the resulting four-body pole $E_r-i\Gamma/2$, with channel 0 open and 1–6 retained as closed channels. Binding energies here are **negative**. With $b=E_r/E_{3,1}$, $\delta=(E_r-E_{\rm bare})/|E_{3,1}|$, $w=(\Gamma/2)/|E_{3,1}|$, positive shift means less bound. The [recorded output](verification_output.txt) gives

|$a_{IB}/r_c$|$b$|$\delta$|$w$|
|---:|---:|---:|---:|
|∞|2.01942|.03661|.01386|
|80|1.74068|.02740|.01133|
|40|1.57788|.02204|.01014|
|20|1.39418|.01688|.00876|
|12|1.26918|.01288|.00546|
|8|1.18801|.00732|.00436|

## Unitarity comparison and accuracy

[Blume, Phys. Rev. A 99, 013613 (2019), Table III](https://arxiv.org/pdf/1901.03542) gives $(b,w)=(2.19,.009)$ for the deeper resonance tied to the first excited trimer, and $(2.08,.020)$ with the second excited trimer as reference. Relative to the first, Suite 3C is about 7.8% lower in energy ratio and 54% higher in half-width. The second is a different level. Its closer energy ratio cannot be used as an error estimate. Even the small spread of the five- through nine-channel results in Suite 3B probes only one numerical truncation. It does not bound the change of potential or light-surface approximation. I claim a trend and conditional budget within this model only. At finite positive scattering length the shift and half-width both decrease as the ratio drops from 80 to 8, but the detuning shrinks too. There is no calibrated precision for actual finite-range widths.

## Conditional diagnostic

The dimensionless quality factor $(b-1)/(2w)$ varies nonmonotonically in the five finite rows. If an external full broadening \(W\ge0\) in dimer units adds to the intrinsic width and \(z=|E_{3,1}|/|E_d|\), a unit quality threshold in this model is equivalent to \(W\le z(b-1-2w)\). At 20 the right side is about 1.34 while at 8 it is only 0.308. This is a conditional resolution budget with a specified detuning. Substitution of \(z=3.5\) at 5.4–7.7 lacks support. Even the row at 8 cannot be extrapolated to those mixtures here.

## Discarded inputs

The 0.50 and 0.35 spacings, upper-tetramer gap 0.03, width multipliers, elastic coefficients and intermediate-state matrix entries were assumptions. No 5B or 5C entry is retained. In particular a linewidth test cannot decide survival without a spacing. In a **different** complex-rotation calculation using a Gaussian impurity potential with its own range $r_0$, at $a_{IB}/r_0=25$ the normalized half-widths for angles 0.16, 0.22, 0.28 are 0.0257, 0.0200, 0.0098 with zero repulsion and 0.0230, 0.0164, 0.0012 at 0.8. The endpoint factors are large and neither series demonstrates a stationary pole. No rotated width is used as an independent validation.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013345/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14286#issuecomment-8231019607) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/7b4735c2dc2566685e170e80701dafe1134d5867/problems/atomic-molecular/PC-013345-light-bose-impurity-efimov-resonances) · [Sources and checks](README.md)
