# PC-11575 · Dependence of the boson-peak conversion test on the length proxy

**Partial result.** Conditional on proxy choice, variance estimate and scattering regime. OTP shear fluctuations remain untested.

I include the alternative length relation of Voylov et al., recompute both endpoint requirements and separate variance from radius evidence.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## What can be tested

Only glycerol has a shear-variance comparison here. It challenges the amplitude-only explanation with the susceptibility length and the stated Rayleigh assumptions. For OTP the variance series is missing. A diffraction-radius diagnostic is separate and conditional on identifying the elastic radius with inverse diffraction width.

All ratios below use the corresponding value at $T_g$ as denominator. Write $x=T/T_g$, $W=(c_t/\nu_{\rm BP})/(c_t/\nu_{\rm BP})_g$, and $H=L_{\rm het}/L_{{\rm het},g}$ for the susceptibility-based estimate in [Fragiadakis, Casalini and Roland](https://arxiv.org/pdf/1109.0167), Eqs. (3)–(5) and Fig. 3. Their curves are for ambient pressure, above the transition. Put $s=S(T)/S(T_g)$. The identification requires $s=H/W$ whatever the absolute conversion at $T_g$.

## How much change is needed?

Using the measured common range, interpolating only between plotted points, gives the following approximate values.

| Liquid | $x$ | $W$ | $H$ | required $s$ | $s^{-3}$ |
|---|---:|---:|---:|---:|---:|
| glycerol | 1.101 | 0.995 | 0.740 | 0.744 | 2.43 |
| glycerol | 1.226 | 0.995 | 0.580 | 0.583 | 5.05 |
| OTP | 1.047 | 1.032 | 0.787 | 0.763 | 2.25 |
| OTP | 1.081 | 1.049 | 0.727 | 0.693 | 3.01 |

The inputs are marker centers on a rendering 1330 pixels high. The axes obey $x=1+(p_x-260)/825$ and $Y=1+(244.5-p_y)/375$ with image origin at top left. Circles denote glycerol and squares OTP. Open markers give $H$, filled markers $W$. For the final glycerol row the open marker is at $(446.5,402)$ and the two bracketing filled markers are at $(433,244.5)$ and $(455,247.5)$. For the final OTP row the filled marker is at $(327,226)$ and open markers bracket it at $(321,341.5)$ and $(332,351.5)$. Other positions are given in the script. Avoiding overlapping markers near the origin leaves ten glycerol and eight OTP comparisons including the interpolated endpoint. The last decimals indicate computational precision.

A sensitivity check deliberately raises each final $H$ by 0.02 and lowers $W$ to 0.88, roughly the lower edge or below the displayed error bars. Then $s$ is still at most 0.682 and 0.849 respectively. These are stress tests of the plot readings. Experimental systematics of $H$, including the approximation to the four-point susceptibility, are distinct and could be larger.

## Testing elastic fluctuations

Write $V=\langle(\delta G/\bar G)^2\rangle$ for relative shear-modulus variance on a specified structural scale $R$. In three dimensions the spatial covariance $Vf(r/R)$ has a small-wave-number spectral density proportional to $V R^3$ for fixed integrable shape with nonzero integral. In a Born scattering estimate the inverse mean free path thus goes as $A V R^3 k^4$ in the Rayleigh regime. Equivalently the disorder coefficient in [Schirmacher and Ruocco, Sec. II B, Eqs. (8)–(9)](https://arxiv.org/pdf/2009.05970) contains variance times a volume. $A$ includes the dimensionless shape, polarization and speed ratios.

For a quantitative benchmark take the transverse Ioffe–Regel criterion $\ell_{\rm mfp}^{-1}/k=\text{constant}$ at the peak and continue this Rayleigh estimate to that scale. If the fraction of total inverse mean free path from this channel is $f_e$, the result is

$$
W^3=\frac{V}{V_g}\left(\frac{R}{R_g}\right)^3
\frac{A/f_e}{(A/f_e)_g}.
$$

Thus an amplitude-only correction with $R/R_g=H$ and fixed $A/f_e$ requires $V/V_g=s^{-3}$, the last column above. This approximation provides a sensitivity scale. The Rayleigh law is a low-frequency expansion and can have finite-wave-number corrections at the peak. A separate check below eliminates the scattering law entirely.

**Glycerol.** A useful source for the actual interval is [Novikov, Dobrynina and Zaitseva, Yenisei Photonics 2024, printed pp. 78–79, Fig. 1](https://efir.sfu-kras.ru/downloads/abstracts-yeph-2024-t1.pdf). Their inversion uses the boson-peak spectrum, sound speeds and a diffraction radius, accounting for relaxational damping. The vertical axis is a *mean square*, so the following readings require no additional squaring.

| $T$ (K) | 190 | 200 | 210 | 220 | 230 | 240 |
|---|---:|---:|---:|---:|---:|---:|
| $V$ | 0.101 | 0.105 | 0.102 | 0.104 | 0.101 | 0.099 |

The 1670-pixel rendering has $V=0.12(615-p_y)/269.5$. These points bracket the relevant warm endpoint whether one takes $T_g$ as 186 or 191 K. The text gives about 0.10 at the transition. Even taking the most favorable pair anywhere in this table, with an extra 0.002 vertical allowance in either direction, permits only a factor of 1.10 in $V$. This gives $s\gtrsim0.968$ under the amplitude-only estimate. The actual requirement is about 0.583. At $V_g=0.10$ the inferred variance would have to reach about 0.51. Such a large required value would itself strain weak scattering. With the stressed readings the required **ratio** is still 3.15. Even allowing the 1.10 variance ratio, a further factor of at least 2.86 would be needed from $A/f_e$.

The same discrepancy has a sign test. From 200 to 230 K the central variance declines while the required $s$ falls strongly. A conversion decreasing monotonically with variance would move in the opposite direction. The characteristic decline above 250 K discussed in [Novikov's journal abstract](https://pubmed.ncbi.nlm.nih.gov/39087539/) occurs beyond this comparison. The inversion is model-dependent and uses diffraction information. It is not an independent local mechanical measurement.

## Independent test with no Rayleigh extrapolation

Use the structural-radius assignment of the published inversion, $R\propto 2\pi/\Delta Q$, where $\Delta Q$ is the main diffraction peak width. For any detailed elastic inversion consistent with that input, its own conversion must give

$$
s_{\rm el}=\frac{1}{W q},\qquad
q=\frac{\Delta Q(T)}{\Delta Q(T_g)},\qquad
\frac{s_{\rm el}}{s_{\rm req}}=\frac{1}{qH}.
$$

The uncertainty in the shared wavelength cancels. Tuning a line shape or damping term while reproducing the same wavelength and structural radius cannot repair a failed $qH=1$. This also avoids counting the inversion and the diffraction result as two independent measurements of the variance.

[Voylov et al., Fig. 2 and Table 1](https://link.aps.org/accepted/10.1103/PhysRevE.94.060603) use the nearly frozen width near $0.9T_g$ as a proxy for $T_g$ and tabulate liquid widths near $1.3T_g$. The accepted manuscript's glycerol entry prints 0.048 for the cold width. This is internally inconsistent. The hot width 0.53 and reported 10.4% growth imply 0.480, independently consistent with the Fig. 2 green diamond at $\Delta Q/Q_{\max}\simeq0.307$ and $Q_{\max}=1.56$ inverse angstroms. I explicitly use 0.480 and retain the printed absolute uncertainty 0.015. For OTP I use the two printed widths rather than the rounded percent.

| Liquid | cold and hot widths in inverse angstroms | $q$ near 1.3 | maximum using quoted endpoint errors | $q$ needed already at last common point |
|---|---|---:|---:|---:|
| glycerol | $0.480\pm0.015,\ 0.53\pm0.01$ | 1.104 | 1.161 | 1.724 |
| OTP | $0.41\pm0.03,\ 0.52\pm0.02$ | 1.268 | 1.421 | 1.376 |

With monotone broadening, glycerol must retain at least 0.861 of the structural radius even at the extreme endpoints. The relaxation proxy retains only 0.580. For OTP the central widths give a floor of 0.788 against 0.727. The extreme width errors **can** overlap the last common OTP point if almost all the change occurs immediately. A linear interpolation of width from $T_g$ to $1.3T_g$ gives $s_{\rm el}=0.932$ and 0.888 respectively, far above 0.583 and 0.693. This interpolation is a diagnostic, not an extra observation.

One can strengthen the OTP test without extrapolating any vibrational data. At the additional open square $(352,380)$, $x=1.112$ and $H=0.639$. Equality of the lengths would require $q=1.566$. Even the extreme monotone width envelope gives $H\ge1/1.421=0.704$, above 0.659 after the plot allowance. This last comparison probes continuation of the proposed common structural length over the relaxation data. It lies just outside the joint wavelength coverage. Direct OTP measurements of shear variance would be useful, especially to check a different assignment of $R$.

## Why the relaxation estimate falls

The two probes weight distinct physics. A vibrational scale follows elastic correlations of a structure that changes little during one oscillation. Its frequency can soften along with $c_t$ while $W$ barely changes. The equilibrium relaxation proxy is especially sensitive to the *slope* of the structural clock. In the stretched-exponential approximation of Fragiadakis et al.,

$$
L_\chi\propto (V_m/\Delta c_p)^{1/3}
\left(\beta\left|d\ln\tau/d\ln T\right|\right)^{2/3}.
$$

Here $V_m$ is molecular volume and $\beta$ the stretch exponent. As a check independent of the elastic data, keep the slowly varying prefactors fixed and use $\ln\tau=\mathrm{const}+B/(T-T_0)$. This predicts

$$
H_{\rm VFT}=\left[x\left(\frac{1-z}{x-z}\right)^2\right]^{2/3},
\qquad z=T_0/T_g .
$$

With $z=111/191$ and $169/246$ from [Hong, Table 6.1](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=akron1272292766&disposition=inline), the endpoint predictions are 0.644 and 0.775. RMS discrepancies over the common comparisons are 0.054 and 0.055 in units of the respective transition lengths. This accounts for the scale and direction of the fall without fitting any conversion parameters. The residual is systematic. The approximation suppresses changes in heat capacity, molecular volume, stretching and deviations from the assumed clock. It explains an estimator constructed from relaxation data and therefore cannot independently validate its microscopic spatial interpretation.


## Dependence on the cooperative-length definition

Voylov et al. in Eq. (3) and Fig. 4a report agreement between the Adam–Gibbs cooperative length ratio at $1.3T_g$ and the diffraction-length ratio. That empirical comparison is important evidence for an alternative proxy. For the VFT law $\log(\tau/\tau_0)\propto1/(T-T_0)$ and the Adam–Gibbs prescription $L^3\propto1/S_c\propto T\log(\tau/\tau_0)$, the normalized length is
$$
 H_{\rm AG}=[x(1-z)/(x-z)]^{1/3},\qquad z=T_0/T_g .
$$
At the actual endpoints of common coverage, using the same $W$ values, the two lengths become .92688 and .95041. The variance ratios $(W/H_{\rm AG})^3$ are 1.2374 and 1.3459, substantially smaller than 5.05 and 3.01 for the susceptibility proxy. These are evaluations of a VFT model at the endpoints, not direct diffraction measurements there. The glycerol central requirement still exceeds the stressed measured range 1.1011 within the displayed assumptions. I cannot infer a variance failure for OTP. No argument here selects one cooperative-length prescription uniquely.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-011575/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14178#issuecomment-8210009975) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/423adc5f281952896557edfac4342664e0651fc5/problems/condensed-matter/PC-011575-elastic-conversion) · [Sources and checks](README.md)
