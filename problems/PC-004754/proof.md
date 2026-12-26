# Matched collective peaks, unmatched local spectra

Fix a planar vacuum cavity with optically thick gold mirrors. All waves are normally incident with transverse linear polarization. Use seven identical uniform molecular sheets with no lateral structure, so the dipole on a molecule is proportional to the sheet dipole with the same proportionality everywhere. Consider weak broadband excitation by a unit right-going internal source immediately at the left wall. The observable is the local complex dipole spectrum. This fixes the injected wave independently of changing mirror transmission.

## Self-consistent and independent solutions

Write $x=\omega/\omega_0$, $\lambda_0=756$ nm and measure length in $1/k_0=\lambda_0/(2\pi)$. Take the measured bulk gold constants of [Johnson and Christy](https://doi.org/10.1103/PhysRevB.6.4370) interpolated linearly in wavelength. Set $r=(1-\tilde n)/(1+\tilde n)$, $L=-\arg r(1)$ for bare resonance and $z_j/L=(.08,.23,.38,.50,.62,.77,.92)$. Take a dimensionless sheet susceptibility $a=.003/(1-x^2-.024 i x)$. These are specified linear oscillators, with no claim of a molecular electronic-structure fit.

At each frequency the free outgoing sheet wave is $ixp_j/2$ because the Helmholtz derivative jump is $-x^2p_j$. Summing round trips gives
\[
 D=1-r^2e^{2ixL},\quad f_i=(e^{ixz_i}+r e^{ix(2L-z_i)})/D,
\]
\[
 G_{ij}=\frac{ix}{2D} e^{ix(v-u)}(1+r e^{2ixu})(1+r e^{2ix(L-v)}),\quad
 (u,v)=(\min(z_i,z_j),\max(z_i,z_j)).
\]
Solve $p=a(f+Gp)$ including the diagonal radiative term. As an independent Maxwell benchmark, start with forward and backward amplitudes $(1+rb,b)$, propagate their opposite phases, then add $(ixp_j/2,-ixp_j/2)$ across each sheet. The right boundary requires backward equal to $r$ times forward. Two trial values of $b$ determine the affine solution. This transfer calculation agrees with the Green solve to better than $10^{-9}$ absolute throughout the grid.

## What the calibration can hide

Use a homogeneous coupled cavity and matter pair with equal damping, a common uncoupled center $c$, coupling $g$ and positive half-width $w$. Under cavity driving the common matter response has form
\[
 m(x)=A/[(x-c+iw)^2-g^2].
\]
For collective dipole intensity peaks at $c\pm h$ take $g=\sqrt{h^2+w^2}$, as seen by minimizing the squared denominator. Thus the two peak frequencies match exactly at the measured grid resolution. Fit $A$ by complex projection and $w$ by least squares on the bright average $\bar p$. With norm over sheets and frequencies and $P$ the sheet averaging projector, for **any** homogeneous prediction
\[
 \|p-m\|^2=\|(I-P)p\|^2+\|Pp-m\|^2 .
\]
This is a necessary and sufficient tolerance test, even if the fit is not optimal. It also holds with a common pulse weight by Parseval. The first term is irreversible by any common recalibration. For a single sheet the complex difference can instead cancel, so inspect both peaks individually.

Set $q$ to the same distributed calculation with $r$ frozen to its complex center value, retaining loss. A two-by-two diagnostic applies resolved versus homogeneous readout and measured versus frozen mirrors. The mirror difference splits orthogonally into $P(p-q)$ and $(I-P)(p-q)$, the latter the change in the local pattern caused by dispersion. This is a difference of differences. It must not be added again to the total fit error. As a physical profile control also move all seven sheets to the center with total column susceptibility unchanged.

## Results

Uniform sampling over $[.85,1.15]$, 1001 frequencies. Entries after the peaks are amplitude norms normalized by $\|p\|$ for that geometry.

|distribution|peaks|fit total|spatial floor|common fit error|mirror difference|mean mirror|interaction|
|--|--|--|--|--|--|--|--|
|distributed|.9577, 1.0438|.3047|.2984|.0617|.4012|.3840|.1163|
|centered|.9448, 1.0561|.0641|0|.0641|.4956|.4956|0|

The splitting exceeds the fitted half-width near .008 by about an order of magnitude. Even giving the common model the exact bright average, lower peak intensity relative to this average's intensity ranges from .312 to 1.801. At the upper peak the range is .319 to 1.789. Thus a 10% amplitude criterion passes in the centered control and is impossible for any common spectrum in the distributed geometry. Centering actually increases mirror sensitivity while eliminating the spatial error. This distinguishes collective detuning and local heterogeneity. [Grid refinement and site values](trace/check.txt) support the conclusion. The one-dimensional benchmark excludes lateral disorder, molecular saturation, thermal motion and nonlocal metal response. It complements [MaxwellLink](https://arxiv.org/abs/2512.06173) and [gold-cavity simulations](https://arxiv.org/abs/2601.16299) with a matched-peak control.
