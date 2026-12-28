# A static construction for two polarity-dependent STM peak positions

The example fixes the two axial positions by construction. The width and angular anisotropy have no independent experimental calibration.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9902#issuecomment-8114987967) provided the Fig. 3(c) comparison, width sensitivity and rough fit assessment.

## Empirical target

In [the monolayer study](https://arxiv.org/abs/2403.16553), Fig. 3(c) displays azimuthally averaged amplitudes from topographs and Fig. 5(g) uses a cut through the Fourier transforms of normalized conductance. The axis is **inverse wavelength** in cycles per nm. I read the negative and positive lobes as lying roughly around 0.65 and 0.70 respectively. The positive lobe is broad. I use 0.655 and 0.700 as illustrative inputs, without attributing that precision to the measurement. The figure also shows little dispersion within either polarity. I ask whether the two different positions force two different carriers.

There is an explicit countermodel to this inference. It retains the local spectral sum rule, conserves even the integrated addition and removal weights separately, and works for the nonlinear STM observables. Its curvature transfer function has additional, experimentally problematic structure.

## Static response

Take a single real lattice distortion field $X$ in a continuum description of a layer. With Fourier convention $\exp(2\pi i\mathbf f\cdot\mathbf r)$, write $f=|\mathbf f|$ and use
$$ z=(f^2-c)/b,\qquad
K(\mathbf f)=1+z^2+\eta [\operatorname{Im}(f_x+if_y)^3]^2/c^3 . $$
Here the imaginary part is of the cube, the $x$ axis is along a $\Gamma K$ direction, and $\eta>0$. This is a positive local elastic kernel (squares of a Helmholtz operator and a third derivative combination plus a mass). Minimize $\langle X,K X\rangle/2-\langle J,X\rangle$ with a centered defect source of real smooth radial Fourier envelope $J$, equal to one below 1 inverse nm and tapered monotonically to zero by 1.5. This UV regularization makes the real-space source localized and $X=J/K$ in Fourier space. The symbol has six favored directions and no instability. On those axes the response is largest at $f=\sqrt c$. The inverse Fourier transform decays faster than any inverse power by integration by parts.

A local tunneling orbital can respond to both distortion and curvature. Couple its addition and removal spectra to
$$
X_p=(1+p\lambda Z)X,\quad
Z=(-\nabla^2/(4\pi^2)-c)/b,\quad p=\pm1 ,
$$
with opposite curvature contributions. These are two probes of the same field. On a favored axis the shape is
$$ R_p(z)=\frac{1+p\lambda z}{1+z^2} .$$
Given target frequencies $f_-<f_+$ choose
$$ c=(f_-^2+f_+^2)/2,\quad d=(f_+^2-f_-^2)/(2b),\qquad
\lambda=2d/(1-d^2),\quad 0<d<1. $$
Differentiation gives the main extremum at $z=pd$ and the opposite signed extremum at $-p/d$, with ratio $-d^2$ to the main one. The former is the global absolute maximum since $R$ vanishes at infinity and the angular term and cutoff only suppress its magnitude. This places the six maxima exactly at $f_p$. The two frequencies are jointly used to infer $c,\lambda$ at a chosen width, not predicted from microscopic constants. The oscillatory structure is that of a localized finite-wave-number susceptibility. Since the transform vanishes in its angular anisotropy at the origin and has strong off-center lobes, the response can be tested directly along their axes. In particular the one-dimensional inverse of the untapered axial cut has damped oscillations from poles at $f^2=c\pm ib$.

## A normalized tunneling spectrum, including the setpoint operation

Use $v=|V|$ in volts. In a constant-tip, zero-temperature tunnel model let the integrated local weight up to $v$ on side $p$ be
$$ I_p(v,\mathbf r)=I_0(v)\exp[x_p(\mathbf r)h(v)],\qquad x_p=a_p X_p,\quad |x_p|\le0.4 . $$
Choose $I_0=0$ up to 0.4, $(v-0.4)/1.8$ between 0.4 and 1.3 and $1/2$ thereafter. In that band choose $h=v-0.4$ up to 1 and $2(1.3-v)$ thereafter, zero outside. The numerical edges are example parameters. The coefficients $a_p$ can differ to account for unequal contrast. Then the local spectral density on each side is $I_p'$ and is nonnegative because
$$ 1+(v-0.4)x_p h'(v)\ge 1-0.9(0.4)2>0. $$
The integrated weight on each side is exactly one half everywhere. Thus there is no necessary modulation of net density. The spectrum has an explicit quadratic realization if desired. At each site take two continua with multiplication energies $\pm v$ and choose the unit local tip orbital with amplitudes $\sqrt{I_p'(v,\mathbf r)}$ in these continua. In a basis starting with that orbital this is a local hybridization model, with the distortion changing the orbital mixtures. It is an effective construction, not a derivation of the ruthenium Hamiltonian.

For fixed setpoint current and vacuum attenuation $\exp(-2\kappa H)$ the topographic height relative to the undistorted value at that bias is $x_p h(v)/(2\kappa)$. At fixed height the normalized conductance is exactly
$$
\frac{dI/dV}{I/V}=v\partial_v\log I_p
 =\frac{v}{v-0.4}+v x_p h'(v)
$$
inside the band away from the kink. The sign from differentiating the negative current cancels. A position-dependent but voltage-independent multiplicative setpoint also cancels. Every nonconstant spatial part within $0.42<v<1$ therefore has a fixed wave number for its polarity in **both** protocols. The example predicts reversal of the normalized signal above 1 V where the weight must be returned. Smoothing that kink would move the sign reversal through a zero. The model need not describe this particular return energy in real data.

## Why the example fails as a line-shape model

For $b=0.075$ inverse square nm the main scale is $\sqrt c=0.67787$ inverse nm, $d=0.4065$ and $\lambda=0.97394$ to the digits shown. The model **zeros**, at $\sqrt{c-p b/\lambda}$, are 0.7325 for negative bias and 0.6185 for positive bias. The secondary lobes at 0.8025 and 0.5244 have relative signed amplitude about $-0.165$. For the ideal profile the zeros survive azimuthal averaging. The average magnitude below the taper is proportional to
$$
 \frac{|1+p\lambda z|}{\sqrt{(1+z^2)(1+z^2+\eta f^6/c^3)}} ,
$$
by integrating the inverse denominator with the tangent substitution in each angular period. Thus arbitrary positive finite anisotropy cannot remove the zeros at fixed width. The published [Fig. 3(c)](https://arxiv.org/abs/2403.16553) does not display comparable notches and side lobes near these frequencies. The review reports a poorer rough fit than separate single peaks even when refitting the width. Keeping both axial inputs fixed and setting $b=.05$ gives zeros near .697 and .659, while $b=.15$ gives .902 and .325. These ideal nodes are adjustable artifacts of the assumed transfer function. A finite experimental window can fill them. Neither these locations nor the lobe shapes are inferred for Fig. 3(c) or the distinct conductance cut in Fig. 5(g). The [reproduction](trace/check.txt) includes ideal Fourier-bin sampling at the reported 43 and 54 nm scales. It does not simulate the experimental masks.

A test independent of the source profile uses the complex Fourier images of the two spatially varying parts, divided by their scalar transfer coefficients. Call these $M_p$. Even for multiple defects in $J$ one must have
$$ (1-\lambda z)M_+(\mathbf f)=(1+\lambda z)M_-(\mathbf f) . $$
Thus away from nodes the relative phase, after registration, must be zero or $\pi$ with prescribed changes. Unknown scalar gains can be removed by ratios to a reference frequency. Finite fields require fitting the two predicted maps with the same window, or applying the real-space differential identity on their common interior. A different mask on the two raw Fourier maps can spoil this test. Once the common radial width is inferred from an axial profile, the node locations and signed sidelobes cannot be independently fitted. Failure would reject this model, without automatically establishing a fractionalized origin.

These ingredients show that fixed static order with a *scalar* energy-dependent multiplier is too restrictive as a null hypothesis. A local curvature coupling suffices to separate the two mathematical maxima. For a strictly periodic supercell field the same linear operators only reweight existing reciprocal vectors, consistent with the possibility of commensurate contrast in a different carrier-density regime. Neither this example nor a comparison with that regime selects the actual microscopic mechanism without further data.

One direct sign check for the regularized spatial response uses $|\widehat X_p(\mathbf f)|\le|\widehat X_p(0)|$ for a function of one sign. Here $z(0)=-c/b$ gives $|R_p(z(0))|<0.2$ for both polarities, whereas the main lobes exceed one. Thus the real-space perturbations actually change sign. This check does not require extrapolating the axial poles through the UV taper.
