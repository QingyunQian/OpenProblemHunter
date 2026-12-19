# A rate-resolved single-event response in a driven amorphous layer

## Material and intervention

Specify an effective material: a two-dimensional incompressible overdamped glass on a drag substrate, with small-strain kinematics in material coordinates, elastic shear modulus $G$, drag $\zeta$ and background structural renewal. Prepare in steady homogeneous shear at imposed rate $r$. Regions lose their elastic memory at Poisson renewals with survival $\exp[-\lambda(r)t]$, $\lambda=\tau_0^{-1}+|r|/\gamma_c$. This follows from independent exponential waiting budgets in time and accumulated imposed strain. Take the continuum population limit with common local strain, so the mean deviatoric stress follows the Maxwell equation below. The parameters can be fixed independently by small-amplitude relaxation at several imposed rates and a shear-mode decay test. The steady shear stress is $Gr/\lambda$.

Impose one irreversible eigenstrain step of engineering shear $\gamma_* F(\mathbf x)$ at zero time, $F=e^{-|\mathbf x|^2/(2a^2)}$. Match two histories with the same drive, preparation and renewal law. Hold additional discrete event sources fixed in the two histories, or inhibit them in both. Subtract the control. This defines the direct response including smooth background stress relaxation. If discrete cascades are allowed to differ, the additional source difference must be convolved separately and subtracted. A raw alignment of all events does not isolate this derivative.

For the difference, write $e_{xy}=e_{yx}=\gamma_* F/2$, zero diagonals, and
$$\zeta\dot u=\nabla\cdot s-\nabla p,\qquad \nabla\cdot u=0,\qquad
\dot s+\lambda s=2G[\operatorname{sym}\nabla\dot u-e\,\delta(t)].$$
This is a linear incremental model. It neglects advective rotation of the disturbance and should be used for small accumulated strain or in a material satisfying the stated reference-coordinate law.

## Solution

For nonzero wave vector $k$ put $n=k/|k|$, $m=(-n_y,n_x)$, $D=G/\zeta$ and define $Qe=(mn^T+nm^T)(m^Ten)$. In Fourier space this is the orthogonal projection onto compatible incompressible strains. Pressure is $\hat p=n^T\hat s n$. Force balance gives $\operatorname{sym}\widehat{\nabla\dot u}=-|k|^2Q\hat s/(2\zeta)$. Therefore for $t>0$
$$\hat s=-2G e^{-\lambda t}[I-Q+Qe^{-D|k|^2t}]\hat e,\quad
\widehat{\operatorname{sym}\nabla u}=\frac{D|k|^2(1-e^{-(D|k|^2+\lambda)t})}{D|k|^2+\lambda}\,Q\hat e.$$
At zero wave number strain increment is zero as required under imposed drive. The elastic strain is $s/(2G)$ and the full stress increment is $s-pI$. These formulas determine all components in distance and direction by inverse transform.

More explicitly let $R,\varphi$ be the observation radius and polar angle. Write $B=Dk^2$, $J_j=J_j(kR)$ for Bessel functions. The real-space shear stress divided by $-G\gamma_*$ is
$$a^2 e^{-\lambda t}\int_0^\infty k\,dk\,e^{-a^2 k^2/2}
\frac{(1+e^{-Bt})J_0+(e^{-Bt}-1)\cos(4\varphi)J_4}{2}.$$
The total engineering strain divided by $\gamma_*$ is the same Gaussian integral without the outside relaxation exponential, with the last fraction replaced by
$$\frac{B(1-e^{-(B+\lambda)t})}{B+\lambda}\frac{J_0+\cos(4\varphi)J_4}{2}.$$
Indeed $Q$ multiplies the shear component of a pure shear by $\cos^2(2\arg k)$. The Fourier angle integral gives the plus sign for $J_4$ because $i^4=1$. Gaussian tails above cutoff $K$ contribute at most $2e^{-a^2K^2/2}$ to either normalized result.

At fixed time, increasing $|r|$ attenuates the entire direct stress by $\exp[-\Delta|r|t/\gamma_c]$ at fixed source strength. Total strain is different: each compatible mode has permanent fraction $B/(B+\lambda)$, with crossover length $\sqrt{D/\lambda}$. Diffusive build-up competes with renewal. This length is not a hard causal front. At the event center the normalized stress is $e^{-\lambda t}(1+a^2/(a^2+2Dt))/2$. A measured change of angular harmonics with rate at fixed time and geometry would falsify the common-renewal closure. There is no universal rate law independent of material assumptions.

## Check

The script integrates the center kernel numerically and tests the full angular projection against direct matrix action on a shear.

## What an independent response measurement could identify

This is conditional on an overdamped substrate, a Maxwell closure and a prescribed Poisson renewal rate. No steady-state drag or waiting law has been measured for an actual glass here. The assumed additive rate is the only rate-dependent input to the kernel.

There is a way to *test* the parameters independently of a fit at the center. For an imposed shear source with resolved wavevector, record the transverse shear $s_{xy}$ relative to its value just after the jump. At wavevectors making angles $0$ and $\pi/4$ with the axis, the source is respectively compatible and orthogonal to the compatible projector. Hence for the same wavenumber magnitude $k$,
$$
 C_0(k,t)=e^{-(Dk^2+\lambda)t},\qquad
 C_{\pi/4}(k,t)=e^{-\lambda t}.
$$
These are deviatoric shear components. The pressure does not enter them. Thus $-\log C_{\pi/4}/t$ identifies $\lambda$ and $\log(C_{\pi/4}/C_0)/(tk^2)$ identifies $D$. If the modulus is measured separately this gives the drag. If each measured ratio has relative error bounded by $0\le\delta<1$, the respective parameter errors are bounded by $-\log(1-\delta)/t$ and $\log[(1+\delta)/(1-\delta)]/(tk^2)$. The first estimate must be wavevector independent and affine in $|r|$ for the proposed rate law. The second must be constant across rates in this model. This gives falsifiable angular restrictions without claiming an actual rate calibration or validating the off-center response of a particle glass.
