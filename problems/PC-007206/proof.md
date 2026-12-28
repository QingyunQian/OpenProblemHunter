# An exact rotating-wave optimum under a quadrature moment constraint

At the saturating Gaussian, x has mean μ and variance Y with μ² = 2Y. Consequently Pr(x < 0) = Φ(−√2) ≈ 7.86%. The tracked phase can spend this fraction outside a right angle. A one-time error gives no no-slip guarantee. The review reports repeated slips and lower occupation outside this constraint. I withdraw any locked-loop floor interpretation.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9769#issuecomment-8113062404) discusses the limitation and motivates this revision.

There is a missing specification in a floor that is to depend only on detector efficiency and heating per cycle. The admissible phase detectors, filters, delays and the meaning of lock matter. Here is an exactly optimizable example, including the loop's own phase diffusion. It also provides a way to distinguish the nonuniqueness from a small correction to a classical cooling rate.

## Measurement and controller

Use a high-Q oscillator, white uncorrelated torque and readout imprecision, and resonant quadrature averaging. Write the angle as $\sqrt{\hbar/(I\Omega)}(X\cos\Omega t+Y\sin\Omega t)$. The vacuum variance per quadrature is $1/2$. Symmetric ordering gives $n+1/2=E(X^2+Y^2)/2$. Let $\Gamma$ denote the backaction heating in quanta per second and $h=2\pi\Gamma/\Omega$ the heating per cycle. With the problem's one-sided convention
$$
 2D=\Gamma={S_{\tau\tau}\over4I\hbar\Omega},\quad
 R={I\Omega S_{\rm imp}\over\hbar},\qquad 2DR={1\over4\eta}.
$$
Indeed the force is mixed by a sine or cosine of mean square $1/2$ and its two-sided density is half the one-sided one. The angle readout is mixed with twice a sine or cosine. In the averaged model each physical quadrature diffuses with increment variance $2D\,dt$ and the two independent integrated imprecisions have variance $R\,dt$. These equations can also be used for a Gaussian Wigner signal model with a linear position meter, where the conditional density follows a linear observation update and independent backaction diffusion. We assume this measurement model, not just two spectral values.

Rotate into the estimated frame $(x,y)$ with $x$ the in-phase component. The quadrature detector and proportional-integral (PI) oscillator obey
$$
 dZ=y\,dt+\sqrt R\,dB,\qquad d\phi=k\,dZ+v\,dt,\qquad dv=j\,dZ .
$$
Here $k>0,j\ge0$, and $v=0$ on the proportional boundary $j=0$. Take the detector direction before the increment. Drive at twice the tracked angle with the squeeze axis along $x$. For fractional stiffness modulation $m$, the resonant envelope drift is $(-\gamma x,\gamma y)$, $\gamma=m\Omega/4$. The feedback does **not** damp both quadratures. An estimated frame rotation acts by $J=y\partial_x-x\partial_y$. Thus the joint backward generator is
$$
 {\cal L}=D\Delta_{xy}+\gamma(-x\partial_x+y\partial_y)
 +(ky+v)J+jy\partial_v+{R\over2}(kJ+j\partial_v)^2 .
$$
The square here acts on the rotation as well as on the test function. This follows by expanding the finite frame rotation to second order. Omitting $H=k^2R/2$ would discard precisely the phase noise in question. Near an amplitude $a>0$ the ideal fixed-amplitude phase-error equation has characteristic polynomial $s^2+ka s+ja$. Varying both gains permits varying bandwidth and damping independently, with a first-order boundary.

Adopt a reproducible **statistical** lock test, $E x=\mu>0$ and $\mu^2\ge 2E y^2$. This is a 3 dB coherent-to-transverse-power threshold. It is a selectable engineering convention. It permits excursions through small amplitudes and is not a zero-slip assumption. Optimize over stationary operation with finite second moments subject to that moment constraint.

## Bound and equality

The radius is invariant under the noisy frame rotation. Stationarity on $x^2+y^2,v^2,x$ in that order gives
$$
 E x^2-E y^2=2D/\gamma,\qquad E(vy)=-jR/2,\qquad
 (\gamma+H)\mu=k E y^2-jR/2 .
$$
The middle equation also holds on the proportional boundary. The identities follow by localization or by expectation of the stochastic increment equations, with finite quadratic moments. Putting $Y=E y^2$,
$$
 Y\ge 2(\gamma+H)^2/k^2\ge4R\gamma,\qquad
 n+\tfrac12=Y+D/\gamma\ge4\sqrt{DR}.
$$
The second inequality for $Y$ is minimized at $H=\gamma$. Both gains and the squeeze rate have been varied. The optimum requires
$$
 j=0,\quad \gamma_*=\sqrt{D/(4R)},\quad k_*=\sqrt{2\gamma_*/R}.
$$

A moment bound alone could be unattainable. For $j=0$ set $a=\gamma/D$, $b=\sqrt{2a}$ and try
$$
 p(x,y)=C\exp[-a(x^2+y^2)/2+bx].
$$
In ${\cal L}^*p/p$ the constant and $x^2$ terms vanish. The remaining coefficients are $k-(\gamma+H)b$ for $x$ and $2\gamma a-kb+Hb^2$ for $y^2$. At the proposed gains both vanish. The planar diffusion is elliptic, with smooth drift and no finite-time explosion since rotation drops out of the radius and the remaining radial second moment grows at most exponentially on finite intervals. The normalized Gaussian with vanishing boundary flux at infinity is invariant. Ellipticity and irreducibility give uniqueness. It has $\mu=b/a$, $Y=1/a$ and $\mu^2=2Y$, so the lock test and cost both saturate. Its quadrature variance $D/\gamma_*=1/\sqrt{2\eta}$ respects the vacuum constraint for $0<\eta\le1$.

Thus, **for this controller class including its first-order boundary and this moment constraint**, the exact rotating-wave answer is
$$
 n_*=\sqrt{2/\eta}-1/2,\qquad
 m_*={2h\over\pi}\sqrt{\eta/2}.
$$
Heating fixes the rates, not the dimensionless occupation, as long as the optimum is within the averaging regime. The mean linearized proportional rate $k_*\mu=4\gamma_*$ and phase diffusion $H_*=\gamma_*$ must both be small compared to $\Omega$. With a depth cap $\gamma\le\gamma_{\max}<\gamma_*$ the lower bound becomes $4R\gamma_{\max}+D/\gamma_{\max}$ on $n+1/2$, with no assertion of equality. If a strictly positive integral gain is mandatory, equality is excluded for every such finite-moment state.

## Dependence on the imposed moment threshold

For the very same observation process, replacing 2 by $c$ in the lock test gives $Y\ge 2cR\gamma$ and $n+1/2\ge2\sqrt{2cRD}$. For $c>2$ even the bound exceeds the attained optimum above. A criterion based on a finite observation time and a cycle-slip probability would need those two inputs as well.

There is also an architecture obstruction independent of this choice. Give the controller an unavoidable processing delay $\tau$. Conditional on the entire record up to $t-\tau$, the drive on the last interval is fixed. Independent backaction over this interval adds covariance
$$
 2D\int_{t-\tau}^t S(t,u)S(t,u)^T\,du,
$$
where $S$ propagates the prescribed quadratic Hamiltonian. In two dimensions it has determinant one, so the trace of $SS^T$ is at least two. Consequently **all** its gain and depth choices have $n+1/2\ge2D\tau=\Gamma\tau$. Choosing a delay for which this exceeds $\sqrt{2/\eta}$ excludes the instantaneous optimum without changing either detector parameter. Conditioning here is on the available past, not on postselected future data. Extra classical delay is not a source of torque noise.

The Gaussian attains equality for the factor two only. Changing this definition changes the optimization problem. No conclusion about an optimum subject to physical lock survival follows.
