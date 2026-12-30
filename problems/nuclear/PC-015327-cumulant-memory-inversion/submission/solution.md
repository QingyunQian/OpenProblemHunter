# PC-15327 · An acceptance singularity in two- and three-point freeze-out thermometry

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Hydrodynamic memory as the cause of the proton-cumulant freeze-out offset](https://openrsi.foundation/openrsi-physics/commons/p/PC-015327/)

**Partial result**

In a number-conserving Bjorken diffusion benchmark, the same dynamics gives a second proton factorial offset of 10.44 MeV while the third has no matching equilibrium temperature in the 30 MeV cooling interval. I derive an explicit acceptance-dependent zero of the equilibrium third-order response and separate it from the finite dynamical lag.

This is a non-Gaussian conserved-carrier benchmark. It diagnoses a failure of a common-offset inference, without fitting STAR or evolving a realistic energy and multi-charge fluid. The coefficients and rapidity acceptance kernel are illustrative.

## A controlled question

Can finite relaxation with a fixed mean make the two extracted offsets radically different even without a critical point? Consider independent packets of three conserved proton carriers diffusing on a periodic space-rapidity line of length 6. Different packets are independent and the total number of packets is fixed. This is a model for a conserved component before recognition as an accepted proton. It has no fluctuating volume or antibaryon subtraction. Cumulants of independent packets add, so ratios used for inferring offsets are unaffected by their number.

Use $n$ sites of spacing $h=6/n$. Define angles $\theta_i=2\pi i/n$ and the two symmetric functions of three sites
$$H=\sum_{i<j}\cos(\theta_i-\theta_j),\qquad
G=\sum_{\rm cyclic}\cos(\theta_i+\theta_j-2\theta_k),$$
where the indices in the sums label carriers. The instantaneous equilibrium law relative to three uniform independent positions is

$$f_*=1+s(aH+bG),\quad s=(10-\tau)/7,\qquad T=155+30s\ {\rm MeV}.$$

Time runs from 3 to 10 fm in units with light speed one. Take $a=0.04$ and $|b|\le0.12$. The density stays above 0.51 and all one-site marginals are uniform. Integrating out any one carrier kills $G$, leaving just the corresponding pair term of $H$. These shapes are prescribed smooth equilibrium correlations, with no singular thermodynamics.

Each carrier can hop in either direction at rate $D/(\tau^2 h^2 f_*)$ evaluated on the current triple, with $D$ in fm. Thus the Markov law is

$$\partial_\tau f=\frac D{\tau^2}\Delta_h(f/f_*),\quad f(3)=f_*(3),$$

where $\Delta_h$ sums the three centered second differences. Opposite equilibrium probability fluxes on each edge agree. This is a local-in-step, configuration-dependent mobility benchmark, not a microscopic transport fit. It conserves normalization, positivity and the number of carriers exactly. Translation symmetry fixes the mean at all times. In the code only the two site differences from carrier one are retained. Its two hops shift both differences together. Omitting these diagonal moves gives the wrong relaxation rates.

## Projection and inversion

At rapidity $z$ accept each carrier independently with probability

$$A(z)=0.62[\Phi((W/2-z)/0.35)-\Phi((-W/2-z)/0.35)],$$

with $\Phi$ the standard normal CDF, using centered representatives of the periodic sites. This models rapidity smearing and fixed transverse selection. $W=1$ corresponds to the stated rapidity width. Define $A_j$ by the uniform site average of $A(z)e^{2\pi ijz/6}$ and put $\mu=A_0$, $c=|A_1|^2$, $d=\Re(A_1^2\bar A_2)$. For an arbitrary evolving density the first three factorial moments per packet are $m_1=3\mu$, $m_2=6E[A(z_1)A(z_2)]$ and $m_3=6E[A(z_1)A(z_2)A(z_3)]$. Apply the factorial cumulant subtractions $F_2=m_2-m_1^2$ and $F_3=m_3-3m_1m_2+2m_1^3$. Under the equilibrium law, multiplying out the Fourier modes yields exactly

$$ F_2^*=-3\mu^2+6sac,\qquad
F_3^*=6\mu^3+s(-36\mu ac+18bd).$$

The constants give the fixed-number binomial limit. The third-order temperature slope can **vanish** when $bd=2\mu ac$ while the pair slope remains nonzero. In particular the mean cannot resolve this degeneracy.

For $j=2,3$ compare the evolved $F_j$ with the equilibrium curve, keeping the projection fixed. Compute
$$\delta_j=30\,\frac{F_j(10)-F_j^*(s=0)}{F_j^*(s=1)-F_j^*(s=0)}\ {\rm MeV}.$$
A value outside $[0,30]$ denotes a failed inversion over the cooling history. It is not an inferred physical temperature.

## Analytic response

To first order in $(a,b)$ each harmonic relaxes toward its own equilibrium amplitude with rate $D\lambda/\tau^2$. For $k=2\pi/n$, use $\lambda_H=4(1-\cos k)/h^2$ and $\lambda_G=\lambda_H+2(1-\cos2k)/h^2$. Integrating the lag equation gives

$$L(\lambda)=\frac{30}{7}\int_3^{10}\exp[-D\lambda(1/u-1/10)]\,du.$$

At leading order for a fixed nonsingular ratio of amplitudes, $\delta_2=L(\lambda_H)$ and
$$\delta_3=\frac{-36\mu ac L(\lambda_H)+18bd L(\lambda_G)}
{-36\mu ac+18bd}.$$
The two relaxation kernels are positive. Their temperature inverse can have signed weights. For $D>0$ the two lags differ strictly, so the numerator does not vanish at a nontrivial slope cancellation at this order. The phenomenon is therefore already present in linear response.

## Full master equation

The verifier integrates the nonlinear-in-parameters generator at finite amplitudes and monitors probability conservation and positivity. At $D=12$ fm and $W=1$, with 64 sites, it gives the following values in MeV.

| $b$ | $\delta_2$ | $\delta_3$ |
|---:|---:|---:|
| −0.12 | 9.718 | 7.109 |
| 0 | 10.073 | 10.060 |
| 0.12 | 10.442 | 119.248 (outside) |

This $D$ is a sensitivity point, not a determination of the physical diffusivity. For the last row, changes going from 48 to 64 sites are under 0.005 and 0.040 MeV respectively. At $n=32$ reducing both amplitudes by $10^4$ recovers the analytic inverses within 0.01 MeV. Zero diffusion returns 30 MeV in both orders. For $b=0.12$ the third equilibrium slope changes sign between $W=0.5$ and 1, vanishing at $W\simeq0.85324$ on the 64-site grid. The full dynamical inversion exits the cooling interval on both sides as one approaches that width.

This suggests a concrete diagnostic for realistic freeze-out calculations. Scan the projected equilibrium temperature sensitivity in the same acceptance and with the same global constraints before assigning a lag. Where the sensitivity vanishes or its uncertainty overlaps zero, compare evolving and equilibrium cumulants directly. The example does not establish such a zero in QCD. Energy flow, multiple conserved charges, realistic hypersurface geometry, maximum-entropy conversion and a data comparison remain open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015327/)

[Equilibrium inversion on hydrodynamic hypersurfaces, including acceptance and global baryon conservation](https://arxiv.org/pdf/2608.10238)
