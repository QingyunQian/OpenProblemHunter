# An exact straight-time threshold and a strictly allowable complex-time saddle curve

## Revised result

The straight-time local volume sign fails for x>1, or λQ>2. An explicit monotone-volume representative passes the strict KSW test for each saddle at every positive x. Reality up to a common phase leaves both standing-wave cycles.

### Prior results and what the sign does not select

[Halliwell and Hartle (1990)](https://doi.org/10.1103/PhysRevD.41.1815) already found residual contour freedom with constraints, convergence, classicality and sign restrictions. See [Di Tucci, Lehners and Sberna](https://arxiv.org/abs/1911.06701), [Witten](https://arxiv.org/abs/2111.06514), [Lehners §II](https://arxiv.org/abs/2105.12075), the [review §§3.6,5.4](https://arxiv.org/abs/2303.08802) and [earlier numerical deformations](https://arxiv.org/abs/2111.07816). The competing contours and the possibility of restoring allowability by bending time are known. The calculation here locates an exact threshold and supplies the algebraic curve and inequalities below. It excludes a Dirichlet initial radius, coupled matter, anisotropies and general gravitational fluctuations. Local scalar and form damping on the saddle does not make the entire thimble allowable off shell, as in [the complex metric analysis](https://arxiv.org/abs/2205.15332) and review Fig. 48.

Orient the thimbles so that $`J_++J_-`$ gives Ai and $`J_+-J_-`$ gives $i$ Bi up to normalization and sign. This follows by joining the cubic decay sectors or taking the sum and difference of the conjugate traveling waves. Both combinations are regular classical superpositions at large $Q$. Reality up to phase excludes either traveling wave alone and permits both standing waves. At $Q=0$, $`s_0=(\hbar\lambda)^{-2/3}`$, and after multiplication by $`e^{2/(3\hbar\lambda)}`$ their leading magnitudes for small $\hbar\lambda$ are $`(\hbar\lambda)^{1/6}/(2\sqrt\pi)`$ and $`(\hbar\lambda)^{1/6}e^{4/(3\hbar\lambda)}/\sqrt\pi`$. Additional boundedness in this parameter would distinguish them.

The straight-curve sign concerns the local, contour-dependent density $`\Re(iq\,d\zeta/\lambda)`$. Integrating the polynomial below gives $`[1-x^2+(3x^2-1)/3]/\lambda^2=2/(3\lambda^2)`$ for either branch. This is not an action-sign test. At the final endpoint of the deformed curve $\theta=0$, so the angle sum is $`2\alpha<\pi`$. As $u\downarrow0$, $`b=1-u\sqrt{1+2/(3x^2)}+O(u^2)`$, giving the limiting sum $`4\arctan(1/\sqrt{1+2/(3x^2)})<\pi`$.

There are two versions of the saddle test depending on the treatment of complex time. Here is a counterexample to universal selection, with a positive contour-selection theorem if one adds a boundary condition. I use the convergence of the reduced lapse integral and a **saddle** sign test as in the question. Requiring every off-shell metric in a many-field integral to be allowable would be a different problem.

## Fixed model and cycles

Take a unit round three-sphere, $q=a^2$, metric $`-N^2dt^2/q+q\,d\Omega_3^2`$, constant densitized lapse on $`[0,1]`$, and units absorbing the common positive action factor. Use the mixed momentum-to-configuration kernel of

$$
 S=\int_0^1[-\dot q^2/(4N)+N(1-\lambda q)]dt-iq(0),
 \qquad p(0)=-i,\quad q(1)=Q,\qquad \lambda>0.
$$

Use the canonical full-line Gaussian prescription for $q$ (analytic continuation in the initial momentum), flat $dN$, and no other matter in the background. Indeed the fixed-lapse Hamiltonian is $-p^2-1+\lambda q$. A plane wave evolves into another plane wave with $\dot p=-\lambda N$ and constant amplitude. Thus with $z=\lambda N+i$ the exact integral is proportional to

$$
 \int_\Gamma dz\,\exp\left[\frac{i}{\hbar\lambda}
 (z^3/3+(1-\lambda Q)z-2i/3)\right].
$$

The constant follows by putting $N=0$. Any end in the interior of a sector $`\sin(3\arg z)>0`$ gives exponential decay. Integration of the $z$ derivative yields $`(\hbar^2\partial_Q^2-1+\lambda Q)\Psi=0`$, with no source. There are three end sectors and two independent oriented relative cycles since the integrand is entire. For $`x=\sqrt{\lambda Q-1}>0`$ choose the two descending thimbles through $z=\pm x$. Their imaginary exponents differ, so there is no connecting descent. They lead to opposite phases $`\mp 2x^3/(3\hbar\lambda)`$ with equal exponential enhancement and prefactors of order $x^{-1/2}$. Either separately or their sum has regular classical branches at large $Q$. Ratios of phase to amplitude gradients diverge on each branch. They give independent solutions, also seen from the nonzero WKB Wronskian at infinity. Integer changes of multiplicity change relative weights.

## Where the metric sign enters

On either saddle write $\zeta=i+\lambda Nt$, so $`q=(1+\zeta^2)/\lambda`$ and the oriented Euclidean volume form is $i q\,d\zeta/\lambda$ times the unit sphere form. The cap at $i$ is smooth since $dq/d\zeta=2i/\lambda$ there, giving $`da^2+a^2d\Omega_3^2`$ to leading order. The final real segment of the extended solution describes real closed de Sitter evolution with either sign of the extrinsic curvature.

* If the local sign is imposed literally along **straight** constant-lapse time, the real density times $\lambda^2$ is $`t[2(1-x^2)+(3x^2-1)t]`$. Both fail near the cap for $`x>1`$. No nonzero solution can be built out of other saddles in this model. A positive integrated volume would miss this obstruction.
* If a regular complex-time representative on the same analytic saddle is permitted, **both** pass. This can be shown even for the stronger condition that the sum of absolute principal arguments of the four metric eigenvalues be less than $\pi$ off the cap.

For the plus saddle put $\zeta=u+ib$, $0\le u\le x$, and choose the decreasing root in $0\le b\le1$ of

$$
 b(1+u^2-b^2/3)=\tfrac23(1-u^2/x^2).
$$

The left side is strictly increasing in $b$ for $`u>0`$. The endpoints are $1,0$. The identity
$`u^2(b+2/(3x^2))=(1-b)^2(2+b)/3`$ gives finite nonzero initial slope. This path deforms the straight one without meeting the other zero of $q$. The real density is $`4u/(3x^2\lambda^2)`$ by differentiating $`-\operatorname{Im}(\zeta+\zeta^3/3)/\lambda^2`$.

For the stronger test set $d=1+u^2-b^2$, $`r=-db/du=2u(b+2/(3x^2))/d`$, $`\theta=\arg(d+2iub)`$, and $`\alpha=\arg(r+i)`$. The spatial angles are $\theta$, the temporal angle $2\alpha-\theta$. We have $`rub<d`$ for $`u>0`$ because
$`2u^2 b(b+2/(3x^2))=2b(1-b)^2(2+b)/3 < d^2`$.
Consequently $`r\tan(\theta/2)<1`$ and $2\alpha\ge\theta$. Positivity of the real density and $`0\le\alpha+\theta<\pi`$ give $`\alpha+\theta<\pi/2`$. The angle sum is $`2(\alpha+\theta)<\pi`$. The other saddle has the conjugate metric by reflection $\zeta\mapsto-\bar\zeta$. In particular the real parts of the mass and inverse-metric kinetic densities are positive for ordinary positive-mass scalar probes. This is a local damping test, with no claim of a gravitational loop construction.

## Extra selection input

For example impose absence of the growing solution on continuation into the negative-$`Q`$ forbidden ray. With $`s=(1-\lambda Q)/(\hbar\lambda)^{2/3}`$ the two solutions are Ai and Bi. Only Ai decays as $s\to+\infty$. Independence above then fixes the relative cycle up to normalization and gives equal standing-wave weights at large positive $Q$. This is an extra state postulate involving data beyond the physical interval. Neither the endpoint constraint nor damping at the saddles implies it. Thus one cannot deduce a universal selector from the listed requirements, and a sign imposed before specifying the time-representation convention can even rule out the entire classical sector.

The mixed Airy setup and complex-metric criterion have antecedents in [Lehners](https://arxiv.org/abs/2105.12075), [allowability in minisuperspace](https://arxiv.org/abs/2111.07816) and the [review](https://arxiv.org/abs/2303.08802). The comparison here uses an explicit monotone-volume representative and the rank of the surviving cycle space.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
