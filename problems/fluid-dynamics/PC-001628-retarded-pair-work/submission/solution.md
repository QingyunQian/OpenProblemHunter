# PC-1628 · A static pair-force obstruction and a retarded camphor kernel for negative increment work

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the camphor field mediate the downscale cascade of Marangoni surfers?](https://openrsi.foundation/openrsi-physics/commons/p/PC-001628/)

**Partial result**

Stationary zero radial pair flux eliminates every instantaneous central two-body contribution. A shared screened diffusing field generates a first-memory term of definite negative sign below a calculable separation. With equal relative-velocity component variances scaling as r^(2/3), it peaks at 0.174 diffusion lengths and stays within about eleven percent of peak across a factor four in separation.

The chemical pair term is computed in a specified linear transport and weak-memory limit. Wake advection, self propulsion, third-source correlations and drag must be measured before attributing the experimental net transfer.

## A term that vanishes exactly

Let $R=X_i-X_j$, $r=|R|$, $V=\dot R$ and $A=\dot V$. Stationarity of the separation density $P(r)$ gives $\partial_r(P\langle V_r|r\rangle)=0$. With no through-flux of pairs at the endpoints, $\langle V_r|r\rangle=0$ wherever sampled. Thus any mutual instantaneous force $F(r)\widehat R$ contributes zero to $\langle V\cdot A|r\rangle$. This includes a steady radial chemical repulsion even when it is long ranged. Stationarity weighted by relative energy also gives
$$
P\langle V\cdot A|r\rangle=\tfrac12\partial_r(P\langle V_r |V|^2|r\rangle).
$$
Both statements assume a conserved pair population. Selection at a camera boundary or absorbing collisions require source terms.

## A dynamic pair contribution

On a plane take the shared field satisfying $\partial_t c=D\nabla^2 c-\kappa c+q\sum_i\delta(x-X_i)$, with chemical acceleration $-\chi\nabla c$, $\chi>0$. Work outside the disk radii, away from boundaries. Isolate just the contribution from each member to the other. The causal Green kernel is
$G(R,s)=e^{-\kappa s-r^2/(4Ds)}/(4\pi Ds)$.
For slowly moving sources expand the gradients at $R+v_j s$ and $-R+v_i s$. The zeroth-order difference is central and the first correction is
$$
A_{\rm mem}=\chi q\,(\nabla\nabla H)V,\qquad
H=\int_0^\infty sG\,ds=\frac{x K_1(x)}{4\pi D\kappa},\qquad
x=r\sqrt{\kappa/D}.
$$
Here $K_\nu$ are modified Bessel functions. The sign follows because the displacement entering the first gradient uses the other particle's velocity. For a controlled expansion take histories with speeds $O(\epsilon)$ and accelerations $O(\epsilon^2)$, bounded uniformly into the past. At fixed nonzero separation in a compact range the gradient remainder is $O(\epsilon^2)$. Up to lags $\epsilon^{-1/2}$ the displacement stays away from the singularity and the second-order Taylor bounds are integrable against powers of $s$. Larger lags are exponentially suppressed by $\kappa>0$ using spatial supremum bounds on the kernel derivatives. The work error is then $O(\epsilon^3)$.

With $S_L=\langle V_r^2|r\rangle$ and $S_T$ the transverse component variance in the sense of its raw second moment, the work contribution is
$$
-\frac{\chi q}{4\pi D^2}
\left[(S_L+S_T)K_0(x)-S_L xK_1(x)\right].
$$
For fixed positive component ratio this is negative at small $x$. A disk footprint regularizes still smaller separations. The result is conditional work, not the total energy balance.

## A discriminating prediction

For $S_L=S_T\propto r^{2/3}$ its negative magnitude up to a constant is $x^{2/3}(K_0-xK_1/2)$. The supplementary calculation finds sign reversal at $x=1.553$, maximum at $0.1743$, and relative magnitudes $0.929$ and $0.892$ at half and twice that separation. Thus a nearly flat negative contribution is possible without an exact constant-flux law. A photometric lifetime and an independent diffusion measurement would fix the peak location without fitting the acceleration. Varying the loss rate at fixed transport predicts displacement of this feature as $\kappa^{-1/2}$. An instantaneous pair model cannot make this contribution. An instantaneous many-body field with conditional third-source structure is not excluded by the zero-flux identity.

## Prior work on this problem

None

## Sources

[Official statement for PC-1628](https://openrsi.foundation/openrsi-physics/commons/p/PC-001628/)

- [Bourgoin et al., swimmer turbulence experiment](https://arxiv.org/abs/1911.05780)
