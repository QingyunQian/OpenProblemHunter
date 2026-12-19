# A sharp common-profile ceiling for local Hubble fits with density and velocity caps

[PC-15122 · Contribution of the proposed local supervoid to the Hubble tension](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15122) · Partial result

## A radial envelope

Use a central, low-redshift, frozen growing-mode perturbation with present expansion $H$, matter fraction $\Omega$, growth rate $f>0$ and density contrast $-a\le\delta\le b$ out to compensation radius $R$. Outside take zero contrast. With $x=r^3$ define $m(x)=-3\int_0^r\delta(t)t^2dt$. Then $-b\le m'\le a$, $m(0)=m(R^3)=0$. Linear continuity and the radial Poisson equation give
$$v(r)=Hf m(r^3)/(3r^2),\qquad
\Phi(0)-\Phi(r)=\tfrac12\Omega H^2\int_0^r m(t^3)t^{-2}dt.$$
Define the fitted fractional shift as a weighted mean, with weights nonnegative and summing to one, of $v/(Hr)+[\Phi(0)-\Phi(r)]/(cHr)$. This fixes the distance proxy and retains only the two redshift terms. It excludes light-cone evolution, distance perturbations and calibration effects.

Suppose upper caps $m(x_j)\le U_j$ from enclosed mass or velocity, including both zero endpoints. Then
$$m_*(x)=\min_j\{U_j+a(x-x_j)_++b(x_j-x)_+\}.$$
Every admissible profile lies below these cones. The minimum obeys both one-sided increment inequalities because each cone does. Check both endpoint equalities and all lower constraints on $m$ against $m_*$. Failure implies infeasibility. Otherwise $-m_*'(r^3)$ realizes the optimum almost everywhere. Both redshift contributions are positive linear functionals of enclosed deficit, so the same profile maximizes them together. This also treats a weighted least-squares through-origin slope by changing the weights.

## Compact example

With only endpoints the switch is at $s=R[b/(a+b)]^{1/3}$. For all $r\ge R$ the velocity vanishes and the potential integral is
$$a s^2/2+b[R^3(1/s-1/R)-(R^2-s^2)/2].$$
Thus the maximum beyond compensation decays as $1/r$, including for an arbitrarily thin compensating shell at large $b$. For $a=b=0.3$, $R=70$ Mpc, $H=70$ km/s/Mpc and $\Omega=0.3$, the absolute fractional enhancement for any sample entirely beyond 100 Mpc is below $2.01\times10^{-4}$. This illustrates the consequence of imposing an actual compensation edge. Uncompensated tails can change this conclusion. With varying caps, integrate each linear segment of the envelope by the same primitive.

## Scope

A 70 Mpc compensation radius is an illustrative hard support hypothesis. The fitted scale in the cited CosmicFlows analysis does not impose such a boundary. This calculation excludes only a specified class and makes no joint observational fit.

## Sources

- [Stiskalek, Desmond and Banik, Testing the local supervoid solution with direct distance tracers](https://arxiv.org/abs/2506.10518)
