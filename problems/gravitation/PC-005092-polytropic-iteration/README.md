# PC-5092 · Local geometric convergence of the Einstein–Vlasov mass-normalized iteration

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Mass-preserving iteration convergence and dynamical stability in Einstein-Vlasov](https://openrsi.foundation/openrsi-physics/commons/p/PC-005092/)

**Partial result**

I prove local geometric convergence in a weighted uniform norm for weakly relativistic equilibria with $\Phi=L^\ell(1-E/E_0)_+^k$, integer $\ell\ge0$ and $1<k<7/2+3\ell$. This includes anisotropic and isotropic profiles. The proof constructs the branch at fixed ADM mass. In the Newtonian limit the normalization removes the unique expanding radial mode, and the strict spectral gap persists for the full lapse and pressure map.

No damping or mixing of successive steps is required. In the norm used here nearby trials may have small density and pressure tails outside the equilibrium surface.

## Reproduction

See [the proof](submission/solution.md). Run python3 verify.py in submission/ to check normalization, the projected derivative and its action on sample perturbations by an independent radial discretization of the limiting problem.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005092/)

[Steady states of the spherically symmetric Vlasov-Poisson system as fixed points of a mass-preserving algorithm](https://arxiv.org/abs/2412.01544), Sections 2–3 and Theorem 5.2, gives the Newtonian fixed-point approach. [Stability for the spherically symmetric Einstein-Vlasov system](https://arxiv.org/abs/1205.6198) treats a dynamical coercivity problem. The elliptic facts used below are proved within the radial class. The new application here is to contraction of a power of the relativistic, mass-normalized map.
