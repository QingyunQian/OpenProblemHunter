# PC-3067 · Exact coarse-grained pilot-wave entropy across inflation and a pulsed reheating stage

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Evolution and survival of pilot-wave quantum nonequilibrium during and after multi-field inflation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3067)

**Full solution**. Two interacting spectator fields with either conformal or minimal curvature coupling, specified inflation and a prescribed sign-switched reheating pump. The cells are the four field-sign quadrants of one real mode pair.

In the original conformal example the $`1/a^2`$ interaction cancels the scale dependence in canonical coordinates. The entropies equal flat switched oscillators. Inflation lasts only $`\log(1+\pi/2)\simeq0.94`$ e-folds and $`k=1`$ only reaches the Hubble scale at its end. In a new minimally coupled example $`k=1/2`$ exits and re-enters. At coupling 0.15 the final entropy is 0.04223 nats versus 0.07207 in its flat control. Both reheating stages are prescribed spectator couplings without an inflaton or a decay model. The finite-time residue is positive for the given unequal initial variance factors.

The model addresses the specified-example question. It does not treat the pump backreaction, non-Gaussian relaxation to equilibrium or observational curvature constraints. The coarse entropy need not decrease in every stage.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
