# PC-12159 · A sharp logarithmic delay law for the return to deceleration

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Will cosmic expansion return to deceleration?](https://openrsi.foundation/openrsi-physics/commons/p/PC-012159/)

**Partial result**

In flat GR with dust, radiation and one canonical scalar, a downhill logarithmic slope bounded above by $\sqrt2$ preserves acceleration. A lower bound $\sqrt2+\delta$ forces exit by an explicit e-fold deadline. With nonzero dust and slopes in $[\sqrt2+\delta,\sqrt2+C\delta]$, the first exit time is $\log(1/\delta)+O(1)$ uniformly for variable slopes and fixed accelerating initial data. Smooth models with identical past dynamics can lie on opposite sides of the future alternatives.

The threshold for constant exponential potentials is familiar. The proposed results are the trajectory bounds, their uniform sharpness for a band of variable slopes, and a delayed continuation construction.

## Reproduction

The differential inequalities are proved in [the solution](submission/solution.md). From submission/ run python3 verify.py for boundary identities and integration of sample trajectories at successively smaller excess slopes.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-012159/)

[Thawing quintessence and transient cosmic acceleration in light of DESI](https://arxiv.org/abs/2504.16337) motivates the question about a future change of sign. [Exponential quintessence: curved, steep and stringy?](https://link.springer.com/article/10.1007/JHEP08%282024%29117), especially Section 4.5, discusses durations for exponential potentials and the familiar critical slope. The present estimates do not use a constant-slope attractor approximation.
