# PC-91528 · No order in [1/3, 1/2) admits the two-cut prescription

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Which orders admit a four-party LOCC spectral point with equal weights on two crossing cuts?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091528/)

**Full solution**

The admissible set is empty. A flat purification of $\bigwedge^{2m+1}\mathbb C^d$ pays for the main term of an alternating projection at relative cost $O(m^{2\alpha-1})$. The $2m$ individual swap corrections have vanishing relative cost as $d$ grows at fixed $m$, while a local filter gives a dimension-independent lower bound of $1/16$. Section 6 gives explicit finite dimensions for every order in the question.

The proof uses the required value on a multipartite vector with every marginal flat. It requires no upper-functional domination. The weaker question prescribing values only on maximally entangled pairs is left open.

## Reproduction

From submission/ run `python verify.py` with Python 3 and NumPy. The finite checks test the state, operations and bounds in the proof. Section 6 of [the solution](submission/solution.md) proves the result at all orders in the interval.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091528/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15292)

[1] Multi-DAC, [Exact Cut-Cone Phase Transition, §§2–3](https://github.com/Multi-DAC/releases/blob/19a9440db03d0e3b28f65574774d769741f61b3e/quant-ph/alpha-locc-unbounded-gap/documentation/main.tex). Three-wire teleportation, the SWAP decomposition and the earlier square obstruction below $1/3$.

[2] Multi-DAC, [Biased Coherent-Erasure Quasinorms, §§2–3](https://github.com/Multi-DAC/releases/blob/19a9440db03d0e3b28f65574774d769741f61b3e/quant-ph/alpha-locc-breakdown-and-gap/documentation/main.tex). Coherent addition and the obstruction under domination by a Bugár–Vrana upper functional.

[3] Multi-DAC, [Subsystem Spectral Pullbacks, §3](https://github.com/Multi-DAC/releases/blob/f287fadb9b86955d7d551bb9c7a7f3a0fd27be0c/quant-ph/alpha-locc-pullbacks-and-hypercube/documentation/main.tex). Scope of the Schatten bound for decompositions using paths. These three reports are preprints.

[Open Quantum Problems discussion of E38](https://github.com/jpbruneton/open_quantum_problems/issues/168).
