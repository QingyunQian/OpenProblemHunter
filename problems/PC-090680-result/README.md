# PC-90680 · Uniform conductance variance and a process CLT for both orthogonal transfer diffusions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Universal conductance fluctuations of a disordered quantum wire: prove Var(g) → 2/(15β) for the Anderson strip in the weak-disorder limit (Conjecture 2 of Bachmann, Butz and De Roeck)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90680)

**Partial result**. Milestones 1–3. Includes the vanishing-hopping process at zero flux in Theorem 8. The fixed transverse hopping problem remains open.

In the unit row-variance clock the variance is at most 9 for all times and channel counts. On compact intervals the centered process has a Gaussian limit with variance $`\frac{2}{15}(1-(1+6s)/(1+s)^6)`$, also the limit of the variances. The shared diagonal and the deficient symmetric diagonal variance leave this limit unchanged.

The time change by the energy-dependent factor is essential for the strip process. The limiting variance takes channel count to infinity first. The bound alone does not interchange these limits.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
