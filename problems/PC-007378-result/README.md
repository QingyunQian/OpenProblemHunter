# PC-7378 · Exterior-uniform exchange bounds and a conditional entropy floor at the ARW threshold

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Universal subcritical local limit of activated random walk near fixation](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7378)

**Partial result**. Structural restrictions on every subsequential local law from all-active initial data, and from mixed initial data when the critical input does not fixate. They apply already before taking the limit in the all-active case.

Conditional on everything outside two neighboring sites, the odds of the two one-sleeper patterns lie between $`1/[2d(1+\lambda)]`$ and $`2d(1+\lambda)`$ whenever their total conditional probability is positive. This implies full conditional support within every allowed finite particle-count class on connected sets, quantitative entropy bounds and an explicit error term for unvisited initial sleepers.

The bounds constrain possible limiting laws. They do not prove a unique limit, its ergodicity, or nonfixation at criticality. For mixed inputs the error vanishes under the stated additional hypothesis.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
