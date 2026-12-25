# PC-10272 · Zero projective local content throughout the two-qutrit interval from zero to √2

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Exact EPR2 local content of Scarani's one-parameter family of two-qutrit states](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10272)

**Partial result**. Exact projective-measurement value on $`0\le\gamma\le\sqrt2`$, including the nonmaximally entangled states with a unique largest Schmidt weight on $`1<\gamma\le\sqrt2`$.

I prove vanishing local fraction using only single-copy orthonormal bases. The main step is a branching implication with squared slope $`x\mapsto1+2x/\gamma^2`$. A finite angular grid merges the branches at a fourth-order probability cost. It still works at the critical endpoint. No sequential measurement, communication or general POVM is required.

The exact value above $`\sqrt2`$ remains open here. For $`\gamma>2`$ my earlier general lower bound also gives $`(\gamma-2)^2/(2+\gamma^2)`$. I make no claim of a finite perfect game.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
