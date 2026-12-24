# PC-5440 · A noncrossing response bound on three aging exponents in mixed spherical descent

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Analytical scaling relations among non-universal gradient-descent relaxation exponents in mixed spherical spin glasses](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5440)

**Full solution**. Necessary exponent constraints for every mixture in the question, conditional only on the stated leading powers in physical zero-temperature DMFT. No aging ansatz.

If the initial overlap has a positive limit or decays with exponent below $`3/2`$, then $`\min(1,2(1+\alpha_E)/5)\le\alpha_\mu\le1`$, with the multiplier tending to the marginal edge from below. Always $`\alpha_E\le 1+2\alpha_C`$. There is a sharper amplitude restriction at $`\alpha_\mu=1`$.

These are inequalities for nonzero pure leading powers. They do not assert that an exponent exists, that any fitted exponent is asymptotic, or that the overlap limit is nonzero.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
