# PC-14018 · Click-free selection defeats a product-only VBC threshold even with zero communication

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Dark-count-tolerant closed-laboratory test for the VBC causal inequality](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14018)

**Negative result**. No nontrivial corrected threshold from the stated upper bounds on joint click products and lower bounds on tapping and detection alone. The obstruction already occurs with a fixed causal order and exact zero products. I also bound raw directional dependence under calibrated monitoring.

A shared pair of guesses and early optical pulses make the click-free score approach $`1+(2+\sqrt2)/4`$, with success probability independent of the settings. The same limit holds for independent nonzero dark counts compatible with any positive proposed product tolerances. Actual communication can be identically zero.

This does not challenge the unconditional VBC inequality or claim a loophole for a test with extra sampling assumptions. A bound using further observed data such as a sufficiently large retained fraction, or a restriction on emissions, is a different question.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
