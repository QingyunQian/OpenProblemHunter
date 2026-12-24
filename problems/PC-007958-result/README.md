# PC-7958 · Overlap versus containment of the feed-forward zone in Fewster-Verch networks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Closure of Fewster–Verch instruments under adaptive causal composition](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7958)

**Partial result**. For the literal nonempty-overlap routing rule on the card, even the summed channel can fail FV realizability for every compact localization. I separate this from a stronger causal routing rule.

A binary local POVM followed by a selected displacement at a node straddling the future boundary leaves a nonzero commutator across a null strip. No compact enlargement removes the commutator.

Partial relative to the stronger physically causal interpretation. The construction does not refute closure when the entire outcome-dependent part must be in the common future. That distinction affects which networks are admissible.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
