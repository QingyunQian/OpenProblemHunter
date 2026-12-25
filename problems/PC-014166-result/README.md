# PC-14166 · A stronger reset criterion and a five-layer obstruction to worst-case conditional independence

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Depth-uniform conditional-mutual-information decay for nonunital noisy circuits at weaker noise](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14166)

**Full solution**. A strict enlargement for all depths, gates and conditioning regions, plus an obstruction at arbitrarily weak nonunital noise in dimension at least two. These are sufficient and failure regimes, without an exact critical threshold.

The inverse admissible residual scale can be taken of order the graph degree instead of its square. The terminal cost can also use only the measured diagonal effects. Conversely, for a family approaching the identity I give a fixed depth nearest-neighbor circuit with conditional mutual information bounded below independently of endpoint distance. The same family has a provable decay regime near reset.

All bounds are worst-case in the permitted circuit model. The converse takes the conditioning set to consist of edge records and marginalizes unused sites. Its small noise constant is conservative. It applies in the plane and higher dimensions.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
