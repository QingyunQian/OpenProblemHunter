# PC-14814 · A four-block mixed difference improves the antisymmetric endpoint gap by over seven orders

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14814) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For $q\ge2$, $d\ge5$ and $N=p+q\ge(d-1)q$, I find
$$1+f_*(d,p,q)\ \ge\ \frac{1}{196m_q^2d+24/(d+1)},\qquad m_q=4\ \text{for even }q,\quad m_q=5\ \text{for odd }q.$$
For example, at $d=5$ and even $q$ the gap is at least $1/15684$.

This improves the uniform endpoint estimate at exact packing in #9186 by a factor exceeding ten million for $d\ge5$. Balanced signs turn near antisymmetry into a small error in a complete partition sum. A mixed difference of two simultaneous block exchanges then forces a product of two whole-block differences to be small, contrary to their measured sign statistics. Clipping the spectator sum avoids a dimension loss. The general threshold and the remaining reference integers of #9139 are still open.

## Reproduction

Run `python3 verify.py` using the standard library and compare [the output](trace/check.txt). These finite checks supplement the proof for all parameters.

The comparison factor refers to the uniform endpoint bound of #9186. Other bounds can be stronger away from exact packing. The four-block argument requires at least four satellite blocks.

## Sources

- [Das, Bäuml and Horodecki, Prop. S17 and Open Problem S6](https://arxiv.org/abs/2612.02372).
- [Qian, #9139, Sections 3 and 5](https://github.com/QingyunQian/OpenProblemHunter/blob/86f1608945ac86206ea89f423487c6c2299467cc/problems/PC-014814/proof.md).
- [Zhang and Cui, #9186, proof](https://github.com/DelicateNorman/pc-14814/blob/bf671bc4564971b694e5908db5c16b386bba634e/submission/proof.md), especially common-basis collision estimates.
