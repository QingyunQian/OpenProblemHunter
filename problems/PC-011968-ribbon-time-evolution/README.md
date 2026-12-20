# PC-11968 · A trace-preserving real-time ribbon theory for nonmodular mixed orders

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For a unitary modular parent and any fusion-closed error sector, paired local ribbon jumps give a normalized two-branch real-time theory. Under local reachability the planar strong probe category is exactly the centralizer, and its transparent lines form the intersection with the error sector. We give a separate conjugation test and a positive short-time loss formula. Examples include non-Abelian survivors and non-Abelian proliferation in the S3 double.

A regulated long-distance construction for the stated proliferation mechanism. Not a classification of arbitrary microscopic channels. The planar statement uses contractible test loops. Noncontractible holonomies depend also on the initial sector.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. All 512 fusion multiplicities and two double-centralizer tests in the S3 double, plus finite-cut channel predictions. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-11968](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11968)
- [Noisy approach to intrinsically mixed-state topological order](https://arxiv.org/abs/2403.13879)
- [SymTFT and maximally decohered boundaries](https://arxiv.org/abs/2612.02573)
- [Replica and negativity comparison](https://arxiv.org/abs/2602.16597)
- [Müger double centralizer](https://arxiv.org/abs/math/0201017)
- [Cui, Hong and Wang on the S3 double](https://arxiv.org/abs/1401.7096)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
