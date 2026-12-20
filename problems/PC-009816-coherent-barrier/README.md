# PC-9816 · An equivalence between coherent energy barriers and ground-space circuit distinguishability

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

A polynomial path with the two endpoint guarantees exists exactly when some polynomial circuit with constant workspace has a ground-space compression inverse-polynomially far from scalars. Whenever this holds, the maximum expected excess energy can be reduced to any prescribed inverse polynomial. One efficiently preparable ground state suffices.

The reduction uses controlled circuits on a small-amplitude flag. It works without the local topological order assumption. The existence of the distinguishing circuit for every family in the question and the lattice-only variant remain open.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. An exact rational matrix test checks the commutator and reflection average on a leaking block. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-9816](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9816)
- [Landon-Cardinal and Poulin, Local topological order inhibits thermal stability in 2D](https://arxiv.org/abs/1209.5750)
- [Gharibian and Sikora, Ground state connectivity of local Hamiltonians](https://arxiv.org/abs/1409.3182)
- [Classifying 2D topological phases](https://arxiv.org/abs/2405.17379)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
