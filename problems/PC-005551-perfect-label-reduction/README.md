# PC-5551 · A terminating Bell-locality reduction on perfectly correlated support faces

We give a choice-independent flag decomposition by linear solves and spectral cuts. An input of rank r has at most r terminal classifications. On the stated promise they have bounded local dimensions. One extra failure output per party lifts a leaf witness through any number of different flag pairs, with a linear penalty for imperfect flags. We withdraw our earlier increasing-cutoff novelty claim.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

If any two parties share a perfectly correlated projective label, Bell locality is equivalent to zero inter-label coherence and locality of every populated diagonal sector. Every local state with two populated labels is a boundary point. This gives an algebraic reduction and a halting test on recursively flagged families with separable or finitely witnessed nonlocal leaves.

Other parties need not see the label. The inequalities include every trial. This leaves the general decision problem on irreducible boundary states open.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. The code checks exact coherence witnesses on rational mixtures and verifies deterministic flag consistency in a finite menu. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
python3 -B boundary.py >> actual.txt
python3 -B flags.py >> actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [Błasiak et al., all-but-one criterion](https://arxiv.org/abs/2012.07285)
- [Gutoski, Proposition 3](https://arxiv.org/abs/0805.2209)
- [Zhang and Chitambar, Proposition 2](https://arxiv.org/abs/2309.09960)

- [PC-5551](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5551)
- [Hirsch et al., Algorithmic construction of local hidden variable models for entangled quantum states](https://arxiv.org/abs/1512.00262)
- [Improved local models and new Bell inequalities via Frank-Wolfe algorithms](https://arxiv.org/abs/2302.04721)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
