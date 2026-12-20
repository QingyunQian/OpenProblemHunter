# PC-5665 · Exact angular operator entropy in interacting ballistic circuits and a uniform localized bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

In each $d\ge2$ we construct a finite-depth Floquet lattice gas with interacting phase scattering, commuting conserved charges and exactly computable operator entropy. A single-site flip has a flat spectrum of rank $2^{N_t}$, with $N_t/t$ the fraction of a line segment cut separating two ballistic rays, while all local operators have entropy $O(t)$. In an interacting one-dimensional version with conserved quantum barriers the same flip has bounded entropy even in coherent superposition of barrier sectors.

This solves the scaling question for the specified model families. The localized example has exact fragmentation. Logarithmic growth in generic disordered Hamiltonians remains open here.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Direct Boolean phase differences and reduced-state spectra are checked independently for short histories. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-5665](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5665)
- [Classical Simulability from Operator Entanglement Scaling](https://arxiv.org/abs/2603.05656)
- [Operator delocalization in disordered spin chains via exact MPO marginals](https://arxiv.org/abs/2601.12446)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
