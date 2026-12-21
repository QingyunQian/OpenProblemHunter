# PC-8711 · A rational series for the all-POVM isotropic Bell threshold with a uniform stopping rule

The [revised proof](proof.md) credits the earlier finite-menu, outer-polytope and setting-saturation results. A smaller rational chart grid now attains the same error guarantee.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

We give an exact convergent series of rational finite LP values for $v_*(d)$ with an a priori error at most $2^{-m}$ at level $m$. A one-sided variant yields algebraic brackets and a finite bound on the required number of settings for any prescribed visibility gap.

This is a constructive representation of the threshold. Its finite games are very large. We make no claim to a practical small-dimensional record, a simple closed form or a terminating comparison of an algebraic input with the exact threshold in the equality case.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. The script checks the net radius, eigenvalue and shrinkage constants with rational arithmetic. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-8711](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8711)
- [Hirsch et al., Algorithmic construction of local hidden variable models for entangled quantum states](https://arxiv.org/abs/1512.00262)
- [Improved local models and new Bell inequalities via Frank-Wolfe algorithms](https://arxiv.org/abs/2302.04721)
- [Werner and Isotropic States Separate Quantum Steering from General-Measurement Bell Nonlocality in Every Dimension](https://hexagonmath.org/pdf/2612.01720v1)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
