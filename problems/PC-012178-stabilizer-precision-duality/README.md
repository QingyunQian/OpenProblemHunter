# PC-12178 · A variational formula for the precision tradeoff and a finite-block test for a strict stabilizer-rank exponent gap

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Write $\Gamma(c)$ for the requested limsup at error $2^{-cn}$. For every slope $0<\lambda\le2$ we identify $\sup_{c>0}(\Gamma(c)-\lambda c)$ with the regularized cost of exact vector decompositions weighted by their ranks and norms. A rank-dependent Bernoulli sampler and a reverse dyadic decomposition give matching exponents. At slope two this yields a finite-block criterion: strict separation exists iff some normalized vector on $m$ qubits has exact rank divided by squared target overlap below $2^{mE}$, with $E$ the exact asymptotic exponent.

The criterion is relative to the unknown exact exponent. We have not established a strict inequality for H powers. The transform determines a concave majorant and need not recover a nonconcave curve.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. Small exact probability spaces check simultaneous rank and variance bounds, including nonorthogonal summands and partially deterministic sampling. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-12178](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12178)
- [Bravyi et al., low-rank stabilizer decompositions](https://arxiv.org/abs/1808.00128)
- [Stabilizer Ranks, Barnes Wall Lattices and Magic Monotones, Theorem 8](https://arxiv.org/abs/2503.04101)
- [Exponential lower bounds on approximate stabilizer rank from planar tensor stability, Sec. 5.3](https://arxiv.org/abs/2612.22763)
- [Related fixed-error criterion for general targets](https://hexagonmath.org/pdf/2612.04009v1)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
