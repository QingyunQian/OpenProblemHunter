# PC-11822 · Weak causality implies past-support non-increase via local Cauchy-data swaps


Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

We prove weak causality implies PSNI for the parity-even free CAR net under the stated Haag hypothesis. The charged scalar extension is conditional on the field-inherited matrix order. The intrinsic invariant-algebra case remains open.

For the even CAR algebra the probes are UCP, also on the norm completion. For the scalar field we specify the matrix cones explicitly and withdraw the claim of intrinsic complete positivity.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. The script checks the causal separation and time-slice steps exhaustively on a finite causal diamond. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-11822](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11822)
- [Jubb, Causal State Updates in Real Scalar Quantum Field Theory, Sec. III](https://arxiv.org/abs/2106.09027)
- [Bär and Ginoux, Classical and Quantum Fields on Lorentzian Manifolds](https://arxiv.org/abs/1104.1158)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
