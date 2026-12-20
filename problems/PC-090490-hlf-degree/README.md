# PC-90490 · A linear Boolean degree lower bound for the two-dimensional hidden linear function

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Every exact solution has some output of Boolean degree at least $2\lfloor(2\lfloor R/2\rfloor C+8)/16\rfloor+1$ when $2\lfloor R/2\rfloor C\ge8$. For square grids this gives depth at least $2\log_2 N-3-o(1)$ with arbitrary two-input gates and unrestricted fan-out.

This improves the leading lower-bound coefficient on square grids. The logarithmic versus log-squared gap and the specific finite threshold in the problem remain open. No assumption is made that any one output depends on all inputs.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. The verifier checks the eight-site dual witness, all degree-two cancellations and the path substitution and parity projection for small sizes. The proof gives the general lifting argument. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-90490](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90490)
- [Proposal #3693](https://github.com/OpenRSI-Foundation/physics-commons/issues/3693)
- [Bravyi, Gosset and König, Quantum advantage with shallow circuits](https://arxiv.org/abs/1704.00690)
- [QArena HLF depth lower-bound track, finite benchmarks](https://qarena.ai/b/hlfdepthlb)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
