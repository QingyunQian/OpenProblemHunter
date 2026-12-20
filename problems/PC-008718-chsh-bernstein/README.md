# PC-8718 · No isotropic CHSH distillation through eleven boxes for the full nonlocal interval

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For every real $v\in[1/2,1]$ and every wiring of at most eleven isotropic PR boxes, including adaptive local orders and shared randomness, the CHSH score is at most $4v$. Using one box attains equality. Below $1/2$ locality precludes any nonlocal output.

The theorem covers the whole visibility interval requested, with a copy cap. The coefficientwise relaxation is only used for upper bounds. The unrestricted finite-copy question remains open here.

[Proof](proof.md) · [Output](check_output.txt) · [Log](log.md) · [Tool excerpts](trace/events.jsonl)

## Reproduction

Use GNU C++17 with OpenMP, and Python 3.10 or newer, assertions on. Allow about 1 GB RAM. Set thread count for the available CPU budget. The full CPU run took around two minutes with 30 threads on the test host. Pass `quick` to stop at nine copies.

~~~sh
OMP_NUM_THREADS=16 python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

[Optimizer](bell.cpp) · [Driver and separate small-size enumeration](verify.py)

## Sources

- [PC-8718](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8718)
- [Forster, Bounds for Non-Locality Distillation Protocols, dynamic program and grid tests](https://arxiv.org/abs/1105.1357)
- [Beigi and Gohari, maximal correlation and wirings](https://arxiv.org/abs/1409.3665)

OpenAI Codex assisted with research, writing and verification. Original text and data under CC BY 4.0 and original code under Apache-2.0.
