# PC-11808 · Partial result: Rigidity at $d+2$ weighted projective 2-design bases and a finite decidability encoding

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Partial-result proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

**Main new result (§4 — Rigidity at $d+2$ bases):** For every $d \ge 3$, any minimal weighted projective 2-design using $d + 2$ orthonormal bases must have **at least four** basis weights strictly below the universal cap $`1/(d+1)`$ (equivalently, at most $d - 2$ bases can attain the maximum weight $`1/(d+1)`$). In particular, deficits of size $r = 1, 2, 3$ are ruled out via a transition-matrix identity $`R_{ij} R_{jl} = -(\delta_j/w_j) R_{il}`$ and diagonal-algebra commutativity inside each basis.

**Decidability / finite encoding remark (§§1–3):** Equation (1) gives a finite integer-coefficient real-algebraic encoding of $`m_{\min}(d)`$ over $`[d+1, 2p]`$ with no feasibility oracle or continuous minimization tolerance. **Scope limitation:** Because Equation (1) encodes the real-algebraic feasibility question already posed by the problem via prohibitive coefficient sums ($`R=13^n`$, determinant height $H$, moment power $`K`$), it cannot be evaluated directly and yields no concrete value of $`m_{\min}(d)`$ for any dimension where neither $d$ nor $d+1$ is a prime power (for example $`d = 6`$). Determining $`m_{\min}(d)`$ explicitly in general remains open.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

The auxiliary tests verify cyclic cancellation and the full two-copy pattern in eleven dimensions, a reduced moment test against an independent recurrence and a complementary projection identity. They do not expand the prohibitive general coefficient powers. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
