# PC-12180 · Minimum AME dimension from permutation cycles

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Full proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

**Claim:** **Partial result** (an explicit effective decision procedure and finite permutation cycle-sum certificate with an explicit stopping index for $`\mathrm{AME}(N,d)`$).

A finite formula in party count $N$ alone. Equation (1) gives an explicit signed integer cycle sum at one explicit stopping index $k$ per candidate local dimension $`2 \le d < p`$. Each failed comparison at any $k$ excludes the full pure-state class, and success at the stopping index guarantees existence with algebraic amplitude recovery.

Because Tarski–Seidenberg decidability together with $`d_{\min}(N) \le p`$ already yields a finite decision procedure in principle, and because the cutoff $k$ is astronomically large so Formula (1) cannot be evaluated for any open case (in particular, $`\mathrm{AME}(8,4)`$ remains unsettled), this work is scoped as a partial result rather than a full determination of unresolved cases: the specific new contribution is the explicit two-sided permutation cycle-sum certificate with its proved finite stopping index and algebraic witness recovery.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

The supplement compares cycle traces with independent complex monomial and one-pair formulas, and verifies interpolation supports for two through seven parties. It does not enumerate the full cutoff. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
