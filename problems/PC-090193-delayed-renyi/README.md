# An arbitrary first failure of additivity at high Rényi orders

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

[Proof with Kraus prescription](proof.md) · [Checks](check.py) · [Output](output.txt) · [Work log](log.md) · [Computation and search excerpts](trace/README.md)

For any prescribed $m\ge3$ one finite channel has exactly additive minimum output entropy at all lengths below $m$, with a strict violation at $m$ simultaneously for every $p\in[m+1,\infty]$. For any given $p>m$ one may enlarge the parameters. The gap can be made arbitrarily large. In particular $m=3$ works at order four and at min-entropy.

The channel offers a constant output and $m$ lists of success operators. The last list uses conjugates of matrices from all the other lists with the same label. Every word with fewer than $m$ letters can be bounded using an independent random matrix family. With all $m$ present, maximally entangled pairs give a large eigenvalue by matching the labels. A finite grid and exact algebraic comparisons specify the channel deterministically. The construction is too large for practical enumeration.

## Verification

The proof is analytic. Sections 2 and 3 give a uniform operator bound including repeated uses of each family. Section 4 handles entangled inputs and failure blocks. Section 5 specifies the input giving the strict inequality. No tolerance or numerical optimizer enters the proof.

Run the optional checks with Python 3.8+ from this directory.

~~~sh
python3 -IS check.py
~~~

The program checks parameter inequalities through $m=64$, exhaustively expands a small fourth trace moment with a repeated matrix family, and checks a small entangled contraction and a sign change. These computations are diagnostics. They do not enumerate the table or certify the general theorem.

## Prior work and scope

- [PC-90193 and proposal #1998](https://github.com/OpenRSI-Foundation/physics-commons/issues/1998). I proposed this question. Its account of the prior work missed the following manuscript.
- [Jinzhao Wang, *Arbitrarily delayed violations of additivity of classical capacity*, Hexagon 2612.01559v1, 13 December 2026](https://hexagonmath.org/2612.01559v1). [Theorem 1](https://hexagonmath.org/pdf/2612.01559v1) with $\Delta=1$ already gives an affirmative answer at orders through $1+\delta$, including the von Neumann case. The high orders established here lie beyond the interval in that theorem. The identifier is on Hexagon.
- [Yuxuan Zhang's three-copy construction](https://yuxuanzhang1995.github.io/agentic-research/delayed-onset-additivity/) uses order $1/1000$ and the option of a constant output. That option also fixes the shorter-length minima here.

I claim no priority for the existential yes/no answer, mixed-unitary realization, small dimensions, or the intermediate range of orders. OpenAI Codex assisted with the research, proofs, checks and writing. Text and data are under CC BY 4.0. Original code is under Apache-2.0.
