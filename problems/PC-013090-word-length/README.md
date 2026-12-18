# PC-13090 · The sharp universal exact word length

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Full proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

**Claim:** **Partial result** (an explicit integer-rank decidability reformulation together with a sharp nilpotent-plus-rank-one subclass classification).

Equation (1) gives a rank-based decidability reformulation of $w(D)$ using two explicit integer coefficient matrices per candidate length $j$. A passing comparison yields a quantitative Gram determinant inequality (Section 4). Section 5 gives an elementary conductor formula and exact equality classification for a nilpotent letter paired with a rank-one letter.

**Scope and open part:** Computability of $w(D)$ by itself already follows from general elimination theory, and the matrices in Equation (1) are far too large to evaluate even at $D = 2$ ($U = 35$, $e = 4^{16}$, degree $m = sUe \approx 6 \times 10^{11}$), so Equation (1) does not determine $w(D)$ for any dimension. The sharp universal word length $w(D)$—conjecturally $D^2 - D + 1$ and known only for $D = 2$ and $D = 3$—therefore remains open, and equality between the general maximum and the two-letter subclass maximum is not asserted.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

Exact rational word spaces are checked for all 62 return sets containing the dimension in sizes 2 through 6. A second implementation enumerates all words for the size-two and size-three extremal examples modulo 101. The supplement also checks the mixed-kernel rearrangement. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
