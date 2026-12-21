# Can a clean reversible Reed–Solomon locator for decoded quantum interferometry use near-linear Toffoli count and linear width?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Fix a binary extension field $\mathbb{F}_{2^m}$ ($q = 2^m$) in polynomial basis and an error-correction radius $t \ge 1$ ($2t < q - 1$). For a Reed–Solomon code of length $N \le q - 1$ correcting up to $t$ errors, an error pattern $e \in \mathbb{F}_{2^m}^N$ of Hamming weight $|e| \le t$ with support $\operatorname{supp}(e) \subseteq \mathbb{F}_{2^m}^\times$ produces $2t$ syndromes
$$S_j = \sum_{a \in \operatorname{supp}(e)} e_a\, a^j \in \mathbb{F}_{2^m} \qquad (j = 1, \dots, 2t).$$
Its normalized **error-locator polynomial** $\Lambda(Z) := \prod_{a \in \operatorname{supp}(e)} (1 + a Z) = 1 + \lambda_1 Z + \dots + \lambda_t Z^t \in \mathbb{F}_{2^m}[Z]$ (with $\lambda_r = 0$ for $r > |e|$) and error-evaluator polynomial $\Omega(Z)$ give the normalized coprime solution of the Reed–Solomon **key equation** (Sugiyama et al., *Inf. Control* **27**, 87–99, 1975)
$$\Lambda(Z)\, S(Z) \equiv \Omega(Z) \pmod{Z^{2t}}, \qquad \deg \Omega < \deg \Lambda \le t, \qquad S(Z) = \sum_{j=1}^{2t} S_j Z^{j-1}.$$

Take the full evaluation set $\mathbb F_{2^m}^\times$ with nonzero magnitudes at distinct error locations. Use coefficient bits in the polynomial basis modulo the lexicographically first monic irreducible polynomial of degree m. Require $\Lambda(0)=1$ and $\gcd(\Lambda,\Omega)=1$. For zero syndrome take $(1,0)$ with $\deg0=-\infty$. Two solutions have identically vanishing cross difference since its degree is below $2t$ and it vanishes modulo $Z^{2t}$. Coprimality and normalization then force equality.

Is there a uniform family with $O(tm\log^C(2tm))$ Toffolis for some universal C and $O(tm)$ total live qubits? Use exact all-to-all X, CX and CCX circuits, no measurements, returning every clean helper to zero and preserving the $2tm$ input bits. Write the t nonconstant coefficients of $\Lambda$ on $tm$ initially zero bits, zero padded. Correctness is coherent on the entire promised subspace. Outside it any reversible extension is allowed. A classical description may take the defining polynomial as input.

## Best known result

The mandatory input and output alone cost $3tm$ qubits. A full decoded word would use another $Nm$ output bits for a different contract. Ordinary reversible Berlekamp–Massey and a blocking argument with $\lceil\sqrt t\rceil$-step windows, linear evaluation/interpolation and adjugate cleanup already motivate a baseline $O(t^{3/2}\operatorname{poly}(m))$ at linear width, as noted in review. The new target is near-linear in **bits**. In arXiv:2510.10967 §III.4, $n=2t,b=m$ gives $2nb=4tm$. The full-GCD space question in §VII.2 is separate. The 440,000-Toffoli phase circuit in arXiv:2610.22367 Eq. (24) and SI I.1 permits failures and has seven wrong signs in 100,000 tests, so it is not an exact locator benchmark.

## Why it matters

A clean locator is a coherent subroutine of decoded quantum interferometry. Avoiding large intermediate histories while retaining fast polynomial operations is the issue.

## How an answer can be checked

Exhibit a polynomial-time classical circuit generator, prove the promised map including zero errors and all cleanup, and bound peak width and CCX count uniformly over the allowed parameters. A disproof must rule out every fixed polylog exponent at linear width. No benchmark minimum, full-word decoding, or approximate phase task is posed.

## Sources

- Y. Sugiyama, M. Kasahara, S. Hirasawa, and T. Namekawa, *A method for solving key equation for decoding Goppa codes*, Information and Control **27**(1), 87–99 (1975), https://doi.org/10.1016/S0019-9958(75)90090-X.
- C. Gidney, *Halving the cost of quantum addition*, Quantum **2**, 74 (2018), https://doi.org/10.22331/q-2018-06-18-74, https://arxiv.org/abs/1709.06648.
- S. P. Jordan, N. Shutty, M. Wootters, A. Zalcman, A. Schmidhuber, R. King, S. V. Isakov, T. Khattar, and R. Babbush, *Optimization by Decoded Quantum Interferometry*, Nature **646**, 831–836 (2025), https://doi.org/10.1038/s41586-025-09527-5, https://arxiv.org/abs/2408.08292.
- T. Khattar, N. Shutty, C. Gidney, A. Zalcman, N. Yosri, D. Maslov, R. Babbush, and S. P. Jordan, *Verifiable Quantum Advantage via Optimized DQI Circuits* (October 2025 / November 2026), https://doi.org/10.1103/2cxf-9srg, https://arxiv.org/abs/2510.10967 (Theorem II.11, Section III.2–III.4, and Section VII.2 Open Questions 1–3).
- A. Gu, A. H. Kemeny, S. F. Yelin, and M. D. Lukin, *Discovering state-of-the-art quantum circuits with large language models* (October 2026), https://arxiv.org/abs/2610.22367 (Table 1 and SI Section I.1).
- T. Khattar, N. C. Rubin, C. Gidney, M. Broughton, G. H. Low, and R. Babbush, *Leveraging verifiable structure in quantum circuits to find more efficient compilations with agentic AI* (October 2026), https://arxiv.org/abs/2610.23832 (Section III.2).
- Live exact-verified finite-field error-locator benchmark: QArena `rslocator` leaderboard (`rs-q16-t2-a64`: `88` rev / `53` `-mx`; `rs-q32-t2-a96`: `128` rev / `77` `-mx`; `rs-q16-t3-a160`: `240` rev / `177` `-mx`, accessed December 19, 2026), https://qarena.ai/b/rslocator.
- [DQI optimization](https://arxiv.org/abs/2510.10967) and [phase-correction comparison](https://arxiv.org/abs/2610.22367).

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
