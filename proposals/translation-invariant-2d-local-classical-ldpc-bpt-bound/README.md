# Can a fixed binary translation-invariant cell saturate the classical two-dimensional locality bound?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3703](https://github.com/OpenRSI-Foundation/physics-commons/issues/3703) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/b85d3d2d5fbe1720ea7457e39e072bd0425d2d10/proposals/translation-invariant-2d-local-classical-ldpc-bpt-bound)

## Question

Fix once and for all $c\ge1$ binary bits per cell and a finite list of finite-support binary linear checks. On an $L\times L$ grid include all translates, either periodically on both axes or, for the open variant, keeping just translates whose full support lies inside the square. Do not tune the cell, interaction range or check list with $L$. Let $n=cL^2$, $k_L$ be the binary kernel dimension and $d_L$ the minimum nonzero Hamming weight.

Does there exist such a model and an unbounded sequence of sizes, with a single boundary choice along the sequence, satisfying $d_L\to\infty$ and $\liminf k_L\sqrt{d_L}/n>0$? An example in either regime suffices for existence. State explicitly which boundary is used. A negative answer must address both regimes or be labeled partial.

## Results and scope after review

The classical Bravyi–Poulin–Terhal bound gives $k\sqrt d=O(n)$. Lin–Wills–Hsieh obtain non-translation-invariant constructions and discuss the broader translation-invariant distance and energy-barrier questions in Sec. 1.5. Yoshida Theorem 2 gives prime-alphabet fractal codes with $k=L$ and distance exponent $\log_p[p(p+1)/2]$ approaching two as the prime grows. This limit changes the alphabet. Perković–Placke Theorem 4.9 and Sec. 5 require a fractal generator for nontrivial torus saturation in their setting. This necessary condition is not a construction or an open-boundary theorem.

For Rule 90 with $x_i(t+1)=x_{i-1}(t)+x_{i+1}(t)$ over the binary field, BPT Appendix A Lemma 3 gives $3^j$ for height $2^j$ on the infinite-width strip. Their odd-width finite checks (Eq. (35), Fig. 4, odd sizes 5 through 23) do not establish a general finite-square distance theorem. An alternating first row at even cyclic width $L$ dies after one step, giving weight $L/2$ with open time. This cylinder is a diagnostic of the discarded distance assertion, separate from the two boundary regimes of the question. In the supplied finite open-time cylinder checks the distances at odd widths 5, 7, 9, 11 and 13 are the widths themselves. Here a constant initial row is allowed. In the separate BPT variant with the first bit of the initial row fixed to zero, the same five widths have distances 11, 19, 29, 37 and 49 respectively by enumeration.

## Motivation

The fixed binary constraint matters for lattice memories with a constant number of bits and check types per cell. Allowing the alphabet to increase changes the asymptotic question.

## Evaluation and reproduction

Give the fixed checks, boundary rule, sequence and rigorous dimension and distance estimates, or prove a universal obstruction. The script exhausts small cylinders and verifies the alternating-row counterexample. It is not an asymptotic proof.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt).

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- S. Bravyi, D. Poulin, and B. Terhal, *Tradeoffs for Reliable Quantum Information Storage in 2D Systems*, Phys. Rev. Lett. **104**, 050503 (2010), https://doi.org/10.1103/PhysRevLett.104.050503, https://arxiv.org/abs/0909.5200 (Eq. (5), Appendix A, Lemma 3).
- T.-C. Lin, A. Wills, and M.-H. Hsieh, *Geometrically Local Quantum and Classical Codes from Subdivision* (2023), https://arxiv.org/abs/2309.16104 (Theorem 1.4, Corollary 1.6, Section 1.5 *Geometrically Local Codes with Translation Invariance?*).
- D. Ruiz, J. Guillaud, A. Leverrier, M. Mirrahimi, and C. Vuillot, *LDPC-cat codes for low-overhead quantum computing in 2D*, Nature Communications **16**, 1040 (2025), https://doi.org/10.1038/s41467-025-56298-8, https://arxiv.org/abs/2401.09541.
- C. Leroux and J. K. Iverson, *Romanesco codes: Bias-tailored qLDPC codes from fractal codes* (2025), https://arxiv.org/abs/2506.00130 (Section II.4, Table 1, Section V).
- L. G. Gunderman, *New local stabilizer codes from local classical codes* (2025), https://arxiv.org/abs/2503.20717.
- J. Guillaud and M. Mirrahimi, *Repetition Cat Qubits for Fault-Tolerant Quantum Computation*, Phys. Rev. X **9**, 041053 (2019), https://doi.org/10.1103/PhysRevX.9.041053, https://arxiv.org/abs/1904.09474.
- A. S. Darmawan, B. J. Brown, A. L. Grimsmo, D. K. Tuckett, and S. Puri, *Practical Quantum Error Correction with the XZZX Code and Kerr-Cat Qubits*, PRX Quantum **2**, 030345 (2021), https://doi.org/10.1103/PRXQuantum.2.030345, https://arxiv.org/abs/2104.09539.
- B. Yoshida, *Exotic topological order in fractal spin liquids*, Phys. Rev. B **88**, 125122 (2013), https://arxiv.org/abs/1302.6248.
- Historical comparison with QArena `catldpc` leaderboard (`https://qarena.ai/b/catldpc`, checked December 2026).
- Yoshida, [arXiv:1111.3275](https://arxiv.org/abs/1111.3275), Theorem 2.
- Perković and Placke, [arXiv:2612.00406](https://arxiv.org/abs/2612.00406), Theorem 4.9 and Sec. 5.
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3703#issuecomment-7881508861).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
