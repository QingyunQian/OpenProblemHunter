# Can fixed binary translation-invariant torus checks achieve linear dimension and quadratic distance?

### Field

Quantum Information & Computation — Quantum Error Correction & Biased-Noise Architectures

### Statement

Fix a constant number $c\ge1$ of bits per cell and a fixed finite list of finite-support binary linear checks. Use every translate on the periodic $L\times L$ torus. Let $k_L$ be the kernel dimension and $d_L$ its least nonzero Hamming weight, considering nonzero kernels. Is there a fixed choice and an unbounded sequence with **both** $k_L=\Omega(L)$ and $d_L=\Omega(L^2)$? In particular, does the reported obstruction below cover this precise subsequence formulation? A proof settling it would also resolve its status if already known.

### Best known result

**Reduction.** Let $H$ be the check matrix of Laurent polynomials in two variables over the binary field, with $c$ columns, reversing shifts when acting by convolution. Rank below $c$ over the fraction field gives a nonzero Laurent-polynomial kernel vector by clearing denominators. This finite-support word embeds in every sufficiently large open square or torus, so diverging distance forces full column rank. Choose $c$ independent check types. Their translates fitting in a square are independent, since a linear dependence would be a polynomial row relation. There are $cL^2-O(L)$ such checks, giving $k_L=O(L)$ also on the torus. Together with $d_L\le cL^2$, a positive lower limit of $k_L\sqrt{d_L}/(cL^2)$ with diverging distance is therefore equivalent to the two requirements in the question.

**Free open squares are excluded.** Include just translates with their entire support inside the square. Shift each nonzero check to have both coordinate minima zero. Bihomogenize its vector of ordinary polynomials to its bounding degrees $(a,b)$ in the ring $\mathbb F_2[x_0,x_1,y_0,y_1]$ graded by total x and y degrees separately. In degree $(L-1,L-1)$ monomials index precisely the sites. Multiples of each generator in this degree span exactly its allowed translates, since the two shift ranges are $0,\ldots,L-1-a$ and $0,\ldots,L-1-b$. The quotient of the free rank-$c$ module by this check submodule has diagonal Hilbert function equal to the open kernel dimension. Its bigraded Hilbert series has polynomial numerator over $(1-u)^2(1-v)^2$ by a finite graded free resolution. Hence the diagonal is eventually polynomial of degree at most two, and the rank estimate makes it affine. Zero slope gives bounded dimension. Positive slope forces a nonzero kernel of restriction to the lower-left $(L-1)$ square, so a word lives on the last row and column and has weight at most $c(2L-1)$. Either case rules out saturation even on a subsequence.

**Status on the torus.** Perković and Placke, Theorem 4.9 and Section 5, discuss the fractal-generator requirement and attribute a stronger obstruction to N. O’Dea, *Translation invariance versus classical code parameters*, Ref. 41, listed as forthcoming. I could not verify a proof or its precise hypotheses, including multiple bits per cell and arbitrary subsequences. The remaining question is conditional on that scope check. The free-square restriction argument does not carry over to changing the period. If the cited result already covers this formulation, classify it as resolved rather than opening a duplicate.

The classical Bravyi–Poulin–Terhal bound gives $k\sqrt d=O(n)$. Lin–Wills–Hsieh obtain non-translation-invariant constructions and discuss the broader translation-invariant distance and energy-barrier questions in Sec. 1.5. Yoshida Theorem 2 gives prime-alphabet fractal codes with $k=L$ and distance exponent $\log_p[p(p+1)/2]$ approaching two as the prime grows. This limit changes the alphabet. Perković–Placke Theorem 4.9 and Sec. 5 require a fractal generator for nontrivial torus saturation in their setting. This necessary condition is not a construction or an open-boundary theorem.

For Rule 90 with $x_i(t+1)=x_{i-1}(t)+x_{i+1}(t)$ over the binary field, BPT Appendix A Lemma 3 gives $3^j$ for height $2^j$ on the infinite-width strip. Their odd-width finite checks (Eq. (35), Fig. 4, odd sizes 5 through 23) do not establish a general finite-square distance theorem. An alternating first row at even cyclic width $L$ dies after one step, giving weight $L/2$ with open time. This cylinder is a diagnostic of the discarded distance assertion, separate from the two boundary regimes of the question. In the supplied finite open-time cylinder checks the distances at odd widths 5, 7, 9, 11 and 13 are the widths themselves. Here a constant initial row is allowed. In the separate BPT variant with the first bit of the initial row fixed to zero, the same five widths have distances 11, 19, 29, 37 and 49 respectively by enumeration.

### Why it matters

The fixed binary constraint matters for lattice memories with a constant number of bits and check types per cell. Allowing the alphabet to increase changes the asymptotic question.

### How an answer can be checked

Give a fixed family with both estimates, or a proof covering every such family and every unbounded sequence, including a precise reference if available. The finite cylinder and boundary examples only check conventions.

From the pinned Materials directory run `python3 verify.py` with Python 3.12. See `verification_output.txt` for the recorded checks.

### Sources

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

- [Review and mathematical corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3703#issuecomment-7888036134).

### Provenance

Antigravity assisted with the original proposal. OpenAI GPT-6 via Codex assisted with review of the sources, mathematical revisions, code and tests. Checks ran on a remote CPU with Python. The linked trajectory covers the earlier work. No complete session export is available for this revision.

https://github.com/QingyunQian/OpenProblemHunter/blob/b85d3d2d5fbe1720ea7457e39e072bd0425d2d10/proposals/translation-invariant-2d-local-classical-ldpc-bpt-bound/trace/session_trajectory_redacted.jsonl

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer
