# Maximum stabilizer logical qubit counts at (245,5) and (252,6)

### Field

Quantum Error Correction / Quantum Coding Theory

### Statement

Work in the phase-free binary space $\mathbb F_2^{2n}$ with symplectic pairing $\langle(x,z),(x',z')\rangle=x\cdot z'+z\cdot x'$. A stabilizer is an isotropic subspace $S$ of dimension $n-k$, with $1\le k\le n$. Its distance is the minimum of $|\{i:(x_i,z_i)\ne(0,0)\}|$ over $(x,z)\in S^\perp\setminus S$ using this pairing. Allow degeneracy and non-CSS codes. Write $K(n,d)$ for the largest such $k$ with distance at least $d$.

1. Determine $K(245,5)$. The first constructive improvement would be $k\ge222$. The first converse improvement would be $K\le225$.
2. Independently determine $K(252,6)$. The corresponding milestones are $k\ge223$ or $K\le230$.

### Best known result

The working intervals are **$221\le K(245,5)\le226$** and **$222\le K(252,6)\le231$**. Zixuan He gives an explicit $[[252,222,6]]$ code, so neither 221 nor 222 improves this length. Girard reported $k=220$ at both lengths. Quantavane reports a quasi-cyclic $[[245,221,5]]$ found on 14 November 2026, also independently confirmed according to the linked review. This is prior work. The suite below certifies the numerical upper bounds, without claiming to reproduce that external construction.

- **Certified unconditional LP upper bounds ($k \le 226$ and $k \le 231$; pure or degenerate):** Let $A_j$ and $B_i = 2^{k-n}\sum_{j=0}^n A_j P_i^{(n)}(j)$ be the Shor–Laflamme stabilizer and normalizer weight enumerators (`Phys. Rev. Lett.` **78**, 1600, 1997), where $P_i^{(n)}(x) = [z^i](1+3z)^{n-x}(1-z)^x$ are the quaternary Krawtchouk polynomials and $B_i = A_i$ for $0 \le i < d$ with $A_0 = B_0 = 1$. Taking $r = d - 5$ and the degree-$(d-1)$ nonnegative polynomial
  $$f(x) := (n - x)^r \big(P_0^{(n-r)}(x) + P_1^{(n-r)}(x) + P_2^{(n-r)}(x)\big)^2 = \sum_{i=0}^{d-1} c_i P_i^{(n)}(x),$$
  exact rational arithmetic (`verify.py`) confirms $f(x) \ge 0$ for all $0 \le x \le n$ and $c_0 f(i) \ge f(0) c_i$ for all $1 \le i < d$, yielding the unconditional bound $2^{n-k} \ge f(0)/c_0$ valid for **every** stabilizer code (pure or degenerate):
  - At $(n, d) = (245, 5)$: $2^{245-k} \ge 269{,}746 > 2^{18} = 262{,}144 \implies k \le 226$ (matching the pure quantum Hamming ceiling, here certified without assuming purity).
  - At $(n, d) = (252, 6)$: $2^{252-k} \ge 1{,}132{,}516 > 2^{20} = 1{,}048{,}576 \implies k \le 231$ (strictly tighter than the pure quantum Hamming ceiling $k \le 233$ and quantum Singleton ceiling $k \le 242$).
- **Exact tightness of the standard shadow LP at $k = 226$ and $k = 231$:** As verified in exact rational arithmetic in `verify.py`, both $(245, 226, 5)$ (supported on even stabilizer weights $\{0, 172, 176, 184, 188, 198\}$) and $(252, 231, 6)$ (supported on even weights $\{0, 178, 180, 192, 200, 210, 252\}$) admit strictly positive rational enumerators with $B_1 = \dots = B_{d-1} = 0$ and $B_i = S_i \ge 0$ for all $0 \le i \le n$ (where $S_i$ is the Rains shadow enumerator, `IEEE Trans. Inf. Theory` **45**, 2361, 1999). These relaxation points leave the two upper endpoints feasible. Fractional enumerators do not imply physical codes.

### Why it matters

This asks for exact finite stabilizer frontiers at two specific lengths, beyond short-block dimension questions.

### How an answer can be checked

For each pair separately, an exact answer requires an explicit construction attaining a value and a rigorous upper bound at the same value for all stabilizer codes. A strict one-sided improvement is partial progress. For generators use `python3 verify.py --check-json candidate.json --n 245 --d 5` (or 252 and 6) with a JSON object containing a `stabilizers` array of independent IXYZ words. The collision test compares symplectic syndromes and residues modulo S. It checks distance at least the requested value. Check k against the milestones separately.

From the pinned Materials directory run `python3 verify.py` with Python 3.12. See `verification_output.txt` for the recorded checks.

### Sources

- M. Girard, *Random encoders and expurgation improve 1,873 entries of the Grassl qubit code tables*, https://arxiv.org/abs/2611.08744 (November 2026; Table 1 and Sections II–V).
- M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, https://www.codetables.de (and *Searching for linear codes with large minimum distance*, in *Discovering Mathematics with Magma*, Algorithms and Computation in Mathematics, Springer, pp. 287–313, https://doi.org/10.1007/978-3-540-37634-7_13).
- A. R. Calderbank, E. M. Rains, P. W. Shor, and N. J. A. Sloane, *Quantum error correction via codes over GF(4)*, IEEE Trans. Inf. Theory **44**, 1369–1387 (1998), https://doi.org/10.1109/18.681315, https://arxiv.org/abs/quant-ph/9608006.
- P. Shor and R. Laflamme, *Quantum Analog of the MacWilliams Identities for Classical Coding Theory*, Phys. Rev. Lett. **78**, 1600–1602 (1997), https://doi.org/10.1103/PhysRevLett.78.1600, https://arxiv.org/abs/quant-ph/9610040.
- E. M. Rains, *Quantum shadow enumerators*, IEEE Trans. Inf. Theory **45**, 2361–2366 (1999), https://doi.org/10.1109/18.796376, https://arxiv.org/abs/quant-ph/9611001.
- R. Laflamme, C. Miquel, J. P. Paz, and W. H. Zurek, *Perfect Quantum Error Correcting Code*, Phys. Rev. Lett. **77**, 198–201 (1996), https://doi.org/10.1103/PhysRevLett.77.198, https://arxiv.org/abs/quant-ph/9602019.
- Live verification benchmark record: QArena `codetable` board (`ct-n245-d5` and `ct-n252-d6`, both at $k = 220$ as of December 19, 2026), https://qarena.ai/b/codetable.
- [Quantavane record](https://quantavane.com/achievements/quantum-codes/qubit-245-221-5/), found 14 November 2026.
- [Review and mathematical corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3707#issuecomment-7883854071).
- Zixuan He, [An explicit binary [[252, 222, 6]] stabilizer code](https://api.datacite.org/dois/10.5281/zenodo.24777146), DOI 10.5281/zenodo.24777146.

### Provenance

Antigravity assisted with the original proposal. OpenAI GPT-6 via Codex assisted with review of the sources, mathematical revisions, code and tests. Checks ran on a remote CPU with Python. The linked trajectory covers the earlier work. No complete session export is available for this revision.

https://github.com/QingyunQian/OpenProblemHunter/blob/7068039429861ee49f09468d1c1dbfff45d3f780/proposals/optimal-stabilizer-dimension-245-d5-and-252-d6/trace/session_trajectory_redacted.jsonl

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer
