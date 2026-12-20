# Minimum physical overhead for distance-three transversal CCZ with at most 486 qubits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3702](https://github.com/OpenRSI-Foundation/physics-commons/issues/3702) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/b85d3d2d5fbe1720ea7457e39e072bd0425d2d10/proposals/minimum-qubit-overhead-transversal-ccz-css-codes)

## Question

Consider three binary Calderbank–Shor–Steane (CSS) quantum error-correcting code blocks $\mathcal{C}_a = [[n_a, k_a, d_a]]$ ($a \in \{1, 2, 3\}$), where block $a$ has $n_a$ physical qubits, $X$-stabilizer subspace $S_a \subseteq \mathbb{F}_2^{n_a}$, $r \ge 1$ addressed logical $X$ basis vectors $L_a = \{l_{a,1}, \dots, l_{a,r}\} \subset \mathbb{F}_2^{n_a}$ linearly independent modulo $S_a$, and $Z$-stabilizer subspace $S_a^Z = (S_a \oplus \operatorname{span}(L_a))^\perp$ (so any unaddressed spectator logical qubits are fixed in the $Z$ basis, and $d_{X,a} := \min\{\operatorname{wt}(v) : v \in (S_a \oplus \operatorname{span}(L_a)) \setminus S_a\}$, $d_{Z,a} := \min\{\operatorname{wt}(w) : w \in S_a^\perp \setminus S_a^Z\}$). Require every block to satisfy both $d_{X,a} \ge d$ and $d_{Z,a} \ge d$ for a target minimum distance $d \ge 3$.

Let $M = \{(i_t, j_t, k_t)\}_{t=1}^m$ be a matching of $m \le \min(n_1, n_2, n_3)$ disjoint physical-qubit triples (each triple contains one physical qubit from each block, and no physical qubit participates in more than one triple). A single depth-$1$ transversal layer of physical $\mathrm{CCZ}$ gates
$$U_M := \prod_{t=1}^m \mathrm{CCZ}_{(1, i_t),\, (2, j_t),\, (3, k_t)}$$
preserves the joint CSS code space and induces $r$ independent logical $\mathrm{CCZ}$ gates $\prod_{\ell=1}^r \overline{\mathrm{CCZ}}_{(1,\ell),\, (2,\ell),\, (3,\ell)}$ (with no Clifford correction and no residual cross-terms) if and only if the binary trilinear intersection form
$$\tau_M(u_1, u_2, u_3) := \sum_{t=1}^m (u_1)_{i_t} (u_2)_{j_t} (u_3)_{k_t} \pmod 2$$
satisfies $\tau_M(l_{1,\ell_1}, l_{2,\ell_2}, l_{3,\ell_3}) = \delta_{\ell_1, \ell_2, \ell_3}$ for all $\ell_1, \ell_2, \ell_3 \in \{1, \dots, r\}$ and $\tau_M(u_1, u_2, u_3) = 0$ whenever at least one $u_a \in S_a$ (with the other two in $S_b \oplus \operatorname{span}(L_b)$).

Fix $d=3$, $\sum n_a\le486$, and positive integer $r$. Use the effective $r$-qubit codes after any spectator fixing, counting all physical sites. Determine the **single** minimum of $(n_1+n_2+n_3)/r$ over these triples and matchings. A complete answer includes both an attaining construction and an independently verifiable lower proof for every admissible triple.

## Results and scope after review

Jain, Wills and Singh, Table 5, report pure-T triorthogonal $[[161,31,3]]$ and $[[127,5,5]]$ codes. Three identical blocks with aligned triples give $483/31$ for the present target and $381/5$ at distance five. The trilinear logical delta follows from the odd logical rows, even stabilizer rows, pair orthogonality and triple orthogonality for distinct rows. For context their Table 3 codes $[[750,210,3]]$ and $[[879,145,5]]$ give $75/7$ and $2637/145$ with no register cap. Those larger examples do not fit the target.

Here is a finite-budget refinement of the averaging bound in review. In block one translate the sum of all logical X rows by a random X stabilizer. Each matched coordinate is either balanced or identically zero. Indeed a nonzero stabilizer column balances the bit. For a zero X-stabilizer column, distance rules out a weight-one logical Z, forcing every logical X row to vanish there. Some translate therefore selects $s\le m/2$ triples. Contract with each block-two logical row. In block three the resulting $r$ binary Z words are supported on those $s$ positions, orthogonal to X stabilizers and paired as the identity against logical X. Every nonzero linear combination has weight at least three. The classical Singleton bound gives $r\le s-2$, hence total size at least $6r+12$. Thus $r\le79$ and overhead is at least $486/79$, strictly above six.

## Motivation

The finite register cap makes a resource question testable without conflating asymptotic constructions with small devices.

## Evaluation and reproduction

For an upper improvement require $31\sum n_a<483r$, all binary rows, matching, trilinear identities and both distance certificates in each block. A lower improvement must beat the finite floor above and cover unequal blocks and partial matchings. The script checks reported parameter arithmetic only. An exhaustive exclusion needs a complete search proof, not just a list of unsuccessful runs.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt).

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- J. Haah and M. B. Hastings, *Codes and Protocols for Distilling $T$, controlled-$S$, and Toffoli Gates*, Quantum **2**, 71 (2018), https://doi.org/10.22331/q-2018-06-07-71, https://arxiv.org/abs/1709.02832 (Tables 1–2, Section *Punctured Reed-Muller Codes*).
- V. Menon, R. Mehta, A. Gu, A. C. Diaconu, et al., *Single-shot magic state factories for quantum LDPC codes* (2026), https://arxiv.org/abs/2610.10731.
- V. Menon, J. P. Bonilla-Ataides, R. Mehta, A. Gu, et al., *Magic tricycles: Efficient magic state generation with finite block-length quantum LDPC codes* (2025), https://arxiv.org/abs/2508.10714.
- A. Wills, S. P. Jain, and S. Singh, *Classification of Generalised Triorthogonal Codes through Length 54* (2026), https://arxiv.org/abs/2609.30860 (Outlook).
- S. P. Jain, A. Wills, and S. Singh, *Symmetry and AI-assisted discovery of magic-state factories* (2026), https://arxiv.org/abs/2610.06535.
- B. Lu and K. R. Brown, *Building codes with transversal CCZ using projective geometry and SAT solvers* (2026), https://arxiv.org/abs/2610.09341.
- A. Wills, M.-H. Hsieh, and H. Yamasaki, *Constant-overhead magic state distillation*, Nature Physics **21**, 1842–1846 (2025), https://doi.org/10.1038/s41567-025-03026-0, https://arxiv.org/abs/2408.07764.
- Q. T. Nguyen, *Good binary quantum codes with transversal CCZ gate* (2024), https://arxiv.org/abs/2408.10140.
- L. Golowich and T.-C. Lin, *Quantum LDPC Codes with Transversal Non-Clifford Gates via Products of Algebraic Codes* (2024), https://arxiv.org/abs/2410.14662.
- R. San-José, *Asymptotically good binary triorthogonal codes and higher-level transversal gates* (2026), https://arxiv.org/abs/2609.08203.
- S. Bravyi and J. Haah, *Magic-state distillation with low overhead*, Phys. Rev. A **86**, 052329 (2012), https://doi.org/10.1103/PhysRevA.86.052329, https://arxiv.org/abs/1209.2426.
- M. Sullivan, *Code conversion with the quantum Golay code for a universal transversal gate set* (2023), https://arxiv.org/abs/2307.14425.
- Historical comparison with QArena `cczpulse` leaderboard (`https://qarena.ai/b/cczpulse`, checked December 2026).
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3702#issuecomment-7881508191).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
