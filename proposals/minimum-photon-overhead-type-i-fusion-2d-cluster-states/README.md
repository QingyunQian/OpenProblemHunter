# Sharp Type-I fusion photon cost for the 4 by 4 cluster and asymptotic square grids

### Field

Quantum Information / Photonic Quantum Computing

### Statement

Consider the deterministic-outcome-adaptive preparation of a target $N$-qubit photonic graph state $|G\rangle$ (unique $+1$ eigenstate of $K_v = X_v \prod_{u \in N_G(v)} Z_u$) from two-photon Bell pairs ($|P_2\rangle$, each costing $2$ supplied photons) using ideal, unboosted **Browne–Rudolph Type-I linear-optical fusion** (*Phys. Rev. Lett.* **95**, 010501, 2005) and free single-qubit operations. Formally, an adaptive policy is a halting Markov decision process over graph states starting from the empty graph ($n = 0$):
- **Paid resource generation (`B`):** Append a fresh two-vertex connected component (Bell pair, $2$ supplied photons). Every supplied photon is counted permanently, including photons later measured away or destroyed by failed fusions.
- **Free operations:** Local complementation (`LC(v)`, complementing all edges among neighbors of $v$, realized by single-qubit Cliffords), Pauli-$Z$ measurement (deleting any chosen vertices to leave the induced subgraph), classical feed-forward, and vertex relabelling.
- **Ideal unboosted Type-I fusion (`FUSE(u, v)`):** Applied to any two distinct live photons $u, v$, with Kraus operators $K_{\pm} = (|0\rangle\langle 00| \pm |1\rangle\langle 11|)/\sqrt{2}$ on success and odd-parity projections $|01\rangle, |10\rangle$ on failure (known Pauli byproducts corrected immediately):
  - *Success (probability $1/2$):* Photon $v$ is detected and removed, while photon $u$ survives with updated neighborhood equal to the **symmetric difference** $N'(u) = (N(u) \triangle N(v)) \setminus \{u, v\}$ (common neighbors cancel).
  - *Failure (probability $1/2$):* Both $u$ and $v$ are destroyed, leaving the induced subgraph on all remaining live photons, whose surviving entangled fragments may be arbitrarily **recycled**.

For a policy $\pi$ halting with probability $1$ at a state holding $|G\rangle$ (up to vertex relabelling), let $E(\pi)$ be the expected total number of supplied photons (computed exactly via the linear balance system $E_i = c_i + \tfrac{1}{2} E_{s(i)} + \tfrac{1}{2} E_{f(i)}$ for finite-state policies, where $c_i = 2 \cdot \#\text{Bell pairs added in state } i$, and $E_{\mathrm{term}} = c_{\mathrm{term}}$). Define the minimum expected photon overhead
$$E^*(G) := \inf_{\pi} E(\pi).$$

For the small linear cluster states $P_2, P_3, P_5$, the exact optima are completely settled: $E^*(P_2) = 2$, $E^*(P_3) = 8$, and $E^*(P_5) = 28$. By contrast, for two-dimensional open grid cluster states $P_a \square P_b$ (the canonical resource states of measurement-based and fusion-based photonic quantum computing; Browne–Rudolph 2005, Kieling–Gross–Eisert 2006–2007, Bartolucci et al. 2023, Staudacher–Jeevanesan–Guggemos 2026), exact optimal policies and sharp lower bounds remain wide open.


1. Determine $E^*(P_4\square P_4)$ with unrestricted adaptive recycling.
2. Given quadratic growth, determine the sharp $\liminf_{L\to\infty} E^*(P_L\square P_L)/L^2$.

Each invocation uses a fresh independent fair fusion outcome. Any resource cap must be stated separately.

### Best known result

**Quadratic order.** At least $L^2$ photons must survive. For an upper bound make independent stars on a larger square, with three private sacrificial leaves for each incident bond. Each star has bounded expected Bell-pair cost by fusing centers and restarting locally. Try at most three separate leaf pairs per bond until success. On success the surviving leaf has the two centers as neighbors. Local complementation there and deletion insert the desired edge. Failures only remove leaves. Remove unused leaves. Each bond succeeds independently with probability $7/8$. Orient right and down, pad the outer boundary with dummy neighbors, and retain inner sites for which both outgoing bonds succeeded. These are independent sites of density $49/64$, above the square site threshold. All edges between retained neighbors are present. Delete other sites.

Browne et al., Sec. III.2 and App. A.5, extract a regular hexagonal patch of linear side proportional to the starting side with high probability. Van den Nest et al., Theorem 11 and Fig. 2, give the regular lattice conversion with constant scale overhead. The single-site Pauli measurements used are available by local complementation, deletion and frame correction. Start with sufficiently large constant times $L$ per side, crop excess, and restart a failed extraction. Success probability bounded away from zero gives expected $O(L^2)$, hence $\Theta(L^2)$ overall.

**Finite certificate.** The attached tests give
$$2021/12\le E^*(P_4\square P_4)\le84992,$$
a ratio $1019904/2021$. For the upper bound tag one Bell pair by each grid edge, grouped by the row of its smaller row-major endpoint. Merge two edge-disjoint subgraphs by fusing duplicate copies of each common vertex. At the first failure discard both subgraphs and restart this merge from scratch. The symmetric difference rule gives precisely the union on success, since no edge occurs twice. With $s$ shared vertices the exact recurrence is $2^s(C_1+C_2)$, starting with 2 per edge. The script prints and replays a binary tree with row costs 104, 104, 104 and 20. Each of the three higher merges shares four vertices. It checks the final labeled graph, in addition to the separate naive restart bound. The much better **reported** 5,344.46 on QArena is rounded, under caps of 512 states and 80 live photons. An exact policy for this score is unavailable here, so it does not enter the formal interval.

For the lower bound sum the supplied size charges over connected components, stopping when any reaches size 16. The table gives nondecreasing superadditive charges through 16 and bounds expected charge after a fusion of two components by their old sum. Cap the merged size at 16 for the success term. On failure the two reduced components may split, which only lowers charge. Operations internal to a component cannot increase the sum. An isolated input costs zero charge and cannot grow another component. A Bell pair adds 2. Stopping first at a finite horizon and using nonnegativity and Fatou gives the stated bound for almost surely terminating policies. The separate linear charge gives asymptotic cost per photon at least 12.

### Why it matters

The leading constant measures the resource cost of recycling failed entangling operations even after the order of growth is fixed.

### How an answer can be checked

For the finite infimum give matching lower and achievable upper bounds (or a convergent policy sequence). Provide transition graphs and exact expectations for finite policies. Use `python3 verify.py --check-json policy.json --target grid4x4`. A cost above the reported score is only a certification improvement if it improves the rigorous endpoint. For the liminf prove a lower bound valid eventually up to vanishing error and attain it along an unbounded sequence. One-sided improvements are partial.

From the pinned Materials directory run `python3 verify.py` with Python 3.12. See `verification_output.txt` for the recorded checks.

### Sources

- D. E. Browne and T. Rudolph, *Resource-Efficient Linear Optical Quantum Computation*, Phys. Rev. Lett. **95**, 010501 (2005), https://doi.org/10.1103/PhysRevLett.95.010501, https://arxiv.org/abs/quant-ph/0405157.
- D. Gross, K. Kieling, and J. Eisert, *Potential and limits to cluster-state quantum computing using probabilistic gates*, Phys. Rev. A **74**, 042343 (2006), https://doi.org/10.1103/PhysRevA.74.042343, https://arxiv.org/abs/quant-ph/0605014.
- K. Kieling, D. Gross, and J. Eisert, *Minimal resources for linear optical one-way computing*, J. Opt. Soc. Am. B **24**(2), 184–188 (2007), https://doi.org/10.1364/JOSAB.24.000184, https://arxiv.org/abs/quant-ph/0601190.
- S. Bartolucci et al., *Fusion-based quantum computation*, Nature Communications **14**, 912 (2023), https://doi.org/10.1038/s41467-023-36493-1, https://arxiv.org/abs/2101.09310.
- M. C. Löbl, L. A. Pettersson, A. Jena, L. Dellantonio, S. Paesani, and A. S. Sørensen, *Generating graph states with a single quantum emitter and the minimum number of fusions*, Phys. Rev. A **111**, 052604 (2025), https://doi.org/10.1103/PhysRevA.111.052604, https://arxiv.org/abs/2412.04587.
- K. Staudacher, B. Jeevanesan, and T. Guggemos, *Adaptive framework for failure-aware protocols in fusion-based graph-state generation*, Phys. Rev. A **114**, 032614 (2026), https://doi.org/10.1103/2z98-6bsp, https://arxiv.org/abs/2601.02087.
- Live verification benchmark record and verified $P_5$ optimality proof: QArena `fusion` board (`fp-type1-grid4x4` record $5{,}344.46$ photons as of December 19, 2026), https://qarena.ai/b/fusion; W. Nilsson, *The five-photon path has exact Type-I fusion cost (28, 10, 7)*, https://github.com/WillyNilsson/open-math-agents/blob/1582ff7c450eca303625404bd435b9d66285b8db/research/quantum-and-ramsey/five-photon-proof.md.
- Browne et al., [arXiv:0709.1729v3](https://arxiv.org/abs/0709.1729v3), Sec. III.2 and App. A.5.
- Van den Nest et al., [arXiv:quant-ph/0702116v2](https://arxiv.org/abs/quant-ph/0702116v2), Theorem 11 and Fig. 2.
- [Review and mathematical corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3709#issuecomment-7885361505).

### Provenance

Antigravity assisted with the original proposal. OpenAI GPT-6 via Codex assisted with review of the sources, mathematical revisions, code and tests. Checks ran on a remote CPU with Python. The linked trajectory covers the earlier work. No complete session export is available for this revision.

https://github.com/QingyunQian/OpenProblemHunter/blob/7068039429861ee49f09468d1c1dbfff45d3f780/proposals/minimum-photon-overhead-type-i-fusion-2d-cluster-states/trace/session_trajectory_redacted.jsonl

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer
