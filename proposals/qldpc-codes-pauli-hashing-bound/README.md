# Exact hashing-rate attainment with uniformly bounded Pauli stabilizer checks

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3562](https://github.com/OpenRSI-Foundation/physics-commons/issues/3562) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/35ad7a6e1860c4c69c4143529eefa64ba904f279/proposals/qldpc-codes-pauli-hashing-bound)

## Question

For a probability vector $\mathbf{p} = (p_I, p_X, p_Y, p_Z) \in \Delta_3$ ($p_P \ge 0$, $\sum_{P \in \{I, X, Y, Z\}} p_P = 1$), consider the memoryless single-qubit Pauli channel
$$\Lambda_{\mathbf{p}}(\rho) := \sum_{P \in \{I, X, Y, Z\}} p_P\, P \rho P$$
and its unassisted **Pauli hashing rate** (coherent information of a maximally mixed input)
$$R_{\mathrm{hash}}(\mathbf{p}) := \max\{0,\, 1 - H(\mathbf{p})\}, \qquad H(\mathbf{p}) := -\sum_{P \in \{I, X, Y, Z\}} p_P \log_2 p_P \quad (0 \log_2 0 := 0).$$

A family of qubit Pauli stabilizer codes $\{[[n, k_n]]\}$ ($n \to \infty$, with no CSS restriction and allowing degenerate codes) is **uniformly $(w, v)$-LDPC** if there exist fixed positive integers $w, v$ independent of $n$ such that every code in the family admits a generating set (possibly redundant) for its stabilizer group in which:
1. every generator acts nontrivially on at most $w$ physical qubits (check weight $\le w$), and
2. every physical qubit is acted on nontrivially by at most $v$ generators in that set (qubit degree $\le v$).

Say that $\mathbf{p} \in \Delta_3$ is **qLDPC hashing-attainable** ($\mathbf{p} \in \mathcal{A}_{\mathrm{LDPC}}$) if there exist constants $w, v \in \mathbb{N}$ (allowed to depend on $\mathbf{p}$), an infinite uniformly $(w, v)$-LDPC family of stabilizer codes $\{[[n, k_n]]\}$, isometric stabilizer encoding channels $\mathcal{E}_n$ into the codespaces, and unassisted CPTP recovery channels $\mathcal{D}_n$ back to the $k_n$-qubit logical register such that
$$\liminf_{n \to \infty} \frac{k_n}{n} \ge R_{\mathrm{hash}}(\mathbf{p}) \qquad \text{and} \qquad \lim_{n \to \infty} F_e\!\left(2^{-k_n} I_{2^{k_n}},\, \mathcal{D}_n \circ \Lambda_{\mathbf{p}}^{\otimes n} \circ \mathcal{E}_n\right) = 1,$$
where $F_e(\rho, \mathcal{N}) := \langle \Phi_\rho | (\mathrm{id} \otimes \mathcal{N})(|\Phi_\rho\rangle\langle\Phi_\rho|) | \Phi_\rho \rangle$ is the entanglement fidelity on the maximally mixed logical state (with $k_n = 0$ permitted whenever $R_{\mathrm{hash}}(\mathbf{p}) = 0$). No preshared entanglement or classical feedback is allowed.

Characterize $\mathcal A_{\rm LDPC}$ for general Pauli noise with positive hashing rate, including the depolarizing channel with total error $p$ and equal nonidentity probabilities $p/3$. Code locality must stay fixed along the family. The zero-rate part is trivial under the stated convention. This is an attainment problem under a check restriction, distinct from the unrestricted capacity problem.

## Results and scope after review

On a dephasing edge of error probability $0<q<1/2$, bounded check weight $w$ forces
$$ R\le1-h_2(q)/h_2((1-(1-2q)^w)/2)<1-h_2(q). $$
Indeed, use independent syndrome bits from bounded-weight generators with independent X projections, of rank $r_X$. Each entropy is at most the denominator. After the syndrome and logical class are fixed, $n-k-r_X$ pivot error bits specify the remaining pure-Z stabilizer ambiguity. Their entropy is at most $(n-k-r_X)h_2(q)$. Maximum-likelihood logical error vanishes for reliable stabilizer recovery, so Fano contributes only $o(n)$. Comparing with $nh_2(q)$ gives the bound.

**Correction to the old check 5.** The five-qubit repetition code has rate $1/5$. At $p=0.1892$ its syndrome-conditioned coherent information per physical use is about $0.00050541$ versus hashing $0.00033018$. Achieving the former by random hashing uses a further code. The product in the earlier check 5 was invalid. Linear distance does not imply capacity-achieving decoding on the raw induced channel.

**A separate sufficient construction.** Suppose a fixed stabilizer inner block produces an iid pair of classical syndrome $S$ and residual Pauli label $L$ on one encoded qubit, with $(1-H(L|S))/b>R_{\rm hash}>0$ for block length $b$. Choose $u<1-H(L|S)$ and $\rho>0$ small enough that $u(1-2\rho)^2/b>R_{\rm hash}$. First fix a Tanner family of rate at least $(1-2\rho)^2$ and relative distance $\delta_0>0$ by Leverrier–Zémor Theorems 17–18. Next choose a **finite**, possibly very large middle random stabilizer hash on $s$ inner blocks, encoding $j=\lfloor us\rfloor$ qubits. Decode using all inner flags. On conditionally typical strings there are at most $2^{s(H(L|S)+\epsilon)}$ alternatives. By symplectic transitivity a nonzero difference has zero syndrome with probability $(2^{s+j}-1)/(2^{2s}-1)\le 2^{j-s}$. Choosing $\epsilon<1-u-H(L|S)$ and adding the atypical probability gives a fixed middle code with whole-block logical error below $\delta_0/4$, still satisfying $j(1-2\rho)^2/(bs)>R_{\rm hash}$.

Use $j$ parallel Tanner codes of length $N$, with each column encoded into that same fixed $bs$-qubit block. Decode each column independently, then correct each Tanner row by minimum weight. Failures across columns are independent, even when rows in a column are correlated. With probability tending to one fewer than $\delta_0N/2$ columns fail, so every row decodes. The total rate exceeds hashing. Inner and middle checks are confined to fixed columns, and an outer check of weight $w$ lifts to weight at most $bsw$. An outer degree bound $v$ contributes at most $jv$ to any physical degree. This existence argument requires the middle hash and the strict entropy margin. It supplies no practical small-check construction or exact decimal crossover theorem. The old blanket interval claim is withdrawn.

In particular at $p=473/2500$ the rational enclosures in regression.py put hashing below $0.00034$ and the five-site flagged rate above $0.00050$. For example choose $u=0.0024$ per flagged qubit and $\rho=0.05$, giving an asymptotic product before flooring of $0.0003888$. The middle length is fixed only after the positive Tanner distance fraction is fixed. The use of a fixed block followed by Tanner codes follows the gap-dependent construction in the cited QIQCOP Progress section. This provides one strict-margin example without assuming that a Tanner decoder works at the hashing limit of the induced noisy channel.

## Motivation

Exact attainment with fixed locality is stronger than taking a sequence of smaller rate gaps with diverging check weights. The strict-margin argument leaves equality-only channels to investigate.

## Evaluation and reproduction

Prove both membership and exclusions for the proposed characterization. Include rate, a uniform generator weight and degree bound, and a decoder or reliability proof. A finite syndrome calculation only tests the strict-margin premise. The verifier enumerates the five-qubit errors and validates stabilizer examples. It no longer certifies a concatenated code by multiplying coherent information by an outer rate. The regression script bounds each base-two logarithm using a rational atanh series with a geometric tail.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt). Run python3 regression.py for the review examples. See [regression output](regression.txt).

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- M. Hamada, *Exponential lower bound on the highest fidelity achievable by quantum error-correcting codes*, Phys. Rev. A **65**, 052305 (2002), https://doi.org/10.1103/PhysRevA.65.052305, https://arxiv.org/abs/quant-ph/0109114 (Theorem 1).
- A. S. Fletcher, P. W. Shor, and M. Z. Win, *Structured near-optimal channel-adapted quantum error correction*, Phys. Rev. A **77**, 012320 (2008), https://doi.org/10.1103/PhysRevA.77.012320, https://arxiv.org/abs/0708.3658 (Appendix, Theorem 3).
- A. Leverrier and G. Zémor, *Quantum Tanner codes*, in *2022 IEEE 63rd Annual Symposium on Foundations of Computer Science (FOCS)*, pp. 872–883 (2022), https://doi.org/10.1109/FOCS54457.2022.00117, https://arxiv.org/abs/2202.13641 (Theorems 17–18).
- D. P. DiVincenzo, P. W. Shor, and J. A. Smolin, *Quantum-channel capacity of very noisy channels*, Phys. Rev. A **57**, 830–839 (1998), https://doi.org/10.1103/PhysRevA.57.830, https://arxiv.org/abs/quant-ph/9706061.
- G. Smith and J. A. Smolin, *Degenerate quantum codes for Pauli channels*, Phys. Rev. Lett. **98**, 030501 (2007), https://doi.org/10.1103/PhysRevLett.98.030501, https://arxiv.org/abs/quant-ph/0604107.
- J. P. Bonilla Ataides, D. K. Tuckett, S. D. Bartlett, S. T. Flammia, and B. J. Brown, *The XZZX surface code*, Nature Communications **12**, 2172 (2021), https://doi.org/10.1038/s41467-021-22274-1, https://arxiv.org/abs/2009.07851.
- K. Kasai, *Quantum Error Correction Exploiting Degeneracy to Approach the Hashing Bound*, IEEE Trans. Inf. Theory (2026), https://doi.org/10.1109/TIT.2026.3747884, https://arxiv.org/abs/2506.15636 (v2, November 30, 2026).
- K. Kasai, *Finite-Degree Quantum LDPC Codes Reaching the Gilbert–Varshamov Bound*, https://arxiv.org/abs/2603.24588 (v3, September 13, 2026).
- T. Mittal, S. Srivastava, M. Tulsiani, and M. Wootters, *Random Quantum LDPC Codes Approaching the Gilbert–Varshamov Bound*, https://arxiv.org/abs/2610.02648 (v1, October 2, 2026).
- G. Mercanoglu, A. Anastasopoulos, and S. S. Pradhan, *Achievability of CSS codes performance limits over Pauli channels under separate ML decoding with bounded graphical complexity*, https://arxiv.org/abs/2611.02339 (v1, November 2, 2026).
- J. M. Renes, F. Dupuis, and R. Renner, *Efficient Polar Coding of Quantum Information*, Phys. Rev. Lett. **109**, 050504 (2012), https://doi.org/10.1103/PhysRevLett.109.050504, https://arxiv.org/abs/1109.3195.
- J. M. Renes, D. Sutter, F. Dupuis, and R. Renner, *Efficient Quantum Polar Codes Requiring No Preshared Entanglement*, IEEE Trans. Inf. Theory **61**(11), 6395–6414 (2015), https://doi.org/10.1109/TIT.2015.2468084, https://arxiv.org/abs/1307.1136.
- N. Guo, *Scientific review: confirm channel, resource and QEC statements in 10 catalog records*, GitHub issue `#41`, item E (2026), https://github.com/Naixu-Guo/quantum-open-problems/issues/41.
- Catalog pointer: QIQCOP Zoo entry `op_4830398d0c2feb5f` (contributed by Bikun Li), https://qiqc-op.com/problem/op_4830398d0c2feb5f/.
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3562#issuecomment-7874314589).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
