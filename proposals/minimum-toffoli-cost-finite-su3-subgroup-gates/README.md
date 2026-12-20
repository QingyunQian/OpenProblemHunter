# Joint multiplication and inversion Toffoli minima for two finite SU(3) subgroups

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

[Physics Commons #3692](https://github.com/OpenRSI-Foundation/physics-commons/issues/3692) · [Prior version and historical materials](https://github.com/QingyunQian/OpenProblemHunter/tree/5c8c269b12f8626a6f707038a2f8e8142522ea51/proposals/minimum-toffoli-cost-finite-su3-subgroup-gates)

## Question

In the discrete-subgroup digitization of $\mathrm{SU}(3)$ lattice gauge theory for digital quantum simulation (`Lamm–Lawrence–Yamauchi, Phys. Rev. D 100, 034518 (2019)`), each spatial link of a lattice stores an element $g$ of a finite crystal-like subgroup $G \subset \mathrm{SU}(3)$ containing the center $\mathbb{Z}_3 = \{I, \omega I, \omega^2 I\}$ ($\omega = e^{2\pi i/3}$). Up to conjugacy in $\mathrm{SU}(3)$, there are exactly four such crystal-like subgroups (`Grimus–Ludl, J. Phys. A 43, 445209 (2010)`): $\Sigma(36\times 3)$ (order $108$), $\Sigma(72\times 3)$ (order $216$), $\Sigma(216\times 3)$ (order $648$, the determinant-$1$ qutrit Clifford / Hessian group), and $\Sigma(360\times 3) \cong 3.A_6$ (order $1{,}080$, the Valentiner group, the largest crystal-like subgroup of $\mathrm{SU}(3)$).

Fix $G \in \{\Sigma(216\times 3),\, \Sigma(360\times 3)\}$, with $|G| \in \{648, 1{,}080\} \le 2^{11}$. Consider an arbitrary injective $11$-qubit binary encoding $c : G \hookrightarrow \{0, 1\}^{11}$ (used identically for all link registers) and two classical reversible primitive operations required at every link and Trotter step:
1. **Left multiplication ($\mathfrak{U}_\times$):** $|c(g)\rangle |c(h)\rangle |0^A\rangle \mapsto |c(g)\rangle |c(gh)\rangle |0^A\rangle$ for all $(g, h) \in G \times G$ ($419{,}904$ pairs for $\Sigma(216\times 3)$; $1{,}166{,}400$ pairs for $\Sigma(360\times 3)$).
2. **Inversion ($\mathfrak{U}_{-1}$):** $|c(g)\rangle |0^B\rangle \mapsto |c(g^{-1})\rangle |0^B\rangle$ for all $g \in G$.

Each circuit is composed from elementary gates $\{X, \mathrm{CX}, \mathrm{CCX}\}$ (NOT, CNOT, Toffoli) together with standard measurement-assisted clean-ancilla uncomputation operations $\{\mathrm{MX}, \mathrm{RZ}, \mathrm{PZ}, \mathrm{PCZ}\}$—specifically $X$-basis measurement of a wire (`MX`), reset to $|0\rangle$ (`RZ`), and classically controlled $Z$ (`PZ`) or $\mathrm{CZ}$ (`PCZ`) conditioned on the parity of earlier measurement records—subject to the exactness conditions that: (i) every ancilla wire starts and finishes in $|0\rangle$ on all valid inputs, (ii) both circuits compute the exact group permutations on every valid input (behavior on unused $11$-bit codes outside $c(G)$ is unconstrained), and (iii) the measurement-branch phase sign $(-1)^{p_0 + \sum_r m_r \phi_r}$ is strictly **input-independent** (constant across all valid inputs) for every measurement outcome string $m$.

In a first-order Trotter step of the $3+1\text{D}$ ($d=3$) Kogut–Susskind Hamiltonian (`Gustafson–Lamm–Murairi–Osorio Perez, arXiv:2611.08161`, Table 13), each link invokes $6(d-1) = 12$ multiplications and $3(d-1) = 6$ inversions. Letting $M$ and $I$ denote the numbers of Toffoli ($\mathrm{CCX}$) gates in $\mathfrak{U}_\times$ and $\mathfrak{U}_{-1}$ respectively, define the **per-link, per-step Toffoli complexity**
$$C_{\mathrm{Tof}}(G) := \min_{c,\, \mathfrak{U}_\times,\, \mathfrak{U}_{-1}} \bigl(12 M + 6 I\bigr).$$

Minimize this joint score separately for each group, with the **same** encoding for both primitives. Use finite straight-line lists of at most 1,048,576 instructions and at most 256 clean extra wires per primitive. All wire indices are zero-based. Controls and targets in a gate must be distinct. MX creates a fresh immutable classical record, and that wire cannot be touched until RZ resets it to zero. Every MX must be reset before termination. PZ and PCZ apply their phase when the parity of a specified strictly increasing list of earlier record indices equals a specified bit. Empty lists have parity zero. These are the only classically conditioned operations. Measurement records are not quantum work wires.

## Results and scope after review

Reported QArena upper scores for the two groups in order of increasing size are 852 ($M=57,I=28$) and 2658 ($M=168,I=107$). They are reported targets for improvement. The supplied smaller-group test circuit has a separate, reproducible score of 1236.

Inversion alone can cost zero under a suitable encoding. Two disjoint bit swaps on eleven bits have 512 fixed strings and 768 two-cycles, sufficient for the respective inversion orbit counts $(10,319)$ and $(46,517)$. This encoding need not minimize the joint score.

For multiplication take the span over $\mathbb F_2$ of the coordinate functions $c_i(gh)$ modulo affine functions of the two encoded inputs. If $f(gh)$ for a linear combination of output coordinates splits as a sum of separate functions of $g$ and $h$, inserting the identity gives $f(gh)+f(1)=f(g)+f(h)$. Thus $f+f(1)$ is a homomorphism to $\mathbb F_2$. Both groups are generated by squares, as checked from their tables, so this combination is constant. The quotient dimension is therefore the affine dimension of the encoding, at least $\lceil\log_2 |G|\rceil$. Only CCX can add a new Boolean function to the span, at most one per gate. This proves $M\ge10,11$, respectively, and joint floors of 120 and 132.

## Motivation

Encoding choices affect two heavily repeated reversible operations in lattice gauge simulation. Treating the two minimizations independently can underestimate the cost.

## Evaluation and reproduction

An exact answer for either group gives a valid common encoding and attaining circuits plus a matching lower proof over every admissible encoding and pair of circuits. Partial progress must strictly improve a reported joint upper score or a proved lower bound beyond the elementary floors above. For a witness run python3 verify.py --group sigma216x3 --check-json file.json or select sigma360x3. Include code and both mul and inv objects with ancillas and ops. Conflicting group selectors fail. The bit-sliced check compares the constant term and each measurement-phase coefficient globally, retaining one reference across blocks. regression.py rejects the 10,812-cost indicator on indices 606–647 at record 18 using both default and single-block evaluation. structure.py verifies the group facts.

Run python3 verify.py in this directory under Python 3.12. See [recorded output](verification_output.txt). Run python3 regression.py for the review examples. The verification output also includes the regression run. Run python3 structure.py for [group checks](structure.txt).

The current checker and scope supersede the previous version. Historical work logs document earlier attempts. A numerical test alone does not establish a new record or resolve the problem.

## Sources

- E. J. Gustafson, H. Lamm, E. Murairi, and S. Osorio Perez, *Primitive Quantum Gates for an $\mathrm{SU}(3)$ Discrete Subgroup: $\Sigma(216\times 3)$* (2026), https://arxiv.org/abs/2611.08161 (Eq. (1), Tables 1, 11, and 13, and conclusion noting $\Sigma(360\times 3)$ as the remaining subgroup).
- H. Lamm, S. Lawrence, and Y. Yamauchi, *General methods for digital quantum simulation of gauge theories*, Phys. Rev. D **100**, 034518 (2019), https://doi.org/10.1103/PhysRevD.100.034518, https://arxiv.org/abs/1903.08807.
- A. Alexandru, P. F. Bedaque, S. Harmalkar, H. Lamm, S. Lawrence, and N. C. Warrington, *Gluon field digitization for quantum computers*, Phys. Rev. D **100**, 114501 (2019), https://doi.org/10.1103/PhysRevD.100.114501, https://arxiv.org/abs/1906.11213.
- A. Alexandru, P. F. Bedaque, R. Brett, and H. Lamm, *Spectrum of digitized QCD: Glueballs in a $S(1080)$ gauge theory*, Phys. Rev. D **105**, 114508 (2022), https://doi.org/10.1103/PhysRevD.105.114508, https://arxiv.org/abs/2112.08482.
- E. J. Gustafson, Y. Ji, H. Lamm, E. M. Murairi, S. Osorio Perez, and S. Zhu, *Primitive quantum gates for an $\mathrm{SU}(3)$ discrete subgroup: $\Sigma(36\times 3)$*, Phys. Rev. D **110**, 034515 (2024), https://doi.org/10.1103/PhysRevD.110.034515, https://arxiv.org/abs/2405.05973.
- S. Osorio Perez, E. M. Murairi, E. J. Gustafson, and H. Lamm, *Primitive Quantum Gates for an $\mathrm{SU}(3)$ Discrete Subgroup: $\Sigma(72\times 3)$* (2025), https://arxiv.org/abs/2511.17437.
- W. Grimus and P. O. Ludl, *Principal series of finite subgroups of $\mathrm{SU}(3)$*, J. Phys. A: Math. Theor. **43**, 445209 (2010), https://doi.org/10.1088/1751-8113/43/44/445209.
- Historical comparison with QArena `crystalsu3` (`sigma360x3` and `sigma216x3`), https://qarena.ai/b/crystalsu3/ (verified December 19, 2026: current records $2{,}658$ Toffolis for $\Sigma(360\times 3)$ and $852$ Toffolis for $\Sigma(216\times 3)$).
- [Review and suggested corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3692#issuecomment-7882400252).

## Preparation

Original proposal and original trajectory prepared with Antigravity. OpenAI GPT-6 via Codex assisted with the literature review, revised statement, mathematics and tests. Revised programs ran on a remote CPU using Python. The original trajectory linked on GitHub covers earlier work. The revision has no complete session export.
