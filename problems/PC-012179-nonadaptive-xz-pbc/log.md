# Investigation & Verification Log — PC-012179

## Summary of Research Progression

1. **Literature Retrieval and Verification:** Downloaded and inspected the LaTeX sources of all six foundational references: Bravyi–Smith–Smolin (`arXiv:1506.01396`), Yoganathan–Jozsa–Strelchuk (`arXiv:1806.03200`), Delfosse–Guerin–Bian–Raussendorf (`arXiv:1409.5170`), Bremner–Jozsa–Shepherd (`arXiv:1005.1407`), Jozsa–Van den Nest (`arXiv:1305.6190`), and Chia–Chung–Lai (`arXiv:1909.10303`).
2. **Collapse of Non-Commuting $X/Z$-PBC to Commuting CSS-PBC (Theorem 1):**
   - Established the Pauli-factorized anticommuting pullback identity (Lemma 1.1) separating the outcome-independent Clifford $W_+ = (A + B)/\sqrt{2}$ from the Pauli byproduct $Q_{AB} = i A B$, yielding deterministic $\mathrm{poly}(m, L)$ compilation of any nonadaptive Pauli list to a fixed commuting stabilizer group (Lemma 1.2).
   - Proved backward CSS invariance of the POVM operator $F_t = \Pi_{P_t}(s_t) \cdots \Pi_{P_L}(s_L) \cdots \Pi_{P_t}(s_t)$ (Lemma 1.3), showing that $\mathcal{G}$ always admits a commuting CSS generating set even when intermediate non-commuting measurements generate non-CSS Cliffords $W_+$.
3. **Purely-CNOT Diagonalization, Depth-5 Compilation, and Dual Barrier (Theorems 2–3):**
   - Constructed the exact purely-CNOT diagonalizer $U_M$ ($M \in \mathrm{GL}_m(\mathbb{F}_2)$) and strictly 5-layer parallel Bell-pair teleportation circuit in $\mathsf{QNC}_5$ (following Chia–Chung–Lai Definition 3.4).
   - Combined with the exact uniform coin gadget ($Z_1, X_1, \dots, Z_r, X_r$) to obtain the unconditional inclusion chain $\mathsf{BPP} \subseteq \mathsf{NA\text{-}XZ\text{-}PBC} = \mathsf{NA\text{-}CSS\text{-}PBC} \subseteq \mathsf{CM} \subseteq \mathsf{P}^{\mathsf{QNC}_5[1]} \subseteq \mathsf{BQNC}_5^{\mathsf{BPP}} \cap \mathsf{BPP}^{\mathsf{BQNC}_5} \subseteq \mathsf{BQP}$.
   - Isolated the dual unconditional complexity-theoretic obstruction ($\mathsf{BPP} \neq \mathsf{BQP}$ for NO; $\mathsf{BQP} = \mathsf{P}^{\mathsf{QNC}_5[1]}$ and Chia–Chung–Lai's oracle separation for YES).
- Revision note: Removed "standard" from descriptions of quantum-depth separations in the verdict, Theorem 3, `README.md`, and the issue text; clarified that `PC-012179` remains open unconditionally and that the conditional NO follows from $\mathsf{NA\text{-}XZ\text{-}PBC} \subseteq \mathsf{P}^{\mathsf{QNC}_5[1]}$ only under an unproven quantum-depth hypothesis.
4. **Coding-Theoretic Formula, Wigner Separation, and Postselected Universality (Theorem 4):**
   - Derived the exact BSC-syndrome / square-root-posterior Hadamard formula (Proposition 4.1) and demonstrated strict POVM separation from general $\mathrm{CM}$ via rebit Wigner non-negativity vs $|K_3\rangle$ ($\min W = -1/16$).
   - Constructed a 4-column linear-code AND-gate gadget ($E_0 + E_1 + E_2 + E_3 \in \{1, 3\}$) and geometric scale sweep at $\theta = \tan(\pi/8) = \sqrt{2} - 1$ to prove $\mathsf{Post\text{-}NA\text{-}CSS\text{-}PBC} = \mathsf{PostBQP} = \mathsf{PP}$ directly from first principles.

## Independent Audit & Replay

- Verified every theorem, definition, corollary, and equation locator directly against the downloaded `.tex` files of all six cited arXiv preprints (confirming Chia–Chung–Lai Definitions 3.4, 3.7, 3.9, Theorems 7.4 & 8.10, and Corollaries 7.6 & 8.12; Delfosse et al. Lemma 1, Theorem 1, Lemma 2; Bremner–Jozsa–Shepherd Theorems 1–2 and Corollary 1; Yoganathan–Jozsa–Strelchuk Theorems 3.1–3.2, 4.1, 5.1, Corollary 5.2).
- Tightened the von Neumann coin extraction count in Theorem 1 from $O(r)$ to $32(r + n)$ ancillas ($16(r + n)$ pairs, exact success probability $1/4$ per pair) so failure probability stays $\le 2^{-\Omega(n)}$ even for $r = O(1)$.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py`: all 5 verification suites passed to machine precision (max TVD $\le 4.805 \times 10^{-15}$, exact 9-qubit Hilbert-space Born match to $1.110 \times 10^{-16}$).
- Verified `shasum -a 256 -c SHA256SUMS` and zero-leak audit before publishing.
