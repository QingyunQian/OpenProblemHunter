# PC-012179: Structural Collapse, Depth-5 Compilation, Dual Complexity Barrier, and Postselected Universality of Nonadaptive $`X`$- and $`Z`$-Type Pauli-Based Computation

**Claim:** Rigorous **partial result** providing an exact structural characterization, dual unconditional complexity-theoretic barrier (`PC-012179` remains open; conditional **NO** follows from $`\mathsf{NA\text{-}XZ\text{-}PBC} \subseteq \mathsf{P}^{\mathsf{QNC}_5[1]}`$ only under an unproven quantum-depth hypothesis), and postselected universality theorem for `PC-012179` (`PC-12179`).

## Main Theorems

1. **Theorem 1 (Exact Collapse of Non-Commuting $`X/Z`$-PBC to Commuting CSS-PBC):** Every fixed, arbitrarily *non-commuting* sequence of $`X`$- and $`Z`$-type Pauli measurements $`P_1, \dots, P_L \in \{I, X\}^{\otimes m} \cup \{I, Z\}^{\otimes m}`$ on $`|H\rangle^{\otimes m}`$ collapses (via deterministic classical $`\mathrm{poly}(m, L)`$ compilation, using Pauli-factorized anticommuting pullback and backward CSS projector invariance) to a single fixed **commuting CSS** stabilizer measurement plus uniform coins and $`\mathbb{F}_2`$-affine postprocessing: $\mathsf{NA\text{-}XZ\text{-}PBC} = \mathsf{NA\text{-}CSS\text{-}PBC}$.
2. **Theorem 2 (Purely-CNOT Diagonalization & Strictly Depth-5 Quantum Compilation):** Every commuting CSS group is diagonalized by a purely-CNOT unitary $`U_M`$ ($`M \in \mathrm{GL}_m(\mathbb{F}_2)`$) and compiled via parallel Bell-pair teleportation into a **strictly depth-5** circuit of disjoint 1- and 2-qubit gates, establishing the unconditional inclusion chain:

   ```math
   \mathsf{BPP} \;\subseteq\; \mathsf{NA\text{-}XZ\text{-}PBC} \;=\; \mathsf{NA\text{-}CSS\text{-}PBC} \;\subseteq\; \mathsf{CM} \;\subseteq\; \mathsf{P}^{\mathsf{QNC}_5[1]} \;\subseteq\; \mathsf{BQNC}_5^{\mathsf{BPP}} \cap \mathsf{BPP}^{\mathsf{BQNC}_5} \;\subseteq\; \mathsf{BQP}.
   ```

3. **Theorem 3 (Dual Complexity-Theoretic Barrier & Conditional NO):** An unconditional negative resolution immediately proves $\mathsf{BPP} \ne \mathsf{BQP}$ (hence $`\mathsf{P} \ne \mathsf{PSPACE}`$); an affirmative resolution immediately collapses $`\mathsf{BQP} = \mathsf{P}^{\mathsf{QNC}_5[1]} = \mathsf{BQNC}^{\mathsf{BPP}} = \mathsf{BPP}^{\mathsf{BQNC}}`$, which is strictly stronger than Jozsa's open depth-collapse conjecture and refuted relative to a decision oracle by Chia–Chung–Lai (`arXiv:1909.10303`, Corollaries 7.6 & 8.12). Because only an oracle separation is known and $\mathsf{BQP} \not\subseteq \mathsf{BPP}^{\mathsf{BQNC}}$ is the negation of Jozsa's open conjecture, `PC-012179` remains open; the proved containment $`\mathsf{NA\text{-}XZ\text{-}PBC} \subseteq \mathsf{P}^{\mathsf{QNC}_5[1]}`$ yields a **conditional NO** only under the unproven hypothesis $`\mathsf{BQP} \not\subseteq \mathsf{P}^{\mathsf{QNC}_5[1]}`$.
4. **Theorem 4 (Exact BSC-Fourier Formula, Rebit-Wigner POVM Separation from CM, and $`\mathsf{Post\text{-}NA\text{-}CSS\text{-}PBC} = \mathsf{PP}`$):** Proves that although every $\mathrm{NA\text{-}XZ\text{-}PBC}$ POVM element has non-negative rebit Wigner function (strictly excluding non-CSS $\mathrm{CM}$ POVMs such as $`|K_3\rangle`$, $`\min W = -1/16`$), a 4-column linear-code AND-gate gadget with geometric scale sweep proves $\mathsf{Post\text{-}NA\text{-}XZ\text{-}PBC} = \mathsf{Post\text{-}NA\text{-}CSS\text{-}PBC} = \mathsf{PostBQP} = \mathsf{PP}$, implying $`\#\mathsf{P}`$-hardness of strong simulation and $`\mathsf{PH} = \Delta_3^p`$ collapse under constant multiplicative-error weak simulation.

## Contents

- [`proof.md`](proof.md): Complete self-contained mathematical proofs of Theorems 1–4 and Propositions 4.1–4.2.
- [`verify_all.py`](verify_all.py): Independent numerical and algebraic verification suite (all 5 suites verified to $`\le 4.8 \times 10^{-15}`$).
- [`verification_output.txt`](verification_output.txt): Verbatim output of `python3 -B verify_all.py`.
- [`log.md`](log.md): Investigation and independent audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
PYTHONDONTWRITEBYTECODE=1 python3 -B verify_all.py
shasum -a 256 -c SHA256SUMS
```
