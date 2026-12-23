# PC-005660: Comparative Operator-Algebraic Framework for Anomaly-Enforced and Anomaly-Free Symmetry-Sector LSM Constraints (Partial Result)

This directory contains a **partial result** on Physics Commons open problem **PC-005660** (*Unified operator-algebraic framework for anomaly-enforced and anomaly-free symmetry-sector LSM constraints*), organized as a comparative operator-algebraic framework across the strict state-sequence hierarchy $`\mathcal{S}_{\mathrm{FDLU}} \subsetneq \mathcal{S}_{\mathrm{UAL}} \subsetneq \mathcal{S}_{\mathrm{split}}`$.

## Overview

Rather than claiming a single disentangler-independent purely state-level criterion capturing all LSM obstructions uniformly, we organize and compare known and extended obstructions for **sector-decorated symmetric state sequences** $`\mathfrak{S} = (G, \varphi, \{\tilde{\alpha}_L\}, \tilde{\alpha}, \{\psi_L\}, \Sigma)`$ on finite periodic bosonic spin rings $`\mathbb{Z}_L`$ together with their infinite-chain quasi-local $`C^*`$-algebra $\mathcal{A}^{ql}$ across $`\mathcal{S}_{\mathrm{FDLU}} \subsetneq \mathcal{S}_{\mathrm{UAL}} \subsetneq \mathcal{S}_{\mathrm{split}}`$ (proving $`\mathcal{S}_{\mathrm{FDLU}} \subsetneq \mathcal{S}_{\mathrm{UAL}}`$ via an explicit commuting-Ising witness $`|\psi_L^{\mathrm{ZZ}}\rangle`$ in Proposition 1.3 and $`\mathcal{S}_{\mathrm{UAL}} \subsetneq \mathcal{S}_{\mathrm{split}}`$ via the single-magnon W-state in Section 5):
1. **Tier 1 (Bulk Half-Chain GNS Equivariant Splitting — $`\mathcal{S}_{\mathrm{split}}`$):** Recovers Liu–Yi–Zou's twisted $`H^3_\varphi(G; U(1))`$ anomaly obstruction (including antiunitary conjugation and GNVW-index compensation on a stacked copy, Theorem 3.2) and proves bulk fractional $`U(1) \times \mathbb{Z}`$ filling quantization via an elementary Bochner-integral continuous $`U(1)`$ lift (Theorem 3.3).
2. **Tier 2 (Finite-Ring Periodic Defect Localization — $`\mathcal{S}_{\mathrm{FDLU}}`$ & $`\mathcal{S}_{\mathrm{UAL}}`$, main new contribution Theorem 4.2):** Recovers Gioia–Wang's finite-depth nonzero-momentum obstruction $`e^{i P_L} = 1`$ as an exact single-ring statement for $`L \ge \max(1, 8\xi)`$ via a direct $m = L + 1$ unstitch-and-cut proof (Theorem 4.1), extends it to all uniformly almost-local finite-time Hamiltonian evolutions $`\mathcal{D}_{\mathrm{UAL}}(b)`$ via self-contained ring lemmas with explicit $`b`$-dependent super-polynomial bounds and dimension-free Schmidt stability (Theorem 4.2), and deduces exact finite-ring $`U(1)`$ charge quantization $`q(L) \in L\mathbb{Z}`$ (including sub-extensive $`q(L)=1`$) and discrete $`\mathbb{Z}_n \times \mathbb{Z}_L`$ constraints via depth-1 on-site gauge twists (Section 4.3). Because Tier 2 Eq. (2.1) depends on the disentangler class ($`\mathcal{D}_{\mathrm{FDLU}}`$ vs $`\mathcal{D}_{\mathrm{UAL}}`$) and encodes $`\chi_L^{\mathrm{trans}}(\psi_L^W) = 1`$, obtaining a single criterion phrased purely in terms of state sequences without disentangler-class indexing remains open.

## Contents

- `proof.md` — Proofs and derivations (Definitions 1.1–2.1, Proposition 1.3, Master Comparison Theorem 2.2, Proposition 3.1, Theorems 3.2–3.3, Lemmas 4.1–4.5, Theorems 4.1–4.2, Section 5 comparison).
- `verify_all.py` — Standalone verification script (40 independent checks across 3 suites, including Proposition 1.3 Ising witness verification).
- `verification_output.txt` — Verbatim output of `python3 -I -W error verify_all.py` (40/40 PASS, exit code 0).
- `log.md` — Derivation and verification log.
- `sources.md` — Directly opened and verified literature references.
- `trace/session_trajectory_redacted.jsonl` — Redacted solver trajectory preserving timestamps.
- `SHA256SUMS` — SHA-256 checksums for all tracked files.

## Reproduction

```bash
python3 -I verify_all.py
```
