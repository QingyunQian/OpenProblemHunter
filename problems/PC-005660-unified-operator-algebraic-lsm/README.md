# PC-005660: Unified Operator-Algebraic Framework for Anomaly-Enforced and Anomaly-Free Symmetry-Sector LSM Constraints

This directory contains a complete, self-contained resolution of Physics Commons open problem **PC-005660** (*Unified operator-algebraic framework for anomaly-enforced and anomaly-free symmetry-sector LSM constraints*).

## Overview

We construct a unified state-level operator-algebraic framework of **sector-decorated symmetric state sequences** $\mathfrak{S} = (G, \varphi, \{\tilde{\alpha}_L\}, \tilde{\alpha}, \{\psi_L\}, \Sigma)$ on finite periodic bosonic spin rings $\mathbb{Z}_L$ together with their infinite-chain quasi-local $C^*$-algebra $\mathcal{A}^{ql}$, governed by a two-tier **Local Equivariant Splittability** criterion ($\mathsf{LES}$) across the strict state hierarchy $\mathcal{S}_{\mathrm{FDLU}} \subsetneq \mathcal{S}_{\mathrm{UAL}} \subsetneq \mathcal{S}_{\mathrm{split}}$:
1. **Tier 1 (Bulk Half-Chain GNS Equivariant Splitting — $\mathcal{S}_{\mathrm{split}}$):** Recovers Liu–Yi–Zou's twisted $H^3_\varphi(G; U(1))$ anomaly obstruction (including antiunitary conjugation and GNVW-index compensation on a stacked copy, Theorem 3.2) and proves bulk fractional $U(1) \times \mathbb{Z}$ filling quantization via an elementary Bochner-integral continuous $U(1)$ lift (Theorem 3.3).
2. **Tier 2 (Finite-Ring Periodic Defect Localization — $\mathcal{S}_{\mathrm{FDLU}}$ & $\mathcal{S}_{\mathrm{UAL}}$):** Recovers Gioia–Wang's finite-depth nonzero-momentum obstruction $e^{i P_L} = 1$ as an exact single-ring statement for $L \ge \max(1, 8\xi)$ via a direct $m = L + 1$ unstitch-and-cut proof (Theorem 4.1), extends it strictly to all uniformly almost-local finite-time Hamiltonian evolutions $\mathcal{D}_{\mathrm{UAL}}(b)$ via four self-contained ring lemmas with dimension-free Schmidt stability (Theorem 4.2), and deduces exact finite-ring $U(1)$ charge quantization $q(L) \in L\mathbb{Z}$ (including sub-extensive $q(L)=1$) and discrete $\mathbb{Z}_n \times \mathbb{Z}_L$ constraints via depth-1 on-site gauge twists (Section 4.3).

## Contents

- `proof.md` — Complete self-contained proofs (Definitions 1.1–2.1, Master Theorem 2.2, Proposition 3.1, Theorems 3.2–3.3, Lemmas 4.1–4.5, Theorems 4.1–4.2, Section 5 exact comparison).
- `verify_all.py` — Standalone verification script (37 independent checks across 3 suites).
- `verification_output.txt` — Verbatim output of `python3 -I -W error verify_all.py` (37/37 PASS, exit code 0).
- `log.md` — Derivation and verification log.
- `sources.md` — Directly opened and verified literature references.
- `trace/session_trajectory_redacted.jsonl` — Redacted solver trajectory preserving timestamps.
- `SHA256SUMS` — SHA-256 checksums for all tracked files.

## Reproduction

```bash
python3 -I verify_all.py
```
