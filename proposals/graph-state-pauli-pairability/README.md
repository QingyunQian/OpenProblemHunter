# Quasi-Linear Graph-State Resources for Pauli Pairability (`op_21cb3e1c3ed33976`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_21cb3e1c3ed33976`**: determining whether quasi-linear-size $n$-qubit graph states ($N_{\mathrm{P}}(k) = O(k [\log_2(k+1)]^a)$ for some constant $a \ge 0$) suffice for universal single-qubit Pauli pairability of arbitrary $k$ disjoint qubit pairs.

## Problem Summary

For a finite simple graph $G = (V, E)$ with $|V| = n$, let $|G\rangle := \prod_{\{u,v\} \in E} CZ_{uv} |+\rangle^{\otimes n}$ denote its $n$-qubit graph state (one qubit per party). Define $N_{\mathrm{P}}(k)$ as the minimum $n \ge 2k$ for which there exists an $n$-vertex graph $G$ allowing deterministic extraction of $\bigotimes_{j=1}^k |\Phi^+\rangle_{a_j b_j}$ for every choice of $k$ disjoint labelled pairs $(a_1, b_1), \dots, (a_k, b_k)$ via single-qubit Clifford gates, destructive single-qubit Pauli measurements on discarded parties, and classical communication—equivalently, every perfect matching $M$ on every $2k$-subset $S \subseteq V(G)$ is a labelled vertex-minor of $G$ ($M \le_{\mathrm{vm}} G$).

- **Best known lower bounds:** $\Omega(k \log k / \log\log k)$ even under unrestricted LOCC with $O(1)$ qubits per party (Bravyi–Sharma–Smolin–de Wolf 2024, Theorem 13 & Corollary 15), and $N_{\mathrm{P}}(k) \ge 2k + \lceil \log_3 ((2k)! / (2^k k!)) \rceil = \Omega(k \log k)$ by Pauli-measurement counting (using the normal form of Claudet–Mhalla–Perdrix 2023).
- **Best known upper bounds:** $N_{\mathrm{P}}(k) \le 2^{3k}$ explicitly via Reed–Muller CSS states (Bravyi et al. 2024); $O(k^3 \ln^3 k)$ probabilistically (Claudet–Mhalla–Perdrix 2023); $O(k^4)$ explicitly via projective-plane polarity graphs and $(8 + \varepsilon)k^2$ non-constructively (Cautrès–Claudet–Mhalla–Perdrix–Savin–Thomassé 2024, ICALP, Theorem 8); and $\limsup_{k\to\infty} N_{\mathrm{P}}(k) / k^2 \le 2 / \log_2(4/3) \approx 4.818842$ via random-graph $2k$-vertex-minor universality (Ascoli–Frederickson–Frederickson–McFarland–Post 2026, Theorem 1.1).
- **Open question:** Does there exist a constant $a \ge 0$ such that $N_{\mathrm{P}}(k) = O(k [\log_2(k+1)]^a)$ as $k \to \infty$, or does $N_{\mathrm{P}}(k)$ grow super-polylogarithmically (e.g., $k^{1+\Omega(1)}$)?

## Files

- `verify.py`: Pure Python 3 standard library verification suite and `--check-json` small-graph candidate checker (`< 0.8 s`).
- `verification_output.txt`: Verbatim output of `python3 -B verify.py`.
- `trace/session_trajectory_redacted.jsonl`: Redacted preparation and verification trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft GitHub issue title and 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration and verification suite:
```bash
python3 -B verify.py
```

Check a small candidate graph state (`{"n": 4, "k": 1, "edges": [[0, 1], [1, 2], [2, 3]]}`):
```bash
python3 -B verify.py --check-json candidate.json
```
