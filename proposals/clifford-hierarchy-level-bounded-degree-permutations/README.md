# Clifford-Hierarchy Level of Bounded-Degree Permutation Gates (`op_422d240a5f2cb7da`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_422d240a5f2cb7da`**: determining whether, for each fixed degree bound $d \ge 2$ (in particular $d = 2$), there exists a deterministic polynomial-time algorithm that computes the exact Clifford-hierarchy level $\ell_n(U_\pi)$ of an $n$-qubit permutation gate $U_\pi |x\rangle = |\pi(x)\rangle$ from degree-at-most-$d$ algebraic normal forms (ANFs) of both $\pi$ and $\pi^{-1}$, or reports that $U_\pi \notin \mathcal{C}_\infty(n)$.

## Problem Summary

Let $\mathcal{P}_n$ be the $n$-qubit Pauli group and define the $n$-qubit Clifford hierarchy recursively by $\mathcal{C}_1(n) := \mathcal{P}_n$ and $\mathcal{C}_{k+1}(n) := \{ U \in U(2^n) : U P U^\dagger \in \mathcal{C}_k(n) \ \forall P \in \mathcal{P}_n \}$ for $k \ge 1$, with $\mathcal{C}_\infty(n) := \bigcup_{k \ge 1} \mathcal{C}_k(n)$ and $\ell_n(U) := \min\{ k \ge 1 : U \in \mathcal{C}_k(n) \}$.

Fix an integer $d \ge 2$. Given the multilinear $\mathbb{F}_2$ algebraic normal forms of every coordinate of a bijection $\pi : \mathbb{F}_2^n \to \mathbb{F}_2^n$ and its inverse $\pi^{-1}$, each of total degree at most $d$ (input length $\le 2n \sum_{j=0}^d \binom{n}{j} = O(n^{d+1})$ monomials):

- **Open question:** For each fixed $d \ge 2$ (and in particular $d = 2$), is there a deterministic classical algorithm running in time $\operatorname{poly}(n)$ that outputs $\ell_n(U_\pi)$ if $U_\pi \in \mathcal{C}_\infty(n)$ and reports $U_\pi \notin \mathcal{C}_\infty(n)$ otherwise (with no ancillas)?
- **Why this is nontrivial:** Levels $1, 2, 3$ are decidable in $\operatorname{poly}(n)$ time (deduced from He–Robitaille–Tan 2025 / TQC 2026, `arXiv:2510.04993v1`), yet quadratic ($d = 2$) permutations can reach unboundedly growing levels $\ell_n(U_\pi) = \lceil \log_2(n - 1) \rceil + 2$ via controlled Jordan-block CNOTs (Xu–Wang 2026, `arXiv:2602.22201v1`) or lie completely outside $\mathcal{C}_\infty(n)$ already at $n = 3$ via $\mathrm{TOF}_{1,2,3}\mathrm{TOF}_{1,3,2}$ (Anderson–Weippert 2024; Anderson 2024).

## Files

- `verify.py`: Pure Python 3 standard-library calibration and candidate-checking suite (`0.9488 s` runtime) plus `--check-json` ANF verifier.
- `verification_output.txt`: Verbatim stdout from `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration suite:
```bash
python3 -W error -B verify.py
```

Check a candidate permutation gate specified by ANFs of `pi` and `pi_inv`:
```bash
python3 -W error -B verify.py --check-json candidate.json
```
