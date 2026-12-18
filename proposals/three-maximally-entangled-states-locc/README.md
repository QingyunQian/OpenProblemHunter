# LOCC Discrimination of Three Maximally Entangled States (`op_0c63e4d2400a95b1`)

This directory contains a Physics Commons `[New problem]` proposal and lightweight verification/candidate-checking suite for **QIQCOP `op_0c63e4d2400a95b1`**: determining whether every set of three mutually orthogonal maximally entangled pure states on $\mathbb{C}^d \otimes \mathbb{C}^d$ can be perfectly distinguished from a single copy using finite-round two-way local operations and classical communication (LOCC) across all dimensions $d \ge 4$—specifically in the completely open intermediate regime $5 \le d < d_0$ below Lim's (`arXiv:2610.04288`) non-explicit asymptotic threshold $d_0$, as well as obtaining a peer-reviewed verification (and two-message sharpening) of Abdul-Hadi's unrefereed $d = 4$ claim (`doi:10.5281/zenodo.25297401`).

## Problem Summary

Any three orthogonal maximally entangled states $|\psi_i\rangle \in \mathbb{C}^d \otimes \mathbb{C}^d$ ($i \in \{1, 2, 3\}$) take the Choi–Jamiołkowski form $|\psi_i\rangle = (I_d \otimes U_i)|\Phi_d\rangle$ for unitary operators $U_i \in \mathrm{U}(d)$ satisfying $\operatorname{Tr}(U_i^\dagger U_j) = d\,\delta_{ij}$, where $|\Phi_d\rangle = \frac{1}{\sqrt{d}}\sum_{r=0}^{d-1}|rr\rangle$. Exact one-copy LOCC discrimination asks for a three-outcome POVM $\{M_1, M_2, M_3\}$ implementable by finite-round LOCC (without auxiliary shared entanglement) such that $\langle\psi_j|M_i|\psi_j\rangle = \delta_{ij}$.

- **$d = 2$ (impossible):** Even PPT measurements fail for three Bell states ($k > d$).
- **$d = 3$ (always possible):** Nathanson (2005, Proposition 1) proved that every orthogonal maximally entangled triple in $\mathbb{C}^3 \otimes \mathbb{C}^3$ is exactly distinguishable by a product/one-way LOCC measurement.
- **$d = 4$ (unrefereed Dec 16, 2026 preprint):** Abdul-Hadi (`doi:10.5281/zenodo.25297401`, Theorem 1.1) claims that every orthogonal maximally entangled triple on $\mathbb{C}^4 \otimes \mathbb{C}^4$ is exactly distinguishable by LOCC using at most three classical messages, while explicitly noting that the preprint is unrefereed, Lean formalizes supporting lemmas only, two-message sufficiency remains open, and the theorem concerns $d = 4$ only.
- **One-way vs. two-way separation for $d \ge 4$:** Nathanson (2013, Theorem 1 & Appendix A) constructed orthogonal maximally entangled triples in every even $d \ge 4$ and every $d \equiv 2 \pmod{3}$ that are impossible to distinguish with one-way LOCC yet admit explicit two-way LOCC discrimination.
- **Universal PPT & bounded-error one-way results:** Nathanson (2013, Theorems 3–4 & Corollary 1) proved that every triple in $d \ge 3$ is perfectly distinguishable by a PPT POVM ($M_i = \rho_i + \frac{1}{3}(I - \sum_{j=1}^3 \rho_j)$ for $d \ge 4$) and by one-way LOCC with average error at most $\frac{2}{3d}$.
- **Generalized Bell triples:** Wang, Li, Fei, and Zheng (2017, Section 3) proved that every triple of distinct generalized Bell states is LOCC-distinguishable for all $d \ge 4$.
- **Asymptotic resolution ($d \ge d_0$) & open intermediate gap ($5 \le d < d_0$):** Lim (`arXiv:2610.04288`, October 3, 2026, Theorem 1) proved that every set of $k \ge 3$ orthogonal maximally entangled states is distinguishable by a two-round ($A \to B \to A$) protocol whenever $d \ge C k^4 [\log(2k)]^\nu$ for universal constants $C, \nu > 0$, settling $k = 3$ for all sufficiently large $d \ge d_0$ while explicitly leaving $C, \nu$ unevaluated and smaller dimensions unresolved. Xiong et al. (v2, April 12, 2026, `arXiv:2403.10969`) likewise list the $d \ge 4$ triple problem as unsolved.

## Files

- `verify.py`: Self-contained Python 3 + NumPy verification suite and candidate checker (`< 0.1 s`).
- `verification_output.txt`: Verbatim stdout of `python3 verify.py`.
- `trace/session_trajectory_redacted.jsonl`: Redacted preparation and primary-source verification trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft Physics Commons `[New problem]` title and 12-heading issue body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the built-in calibration and boundary test suite:
```bash
python3 verify.py
```

Check a candidate unitary triple `U` of shape `(3, d, d)` (plus optional POVM `M` of shape `(3, d^2, d^2)` or separable `branches` decomposition):
```bash
python3 verify.py --check-json candidate.json
python3 verify.py --check-npz candidate.npz
```
