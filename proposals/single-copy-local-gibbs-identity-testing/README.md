# Minimax Copy Complexity of Single-Copy Identity Testing for $k$-Local Gibbs States (`op_b17234613637b07e`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_b17234613637b07e`**: determining, up to logarithmic factors in all parameters $(n, \beta, \varepsilon)$, the minimax sample complexity of testing whether two unknown $k$-local $n$-qubit Gibbs states are identical or $\varepsilon$-far in trace norm using only single-copy measurements.

## Problem Summary

For a fixed locality integer $k \ge 2$, number of qubits $n \ge k$, and inverse temperature $\beta > 0$, define the class of bounded-coefficient $k$-local Hamiltonians and their corresponding Gibbs states:
$$\mathcal{H}_{n,k} := \left\{\sum_{P:\, 1 \le |P| \le k} h_P P \;:\; |h_P| \le 1\right\}, \qquad \mathcal{G}_{n,k,\beta} := \left\{\frac{e^{-\beta H}}{\operatorname{Tr}(e^{-\beta H})} \;:\; H \in \mathcal{H}_{n,k}\right\},$$
where $P$ ranges over all $M_{n,k} = \sum_{j=1}^k \binom{n}{j} 3^j$ non-identity $n$-qubit Pauli strings of Pauli weight $1 \le |P| \le k$, with **no** bounded-degree or spatial-locality promise. Given independent copies of two **unknown** states $\rho, \sigma \in \mathcal{G}_{n,k,\beta}$ promised to satisfy either $\rho = \sigma$ or $\|\rho - \sigma\|_1 \ge \varepsilon$ (Schatten $1$-norm $\|A\|_1 := \operatorname{Tr}\sqrt{A^\dagger A}$), let $N^*_{\mathrm{sc}}(n, k, \beta, \varepsilon)$ be the smallest worst-case total number of copies required to decide between the two hypotheses with probability at least $2/3$ using only (possibly adaptive) single-copy measurements (no joint multi-copy measurements).

- **Open question:** Determine $N^*_{\mathrm{sc}}(n, k, \beta, \varepsilon)$ up to polylogarithmic factors, including its simultaneous scaling with system size $n$, inverse temperature $\beta$, and trace-norm precision $\varepsilon$.
- **Best known bounds:**
  - *Single-copy upper bound (Bluhm–Caro–Escudero Gutiérrez–Lee–Oufkir–Rouzé–Shin 2026, `arXiv:2603.29809v1`, Theorem 17):* Proves a time-efficient, non-adaptive Pauli-measurement protocol (explicitly covering two unknown Gibbs states) achieving
    $$N^*_{\mathrm{sc}}(n, k, \beta, \varepsilon) \le \widetilde{O}\!\left(3^k k\,\beta^2 n^{2k}\,\varepsilon^{-4}\right)$$
    via classical shadows and the Pinsker-based trace-norm control `Lemma 4`. In `Section 1.3 ("Optimal Gibbs state certification")`, the authors explicitly identify the lack of a matching lower bound—even classically—as open.
  - *Baseline lower bounds:* A single-qubit Le Cam / Uhlmann fidelity test gives $N^*_{\mathrm{sc}} = \Omega(\varepsilon^{-2})$ (independent of $n$ and $\beta$ once $\varepsilon \le \tanh\beta$), and commuting $1$-local product Gibbs states under classical computational-basis single-copy measurements yield a Paninski $\chi^2$ baseline scaling as $\Omega(\sqrt{n}/\varepsilon^2)$, leaving wide polynomial gaps in $n$, $\beta$, and $\varepsilon$.

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`0.1782 s` runtime) plus `--check-json` Hamiltonian-pair verifier.
- `verification_output.txt`: Verbatim output of `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -W error -B verify.py
```

Check a candidate pair of $n$-qubit $k$-local Hamiltonians `(H1, H2)` at inverse temperature `beta`:
```bash
python3 -W error -B verify.py --check-json candidate.json
```
