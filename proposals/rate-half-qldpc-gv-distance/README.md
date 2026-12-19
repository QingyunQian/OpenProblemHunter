# Exact Gilbert–Varshamov Relative Distance for Rate-1/2 Quantum LDPC Stabilizer Codes (`op_787284adc73c8f63`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_787284adc73c8f63`**: determining whether an infinite family of qubit stabilizer codes with a single uniform locality bound $w$ on both generator weight and qubit incidence can attain the exact quantum Gilbert–Varshamov (GV) relative distance $\delta_* \approx 0.074390$ at rate $1/2$.

## Problem Summary

Let $h_2(x) := -x \log_2 x - (1-x) \log_2(1-x)$ be the binary entropy function, and let $\delta_* \in (0, 1/2)$ be the unique root of the rate-$1/2$ qubit quantum Gilbert–Varshamov equation
$$h_2(\delta_*) + \delta_* \log_2 3 = \frac{1}{2} \qquad (\delta_* \approx 0.074389600469).$$
For an $n$-qubit stabilizer code $[[n, k_n, d_n]]$ defined by an abelian Pauli stabilizer group $\mathcal{S}_n$ (excluding $-I$), the minimum distance $d_n$ is the smallest Pauli weight of an element in the normalizer $N(\mathcal{S}_n) \setminus \langle iI, \mathcal{S}_n \rangle$ (preserving the codespace while acting nontrivially on it). A family is **uniformly $w$-LDPC** if there is a single constant $w \in \mathbb{N}$ independent of $n$ such that every code in the family admits a generating set for $\mathcal{S}_n$ in which each generator acts nontrivially on at most $w$ qubits and each qubit is acted on nontrivially by at most $w$ generators.

- **Open question:** Does there exist a constant $w$ and an infinite family of uniformly $w$-LDPC qubit stabilizer codes $[[n, k_n, d_n]]$ with $n \to \infty$ satisfying
  $$\liminf_{n \to \infty} \frac{k_n}{n} \ge \frac{1}{2} \qquad \text{and} \qquad \liminf_{n \to \infty} \frac{d_n}{n} \ge \delta_*?$$
- **Best known results & key distinctions:**
  - *Approaching the GV bound with $\varepsilon$-dependent locality (Mittal–Srivastava–Tulsiani–Wootters 2026, `arXiv:2610.02648v1`):* Constructs a random concatenated Alon–Edmonds–Luby qLDPC ensemble attaining rate $R = 1/2$ and relative distance $\ge \delta_* - \varepsilon$ for every fixed $\varepsilon > 0$ (`Theorem 1.2`, `Theorem 4.5`, `Section 5`), but with check-weight bound $w = O_{\varepsilon}(1)$ diverging as $\varepsilon \to 0$. Hence diagonalizing over $\varepsilon \to 0$ does not produce a single fixed $w$ at exact equality $\delta_*$.
  - *Finite-degree punctured hidden-variable CSS codes (Kasai 2026, `arXiv:2603.24588v3`):* Certifies 56 finite-degree balanced regular triples (including four rate-$1/2$ triples) attaining the strictly smaller **CSS** GV threshold $\delta_{\mathrm{CSS}}(1/2) = h_2^{-1}(1/4) \approx 0.041693 < \delta_*$ (`Corollary 5.2`, `Section 6`), and as `Section 2.4` and `arXiv:2610.02648v1` Footnote 2 note, eliminating hidden variables generally produces dense compressed physical parity-check matrices rather than uniformly bounded-weight physical stabilizers.

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`0.0012 s` runtime) plus `--check-json` symplectic stabilizer code checker.
- `verification_output.txt`: Verbatim output of `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -W error -B verify.py
```

Check a candidate binary symplectic stabilizer matrix `{"Hx": [...], "Hz": [...]}`:
```bash
python3 -W error -B verify.py --check-json candidate.json
```
