# Linear-Size Exact Quantum Fourier Transform (`op_3b3bfcda365a83a9`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_3b3bfcda365a83a9`**: determining whether a polynomial-time uniform family of exact coherent quantum circuits on $n$ qubits (with clean ancillas restored to $|0\rangle$) can implement the quantum Fourier transform $F_{2^n}$ using $O(n)$ arbitrary one- and two-qubit unitary gates.

## Problem Summary

For $n \ge 1$, the exact $n$-qubit quantum Fourier transform acts on computational basis states $|x\rangle$ ($0 \le x < 2^n$) by
$$F_{2^n} |x\rangle := 2^{-n/2} \sum_{y=0}^{2^n - 1} e^{2\pi i\, x y / 2^n}\, |y\rangle.$$
A circuit $C_n$ acts on $n$ data qubits plus $a(n) \ge 0$ clean ancillas initialized in $|0\rangle^{\otimes a(n)}$, using arbitrary exact one- and two-qubit unitaries (unit cost per gate, all-to-all connectivity) to satisfy $C_n(|\psi\rangle \otimes |0\rangle^{\otimes a(n)}) = (F_{2^n}|\psi\rangle) \otimes |0\rangle^{\otimes a(n)}$ exactly (up to global phase) for every $|\psi\rangle \in (\mathbb{C}^2)^{\otimes n}$. Polynomial-time uniformity requires a single deterministic classical algorithm that outputs the gate sequence and qubit indices in $\operatorname{poly}(n)$ time and approximates any gate's matrix entries to additive error $2^{-p}$ in $\operatorname{poly}(n, p)$ time.

- **Open question:** Does there exist a polynomial-time uniform family of exact coherent circuits $\{C_n\}_{n\ge 1}$ implementing $F_{2^n}$ with clean ancillas and total size $\operatorname{size}(C_n) = O(n)$?
- **Current frontier (through December 2026):**
  - *Upper bounds:* Cleve–Watrous (FOCS 2000) achieved $O(n \log^2 n \log\log n)$; Kahanamoku-Meyer–Yao (`arXiv:2403.18006v4`) achieved zero-ancilla $O(n^{\log_k(2k-1)})$ ($O(n^{1+\varepsilon})$ for every $\varepsilon > 0$); Kayal–Mittal–Paraashar–Saurabh (`arXiv:2611.06341v1`, Nov 2026) achieved non-uniform $O(n \log n)$ via Harvey–van der Hoeven multiplication; and Zhou (`Hexagon:2611.01104v1`, Nov 2026, building on OpenAI's Nov 24, 2026 multiplication algorithm) achieved **polynomial-time uniform** size $O_\delta(n (\log n)^{1/2+\delta})$ for every fixed $\delta > 0$.
  - *Lower bounds:* Elementary connectivity forces at least $n - 1$ two-qubit gates; Dong–Fan (`arXiv:2612.20597v1`, Dec 13, 2026) proved a **conditional** lower bound of $\Omega(n\sqrt{\log n})$ two-qubit gates under Weak `#ETH` (pinning the optimal logarithmic exponent to $1/2$ conditionally) and an **unconditional** $\Theta(n^2)$ bound for planar circuit graphs. An unconditional superlinear lower bound (or an $O(n)$ construction refuting Weak `#ETH`) remains open.

## Files

- `verify.py`: Pure Python 3 standard-library calibration and candidate-checking suite (`0.2926 s` runtime) plus `--check-json` exact coherent circuit simulator.
- `verification_output.txt`: Verbatim stdout from `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration suite:
```bash
python3 -W error -B verify.py
```

Check a candidate exact coherent QFT circuit JSON (`n`, `ancillas`, `gates`):
```bash
python3 -W error -B verify.py --check-json candidate.json
```
