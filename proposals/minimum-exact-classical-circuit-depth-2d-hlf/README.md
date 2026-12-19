# Minimum Exact Classical Circuit Depth for the 2D Hidden Linear Function Problem (`hlfdepth`)

This directory contains a Physics Commons `[New problem]` proposal and exact bit-sliced verification/calibration suite for determining the exact minimum depth $D_{\mathrm{exact}}(R, C)$ of a bounded-fan-in (two-input gate) deterministic classical circuit solving the two-dimensional Hidden Linear Function (2D HLF) problem of Bravyi, Gosset, and König (*Science* **362**, 308, 2018) across all $2^s$ grid-supported symmetric binary matrices on an $R \times C$ planar grid.

## Problem Summary

On an $R \times C$ planar grid with $n = RC$ vertices, $m = R(C-1) + C(R-1)$ nearest-neighbor edges, and $s = n + m$ input bits specifying a grid-supported symmetric binary matrix $A \in \{0,1\}^{n\times n}$, the 2D HLF relation asks for a binary vector $z \in \{0,1\}^n$ satisfying $x^T A x \equiv 2 z \cdot x \pmod 4$ for every $x \in \ker_{\mathbb{F}_2}(A)$. While a constant-depth 2D quantum circuit solves every instance with probability $1$, Bravyi, Gosset, and König's asymptotic lower bound ($\ge \log(N)/(8 \log K)$ for success probability $> 7/8$) only becomes nontrivial at enormous grid sizes. In *Science* **394**, 870 (2026) (`arXiv:2512.02284`), Google Quantum AI executed 2D HLF on Willow processors from $n = 9$ ($3\times 3$) up to $n = 105$ qubits and benchmarked against a conjectured classical depth lower bound $L_{\mathrm{classical}} = \log_2(s)$.

- **Open question:** Determine the exact minimum two-input classical circuit depth $D_{\mathrm{exact}}(R, C)$ (and tight asymptotic scaling $D_{\mathrm{exact}}(N, N)$) solving 2D HLF identically on all $2^s$ matrices—specifically closing the concrete small-grid gaps on $2 \times 3$ ($3 \le D_{\mathrm{exact}} \le 4$), $2 \times 4$ ($3 \le D_{\mathrm{exact}} \le 7$), and Google's smallest Willow grid $3 \times 3$ ($3 \le D_{\mathrm{exact}} \le 13$, where $\log_2 21 \approx 4.39$ and Willow achieved $4.118$ effective layers), and deciding whether $D_{\mathrm{exact}}(R, C) \ge \log_2(s)$ holds beyond $2\times 2$ (where $D_{\mathrm{exact}}(2, 2) = 2 < \log_2 8 = 3$ already refutes the unqualified formula!).
- **Best known result (checked December 19, 2026):** Combining QArena's `hlfdepth` upper bounds and `hlfdepthlb` LRAT-certified lower bounds:
  - $2 \times 2$ ($s = 8$): **closed** at $D_{\mathrm{exact}}(2,2) = 2$ (exact $8$-gate circuit $z_v = \neg d_v \land (e_{vu}\land e_{vw})$ vs. exhaustive depth-$1$ refutation).
  - $2 \times 3$ ($s = 13$): $3 \le D_{\mathrm{exact}}(2,3) \le 4$ ($38$ gates).
  - $2 \times 4$ ($s = 18$): $3 \le D_{\mathrm{exact}}(2,4) \le 7$ ($389$ gates).
  - $3 \times 3$ ($s = 21$): $3 \le D_{\mathrm{exact}}(3,3) \le 13$ ($533$ gates).

## Files

- `verify.py`: Pure Python 3 standard-library exact bit-sliced exhaustive verifier (covering all $2^{21} = 2{,}097{,}152$ matrices on $3\times 3$), zero-heuristic $2\times 2$ depth-$1$ impossibility proof, explicit depth-$2$ $8$-gate $2\times 2$ circuit, oblivious Gauss–Jordan compiler, exact $2\times 2$ quantum circuit simulator, and `--check-json` candidate verifier.
- `verification_output.txt`: Verbatim output of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic exhaustive verification suite:
```bash
python3 -B verify.py
```

Verify a candidate circuit JSON file:
```bash
python3 -B verify.py --check-json candidate.json --rows 3 --cols 3
```
