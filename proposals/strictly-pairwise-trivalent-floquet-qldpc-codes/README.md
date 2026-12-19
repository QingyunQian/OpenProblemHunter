# Asymptotically Good Strictly Pairwise Trivalent Floquet qLDPC Codes

This proposal formalizes the fundamental parameter-scaling open problem for **strictly two-body Pauli measurement Floquet codes** on bounded-degree (specifically trivalent, degree-$3$) interaction graphs with constant schedule period $T = O(1)$, **no single-qubit measurements or ancilla resets, and no unitary gates** — the native hardware paradigm of Hastings and Haah's honeycomb code (*Quantum* 2021) and hyperbolic Floquet codes (Higgott–Breuckmann, *PRX Quantum* 2024; Fahimniya et al., *Quantum* 2025). Using the exact benign-error spacetime code distance $d_{\mathrm{FT}}$ formalized by Blackwell and Haah (`arXiv:2510.05549`, October 2025), it asks whether strictly pairwise trivalent Floquet codes can simultaneously achieve constant encoding rate $k = \Theta(n)$ and linear (or even polynomial $\Omega(n^\gamma)$) spacetime distance, overcoming the $d = O(\log n)$ barrier of hyperbolic Floquet codes and the $k d^2 = O(n)$ ceiling of semi-hyperbolic Floquet codes without introducing weight-1 operations or unbounded connectivity.

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Exact $\mathbb{F}_2$ symplectic stabilizer verification of the $3 \times 3$ torus Hastings–Haah honeycomb Floquet code ($n = 18$, degree $3$, period $3$, strictly weight-$2$ checks, steady $k = 2$, $8$ independent plaquettes, $0$ undetected weight-$1$ errors), Blackwell–Haah benign spacetime error invariants, the exact $\{8, 3\}$ hyperbolic Floquet Euler-characteristic rate formula $k = n/8 + 2$ against Moore's $O(\log n)$ girth bound, and a mismatched-Pauli negative control leaving `0/9` persistent plaquettes and dropping $3$-round persistent stabilizer dimension from `8` to `5` (`< 0.1 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
