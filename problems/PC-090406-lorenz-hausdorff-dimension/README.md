# PC-90406: Rigorous Bounds on the Hausdorff Dimension of the Classical Lorenz Attractor

## Theorem

For the classical Lorenz attractor $\Lambda \subset \mathbb{R}^3$ ($\sigma = 10, \rho = 28, \beta = 8/3$, maximal invariant set of Tucker's trapping region):

$$\frac{4121}{2000} = \frac{20605}{10000} = 2.0605 \;\le\; \dim_H(\Lambda) \;\le\; \frac{20651}{10000} = 2.0651,$$

with total width $U - L = \frac{23}{5000} = 0.0046 < 0.01$ (achieving Milestones 1, 2, 3, and 4 of `PC-90406`).

## Files

- `proof.md` — Complete, self-contained mathematical proof (7-certificate architecture, zero external foliation/SRB black boxes).
- `lorenz_cap.hpp` — Self-contained IEEE-754 outward-rounded interval-arithmetic library (`nextafter`), verified Taylor `exp`/`ln`/`pow`, and order-14 Taylor-Lohner ODE/variational solver.
- `lorenz_verify.cpp` — Standalone C++17 verifier certifying all 7 certificates across 1,107 micro-cells (7,974 regular sub-cells), 1,108 boundary segments, 100 origin exit sub-boxes, 48 upper-bound macro-bins, and 47 lower-bound macro-boxes (9,486 edges, 100% distinct itineraries).
- `verify_all.py` — Zero-dependency Python 3 driver that compiles & runs `lorenz_verify.cpp` (Stage 1) and independently re-verifies Certs 1, 2, 3 (28 stratified micro-cells via pure-Python order-14 Taylor-Lohner), 5, 6, and 7 using a completely separate pure-Python `math.nextafter` interval-arithmetic engine (Stage 2).
- `verification_output.txt` — Complete stdout from running `verify_all.py` (`ALL CHECKS PASSED`).
- `log.md` — Concise research and verification log.

## Reproduction

Requires Python 3 and any C++17 compiler (`g++`, `c++`, or `clang++`; OpenMP optional and auto-detected):

```bash
python3 verify_all.py
```

On a multi-core Linux CPU with `g++ -fopenmp`, Stage 1 completes in ~37 s and Stage 2 completes in ~100 s, ending with `ALL CHECKS PASSED`.
