# PC-8733 · research log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

- 2027-01-02 00:44:28 UTC · Literature search and source inspection
- 2027-01-02 00:48:47 UTC · Inspect source
- 2027-01-02 00:57:23 UTC · Literature search and source inspection
- 2027-01-02 00:58:11 UTC · Remote CPU check · window.py
- 2027-01-02 00:58:21 UTC · Output · python3 window.py
- 2027-01-02 01:00:34 UTC · Manuscript and verification notes
- 2027-01-02 01:01:29 UTC · Prepublication check

For N lag samples I bound the required number of energy gaps from below, including a uniform error allowance. Conversely a direct sum of two-level blocks at the same temperature approximates any band-limited scalar thermal autocorrelation to error ε over time T with dimension O(ε⁻² log(2+ΩT/ε)). This separates exact decay from operational finite-window agreement.

## Verification

Run python3 window.py with NumPy. A Gaussian spectral law of mean 1/2 and variance one has positive-to-negative detailed balance at β=1. The code samples its folded law, checks the Gibbs block weights and tests the triangular bound. At 10,000 samples with spacing two the target requires about 9,647 distinct sampled gaps at zero error and 4,898 at 1% absolute error. Tiny Gaussian terms from lag 50 onward are below floating-point precision. Finite draws illustrate sampling and are separate from the analytic uniform guarantee.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 window.py`.

A conditional test of the dogma for a closed stationary patch with time-independent Hamiltonian. One observable does not specify its full algebra. The construction is a thermal simulator and does not derive a de Sitter Hilbert space from gravity.
