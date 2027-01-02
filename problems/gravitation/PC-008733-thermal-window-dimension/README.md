# Two-sided finite-window tests of a unitary static patch using a thermal correlator

PC-8733 · [Finite-dimensional quantum dynamics for a cosmological horizon](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For N lag samples I bound the required number of energy gaps from below, including a uniform error allowance. Conversely a direct sum of two-level blocks at the same temperature approximates any band-limited scalar thermal autocorrelation to error ε over time T with dimension O(ε⁻² log(2+ΩT/ε)). This separates exact decay from operational finite-window agreement.

A conditional test of the dogma for a closed stationary patch with time-independent Hamiltonian. One observable does not specify its full algebra. The construction is a thermal simulator and does not derive a de Sitter Hilbert space from gravity.

What can an observer infer about an entropy-sized Hilbert space from the persistence or decay of a stationary thermal two-point function?

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

Run python3 window.py with NumPy. A Gaussian spectral law of mean 1/2 and variance one has positive-to-negative detailed balance at β=1. The code samples its folded law, checks the Gibbs block weights and tests the triangular bound. At 10,000 samples with spacing two the target requires about 9,647 distinct sampled gaps at zero error and 4,898 at 1% absolute error. Tiny Gaussian terms from lag 50 onward are below floating-point precision. Finite draws illustrate sampling and are separate from the analytic uniform guarantee.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 window.py`.

## Sources

[Official statement for PC-8733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/)

- [Central dogma as formulated for black holes](https://arxiv.org/abs/2006.06872)
- [Goheer, Kleban and Susskind on de Sitter symmetry and finiteness](https://arxiv.org/abs/hep-th/0212209)
- [An Algebra of Observables for de Sitter Space](https://arxiv.org/abs/2206.10780)
