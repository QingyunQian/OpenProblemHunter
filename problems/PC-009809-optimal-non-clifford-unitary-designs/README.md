# PC-009809: Optimal Non-Clifford Gate Count for Information-Theoretically Secure Unitary Designs

This directory contains a complete, unconditional affirmative resolution of Physics Commons open problem **PC-009809** (*Optimal non-Clifford gate count for information-theoretically secure unitary designs*).

## Main Theorem

For any fixed error $`\varepsilon \in (0, 1/8)`$ and all $n$ sufficiently large compared with $k$, the least worst-case number $`T^*(k, \varepsilon)`$ of single-qubit non-Clifford gates per draw for an $`\varepsilon`$-approximate **quantum-secure** (unrestricted adaptive $`k`$-query) unitary $`k`$-design on $n$ qubits scales linearly in $k$ up to a single logarithmic factor, uniformly in $n$:
- $`T^*(k, \varepsilon) = 0`$ for $k \in \{1, 2, 3\}$,
- $`\lceil (k - 10)/12 \rceil \le T^*(k, \varepsilon) \le O(k \log k + \log k \log(1/\varepsilon))`$ for all $k \ge 4$ and all $`n \ge m(k, \varepsilon) = O(k + \log(1/\varepsilon))`$, with **zero ancilla qubits** and **no cryptographic assumptions**, using only Clifford gates and single-qubit $T / T^\dagger$ gates.

## Contents

- `proof.md` — Complete self-contained mathematical proof (Gap-free Clifford Dilution Theorem 4.3 with Jucys–Murphy relative-error twirl Lemma 4.1 and Shifted Vandermonde Lemma 4.2; Linear-Independence Shattering Lemma A; Orthogonal-Group Ring-Automorphism Shattering Lemma B via Fourier commutator rank and spanning-forest Shannon entropy; Adaptive Security Theorem 7.2 for $`U_m = A_{\mathrm{out}} F_{\mathrm{magic}} P_1 C_0`$; and matching $`\Omega(k)`$ lower bound).
- `verify_all.py` — Standalone Python 3 verification suite (7 independent tests, including exact rational `fractions.Fraction` Vandermonde inversion, exact $`O_4^{\mathrm{aff}}`$ / $`O_8^{\mathrm{aff}}`$ Fourier commutator identity, adaptive $k=2$ teleportation & inductive trace identity, Choi-matrix Weingarten CP order, zero-ancilla 7-$`T`$ Toffoli decomposition, and overflow-safe error-budget audit up to $`k = 10^6`$).
- `verification_output.txt` — Verbatim output of `python3 -I -W error verify_all.py` (exit code 0, zero warnings).
- `log.md` — Research and verification log.
- `sources.md` — Directly opened and inspected primary sources.
- `trace/session_trajectory_redacted.jsonl` — Redacted solver trajectory preserving timestamps.
- `SHA256SUMS` — SHA-256 checksums for all tracked files.

## Reproduction

```bash
python3 -I verify_all.py
```
