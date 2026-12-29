# Absence of Universal Hexamer and Heptamer Bound States in 3D Heavy–Light Fermion Mixtures (`PC-001842`)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Problem: `PC-001842` (Physics Commons — Atomic & Molecular Physics / Ultracold Gases) · **Verdict: Negative (no universal $(5+1)$ hexamer or $(6+1)$ heptamer bound state exists below the lowest breakup threshold anywhere in the non-Efimovian regime $0 < M/m < \alpha_{\mathrm{Ef}}(4,1) = 13.279(2)$)**

## Executive Summary

We investigate $N$ identical spin-polarized heavy fermions of mass $M$ interacting with one distinguishable light particle of mass $m$ in three-dimensional free space through a zero-range $s$-wave interaction of positive scattering length $a > 0$, throughout the non-Efimovian mass-ratio window $0 < \alpha \equiv M/m < \alpha_{\mathrm{Ef}}(4,1) = 13.279(2)$ where every breakup channel—dimer ($1+1$), trimer ($2+1$), tetramer ($3+1$), and pentamer ($4+1$)—is strictly universal with no Efimov three-, four-, or five-body short-distance parameter.

Using three independent first-principles methods—(1) an exact zero-range ($r_0 \equiv 0$) momentum-space Skorniakov–Ter-Martirosian Explicitly Correlated Gaussian (STM-ECG) variational solver paired with a Galilean-boosted contracted-core Resonating Group Method (RGM) and unrestricted hybrid SVM, which eliminates the nodal sign problem that prevented diffusion Monte Carlo (STM-DMC) from treating $N \ge 5$; (2) an independent coordinate-space finite-range Gaussian ECG solver cross-checked against 2-body Numerov, 3D harmonic-oscillator exact benchmarks, Blume–Daily finite-range Gaussian resonances, and Bazak's unitary harmonic-trap spectrum; and (3) exact zero-range $N$-center Bethe–Peierls Born–Oppenheimer calculations combined with exact $T_d$ and $O_h$ point-group character reductions and Werner–Castin trap-to-free-space universality—we establish that:

1. **No universal $(5+1)$ hexamer exists** below the $(4+1)+1$ breakup threshold anywhere in $0 < M/m < \alpha_{\mathrm{Ef}}(4,1) = 13.279(2)$ in the candidate $L^\pi = 0^-$ or competing $2^-$ channels, nor in any of the other six angular-momentum/parity sectors tested ($1^\pm, 0^+, 2^+, 3^-$). Across $\alpha \in [11.0, 13.25]$, the exact zero-range Galilean-boosted polarized-core RGM ground state remains 100.0% in the free atom–pentamer continuum ($\lambda_0 - \lambda_4 = +4\times 10^{-8}$ to $+6\times 10^{-7}$), unchanged to 8 digits upon coupling to 80 unrestricted non-product 5-body correlated Gaussians.
2. **Strictly repulsive $s$-wave atom–pentamer interaction**: Extracting the exact asymptotic Born shift from the zero-range RGM spectrum yields a strictly positive (repulsive) $s$-wave atom–pentamer scattering length $a_{\mathrm{AP}}^{(0^-)}(\alpha) > 0$ across $\alpha \in [11.0, 13.25]$ (shrinking monotonically with the closed-shell $0s\,0p^3$ pentamer radius $R_{\mathrm{pent}} \propto E_{4+1}^{-1/2}$ from $+2.18\,a$ at $\alpha = 11.0$ to $+0.22\,a$ at $\alpha = 13.25$, with $a_{\mathrm{AP}}\sqrt{E_4/E_2} \sim +0.7$–$2.6$), precluding any $s$-wave threshold pole ($a_{\mathrm{AP}} \to \infty$). In $2^-$, the $l=2$ centrifugal barrier enforces scale-invariant repulsion (exact $7/3$ asymptotic kinetic ratio vs $0^-$; Born–Oppenheimer binding requires $\alpha \gtrsim 60$).
3. **No universal $(6+1)$ heptamer exists** below the $(4+1)+1+1$ breakup threshold anywhere in $0 < M/m < \alpha_{\mathrm{Ef}}(4,1) = 13.279(2)$ in Bazak's shell-model candidate $L^\pi = 2^-$ ($0s\,0p^3\,1s\,0d$), in $0^-$, in the rigid-octahedron $O_h$ antisymmetric channels $3^-$ and $1^-$ ($\bigwedge^6(A_{1g}\oplus T_{1u}\oplus E_g) = A_{2u} \subset 3^-$), or in $1^+, 0^+, 2^+$. Across $\alpha \in [12.0, 13.27]$, the polarized-core RGM ground state sits 100.0% in the free $(4+1)+1+1$ continuum ($\lambda_0 - \lambda_4 = +1.9\times 10^{-7}$ to $+9.7\times 10^{-7}$) and exhibits ~1.5%-level scale-invariant collapse as $\alpha \to \alpha_{\mathrm{Ef}}(4,1)^-$.
4. **Unified scale-invariance explanation**: Because $E_{4+1}/E_2 \to 67(3) \gg 1$ as $\alpha \to \alpha_{\mathrm{Ef}}(4,1)^-$, the closed-shell $(4+1)$ pentamer enters the scale-invariant unitary limit $R_{\mathrm{pent}}/a \to 0$, where Pauli exclusion outside the $0s\,0p^3$ core and light-particle mediation both scale as $R_{\mathrm{pent}}^{-2}$. Consequently, neither the $5+1$ nor the $6+1$ threshold is reached before the $(4+1)$ pentamer itself becomes Efimovian at $\alpha_{\mathrm{Ef}}(4,1) = 13.279(2)$—directly consistent via Werner–Castin hyperspherical universality with Bazak's unitary trapped scaling exponents $s_{5+1} = s_{4+1} + 3.5$ and $s_{6+1} = s_{4+1} + 7.0$ (`arXiv:1812.11499`).

## File Manifest

- [proof.md](proof.md): Complete analytical derivations, methodological proofs, full numerical tables across all three methods, finite-range Gaussian resonance analysis, and explicit scope/limitations.
- [verify_all.py](verify_all.py): Self-contained, zero-LAPACK-dependency verification suite (Python 3 + NumPy/SciPy + embedded portable C++17 `-pthread` STM-ECG/RGM and coordinate-space ECG kernels) reproducing all four independent verification pillars from scratch.
- [verification_output.txt](verification_output.txt): Complete captured output of `python3 verify_all.py` confirming all assertions pass.
- [log.md](log.md): Concise chronological research log recording benchmarks, intermediate bugs caught and resolved, and methodological refinements.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Full redacted AI session trajectory exported directly from the solver session transcript.
- [SHA256SUMS](SHA256SUMS): SHA-256 checksums for every tracked file in this directory.

## Reproduce

```bash
python3 verify_all.py
```

Requires Python 3.9+, `numpy`, `scipy`, and a standard C++17 compiler (`clang++`, `g++`, or `c++`) with `-pthread`. No external BLAS/LAPACK libraries are required.
