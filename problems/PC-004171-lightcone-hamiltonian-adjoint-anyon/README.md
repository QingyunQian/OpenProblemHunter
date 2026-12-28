# PC-004171: Lightcone Hamiltonian Derivation of the Planar Adjoint Anyon Amplitude

## Overview

This directory contains a complete, self-contained analytic derivation and independent symbolic/numerical verification of the connected $2 \to 2$ fermion–antifermion scattering amplitude in the **adjoint color channel** of massive $2+1$-dimensional $U(N)$ Chern–Simons theory with one fundamental Dirac fermion at large $N$ and fixed lightcone coupling $\lambda = N/k_{\rm LC}$, starting strictly from the cutoff-regularized lightcone Hamiltonian and asymptotic-state conventions of Gabai, Sandor, and Yin ([arXiv:2205.09144](https://arxiv.org/abs/2205.09144)).

## Main Results

1. **Exact $O(1/N)$ All-Orders Lippmann–Schwinger System:** The leading nonzero connected adjoint amplitude arises solely from direct $2 \to 2$ scattering ($\widehat{\mathcal{H}}_4^{\rm A}$) plus $4$-particle intermediate states carrying a $t$-channel color-singlet $q\bar q$ pair (Process I for $q^+ = p_1^+ - p_3^+ > 0$; Process II for $q^+ < 0$), with invariant pair mass squared $s_{\rm pair} = t < 0$. All UV ($\Lambda$) and IR ($\Lambda\ln\delta$) divergences cancel identically against $\mathcal{C}_4^{\rm A}, \mathcal{C}_4^{1\to 3}, \mathcal{C}_4^{3\to 1}, \mathcal{C}_4^{\rm S}$, yielding a manifestly finite 1D Cauchy singular integral equation for the dressed $1 \to 3$ emission amplitude $\mathcal{E}^b(w)$ and a finite projection integral for $\mathcal{T}_{\rm A}$.
2. **Closed-Form Analytic Solution via Cauchy's Residue Theorem on $\mathbb{CP}^1$:** Under the rational uniformization $u = e^{2i\psi}$ of $\ell^2 = t w(1-w) - m^2$ ($a = e^{i\alpha_0}$, $\alpha_0 = \arctan(\sqrt{-t}/(2m))$), the two-sheeted integral equation collapses to a pure Cauchy singular integral equation on two antipodal unit-circle arcs $\Gamma_+ \cup \Gamma_-$, solved in closed form to all orders in $\lambda$ by Cauchy's Residue Theorem with the Carleman function $G(u) = \big(\frac{u^2 - a^4}{a^2(u^2 - 1)}\big)^{\widetilde\lambda/2}$ ($\lambda = \frac{2}{\pi}\tan(\frac{\pi\widetilde\lambda}{2})$).
3. **Asymptotic Anyonic Phases:** In the covariant rotational basis of [arXiv:2205.09144](https://arxiv.org/abs/2205.09144), the adjoint two-particle asymptotic phase is $\varphi_{\rm A}(\alpha) = (1 + \widetilde\lambda)\varphi^{(0)}(\alpha)$ with **no** $\pi\widetilde\lambda\Theta(-\alpha)$ jump at $\alpha = 0$, matching the $U(N)$ Casimir composite spin $h_{\rm pair}(\text{adj}) = 1 + \widetilde\lambda$ (vs. $h_{\rm pair}(\text{singlet}) = 1$). Relative to the $q^\pm = 0$ lightcone spinor convention of [arXiv:1404.6373](https://arxiv.org/abs/1404.6373), $T_{\rm A}^{\rm GSY}(s, \theta) = -e^{+2i(1+\widetilde\lambda)\varphi^{(0)}(\theta/2)} T_{\rm A}^{\rm JMM}(s, \theta)$.
4. **Level Convention and Modified Crossing:** The unmodified bare lightcone Hamiltonian $\widehat{H}_{\rm naive}$ produces prefactor $\frac{4\pi}{k_{\rm LC}} = \frac{4\pi\lambda}{N}$ and crossing factor $N\cos^2(\frac{\pi\widetilde\lambda}{2}) = \frac{k_{\rm LC}\sin(\pi\widetilde\lambda)}{\pi}$. Restoring the physical dimensional-reduction level $k_{\rm dr} = N/\widetilde\lambda$ at fixed integer $N$ — uniquely fixed by Bose–Fermi duality (including the finite critical $O(N_B)$ boson limit $\widetilde\lambda \to -1^+$) and Witten's modified crossing relation $\widetilde T_{\rm S}^{\rm GSY}(s, t, u) = N\frac{\sin(\pi\widetilde\lambda)}{\pi\widetilde\lambda} T_{\rm A}^{\rm JMM}(t, s, u)$ — requires the Hermitian, UV-consistent, Lorentz-preserving finite $O(1/N)$ renormalization $Z_{\rm A}(\lambda) = \frac{k_{\rm LC}}{k_{\rm dr}} = \frac{\widetilde\lambda}{\lambda} = \frac{\arctan(\pi\lambda/2)}{\pi\lambda/2}$ on $\widehat{\mathcal{H}}_4^{\rm A}$ and $\sqrt{Z_{\rm A}(\lambda)}$ on $\widehat{\mathcal{H}}_4^{1\to 3, 3\to 1}$.

## Files

- `proof.md` — Complete self-contained analytic derivation and proofs of Theorems 1–4.
- `verify_all.py` — Independent 8-gate symbolic (SymPy) and high-precision numerical (NumPy/SciPy) verification suite.
- `verification_output.txt` — Exact stdout output of `verify_all.py`.
- `log.md` — Research, derivation, and verification log.
- `trace/session_trajectory_redacted.jsonl` — Sanitized research trajectory.
- `SHA256SUMS` — SHA-256 checksums of all tracked files in this directory.

## Reproduction

```bash
python3 verify_all.py
```
