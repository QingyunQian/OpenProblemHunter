# PC-3705 (`PC-003705`): No Microscopic Unitary Large-$N$ Realization of Four-Dimensional 2PRR Scattering

## Verdict

**No.** No unitary microscopic quantum field theory (deterministic or random-coupling) can produce the four-dimensional crossing-symmetric 2PRR (parquet) scalar scattering amplitude with its $\frac{\lambda}{4!}\phi^4$ weights as the leading large-$N$ elastic four-point amplitude in any physical two-particle scattering channel.

## Summary of Main Theorems

1. **Model-Independent 3-Loop Unitarity Obstruction (`Theorem 1`):**  
   At $O(\lambda^4)$ (three loops), the literal sum of crossing-symmetric 2PRR Feynman diagrams (`arXiv:2601.22145`, Fig. 1; `arXiv:2303.08839`, Fig. 2)—and even its dressed-propagator extension retaining the 3-loop `FROG` graph while dropping only the non-2PRR open-envelope $K_4$ graph—has a **strictly negative $S$-wave four-particle inelasticity** $\eta_0^{(3)}(s) < 0$ (violating $|S_0(s)| \le 1$) at every energy $s > 16m^2$, and a strictly negative forward four-body discontinuity $\operatorname{Im}_{4\text{-body}} T^{(3)}(s,0) < 0$ on $16m^2 < s \lesssim 430\,m^2$. At threshold $s \to 16m^2$, the exact ratio of the five 3-loop four-particle cut topologies is
   $$\text{FROG} : \text{EYE} : \text{KITE} : \text{AKS} : K_4 = (+4) : (+12) : (-96) : (+48) : (+96),$$
   yielding $+64 > 0$ for full $\phi^4$, **$-36 < 0$** ($-\frac{9}{16}$ of full $\phi^4$) for Feynman-graph 2PRR (`EYE + KITE + AKS`), and **$-32 < 0$** ($-\frac{1}{2}$ of full $\phi^4$) for dressed-propagator parquet (`FROG + EYE + KITE + AKS`). This rules out any unitary microscopic realization regardless of field content, spins, symmetries, higher-point vertices, auxiliary fields, or disorder averaging.

2. **3-Loop Inequivalence Between Feynman-Graph 2PRR and Dispersive Atkinson–Mandelstam 2PRR (`Theorem 2`):**  
   The dispersive Atkinson–Mandelstam 2PRR amplitude (`arXiv:2601.22145`, Eq. (2.23)) diverges from the Feynman-graph 2PRR sum at $O(\lambda^4)$ because the 2PRR graphs `EYE` ($G_{4.2}$) and `KITE` ($G_{4.5}$) have identically vanishing double spectral density ($\rho_{\mathrm{eye}} = \rho_{\mathrm{kite}} \equiv 0$) yet possess strictly nonzero negative $s$-channel four-particle cuts ($\eta_{\mathrm{EYE}} + \eta_{\mathrm{KITE}} < 0$). Setting $\eta_0 = \eta_{\mathrm{2PRR}}^{\mathrm{FG}}$ implicitly adds a strictly positive $S$-wave multiparticle counter-contribution $\Delta\eta_0^{(3)}(s) = -(\eta_{\mathrm{EYE}}(s) + \eta_{\mathrm{KITE}}(s)) > 0$ ($+\frac{21}{16}$ of full $\phi^4$ at threshold), leaving only $\eta_{\mathrm{AKS}}(s) > 0$.

3. **Exact Algebraic Obstructions for All Unitary Multi-Index Local Quartic Scalar QFTs & Random-Coupling Ensembles (`Theorems 3A, 3B, 3C`):**  
   For any real totally symmetric quartic coupling tensor $\lambda \in \mathrm{Sym}^4(\mathbb{R}^D)$, any normalized channel $|C\rangle \in \mathcal{H}_1 \otimes \mathcal{H}_1$, and any probability ensemble $\mu(\lambda)$ over Hermitian quartic Hamiltonians (including bosonic Kraichnan random-phase models `arXiv:2209.12200`):
   - **1-Loop Crossing–Sunset Bound:** $|\mathbb{E}[w_{1,t}]|,\,|\mathbb{E}[w_{1,u}]| \le \frac{1}{2}(\mathbb{E}[w_{\mathrm{sunset},C}^{(1)}] + \mathbb{E}[w_{\mathrm{sunset},C}^{(2)}])$.
   - **2-Loop Wineglass–Frog–Sunset Bound:** $|\mathbb{E}[w_{\mathrm{wg}}]|^2 \le \mathbb{E}[w_{\mathrm{frog},s}] \cdot \mathbb{E}[w_{\mathrm{sunset},C}^{(2)}]$. (Excludes even the unitary dispersive Atkinson–Mandelstam 2PRR amplitude in all unitary local quartic QFTs and random-coupling ensembles.)
   - **3-Loop $10\times 10$ Unitarity Gram Matrix Positivity:** $S_4$-irrep decomposition yields $w_{\mathrm{frog}} \ge w_{\mathrm{eye}}$, $w_{\mathrm{Aks},t} + w_{\mathrm{Aks},u} \ge 2 w_{K_4}$, and $(w_{\mathrm{frog}}+3w_{\mathrm{eye}})(w_{\mathrm{Aks},t}+w_{\mathrm{Aks},u}+4w_{K_4}) \ge 6(w_{\mathrm{kite,in}}+w_{\mathrm{kite,out}})^2$. Dressed crossing-symmetric parquet uniquely pins $w_{K_4} = 1$, while killing $K_4$ requires $w_{\mathrm{frog}} \ge 9$.

4. **Standard Large-$N$ Models & Sharpness of Unitarity (`Theorem 4`, `Proposition 5`):**  
   Hermitian matrix models (`hep-th/9605005`) saturate the $1$-irrep bound at $w_{K_4} = 0$ only via $w_{\mathrm{Aks},u} = 0$ and $w_{\mathrm{frog}} = 3 w_{\mathrm{eye}}$ (ordered adjoint) or $w_{1,t}=w_{1,u}=\frac{1}{2}w_{1,s}$ and $w_{\mathrm{frog}} = 6 w_{\mathrm{Aks}}$ (symmetrized adjoint). For all $O(N)^r$ crossing-symmetric $(k,k,k)$ tensor models (`arXiv:1611.08915`), the 2-loop melon has $3k$ color loops vs. $k$ for the 1-loop bubble, and gluing two $(k,k,k)$ vertices generates crossing-asymmetric $(k,2k,0)$ pillows. Conversely, dropping unitarity (complex couplings or a single ghost $\eta = \mathrm{diag}(+1,+1,-1)$ at $D=3$) solves all eleven 0–3 loop pure-2PRR equations to $< 10^{-14}$, proving that Hilbert-space positivity is the exact sharp obstruction.

## Repository Contents

- `proof.md` — Complete self-contained mathematical proofs of Theorems 1–4 and Proposition 5.
- `verify_all.py` — Independent Python verification suite (7 automated checks covering graph enumeration through 4 loops, Cutkosky counting, 4D 4-body phase-space integrals, $S_4$-irrep Gram diagonalization, random-tensor Monte Carlo, vector/matrix/tensor/Kraichnan benchmarks, and non-unitary/ghost sharpness witnesses).
- `verification_output.txt` — Full recorded output of `verify_all.py` (`ALL 7 INDEPENDENT VERIFICATION CHECKS PASSED`).
- `log.md` — Chronological research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory exported directly from the solver transcript.
- `SHA256SUMS` — SHA-256 integrity manifest for all tracked files in this directory.

## How to Reproduce

```bash
python3 verify_all.py
```

Requires Python 3 with `numpy` and `scipy`.
