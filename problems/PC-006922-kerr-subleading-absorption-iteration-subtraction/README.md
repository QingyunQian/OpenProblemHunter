# PC-006922: Iteration Subtraction for Subleading Kerr Absorption in Two-Body Scattering

## Problem Statement

A massless wave of frequency $\omega$ scatters elastically off a Kerr black hole of mass $M$ and dimensionless spin $\chi = a/(GM)$. In each partial wave, the $S$-matrix element factorizes as
$$
{}_s\mathsf{S}_{\ell m}^P(\omega) = {}_s\eta_{\ell m}(\omega)\exp\!\big[2i({}_s\delta_{\ell m}^{\mathrm{FZ},P}(\omega) + {}_s\delta_{\ell m}^{\mathrm{NZ}}(\omega))\big],
$$
where ${}_s\eta_{\ell m}$ encodes horizon absorption or superradiance and ${}_s\delta_{\ell m}^{\mathrm{FZ},P}$, ${}_s\delta_{\ell m}^{\mathrm{NZ}}$ are real far-zone and near-zone phases. At leading order in $\varepsilon = 2GM\omega$, the absorptive contribution ${}_s\eta_{\ell m} - 1$ enters the amplitude as a separate purely absorptive term; at subleading order in $G$, it multiplies the far-zone phase and also receives 1-loop gravitational tail/Sommerfeld rescattering inside ${}_s\eta_{\ell m}$.

The open problem asks for:
1. A systematic prescription identifying and removing lower-order iteration terms when matching the black-hole wave scattering amplitude to a two-body description (including determining which mixed terms cancel versus survive in two-body observables);
2. Application of the prescription to compute the first subleading $\mathcal{O}(G)$ correction beyond leading order to an absorptive two-body scattering observable of a Kerr black hole (specifically its change of mass $\Delta M_1$, and additionally its change of spin $\Delta S_1$).

## Summary of Main Results

- **Theorem 1 (Two-Stage Iteration-Subtraction Prescription):** Separates subleading mixed terms into **Type I** far-zone phase $\times$ absorption products (removed to all orders by distorted-wave stripping ${}_s\mathsf{S}_{\ell m}^{\mathrm{NZ}} = e^{-i\,{}_s\delta_{\ell m}^{\mathrm{FZ},P}} {}_s\mathsf{S}_{\ell m}^P e^{-i\,{}_s\delta_{\ell m}^{\mathrm{FZ},P}}$, including the finite helicity-reversing cut $\frac{i}{4}\,{}_{-2}\beta_{2,m}^{(5)}\varepsilon^6$) and **Type II** on-shell gravitational Sommerfeld tails $+\pi\,\mathrm{sgn}(\omega)\,\varepsilon^{n_0+1}\,{}_s\beta_{\ell m}^{(n_0)}$ inside ${}_s\eta_{\ell m}$ (subtracted to isolate local NLO absorptive Wilson coefficients). Proves ${}_{-2}\beta_{2,m}^{(6),\mathrm{odd},\mathrm{local}} \equiv 0$, fixing the spurious parity-violating terms $A_{5,2}, A_{5,4}, A_{5,7} \neq 0$ in `arXiv:2411.03382` Eq. (86) by setting $c_{5,1}^{\mathrm{local}} = c_{5,3}^{\mathrm{local}} = 0$. Includes the **Duhamel Projection Lemma** resolving the $\frac{1}{3}$ vs. $\frac{1}{2}$ in-in Magnusian cross-term tension noted in `arXiv:2611.31377`.
- **Theorem 2 (Exact 1PM Horizon Green's Kernels & Cancellation vs. Survival in Two-Body Scattering):** Derives closed-form 1PM horizon Green's kernels ${}_0 K_0^H(\rho)$ and ${}_{-2} K_2^H(\rho)$ from both radial black-hole perturbation ODEs and the 1-loop worldline EFT tail integral. Proves that far-zone IR phases cancel out of inclusive observables, while the $\pi\varepsilon$ Sommerfeld tail **cancels identically** in the near-zone / post-Newtonian limit ($\rho = \omega r \to 0^+$) via $e^{-2i\rho}E_1(-2i\rho)$ and **survives and saturates** in the ultrarelativistic / wave-zone limit ($\gamma \to \infty$), dominating the subleading odd-in-$\chi$ probe mass change at $\mathcal{O}(\gamma^4)$.
- **Theorem 3 (Complete First Subleading $\mathcal{O}(G^7)$ Two-Body Kerr Mass Change $\Delta M_1^{(7)}$ and Spin Change $\Delta S_1^{(7)}$):** Computes all three physical sectors at $\mathcal{O}(G^7)$ beyond known leading order:
  1. **Sector A (Even-in-$\chi$, $\mathcal{O}(G^7 m_1^6 m_2^2 / b^7)$):** Closed-form expression for all $\chi \in (-1,1)$ (aligned and generic spin), matching Method 1 (iteration-subtracted EFT/KMOC) and Method 2 (direct Teukolsky $\ell=2$ mode integrals) identically on $C_1, C_2, \kappa$, and $\chi=0$ (with a purely polynomial $\mathcal{O}(\chi^2,\chi^4)$ spheroidal/spin-multipole mixing residual), with smooth Schwarzschild limits $\frac{5\pi}{16}\sqrt{\gamma^2-1}(21\gamma^4-14\gamma^2+1)$ and $\frac{\pi}{2}\gamma(7\gamma^2-3)$.
  2. **Sector B (Odd-in-$\chi$ Recoil, $\mathcal{O}(G^7 m_1^5 m_2^3 / b^7)$ and $\mathcal{O}(G^7 m_1^5 m_2^3 / b^6)$):** Exact closed-form expressions for $\Delta M_1^{(7),\mathrm{recoil}}$ and $\Delta S_1^{(7),\mathrm{recoil}}$ for all $\gamma > 1$ and $\chi^1, \chi^3$ via Marck's Schwarzschild tidal tensors, verified to $<10^{-8}$ against exact non-perturbative Schwarzschild geodesics.
  3. **Sector C (Odd-in-$\chi$ Probe, $\mathcal{O}(G^7 m_1^6 m_2^2 / b^7)$):** Exact 1PM Teukolsky horizon-flux integral evaluated to 14 digits across $\gamma \in [1.0005, 10]$, reproducing exact 0PN Newtonian mass symmetry with Sector B, exact 1PN probe-minus-recoil shift $-\frac{128}{35}\chi(1+3\chi^2)$ matching `arXiv:2212.13095` Eq. (57), and exact closed-form ultrarelativistic Sommerfeld tail polynomials $c_{1,\mathrm{somm}}(\gamma) = -\frac{1024}{225}\gamma\sqrt{\gamma^2-1}(8\gamma^2-3)$ and $c_{3,\mathrm{somm}}(\gamma) = -\frac{1024}{75}\gamma\sqrt{\gamma^2-1}(3\gamma^2+2)$.
  4. **Companion Scalar ($s=0$) Benchmark ($\mathcal{O}(G^3)$):** Exact closed-form recoil $\frac{32(8\gamma^2-3)}{15\pi(\gamma^2-1)}$ and keyhole-residue non-tail probe ratio $\frac{32\gamma}{\pi(\gamma^2-1)^2}\!\big(\frac{\gamma\operatorname{arccosh}\gamma}{\sqrt{\gamma^2-1}}-1\big)$, verified to $<6\times 10^{-7}$ across $\gamma \in [1.01, 20]$ ($< 5\times 10^{-12}$ at $\gamma=1.01$).

## Repository Files

- `proof.md` — Complete self-contained mathematical derivation and proofs of Theorems 1–3.
- `verify_all.py` — Independent symbolic (SymPy) and high-precision numerical (NumPy/SciPy) verification suite covering all four test suites.
- `verification_output.txt` — Exact stdout from running `verify_all.py`.
- `log.md` — Concise research, derivation, and verification log.
- `trace/session_trajectory_redacted.jsonl` — Sanitized structured trajectory of the research and verification workflow.
- `SHA256SUMS` — SHA-256 checksums for all tracked files in this directory.

## Reproduction

```bash
python3 verify_all.py
```

Requires Python 3 with `numpy`, `scipy`, and `sympy`. Runs deterministically in under 30 seconds on a single CPU core.
