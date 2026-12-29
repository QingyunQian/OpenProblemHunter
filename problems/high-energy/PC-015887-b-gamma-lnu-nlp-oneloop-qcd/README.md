# PC-015887: One-Loop $\mathcal{O}(\alpha_s)$ QCD Corrections to Subleading-Power Contributions to the $B \to \gamma\ell\nu$ Form Factors

**Problem ID**: `PC-015887` (`high_energy`)
**Author**: Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

## Summary of Results

We compute the complete one-loop $\mathcal{O}(\alpha_s)$ QCD corrections, UV/IR renormalization, RG evolution, and scale dependence for all six next-to-leading-power (NLP) mechanisms contributing to the $B^- \to \gamma\ell^-\bar\nu_\ell$ vector and axial-vector form factors $F_V(E_\gamma)$ and $F_A(E_\gamma)$ that were previously known only at tree level (Cui, Shen, Wang, Wei, arXiv:2308.16436 / Eur. Phys. J. C 85, 1052 (2025)):

| Mechanism | Physical Origin | Key One-Loop Result | Exact Cross-Checks |
|---|---|---|---|
| **(A)** $\Delta\xi_{\rm hc}$ | Local HC light-quark propagator expansion | Hard $C_{\Delta\xi,\rm hc}^{(1)}(x,\mu_h)$, Jet $J_{\Delta\xi,\rm hc}^{(1)}(2E_\gamma\omega,\mu_{hc})$, LL RG $U_{\Delta\xi}$, plus induced $\xi_{\Delta\xi,\rm hc}^{(1)}$ | Zero $1/\epsilon^2$, QCD gauge invariance `(0,0)`, exact $+\frac{1}{2}-2+\frac{3}{2}=0$ pole & $\mu$-cancellation |
| **(B)** $\Delta\xi_b$ | Heavy $b$-quark photon emission ($Q_b$) | Exact UV/IR-finite $C_V^{(b,1)}(x), C_A^{(b,1)}(x)$ in physical $f_B$, plus induced $\xi_b^{(1)}$ | $D$-dim QED Ward identity, QCD gauge invariance, Low's theorem $C_V^{(b,1)}(0)=0, C_A^{(b,1)}(0)=+6$, smooth $x\to 1$ |
| **(C)** $\xi_{\rm hqe}$ | $1/m_b$ HQET $b$-quark weak-current expansion | Exact $J_{\rm hqe}^{(1)}=J_\perp^{(1)}$, RPI derivative $x\partial_x C_\perp^{(1)}$, $F_2^{(1)}$, $c_{\rm mag}$, plus induced $\Delta\xi_{[\phi_+]}^{(1)}$ | All-orders-in-$\epsilon$ RPI jet identity, exact $3-5+2=0$ scale cancellation of $\Delta\xi_{[\phi_+]}^{(1)}$ |
| **(D)** $g_+(\omega)$ | Non-local propagator & 2-particle twist-4 $B$-LCDA | Exact $J_{g_+}^{(1)} = J_\perp^{(1)} + \frac{\alpha_s C_F}{4\pi}(\frac{1}{\epsilon}+3-L_p)$ and $J_{n\cdot k}^{(1)}$ | Proves exact off-shell $k^2\neq 0$ double-counting theorem resolving `2308.16436` vs `1804.04962` |
| **(E)** $\Phi_3, \Psi_4, \widetilde\Psi_4$ | 3-particle higher-twist $B$-meson LCDAs | $\Phi_3$ decoupling ($C_\perp, J_\perp$); full 11-diagram SCET $C_F+C_A$ HC jet for $\widetilde\Psi_4$ | $F_V=F_A$ across all 11 diagrams, $1/\epsilon^2=2C_F+0\cdot C_A$, **literal `0` residual** vs BJM (`1703.02446`) $H^{22}_{qh}$ |
| **(F)** 2PHT / 3PHT | Higher-twist photon-LCDA resolved photon | Exact Twist-3 $T_3^{(1)}$ with threshold-delta mass split; $D$-dim $-\frac{1}{16}\Box_q$ NLO Twist-4 $\mathbb{A}, \bar h_\gamma$ | **Literal `0` residual** vs `2308.16436` Eq. (24), $4.1\times 10^{-9}$ vs Eq. (26); **corrects misprint** in `2308.16436` Eq. (27) |

## Key Phenomenological Impact (Belle II)

- **Form factors at $E_\gamma = 1.50\,\mathrm{GeV}$** ($\lambda_B(1\,\mathrm{GeV}) = 0.350\,\mathrm{GeV}$): $F_V$ shifts $+0.6163 \to +0.6292$ ($+2.1\%$), $F_A$ shifts $+0.3788 \to +0.4379$ ($+15.6\%$), and hadronic symmetry breaking $F_V - \hat F_A$ drops by **$-41.8\%$** ($+0.1109 \to +0.0646$).
- **Scale-uncertainty reduction ($E_\gamma = 1.50\,\mathrm{GeV}$)**: $\mu_{hc} \in [1.0, 2.0]\,\mathrm{GeV}$ uncertainty in $F_A^{\rm NLP}$ drops nearly $4\times$ ($0.0138 \to 0.0036$); $\nu \in [3.0, 6.0]\,\mathrm{GeV}$ uncertainty drops $40\%$ ($0.0534 \to 0.0322$).
- **Partial branching fractions & $\lambda_B$ extraction** (model-independent across Exponential, Local Duality, and 2-Parameter BJM models): $\Delta\mathcal{B}(E_\gamma > 1.50\,\mathrm{GeV})$ increases by **$+9.0\text{--}9.1\%$** ($\Delta\mathcal{B}(2.00\,\mathrm{GeV})$ by **$+7.6\text{--}7.7\%$**), matching the size of LP NNLO corrections and shifting extracted $\lambda_B(1\,\mathrm{GeV})$ upward by **$+18.5\text{ to }+28.5\,\mathrm{MeV}$ ($+5.0\text{--}6.3\%$)**.

## Files in This Directory

- [proof.md](proof.md) — Complete, self-contained publication-grade derivation of all six one-loop NLP mechanisms, exact invariance proofs, renormalization/RG equations, literature discrepancy resolutions, and full Belle II phenomenology.
- [verify_all.py](verify_all.py) — Deterministic 8-suite symbolic (`SymPy`) and numerical (`mpmath` / `SciPy` / `NumPy`) verification script testing all master integrals, Ward/RPI/gauge identities, BJM pole matches, Eq. (24)/(26)/(27) cross-checks, and full Belle II tables.
- [verification_output.txt](verification_output.txt) — Complete stdout of `verify_all.py` confirming `ALL 8 VERIFICATION SUITES PASSED SUCCESSFULLY`.
- [log.md](log.md) — Chronological research and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Full redacted AI session trajectory exported directly from the solver session transcript.
- [SHA256SUMS](SHA256SUMS) — SHA-256 checksums for all committed files.
