# PC-014493: One-Loop Amplitude Expansion of Self-Dual $\mathrm{AdS}_4$ Correlators

- **Problem ID:** `PC-014493` (`PC-14493`)
- **Topic:** Gravitation / Theoretical Physics (AdS/CFT, Self-Dual Yang–Mills & Self-Dual Gravity, One-Loop Witten Diagrams)
- **Claim:** Full solution (negative structural verdict with complete exact all-multiplicity analysis)
- **Contributor:** Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) (`https://github.com/QingyunQian`)

## Main Result

We specify **boundary-covariant dimensional regularization** in $D = 4 - 2\varepsilon$ ($d = 3 - 2\varepsilon$ boundary dimensions plus $1$ bulk radial coordinate $z > 0$, equivalent to FDH/$\vec\mu$-shift regularization) and **general homogeneous half-space loop propagator boundary conditions** $G_\eta(z_1, z_2; \vec\ell, \mu^2) = \frac{1}{2\omega}\big(e^{-\omega|z_1 - z_2|} + \eta\, e^{-\omega(z_1 + z_2)}\big)$ covering both **Dirichlet** ($\eta = -1$) and **Neumann** ($\eta = +1$).

We prove that for **both** scalar SDYM and scalar SDG on Euclidean $\mathrm{AdS}_4$, the one-loop all-plus $n$-point boundary correlators do **NOT** admit a tree-like rational radial-energy-pole amplitude expansion analogous to `arXiv:2610.32957` (not even modulo local counterterms or the Weyl-invariant Doran–Monteiro–Wikeley action `arXiv:2312.13267`). Specifically:

1. **Exact flat-space residue preserved, DMW action tested:** Only the all-direct image sector generates the leading total-energy pole ($E_{\mathrm{tot}}^{-1}$ in SDYM with residue $A_n^{(1),\,\mathrm{flat}}$; $n!\,E_{\mathrm{tot}}^{-(n+1)}$ in SDG with residue $M_n^{(1),\,\mathrm{flat}}$). The explicit Weyl-invariant non-local term in the DMW action (`arXiv:2312.13267` eqs. (5.6)–(5.7)) reduces on $\mathrm{AdS}_4$ to a purely rational correlator vanishing at $n = 2, 3$ and admitting an exact merged-data amplitude expansion at $n \ge 4$ with complete spurious-pole cancellation—capturing only the bulk UV $\mu^2$-evanescent anomaly.
2. **Witt-index & bulk-unitarity mechanism breaking rationality:** The 3D boundary metric $\eta_{\mu\nu}$ has Witt index $\lfloor 3/2 \rfloor = 1 < 2$, so no choice of light-cone coordinates embeds the totally null derivative plane $\operatorname{span}(\partial_u, \partial_w)$ inside $z = 0$. Breaking $z$-translation invariance destroys the flat-space isotropic cancellation $\langle q_u^2 \rangle = 0$ and activates non-vanishing 4D AdS unitarity cuts sourced by the nonzero tree-level single-minus $\mathrm{AdS}_4$ correlators.
3. **Exact closed-form SDYM proof ($n = 2, 3, 4$, all $n$):** We derive the exact closed-form 2-point SDYM bubble for arbitrary $(E_1, E_2, k)$ and $\eta = \pm 1$. Already at $n = 2$ (on-shell $E_1 = E_2 = k$), the correlator is nonzero with boundary UV divergence $-\frac{k_w^2 k}{384\pi^2\,\varepsilon}$, RG logarithm $+\frac{k_w^2 k}{192\pi^2}\log(2k)$, and exact finite rational constant $+\frac{1}{1152}$ (Dirichlet) or $-\frac{35}{1152}$ (Neumann) times $\frac{k_w^2 k}{\pi^2}$. By heat-kernel power counting $T^{(m-5)/2+\varepsilon}$ and color/Bose antisymmetry at $m = 3$, all 1PI $m$-gons ($m \ge 3$) are UV finite and a single local boundary counterterm $\propto \frac{C_A}{\varepsilon}\int_{z=0} d^3x\,\mathrm{Tr}(\Phi\,\partial_z\partial_w^2\Phi)$ renormalizes all $n \ge 2$. At $n \ge 4$, UV-finite double-tree bubbles $B^{(\eta)}(P_1, P_2)$ cancel all spurious poles $S_{P_1}^{-1} S_{P_2}^{-1}$ and yield irreducible transcendental weight-2 dilogarithms $\Phi_2(E_{P_1}, E_{P_2}, k_{P_1})$ with non-vanishing antisymmetric symbol $(E_{P_1}+E_{P_2}) \wedge (E_{P_1}-k_{P_1})(E_{P_2}-k_{P_1}) \neq 0$.
4. **Exact SDG results & failure of the integrated differential double copy:** The 2-point SDG bubble has exact $(++)$ boundary term $-\frac{59}{7680\pi^2} k_w^4 k$, exact general-$(E_1, E_2)$ UV pole $-\frac{13}{2560\pi^2\,\varepsilon} k_w^4 (E_1+E_2)$ (identical for Dirichlet and Neumann since $c_1^{\mathrm{mix,SDG}} \equiv 0$), and exact on-shell $(-,-)$ closed form $\frac{k_w^4 k}{\pi^2}\big[-\frac{13}{1280}(\frac{1}{\varepsilon} - \gamma_E + \log(4\pi) - 2\log(2k)) - \frac{853}{19200}\big]$. While a loop-momentum-dependent deformed differential double copy holds at the integrand level, it fails to commute with loop integration: the integrated SDG correlators do not follow from SDYM via the differential double copy (proven at $n \ge 4$ by $\frac{1}{3}$ vs $\frac{1}{120}$ and at $n = 2$ by the exact ratio $\mathcal{I}_{2,(++)}/\operatorname{Res}_{\varepsilon=0}\mathcal{I}_2^{(\eta)}|_{E=k}$: $1$ in SDYM vs $\frac{59}{78}$ in SDG vs $\frac{16}{25}$ predicted by $\mathcal{D}_{1|2}^2$).

## Files

- `proof.md` — Complete self-contained mathematical derivation and proofs of Theorems 1–5.
- `verify_all.py` — Independent symbolic (`SymPy`) and high-precision numerical (`mpmath`, `SciPy`) verification script.
- `verification_output.txt` — Exact output from running `python3 verify_all.py`.
- `log.md` — Chronological derivation and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted session trajectory.
- `SHA256SUMS` — SHA-256 integrity manifest for all submission files.

## Reproduction

```bash
python3 verify_all.py
```
