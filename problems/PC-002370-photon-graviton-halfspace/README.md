# PC-002370: Infrared-Finite Half-Space Positivity Bounds on Photon–Graviton EFT Couplings and Charged-Black-Hole Extremality

Complete, self-contained theoretical construction and 160-bit interval-certified verification for **Physics Commons Problem `PC-002370`**.

- **Contributor**: Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) ([https://github.com/QingyunQian](https://github.com/QingyunQian))
- **License**: Text & data under CC BY 4.0; code under Apache-2.0.

---

## Summary of Certified Results

For four-dimensional parity-even Einstein–Maxwell EFT in mostly-plus signature $(-,+,+,+)$ with $M_{\mathrm{Pl}}^2 = (8\pi G_N)^{-1}$,
$$\mathcal{L} = \sqrt{-g}\left(\frac{M_{\mathrm{Pl}}^2}{2}R - \frac{1}{4}F_{ab}F^{ab} + \alpha_1(F_{ab}F^{ab})^2 + \alpha_2(F_{ab}\tilde{F}^{ab})^2 + \beta W_{abcd}F^{ab}F^{cd}\right),$$
we construct a crossing-compatible, infrared-finite twice-subtracted dispersion functional for polarized light-by-light scattering on the gapped reflecting Dirichlet–Dirichlet (DD) strip (`E-wall` and its exact bulk electromagnetic dual `M-wall`) that decouples the massless Neumann graviton zero mode identically at $O(s_\parallel^2)$, overcomes a 1D-marginal Bochner obstruction for radial $\mathbb{R}^d$ ($d \ge 3$) kernels via an $\mathbb{R}^2$-PSD Bessel-modulated kernel achieving exact Weyl matching $\bar{\eta}_\beta = -1$, and is **unconditionally certified positive semidefinite** on both physical cuts for all $\ell \in \mathbb{Z}$, all $s_\parallel, u_\parallel \ge \Lambda_{\mathrm{EFT}}^2$, all $Y_0\Lambda_{\mathrm{EFT}} \ge 9.82$, and all $\alpha \ge 0$.

### Headline Bounds at Wall Tolerance $\epsilon_{\mathrm{wall}} \le 10^{-6}$

| Charged-Black-Hole WGC Combination | Construction & PSD Proof | Strip Width $Y_0\Lambda_{\mathrm{EFT}}$ | Certified Finite Allowance (160-bit IV) | Double-Weyl $\beta^2$ Coeff. |
| :--- | :--- | :---: | :--- | :--- |
| **Electric**: $\Lambda^4(4\alpha_1 - \beta/M_{\mathrm{Pl}}^2)$ | `E-wall`, $\mathrm{TE}_1+\mathrm{TE}_1$, Bessel $J_0(\alpha q)$, **all-$\ell$ / all-$s_\parallel$ proved** | $40.1$ | $\ge -c_{\mathrm{elec}}\,\Lambda^2/M_{\mathrm{Pl}}^2$, $c_{\mathrm{elec}} \in [39.238,\; \mathbf{39.321}]$ | $c_{\beta^2} \in [+0.01756, +0.01765]$ |
| **Magnetic**: $\Lambda^4(4\alpha_1 + \beta/M_{\mathrm{Pl}}^2)$ | `M-wall` (exact EM dual), $\mathrm{TM}_1+\mathrm{TM}_1$, **all-$\ell$ / all-$s_\parallel$ proved** | $40.1$ | $\ge -c_{\mathrm{mag}}\,\Lambda^2/M_{\mathrm{Pl}}^2$, $c_{\mathrm{mag}} = c_{\mathrm{elec}} \le \mathbf{39.321}$ | $c_{\beta^2} \in [+0.01756, +0.01765]$ |
| **Dyonic**: $\Lambda^4\alpha_2$ (single-mode) | `E-wall`, $\mathrm{TM}_1+\mathrm{TE}_1$, **all-$\ell$ / all-$s_\parallel$ proved** | $375.0$ | $\ge -c_{\mathrm{dyon}}\,\Lambda^2/M_{\mathrm{Pl}}^2$, $c_{\mathrm{dyon}} \in [97.420,\; \mathbf{97.454}]$ | $c_{\beta^2}^{\mathrm{dyon}} \le -0.00604 < 0$ (favorable) |
| **Dyonic**: $\Lambda^4\alpha_2$ (2-mode even TM) | `E-wall`, $\mathrm{TM}\{0,2\}\times\mathrm{TE}\{1,3\}$, $16\times 16$ Cholesky grid | $44.5$ | $\ge -c_{\mathrm{dyon}}\,\Lambda^2/M_{\mathrm{Pl}}^2$, $c_{\mathrm{dyon}} \in [4.246,\; \mathbf{4.252}]$ | $c_{\beta^2}^{\mathrm{dyon}} \le -0.00643 < 0$ (favorable) |
| **Dyonic**: $\Lambda^4\alpha_2$ (2-mode gapped) | `E-wall`, $\mathrm{TM}\{1,3\}\times\mathrm{TE}\{1,3\}$, $16\times 16$ Cholesky grid | $58.0$ | $\ge -c_{\mathrm{dyon}}\,\Lambda^2/M_{\mathrm{Pl}}^2$, $c_{\mathrm{dyon}} \in [8.564,\; \mathbf{8.575}]$ | $c_{\beta^2}^{\mathrm{dyon}} \le -0.00696 < 0$ (favorable) |
| **Pure $F^4$**: $\Lambda^4\alpha_1$ (E+M avg) | Single-mode ($\alpha=0$, $Y_0=40.1$) / 2-mode $\mathrm{TE}\{1,3\}$ ($Y_0=28.5$) | $40.1$ / $28.5$ | $c_{\alpha_1} \le \mathbf{4.745}$ (all-$\ell$) / $\mathbf{2.205}$ (2-mode) | $\beta$ cancels identically |

Full scaling tables across $\epsilon_{\mathrm{wall}} \in [10^{-8}, 10^{-3}]$ (down to $c_{\mathrm{elec}} = c_{\mathrm{mag}} \in [2.443, 2.446]$ at $\epsilon_{\mathrm{wall}} \le 10^{-3}$, $Y_0\Lambda = 10.0$) appear in [`proof.md`](proof.md) and [`verification_output.txt`](verification_output.txt).

---

## Independent Reproduction

The verifier requires **zero third-party libraries** (pure Python 3 standard library only, verified in isolated mode `-IS`):

```bash
python3 -IS verify_all.py
```

Expected runtime: ~3.5–4 minutes on a single CPU core, ending with:

```text
ALL 6 VERIFICATION STAGES PASSED WITH ZERO ERRORS IN ...
```

---

## Repository Contents

- [`proof.md`](proof.md): Complete self-contained mathematical derivation, proofs of Neumann decoupling, nonlocal Weyl formula, 1D-marginal Bochner obstruction, meromorphic standing-wave polarization basis, Kronecker-factorized all-$\ell$ PSD theorem, and certified tables.
- [`verify_all.py`](verify_all.py): Standalone 6-stage pure-stdlib verifier with 160-bit outward-rounded dyadic interval arithmetic (`IV`, `Dual3`) and exact rational Bernstein certificates.
- [`verification_output.txt`](verification_output.txt): Full verbatim stdout transcript and JSON summary from `python3 -IS verify_all.py`.
- [`log.md`](log.md): Research log documenting key discoveries, eliminated dead ends, and numerical certification refinements.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Privacy-audited redacted AI session trajectory.
