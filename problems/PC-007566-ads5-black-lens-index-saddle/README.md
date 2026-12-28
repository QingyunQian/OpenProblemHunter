# PC-007566: A Four-Dimensional Index Saddle for the Proposed $\mathrm{AdS}_5$ Black Lens

## Verdict

**No.** Working strictly in 4D $\mathcal{N}=1$ superconformal field theory on $S^1 \times S^3$ (covering both $\mathcal{N}=4$ $\mathrm{SU}(N)$ SYM with $k_I = 0$ and generic holographic $\mathcal{N}=1$ SCFTs with $k_I \neq 0$, such as the $\mathbb{C}^3/\mathbb{Z}_\nu$ orbifold quivers with $\nu \ge 3$), **no contribution equal to $\exp(-I_{\mathrm{BL}})$ occurs in the large-$N$ superconformal index** for any admissible sign $\sigma = \pm 1$ and quantized bubble data $q^I$ obeying $g_I q^I = (\sigma - 1)/2$.

## Summary of Obstructions

1. **Exact algebraic reduction & mandatory pole at $\omega_1 + 2\sigma\omega_2 = 0$ (Proposition 1):** The $\omega_2$ factor cancels identically from the denominator of both the $k_{IJK}$ and $k_I$ terms of $I_{\mathrm{BL}} = F(\varphi; \omega_1, \omega_2) - F(\varphi - \sigma\omega_2 q; \omega_1 + 2\sigma\omega_2, \omega_2)$, leaving denominator $\omega_1(\omega_1 + 2\sigma\omega_2)$ with a non-vanishing residue at $\omega_1 + 2\sigma\omega_2 = 0$ for every admissible $(\sigma, q^I)$ and leading Cardy ratio $\frac{2\sigma}{b^2 + 2\sigma}$ ($b^2 = \omega_1/\omega_2$).
2. **Cardy-like squashing & 3D EFT obstruction (Theorem 1):** Along real squashing $b \in \mathbb{R}_{>0}$ ($\omega_1 = b\omega_0$, $\omega_2 = b^{-1}\omega_0 \to 0$), the zero/pole wedges of $\Gamma_e(z; b\tau_0, b^{-1}\tau_0)$ collapse to $b$-independent lines, forcing $\lim_{\omega_0\to 0}\omega_0^2 S_{\mathrm{eff}}(\mathbf{u}_*)$ to be strictly independent of $b$ for every real or complexified holonomy saddle (and every 3D $\mathcal{N}=2$ EFT contact term on $S^3_b$ has denominator strictly $\omega_1\omega_2$), ruling out $\frac{2\sigma}{b^2+2\sigma}$ independently in $k_{IJK}$ and $k_I \neq 0$.
3. **Interior essential singularity ($\sigma = -1$) and Cardy upper-bound violation inside $\mathcal{D} = \{\mathrm{Re}\,\omega_1 < 0, \mathrm{Re}\,\omega_2 < 0\}$ ($\sigma = \pm 1$) (Theorem 2):** For $\sigma = -1$, $\omega_1 = 2\omega_2$ slices through the interior of $\mathcal{D}$, giving $\exp(-I_{\mathrm{BL}})$ an essential singularity where the exact index and $(2,1)$ Bethe-Ansatz terms are smooth. Moreover, inside $\mathcal{D}$, $\mathrm{Re}(-I_{\mathrm{BL}})$ strictly violates the exact contour upper bound on $\log|\mathcal{I}|$ for both $\sigma = -1$ (factor $2 > 1$ at $\omega_1 = \omega_2 = r e^{3\pi i/4}$) and $\sigma = +1$ (growth $+\frac{\pi^3(N^2-1)\cot\epsilon}{27 r^2}$ where $\mathrm{Re}(-F_{\mathrm{BH}}) = 0$ at $\omega_1 = 2r e^{i(\pi/2+\epsilon)}, \omega_2 = r e^{i(3\pi/2-\epsilon)}$).
4. **Bethe-Ansatz exhaustion & equal-spin Fourier–convexity obstruction (Theorems 3 & 4):** No Hong–Liu solution $\{M, K, R\}$ (giving $\pm 1/M^3$ and factored cubics) and no arbitrary non-Hong–Liu or continuous BAE solution $\hat{u} \in \mathfrak{M}_{\mathrm{BAE}}(\tilde{\omega})$ reproduces $I_{\mathrm{BL}}$ at $(1,1)$ or general coprime $(a,b)$. On the equal-spin slice $\omega_1 = \omega_2$, exact Fourier bounds exclude $\lambda = 2$ ($\sigma = -1$) and convolution decomposition plus strict convexity/concavity of $V_{\mathrm{eff}}$ exclude $\lambda = \frac{2}{3}$ ($\sigma = +1$).
5. **Explicit $k_I \neq 0$, bubble-data $q^I$, and geometric cone explanation (Theorem 5):** Verified explicitly on $\mathbb{C}^3/\mathbb{Z}_\nu$ ($k_I = -\nu/2 \neq 0$), together with the exact three-factor elliptic Gamma identity showing that $F(\varphi; \omega_1, \omega_2) - F(\varphi; \omega_1 + 2\omega_2, \omega_2)$ corresponds to dividing out a factor $\Gamma_e(z; \tau_1 + 2\tau_2, \tau_2)$ from the $S^1\times S^3$ integrand rather than evaluating the index at a new saddle.

## Files

- `proof.md` — Complete self-contained analytic proof (Proposition 1 and Theorems 1–5).
- `verify_all.py` — Independent symbolic and high-precision numerical verification suite (5 test groups).
- `verification_output.txt` — Exact stdout from running `verify_all.py`.
- `log.md` — Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Sanitized research trajectory.
- `SHA256SUMS` — SHA-256 checksums for all tracked files in this directory.
