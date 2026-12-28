# PC-015087 • Complete Single-Logarithmic Small-$x$ Evolution of Gluon Helicity Distributions in Saturation

Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[Proof](proof.md) · [Verification Script](verify_all.py) · [Verification Output](verification_output.txt) · [Work Log](log.md) · [Redacted Trajectory](trace/session_trajectory_redacted.jsonl)

## Summary of Results

We resolve **PC-015087** in the large-$N_c$ pure-gluon limit by deriving the complete coupled nonlinear evolution equations in $Y = \ln(1/x)$ through full double-logarithmic plus single-logarithmic accuracy ($\mathrm{DLA} + \mathrm{SLA}_L + \mathrm{SLA}_T$) for both the dipole and Weizsäcker–Williams (WW) gluon helicity distributions, retaining all nonlinear dense-target saturation effects, and settling whether their common dilute evolution persists at complete SLA.

| Question / Sector | Result |
|---|---|
| **Dipole sector $(G, \Gamma, G_2, \Gamma_2)$ + BK ($S$)** | Complete closed large-$N_c$ nonlinear $\mathrm{DLA} + \mathrm{SLA}_L + \mathrm{SLA}_T$ system, including the new LCPT orbital-angular-momentum $G\leftarrow (G_2,\Gamma_2)$ UV $\mathrm{SLA}_T$ kernels ($c_{T,12,G_2} = -1/2$, $c_{T,12,\Gamma_2} = -7/3$), UV saturation $\mathrm{SLA}_T$ turn-on $+\frac{11}{6}[1-S]\Gamma_2$, IR collinear polarized DGLAP $\Delta P_{gg}(\xi)$, and a **Region-2 ($1/Q_s \ll x_{20} \ll x_{10}$) saturation correction** shifting the UV neighbor coefficients to $(3S - 2)\Gamma$ in $G$ and $-2(1-S)\Gamma_2$ in $G_2$. |
| **WW sector $(G^{\mathrm{WW}}, \mathcal{Q}^{[1]}_{1234}, \mathcal{Q}^{j[2]}_{1234})$ + $(Q_{1234}, S)$** | Exact finite-$N_c$ $\mathrm{SU}(N_c)$ operator identities reduce every correlator in Kovchegov–Li (`2504.12979`) Eq. (64) to $\{S, Q, G, G^i, \mathcal{Q}^{[1]}, \mathcal{Q}^{j[2]}\}$; the polarized color quadrupoles $(\mathcal{Q}^{[1]}_{1234}, \mathcal{Q}^{j[2]}_{1234})$ close **exactly** at large $N_c$ ($\mathcal{O}(1/N_c^2)$ suppressed, with zero $1/N_c$ single-trace remnants). |
| **Common dilute evolution at complete SLA?** | **YES in the dilute ($S, Q \to 1$) regime:** $g_{1L}^{G\,\mathrm{WW}}(x, k_\perp^2)$ and $g_{1L}^{G\,\mathrm{dip}}(x, k_\perp^2)$ obey identical complete $\mathrm{DLA}+\mathrm{SLA}_L+\mathrm{SLA}_T$ evolution via the upgraded exact relation $G^{\mathrm{WW}}_{\mathrm{dil}} = (1 + x_{10}^2 \partial_{x_{10}^2}) G_2 = \widetilde{G}_2$ once the distributional contact term $-\pi\delta^2(\mathbf{x}_{20})G^{\mathrm{WW}}_{10}$ and smooth lifetime-boundary $\mathrm{SLA}_T$ term are retained. **NO when nonlinear saturation ($S, Q \neq 1$) is retained:** crossed vs. uncrossed IR $S$-matrix weighting, polarized quadrupole coupling, and nonlinear $(\mathcal{E}^i_{0;12}-\mathcal{E}^i_{0;21})(G, G^j)$ products split $g_{1L}^{G\,\mathrm{WW}}$ and $g_{1L}^{G\,\mathrm{dip}}$ at $\mathcal{O}(1)$ for $k_\perp \lesssim Q_s(Y)$. |
| **Exact dilute $\mathrm{DLA}+\mathrm{SLA}$ anomalous dimension & intercept** | Fixed-coupling $\Delta\gamma_{gg}(\omega) = \bar\alpha_s(\frac{4}{\omega} - \frac{13}{6}) + \bar\alpha_s^2(\frac{8}{\omega^3} - \frac{17}{3\omega^2}) + \bar\alpha_s^3(\frac{56}{\omega^5} - \frac{62}{\omega^4}) + \bar\alpha_s^4(\frac{496}{\omega^7} - \frac{736}{\omega^6}) + \cdots$ (pure $\mathrm{SLA}_L$ cancels identically at 1 and 2 loops!) and $\alpha_h^{\mathrm{DLA+SLA}} = \alpha_0\sqrt{\bar\alpha_s} + \alpha_1\bar\alpha_s + \mathcal{O}(\bar\alpha_s^{3/2})$ with $\alpha_0 = \sqrt{u} \approx 3.660744$ ($u^3 - 256u + 1024 = 0$) and $\alpha_1 = \frac{21760 - 6112u + 291u^2}{384(u-6)} \approx -2.775182$ ($\alpha_1^{\mathrm{SLA}_L} \approx -0.064919$, $\alpha_1^{\mathrm{SLA}_T} \approx -2.710264$). |

## Reproduction

Run the self-contained 7-suite verification script with Python 3 (`numpy` and `scipy`):

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
```

Expected final line: `ALL 7 VERIFICATION SUITES PASSED` (compare [verification_output.txt](verification_output.txt)).
