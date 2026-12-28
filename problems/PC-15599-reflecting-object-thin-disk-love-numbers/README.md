# PC-15599: Static Gravitational Love Numbers of a Reflecting Horizonless Object Inside a Light Thin Disk

- **Physics Commons ID:** `PC-15599` (`PC-015599`)
- **Fields:** `gravitation`, `astrophysics`
- **Status:** Complete analytical & computational resolution

## Main Verdict & Summary of Results

We solve the linearized static ($\omega = 0$) Einstein equations coupled consistently to the perturbed equatorial stress-energy tensor ($\delta G_{\mu\nu} = 8\pi\,\delta T_{\mu\nu}^{\mathrm{disk}}$) at first order in the disk mass ratio $\varepsilon = M_d / M \ll 1$ for a reflecting horizonless ultracompact object (radius $r_0 = 2M(1+\tilde\varepsilon)$, $0 < \tilde\varepsilon \ll 1$, general reflectivity $\mathcal{R}$) encircled by a razor-thin, axisymmetric, self-gravitating inverted Kuzmin–Toomre ($m_{\mathrm{KT}}=0, n_{\mathrm{KT}}=1$) Weyl disk of characteristic radius $b = \mathbb{b} M \gg M$ supported by two counter-rotating circular-geodesic pressureless dust streams.

1. **Additive $O(\varepsilon)$ Decomposition — YES (for all non-resonant polar and axial modes).**
   Time-reversal symmetry ($\mathcal{T}: t \to -t$, exchanging the two counter-rotating streams) decouples static polar and static axial gravitational perturbations to all orders in $\varepsilon$; axisymmetry conserves $m$, and equatorial reflection ($\mathcal{P}_z: \theta \to \pi - \theta$) restricts multipole mixing to $\ell' - \ell \in 2\mathbb{Z}$. Using exact Wronskian perturbation theory on the sourced Regge–Wheeler (axial) and horizon-regular $\widetilde H_0 \equiv \frac{1}{2}(H_0 + H_2) = H_0 - r^2 e_G$ (polar, which identically cancels a spurious $1/\tilde\varepsilon$ tidal-shear coordinate pole at the horizon) master ODEs, the static tidal response matrix splits additively at $O(\varepsilon)$:
   $$k_{\ell'\ell, m}^{E/B}(\varepsilon, \tilde\varepsilon, \mathbb{b}; r) = k_\ell^{E/B,\mathrm{iso}}(\tilde\varepsilon)\,\delta_{\ell'\ell} + \varepsilon\,\Delta k_{\ell'\ell, m}^{E/B,\mathrm{BH}}(\mathbb{b}; r) + \varepsilon\,\Delta k_{\ell'\ell, m}^{E/B,\mathrm{cross}}(\tilde\varepsilon, \mathbb{b}; r) + O(\varepsilon^2),$$
   with diagonal cross term $\Delta k_{\ell m}^{E/B,\mathrm{cross}} = \alpha_{\ell m}^{E/B}(\mathbb{b}; r)\,k_\ell^{E/B,\mathrm{iso}}(\tilde\varepsilon) + O(\mathbb{b}^{-2}(k_\ell^{E/B,\mathrm{iso}})^2)$. For a perfectly reflecting Dirichlet surface ($\mathcal{R}=+1$), the logarithmic compactness scaling $k_\ell^{\mathrm{iso}} \propto -1/\ln\tilde\varepsilon$ survives with a strictly $\tilde\varepsilon$-independent cross-term coefficient $\alpha_{\ell m}^{E/B}(\mathbb{b}; r)$.

2. **Large-$\mathbb{b}$ Suppression of the Boundary-Dependent Disk Correction — NO (Falsified in BOTH Sectors).**
   Unlike the scalar ($s=0$) $j_t = 0$ test-field result of Chowdhury, Singha, Bamba, and Chakraborty (`arXiv:2607.24938`), where $\Delta k^{\mathrm{cross}}/k^{\mathrm{iso}} = O(\varepsilon\mathbb{b}^{-2})$, consistent metric–matter coupling ($\delta T_{\mu\nu}^{\mathrm{disk}}$) and multipole mixing destroy the $\mathbb{b}^{-2}$ suppression in **every** gravitational sector:
   - **Polar generic non-resonant modes** ($\ell+m$ even with $|m|\ge 2$, $\ell+m$ odd with $m\neq\pm 1$, and adiabatic $m=0$ on $r>6M$): $\alpha_{\ell m}^E(\mathbb{b}) = O(\mathbb{b}^0)$ approaches a **nonzero constant** as $\mathbb{b}\to\infty$!
     - Dominant quadrupole $(2,\pm 2)$: $\Delta k_{2,\pm 2}^{E,\mathrm{BH}} = \varepsilon\big[\frac{9071}{1024} - \frac{1995}{256}\ln(2r/b)\big]\mathbb{b}^5$, **$\alpha_{2,\pm 2}^E = +\frac{1}{4}$**.
     - Axisymmetric $(2,0)$ [adiabatic $r>6M$]: $\Delta k_{2,0}^{E,\mathrm{BH}} = \varepsilon\big[-\frac{7515}{512} + \frac{1575}{128}\ln(2r/b)\big]\mathbb{b}^5$, **$\alpha_{2,0}^E = -\frac{5}{2}$** (while fixed-density $\delta\tilde\mu=0$ gives $\mathbb{b}^4$ BH and $\mathbb{b}^{-1}$ cross).
     - Octupole $(3,\pm 3)$, $(3,\pm 2)$, $(3,0)$: **$\alpha_{3,\pm 3}^E = +\frac{5}{32}$**, **$\alpha_{3,\pm 2}^E = -\frac{5}{4}$**, **$\alpha_{3,0}^E = +\frac{9}{2}$** (all $O(\mathbb{b}^0)$).
   - **Polar apsidal near-resonance** ($\ell$ odd, $m = \pm 1$, where $\Delta_{\mathrm{rad}} = -6M/r$): cross term **grows linearly with $\mathbb{b}$ and runs logarithmically**!
     - $(3,\pm 1)$: $\Delta k_{3,\pm 1}^{E,\mathrm{BH}} = -\frac{50}{7}\varepsilon\mathbb{b}^8$, **$\alpha_{3,\pm 1}^E = \big[-\frac{71}{64} + \frac{15}{16}\ln(2r/b)\big]\mathbb{b}^{+1}$**.
   - **Axial apsidal near-resonance** ($\ell$ even, $m = \pm 1$): cross term is **unsuppressed $O(\mathbb{b}^0)$**!
     - $(2,\pm 1)$: $\Delta k_{2,\pm 1}^{B,\mathrm{BH}} = \varepsilon\big[\frac{529}{128} - \frac{105}{32}\ln(2r/b)\big]\mathbb{b}^5$, **$\alpha_{2,\pm 1}^B = -2$**.
   - **Axial generic non-resonant modes** ($m \neq \pm 1$): both geometric coupling $\mathcal{E}^{(1)}$ and matter perturbation $\delta T^{(1)}$ enter at leading order; $\Delta k_{\ell m}^{B,\mathrm{BH}} \propto \varepsilon\mathbb{b}^{2\ell}$ with zero leading log running, while $\alpha_{\ell m}^B \propto \mathbb{b}^{-1}$ (strictly slower than $\mathbb{b}^{-2}$). Extracting the gauge-invariant orthonormal-tetrad magnetic Weyl curvature $\delta B_{\hat r\hat r} = \delta C_{\hat 0\hat 1\hat 2\hat 3}$ identifies the exact hexadecapole Weyl shift ($+\frac{17}{21}$ for $(2,0)$, $+\frac{17}{126}$ for $(2,\pm 2)$) on $\Delta k^{B,\mathrm{BH}}$ while leaving $\alpha_{\ell m}^B$ identically invariant:
     - $(2,0)$: $\Delta k_{2,0}^{B,\mathrm{BH}} = +\frac{115}{7}\varepsilon\mathbb{b}^4$ (Weyl) / $+\frac{328}{21}\varepsilon\mathbb{b}^4$ (RW), **$\alpha_{2,0}^B = -\frac{11}{2}\mathbb{b}^{-1}$**.
     - $(2,\pm 2)$: $\Delta k_{2,\pm 2}^{B,\mathrm{BH}} = -\frac{221}{42}\varepsilon\mathbb{b}^4$ (Weyl) / $-\frac{340}{63}\varepsilon\mathbb{b}^4$ (RW), **$\alpha_{2,\pm 2}^B = +\frac{15}{4}\mathbb{b}^{-1}$**.
   - **Off-diagonal multipole mixing** ($\ell \to \ell' = \ell + 2k$, $k \ge 1$): boundary-dependent cross terms **grow as positive powers of $\mathbb{b}$** (e.g. polar $4 \leftarrow 2, m=\pm 2$: $\Delta k_{4\leftarrow 2, \pm 2}^{E,\mathrm{cross}} / (\varepsilon k_2^{E,\mathrm{iso}}) = +\frac{5\sqrt{3}}{12}\,\mathbb{b}^{+2}$).
   - **Exact vertical nodal resonances** ($\ell$ even, $m=\pm 1$ polar such as $(2,\pm 1)$; $\ell$ odd, $m=\pm 1$ axial such as $(3,\pm 1)$): $\Delta_{\mathrm{vert}}(\pm 1) = 1 - m^2 = 0$, driving non-perturbative $O(1)$ inclination realignment with no perturbative static $O(\varepsilon)$ equilibrium.

## Directory Contents

- `proof.md`: Complete, self-contained mathematical proof of all theorems and closed-form formulas.
- `verify_all.py`: Self-contained Python verification script running all 7 independent symbolic, high-precision analytic, full-relativity quadrature, and direct `DOP853` ODE shooting suites.
- `verification_output.txt`: Exact verbatim output of `verify_all.py`.
- `log.md`: Concise chronological research and verification log.
- `trace/session_trajectory_redacted.jsonl`: Sanitized research trajectory.
- `SHA256SUMS`: SHA-256 checksums of all tracked files in this directory.

## Reproduction

```bash
python3 verify_all.py
```

Requires Python 3 with `numpy`, `scipy`, `sympy`, and `mpmath`.
