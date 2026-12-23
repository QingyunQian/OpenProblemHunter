# PC-011081: Affirmative Resolution — Nonzero Steady Thermal Radiative Torque on an Axisymmetric Enclosed Reciprocal Rotor

**Verdict:** **YES** — purely passive, stationary, local, isotropic, causal, Lorentz-reciprocal thermal electromagnetic fluctuations between an axisymmetric rotor (Body 1, $`T_1`$) and an optically thick non-axisymmetric enclosing body (Body 2, $`T_2 \ne T_1`$) separated by a vacuum gap **can produce a strictly nonzero steady axial torque $`\tau_z^{(1)} \ne 0`$**.

## Main Theorems & Constructions

1. **Propositions 1 & 2 (Exact Scattering-Matrix Mechanism):** Proves all-orders equilibrium and zero-point cancellation ($`\mathcal{J}_1^{(1)}(\omega) + \mathcal{J}_2^{(1)}(\omega) \equiv 0`$) from $`[L_z, S_1] = 0`$, and shows why Lorentz reciprocity $`S_2^T = P S_2 P`$ fails to force cancellation once $`[L_z, S_2] \ne 0`$ (imposing zero constraint between dipole spin-flip amplitudes $`(S_2)_{+1,-1}`$ and $`(S_2)_{-1,+1}`$; torque vanishes at first Born order $`O(T_1)`$ and emerges at multiple-scattering order $`O(T_1^2)`$ via chiral back-scattering / thermal self-shadowing).
2. **Theorem 1 (Purely Analytical 3D Existence Proof, Zero Numerics):** Homogeneous isotropic causal Lorentz sphere ($`r \le R_1`$) inside a concentric vacuum gap ($`R_1 < r < R_2`$) surrounded by a single connected semi-infinite optically thick 3D bulk medium ($`r \ge R_2`$) with smooth, local, isotropic, causal, passive permittivity $`\varepsilon_2(\theta,\phi;\omega) = 1 + w_A\chi_A + w_B\chi_B`$ (exact $`C_{2h}`$ symmetry forces $`\mathbf{F}^{(1)} \equiv \mathbf{0}`$ and $`\tau_x^{(1)} = \tau_y^{(1)} \equiv 0`$, i.e., pure axial torque). Equal damping $`\gamma_A = \gamma_B = \gamma > 0`$ with $`\omega_{0A} > \omega_{0B} > 0`$ makes $`\mathcal{J}(\omega)`$ strictly negative at every $`\omega \in (0, \infty)`$, proving $`\tau_z^{(1)}(T_1, T_2) \ne 0`$ with definite sign $`-\operatorname{sgn}(T_2 - T_1)`$ for every $`T_1 \ne T_2`$.
3. **Theorem 2 (Exact All-Orders 3D Bulk Riccati-ODE + Direct 3D Maxwell Stress-Tensor Integration):** Solves the finite-thickness macroscopic bulk enclosure ($`R_1 = 3\,\mu\text{m}, R_2 = 7\,\mu\text{m}, R_3 = 10\,\mu\text{m}`$) to all orders, verifies 13–14 digit agreement against direct 3D Maxwell stress-tensor and Poynting surface integrals on two vacuum spheres ($`r = 0.85, 1.15`$, max diff `6.51e-14`), and obtains full frequency-integrated torque $`\tau_z^{(1)}(300\text{ K}, 600\text{ K}) = -2.106090 \times 10^{-24}\text{ N}\cdot\text{m}`$ ($`\alpha_z \approx 2.07\text{ rad/s}^2`$).
4. **Theorem 3 (50-Digit `mpmath` Certification with Exact `SymPy` Gaunt Matrices):** Certifies reciprocity (`5.91e-52`), strict passivity, equilibrium cancellation (`9.19e-52`), mirror control (`1.04e-53`), chirality sign flip (`1.33e-51`), and $`\mathcal{J}(\omega) = -0.001517407470639647\ldots`$ for the 3D sheet-coated spherical enclosure.
5. **Corollary 1 (Single-Material Homogeneous Bulk Corrugated Enclosure):** Proves via the well-conditioned Müller–Kress second-kind BIE ($`\operatorname{cond} = 10.8`$, reciprocity `6.38e-14`) that even a *single* homogeneous isotropic dielectric bulk with chiral contour $`R_2(\phi) = R_2[1 + 0.10\cos(2\phi) + 0.10\sin(4\phi)]`$ yields $\mathcal{J} = -1.17188574 \times 10^{-2}$ ($`|\mathcal{J}/\mathcal{H}| = 4.06 \times 10^{-3}`$).

## Contents

- [`proof.md`](proof.md): Complete, self-contained mathematical proof of Propositions 1–2, Theorems 1–3, and Corollary 1.
- [`verify_all.py`](verify_all.py): Self-contained verification suite (`SymPy`, 50-digit `mpmath`, all-orders 3D VSW Riccati ODE, direct 3D Maxwell stress-tensor integration, Müller–Kress BIE).
- [`verification_output.txt`](verification_output.txt): Complete verbatim output of `python3 -B verify_all.py` (~63 s, exit code 0).
- [`log.md`](log.md): Investigation and audit log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted solver trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums of all tracked files.

## Reproduction

```bash
python3 -B verify_all.py
shasum -a 256 -c SHA256SUMS
```
