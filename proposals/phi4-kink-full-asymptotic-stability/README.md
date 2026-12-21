# Full Asymptotic Stability of the One-Dimensional $\phi^4$ Kink under Arbitrary Small Energy-Space Perturbations

This proposal formalizes the landmark open problem in nonlinear dispersive PDEs asking whether the static (and Lorentz-boosted) topological kink $H(x) = \tanh(x/\sqrt{2})$ of the classical $(1+1)$-dimensional $\phi^4$ equation $\partial_t^2 \phi - \partial_x^2 \phi + \phi^3 - \phi = 0$ is globally asymptotically stable in the local energy norm under **arbitrary** (non-odd) sufficiently small perturbations in $H^1(\mathbb{R}) \times L^2(\mathbb{R})$. Although odd-perturbation stability (Kowalczyk–Martel–Muñoz, *J. AMS* 2017), finite-time $T \sim \varepsilon^{-4}$ control for localized data (Delort–Masmoudi, *Mem. EMS* 2022), full sine–Gordon kink stability (Chen–Lührmann 2024), and moving-kink stability with one internal mode and **no threshold resonance** (Chen–Li–Yang, `arXiv:2611.13279`, Nov 2026) have all been established, the exact $\phi^4$ kink simultaneously carries an even translation zero mode ($\lambda_0 = 0$), an odd internal shape mode ($\lambda_1 = 3/2$), and an even threshold resonance $R(x) = 1 - \frac{3}{2}\operatorname{sech}^2(x/\sqrt{2})$ at the continuum edge $\lambda = 2$, leaving unrestricted global asymptotic stability open.

## Contents

- `title.txt` — Proposal issue title.
- `verify.py` — Quantitative calibration and negative-control script verifying the exact kink ODE and Lorentz-boosted invariants, the linearized Pöschl–Teller spectral triple and even threshold resonance, the exact reflectionless distorted-Fourier Fermi golden rule amplitude at $k_0 = 2$, the Chen–Li–Yang $\eta$-perturbation bifurcation ($\eta > 0$ removing the resonance vs. $\eta < 0$ bifurcating an even bound state), and symplectic Störmer–Verlet energy conservation for odd vs. unrestricted perturbations (`< 0.1 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```

## Revised research question

### Statement

Consider the classical $(1+1)$-dimensional scalar $\phi^4$ nonlinear Klein–Gordon equation on $\mathbb{R}_t \times \mathbb{R}_x$,
$$\partial_t^2 \phi - \partial_x^2 \phi + \phi^3 - \phi = 0,$$
with conserved Hamiltonian energy
$$E[\phi, \partial_t \phi] := \int_{\mathbb{R}} \left(\frac{1}{2}(\partial_t \phi)^2 + \frac{1}{2}(\partial_x \phi)^2 + \frac{1}{4}(1 - \phi^2)^2\right) dx.$$
This equation admits the static topological **kink** connecting the two vacua $\phi = \pm 1$,
$$H(x) := \tanh\!\left(\frac{x}{\sqrt{2}}\right), \qquad E[H, 0] = \frac{2\sqrt{2}}{3},$$
together with its two-parameter Poincaré orbit of Lorentz-boosted translates $H_{c, x_0}(t, x) := H\bigl(\gamma_c (x - c t - x_0)\bigr)$ for $|c| < 1$, $\gamma_c := (1 - c^2)^{-1/2}$, and $x_0 \in \mathbb{R}$.

Linearizing the $\phi^4$ equation around the static kink $H(x)$ produces the reflectionless Pöschl–Teller Schrödinger operator
$$L := -\partial_x^2 + 2 - 3 \operatorname{sech}^2\!\left(\frac{x}{\sqrt{2}}\right) \qquad \text{on } L^2(\mathbb{R}),$$
whose spectrum simultaneously exhibits **three** distinct dynamical obstructions:
1. An **even translational zero mode** at $\lambda_0 = 0$: $\psi_0(x) = \operatorname{sech}^2(x/\sqrt{2}) \in L^2(\mathbb{R})$ (accompanied by Lorentz boosts).
2. An **odd discrete internal ("shape") mode** at $\lambda_1 = \frac{3}{2}$ (oscillation frequency $\omega_0 = \sqrt{3/2}$): $\psi_1(x) = \tanh(x/\sqrt{2})\operatorname{sech}(x/\sqrt{2}) \in L^2(\mathbb{R})$, whose second harmonic $2\omega_0 = \sqrt{6}$ enters the continuous spectrum $[2, \infty)$ with a nonvanishing nonlinear Fermi golden rule coupling.
3. An **even threshold resonance** at the edge $\lambda = 2$ of the essential spectrum: the bounded, non-$L^2$ solution
   $$R(x) := 1 - \frac{3}{2}\operatorname{sech}^2\!\left(\frac{x}{\sqrt{2}}\right), \qquad (L - 2) R = 0, \qquad \lim_{x \to \pm\infty} R(x) = 1.$$

While **orbital stability** of the $\phi^4$ kink in the affine energy space $(H, 0) + (H^1(\mathbb{R}) \times L^2(\mathbb{R}))$ has been known since Henry, Perez, and Wreszinski (1982), and **asymptotic stability** is proved for **odd** perturbations (Kowalczyk, Martel, and Muñoz 2017)—where parity eliminates both the even translational/boost modes and the even threshold resonance $R(x)$—unrestricted global asymptotic stability remains open.

**Question:** Does there exist $\delta_0 > 0$ such that for **every** (unrestricted, not necessarily odd) initial perturbation $(u_0, u_1) \in H^1(\mathbb{R}) \times L^2(\mathbb{R})$ with $\|u_0\|_{H^1(\mathbb{R})} + \|u_1\|_{L^2(\mathbb{R})} < \delta_0$, the unique global finite-energy solution $\phi(t, x)$ of $\partial_t^2 \phi - \partial_x^2 \phi + \phi^3 - \phi = 0$ with $(\phi(0), \partial_t \phi(0)) = (H + u_0, u_1)$ converges locally in the energy norm to a modulated kink as $t \to \pm\infty$? Specifically, do there exist asymptotic velocities $c_\pm \in (-1, 1)$ and a $C^1$ center trajectory $y(t)$ with $\lim_{t \to \pm\infty} \dot{y}(t) = c_\pm$ such that for every fixed radius $R_0 > 0$,
$$\lim_{t \to \pm\infty} \left( \left\|\phi(t, \cdot + y(t)) - H_{c_\pm}\right\|_{H^1(-R_0, R_0)} + \left\|\partial_t \phi(t, \cdot + y(t)) + c_\pm H_{c_\pm}'\right\|_{L^2(-R_0, R_0)} \right) = 0?$$
Or, conversely, does the nonlinear interaction between the even threshold resonance $R(x)$, kink translation/velocity modulation, and the odd internal mode $\psi_1(x)$ permit arbitrarily small non-odd perturbations that fail to converge locally to a boosted kink (for example, via a persistent wobbling/breathing structure or non-convergent velocity)?

The quantifier over the entire unweighted energy ball is essential. For example, a theorem restricted to $\|(1+x^2)(u_0,u_1)\|_{H^2\times H^1}<\delta$ would be partial progress, even if it treated both parities for all time.

### Best known result

Every individual ingredient of the $\phi^4$ kink problem—orbital stability, odd-perturbation radiative damping, moving kinks without internal modes, sine–Gordon threshold resonance without an internal mode, and moving kinks with an internal mode but without a threshold resonance—has now been proved through late 2026, yet combining all three obstructions for the exact $\phi^4$ kink remains open:

- **Orbital stability (Henry–Perez–Wreszinski 1982):** Proved global orbital stability of the $\phi^4$ kink in the energy space $H^1(\mathbb{R}) \times L^2(\mathbb{R})$ modulo spatial translation (`Commun. Math. Phys.` **85**(3), 351–361, 1982).
- **Full asymptotic stability for odd perturbations (Kowalczyk–Martel–Muñoz 2017):** Established local energy-space asymptotic stability of the static $\phi^4$ kink for all sufficiently small **odd** perturbations in $H^1(\mathbb{R}) \times L^2(\mathbb{R})$, combining localized virial identities with a nonlinear Fermi golden rule showing radiative decay of the internal shape mode (`J. Amer. Math. Soc.` **30**(3), 769–798, 2017; `arXiv:1506.07420`). Odd parity strictly excludes both the even translation/boost modes and the even threshold resonance $R(x)$.
- **Moving kinks without internal modes (Kowalczyk–Martel–Muñoz–Van Den Bosch 2021):** Established a general virial/Darboux criterion for asymptotic stability of moving kinks under arbitrary (non-symmetric) energy-space perturbations when $L$ has no internal mode and no threshold resonance (`Ann. PDE` **7**, 10, 2021; `arXiv:2008.01276`).
- **Delort and Masmoudi (2022), Theorem 2.1.1.** For smooth, spatially localized **odd** perturbations of size $\varepsilon$, the theorem controls dispersive decay and the internal mode on a time interval up to $\varepsilon^{-4+c}$ for each fixed $c>0$. It does not handle the unrestricted energy ball or establish its infinite-time limit.
- **Full asymptotic stability of the integrable sine–Gordon kink (Chen–Lührmann 2024):** Proved full non-symmetric asymptotic stability of the $(1+1)$-dimensional sine–Gordon kink in weighted Sobolev norms (`arXiv:2411.07004`). The sine–Gordon kink has an odd threshold resonance but **no** internal discrete mode and satisfies a quadratic null condition.
- **Moving kinks with one internal mode and no threshold resonance (Chen–Li–Yang, Nov 2026):** Proved unrestricted energy-space asymptotic stability of moving kinks with one internal mode and **no threshold resonance** using a velocity normal form, matrix Darboux transformations, two-scale virial estimates, and a localized Fermi golden rule (`arXiv:2611.13279v1`, Nov 9, 2026). As the authors explicitly detail in Section 1.4, applying their theorem to $\phi^4$-type models requires perturbing the double-well potential by $\eta > 0$ (Eq. (1.19)) specifically to **remove the even threshold resonance** $R(x)$; the unperturbed exact $\phi^4$ kink ($\eta = 0$) remains open. (In contrast, for the planar $\phi^4$ kink in **two** spatial dimensions, higher-dimensional dispersion recently enabled Chen and Yang (`arXiv:2612.23425v1`, Dec 14, 2026) to prove asymptotic stability.)

### How an answer can be checked

- **Yes.** Prove the displayed assertion with one positive smallness threshold for all data in the stated unweighted space, a single admissible center per solution, both asymptotic velocities and the local energy limit for every fixed radius in both time directions.
- **No.** Prove its logical negation. For every positive smallness threshold there must be admissible data below it for which no choice of center and limiting velocities meets all the displayed requirements. Failure in one time direction suffices. Failure of a particular modulation prescription alone does not suffice.
- **Quantitative baseline checks:** The accompanying `verify.py` verifies the exact kink ODE, Bogomol'nyi mass $2\sqrt{2}/3$, Lorentz-boosted energy/momentum relations, the exact Pöschl–Teller spectral triple ($\lambda_0 = 0$, $\lambda_1 = 3/2$, threshold resonance $R(x)$ at $\lambda = 2$), the non-zero second-harmonic Fermi golden rule coupling at $k_0 = 2$, the Chen–Li–Yang $\eta$-perturbation bifurcation negative control ($\eta > 0$ removes the resonance while $\eta < 0$ creates a third bound state), and symplectic PDE conservation for odd versus unrestricted perturbations.

### Sources

- D. B. Henry, J. F. Perez, and W. F. Wreszinski, *Stability theory for solitary-wave solutions of scalar field equations*, Commun. Math. Phys. **85**(3), 351–361 (1982), https://doi.org/10.1007/BF01208719.
- M. Kowalczyk, Y. Martel, and C. Muñoz, *Kink dynamics in the $\phi^4$ model: Asymptotic stability for odd perturbations in the energy space*, J. Amer. Math. Soc. **30**(3), 769–798 (2017; published online 2016), https://doi.org/10.1090/jams/870, https://arxiv.org/abs/1506.07420.
- M. Kowalczyk, Y. Martel, C. Muñoz, and H. Van Den Bosch, *A sufficient condition for asymptotic stability of kinks in general $(1+1)$-scalar field models*, Ann. PDE **7**, 10 (2021), https://doi.org/10.1007/s40818-021-00098-y, https://arxiv.org/abs/2008.01276.
- J.-M. Delort and N. Masmoudi, *Long-Time Dispersive Estimates for Perturbations of a Kink Solution of One-Dimensional Cubic Wave Equations*, Memoirs of the European Mathematical Society **1**, EMS Press (2022), https://doi.org/10.4171/MEMS/1.
- G. Chen and J. Lührmann, *Asymptotic stability of the sine-Gordon kink*, arXiv:2411.07004 (2024), https://doi.org/10.48550/arXiv.2411.07004, https://arxiv.org/abs/2411.07004.
- G. Chen, Y. Li, and Z. Yang, *Asymptotic Stability of Moving Kinks with an Internal Mode*, arXiv:2611.13279 (Nov 2026), https://doi.org/10.48550/arXiv.2611.13279, https://arxiv.org/abs/2611.13279.
- G. Chen and Z. Yang, *Asymptotic stability of the planar kink for the two-dimensional $\phi^4$ equation*, arXiv:2612.23425 (Dec 2026), https://arxiv.org/abs/2612.23425.
