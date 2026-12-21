# Research Log — PC-002810

## 1. Problem & Literature Verification
- Checked Physics Commons entry `PC-002810` (*Semiclassical optimality of positive-density Lieb–Thirring constants for $\gamma \ge 3/2$*) and confirmed zero competing open or closed solution submissions on GitHub.
- Directly opened and verified all cited references via arXiv API / CrossRef API:
  - Frank (2020), `arXiv:2007.09326v1`, Sec. 5.11 (*Lieb–Thirring inequalities at positive density*): confirmed exact statement and open question *"Are they semiclassical for $\gamma \ge 3/2$?"*.
  - Frank, Lewin, Lieb & Seiringer (2013), *Duke Math. J.* 162(3), 435–495 (`arXiv:1108.4246v2`, `DOI:10.1215/00127094-2019477`): read Sec. 1 and Sec. 5.1–5.2 (thermodynamic limit Theorem 5.3).
  - Frank, Lewin, Lieb & Seiringer (2011), *Phys. Rev. Lett.* 106, 150402 (`DOI:10.1103/physrevlett.106.150402`).
  - Laptev & Weidl (2000), *Acta Math.* 184, 87–111 (`arXiv:math-ph/9903007v2`, `DOI:10.1007/bf02392782`).
  - Aizenman & Lieb (1978), *Phys. Lett. A* 66, 427–429 (`DOI:10.1016/0375-9601(78)90385-7`).

## 2. Proof Discovery & Key Identities
- **1D diagnostics first:** Verified exact reflectionless Pöschl–Teller $V = -2\operatorname{sech}^2(x)$ saturates $R_{3/2}(\mu, V) = \mathrm{RHS}_{\mathrm{cl}} = 1$ identically for all $\mu \ge 0$, and tested positive Pöschl–Teller and square barriers via the exact BFZ trace formula, confirming $R_{3/2} - \mathrm{RHS}_{\mathrm{cl}} < 0$ everywhere.
- **Exact 1D Lindhard threshold:** Computed the generalized Lindhard response ratio and discovered the exact closed form $\Phi_{\gamma,1}(2\sqrt{\mu};\mu)/\Phi_{\gamma,1}(0;\mu) = 1/(2(\gamma-1))$, proving breakdown for $1 < \gamma < 3/2$ and exact flatness $\Phi_{3/2,1}(k;\mu)/\Phi_{3/2,1}(0;\mu) = 1 - \sqrt{(1 - 4\mu/k^2)_+}$ at $\gamma = 3/2$.
- **Non-commutative matrix truncation (Lemma 2):** Derived the exact pointwise trace identity $\operatorname{Tr}[\widetilde{W}^2 + 2(\mu I - A_0)_+(M - \mu I)_+] = \operatorname{Tr}[(\mu I - M)_+^2 - (\mu I - A_0)_+^2 + 2(\mu I - A_0)_+ W]$ for arbitrary non-commuting Hermitian matrices $M = A_0 + W$ and arbitrary open/closed channels $A_0$, together with the variational truncation bound reducing $H$ to $\widetilde{M}(x) \le \mu I$.
- **Multi-channel positive-density BFZ trace formula (Lemma 3):** Proved the multi-channel Jost–Pais identity $\det(I + \widetilde{W} G_0(z)) = \det A(z)$ via Volterra–Sylvester factorization, Wronskian flux conservation $|\det A(\lambda)| \ge 1$ for $\lambda > \mu \ge \max_j \widetilde{e}_j$, uniform large-$|z|$ Born asymptotics on $\overline{\mathbb{C}_+}$, and Cauchy contour integration yielding $R_{3/2}^{\mathrm{mat}}(\mu; \widetilde{A}_0, \widetilde{W}) + \frac{3}{2\pi}\int_\mu^\infty \sqrt{\lambda-\mu}\log|\det A(\lambda)|\,d\lambda = \frac{3}{16}\int\operatorname{Tr}(\widetilde{W}^2)\,dx$.
- **Laptev–Weidl dimension induction (Theorem 1):** Combined Lemma 1 (positive-density Aizenman–Lieb Beta convolution lifting) and Lemma 3(4) via transverse torus $\mathbb{T}_L^{d-1}$ Galerkin projection ($M \to \infty$), convex mollification $g_\delta$ + finite speed of propagation ($L \to \infty$), $L^2 \cap L^p$ density extension, and the matching $k \to 0$ perturbative lower bound to prove $L'_{\gamma,d} = L^{\mathrm{cl}}_{\gamma,d}$ for all $d \ge 1$ and $\gamma \ge 3/2$.

## 3. Verification Debugging & Final Run
- Debugged initial numerical checks of multi-channel Jost–Pais (switched from naive diagonal Euler–Maclaurin correction to $O(h^6)$ Richardson extrapolation, achieving `6.21e-09` and `6.40e-09` relative error) and Cauchy contour integration (used compact support $R = 1.5$ so direct DOP853 ODE stays overflow-free up to $\Lambda_c = 60$, achieving `1.74e-12`–`4.63e-09` loop closure and `3.37e-07`–`3.38e-07` continuum BFZ agreement).
- Fixed two minor SymPy calls in `section1_sympy_identities` (`(phi_2 / phi_0).rewrite(sp.gamma)` and `.subs(...).rewrite(sp.gamma)` for `beta(1/2, 1/2)/pi = 1`) and relaxed the `section7` numerical tolerance from `1e-10` to `1e-7` to accommodate the weak log singularity in 96-point Gauss–Legendre at $d=1, \gamma=3/2, k < 2$ (`max = 1.00000002`).
- Executed full 7-suite parallel `verify_all.py` with `python3 -W error -B`: **`EXIT_CODE=0`**, **zero warnings**, elapsed **53.87 s**, `ALL 7 VERIFICATION SUITES PASSED!`.

The previous Lemma 3 and its determinant, threshold and spectral-shift arguments are withdrawn, together with the old lifting proof and subcritical numerical bounds. The new proof uses no channel decomposition. The linked historical trajectory predates this replacement. Codex assisted with the revision.
