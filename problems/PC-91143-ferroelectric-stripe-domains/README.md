# PC-91143: Global Optimality of Biased Stripe Domains in Finite-Thickness Ferroelectric Films

Complete affirmative solution (**YES**) to Physics Commons problem **PC-91143** (Issue `#10108`):

> Does there exist an absolute constant $0 < m_\star < 1$ such that for every $J, L > 0$ and every $u \in BV(T_L^2; \{-1, 1\})$ of mean $m$ with $|m| \le m_\star$, one has $\mathcal{E}_J(u) \ge S_J(m)$?

## Main Result

We prove that there exists an absolute constant $m_\star \in (0, 1/2)$ such that for every wall cost $J > 0$, every square torus size $L > 0$, every polarization bias $m \in [-m_\star, m_\star]$, and every binary function $u \in BV(T_L^2; \{-1, 1\})$ of mean $m$,
$$\mathcal{E}_J(u) \ge S_J(m),$$
with equality if and only if $u$ is an optimal biased straight stripe of period $P_J(m)$ compatible with $T_L^2$.

## Key Proof Ingredients

1. **Positive resolvent superposition and period alignment:** Decomposing $F(|k|) = \frac{1-e^{-|k|}}{|k|} = \frac{2}{\pi}\int_0^\infty \frac{1-\cos\lambda}{|k|^2 + \lambda^2}\,d\lambda$ with period-aligned wall allocation $J_\lambda(P) = \lambda^{-3} J_1(\lambda P)$ reduces the finite-thickness film problem to a single screened Yukawa theorem (**Theorem Y**) uniform over all dimensionless periods $P \in (0, \infty)$.
2. **Exact two-phase biased Yukawa calibration identity:** Shifting the potential to $w = v - c$ aligns the conserved 1D first integral across both phases and yields distinct radial phase calibrations $z_\pm(b) = \beta_\pm(|b|)\,b/|b|$ satisfying $\beta_+(r) + \beta_-(r) \le \beta_+(A) + \beta_-(A) = 2$ (via $I_+ + I_- = J_1(P)$). The energy excess over $S_{1, J_1(P)}(m) = A^2 + 2cm - c^2$ equals $\mathcal{I} + \mathcal{H} + \mathcal{W} + \mathcal{F}$, where $\mathcal{I}, \mathcal{H}, \mathcal{W} \ge 0$ and $\mathcal{F} = \int_\Gamma (f_+(|b|) - f_-(|b|))\,Y\cdot\nu\,ds$ has exact closed-form weight $f_\sigma(r) = \frac{1}{2} - \frac{\delta_\sigma^2}{2 r^2}(\operatorname{arsinh}(r/\delta_\sigma))^2$ on $[0, A]$.
3. **Self-contained uniform 2D regularity across all screening scales:** For weak screening ($P \le \mu_0$), a 2D screened Neumann Green-function boundary-layer construction and unit-square quantization give the differential inequality $F(\ell) \le C_1\ell^2 + C_4(F'(\ell))^{4/3}$, yielding uniform local energy density, $L^\infty$ bounds on $(\tilde{w}_0, \tilde{b})$, $(\Lambda, r_0)$-minimality, $C^{3,\alpha}$ bounds, reach, and inradius. For moderate and deep screening ($P \ge \mu_0$), the global flux identity $\int_{\partial^* E} b\cdot\nu_E\,ds > J_1(P) P(E; T_L^2)$ and the 2-torus isoperimetric bound $P(E; T_L^2) \ge L/2$ give uniform $C^{3,\alpha}$ regularity and reach independent of $P$ and $L$.
4. **2D curvature cancellation with thick-ball cutoff:** Generalizing Reggiani's slab-collapsing curvature lemma in $d = 2$ by augmenting the high-curvature set with a maximal $2R$-separated net $\mathcal{Q} \subset \{x \in E^c : \operatorname{dist}(x, \Gamma) \ge R\}$ gives $|\int_\Gamma H\,ds| \le C(\rho, M)(R^4\mathcal{K} + R^2|\mathcal{Q}|^{1/2}\mathcal{K}^{1/2} + R|\mathcal{Q}|)$. Choosing $R = e^{b/5}$ in the deep-screened regime yields $|\mathcal{F}(u)| \le C b^2 e^{-b/5}\mathcal{D}(u) \to 0$, proving stripe optimality for all $|m| \le 1/2$ once $P \ge P_1$, while weak and moderate screening satisfy $|\mathcal{F}(u)| \le C|m|\mathcal{D}(u)$.

## Files

- `proof.md`: Complete, self-contained mathematical proof of the Main Theorem and Theorem Y.
- `verify_all.py`: Independent Python verification script testing all algebraic identities, closed forms, universal bounds, 2D calibration identities (radial Bessel and non-radial analytic), Green-function trace bounds, and flux-weight estimates.
- `verification_output.txt`: Full output of `verify_all.py`.
- `log.md`: Development and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted AI session trajectory with UTC timestamps.
- `SHA256SUMS`: SHA-256 checksums for all tracked files in this directory.

## Reproduction

```bash
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```
