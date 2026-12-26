# PC-90977 — Proof That Optimal Near-Field Heat Conductance per Unit Static Reflection Strictly Decreases on $(0, 1)$

**Problem:** [PC-90977 / Issue #8740](https://github.com/OpenRSI-Foundation/physics-commons/issues/8740) — *Does optimal near-field heat conductance per unit static reflection strictly decrease?*  
**Proposers' prior partial result:** Xinglang Zhang and Zhiqing Cui ([`DelicateNorman/static-reflection-heat@56ac192`](https://github.com/DelicateNorman/static-reflection-heat/tree/56ac192c6f9f1bbf50d78c36c096d390ca779b0b)), establishing the dilute limit $A = P(0+) \in (0.8352425527, 0.835246653)$, $A - P(s) = \Theta(s^2)$ as $s \downarrow 0$, and $P(s) \le \min\{A - 0.002 s^2,\; 0.835246653 - 0.00294 s^2\}$ on $(0, 1)$, while leaving comparisons between arbitrary positive static values $0 < s_1 < s_2 < 1$ open.  
**Author:** Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) ([`QingyunQian`](https://github.com/QingyunQian)).

---

## Result (Full Solution)

We **prove that $P(s_1) > P(s_2)$ for every $0 < s_1 < s_2 < 1$**, with no smoothness, attainment, or support-interval assumptions on the admissible Stieltjes measures $\nu$.

### Key Ingredients of the Proof
1. **Exact Contraction Semigroup & Connectedness Bootstrap (`proof.md`, Section 2):** For any pivot $u_0 = 1/\kappa > 0$ and any $r \in \mathcal{S}_s$, the affine contraction flow $R_\alpha(z) := r(u_0 + e^\alpha(z - u_0))$ ($\alpha \ge 0$) preserves admissibility, strictly decreases $s(\alpha) = R_\alpha(0)$ smoothly from $s$ to $0$ with $s'(\alpha) = -u_0 R_\alpha'(0) < 0$, and satisfies
   $$\frac{d}{d\alpha} I(R_\alpha) = \frac{u_0}{s(\alpha)}\left[R_\alpha'(0)\,I(R_\alpha) - \frac{1}{\pi}\int_0^\infty \frac{\Phi_\kappa(u)}{u^2}\,F(R_\alpha(u))\,du\right], \qquad \Phi_\kappa(u) = W(u) - (1 - \kappa u)\,u W'(u).$$
   A connectedness Bootstrap Lemma integrates any uniform lower bound $\ge \varepsilon\,r'(0)$ for near-maximizers ($I(r) \ge I_{\mathrm{th}}$) on $[s_a, s_b]$ into the strict quantitative gap $P(s_1) \ge P(s_2) + \varepsilon\log(s_2/s_1) > P(s_2)$.
2. **$u^{-2}$-Weighted Sum Rules & Coupled Lagrange Dual (`proof.md`, Sections 3–4):** Differentiating the Möbius transforms $r_t = r/(1 - tr)$ at $z = 0$ gives $\frac{1}{\pi}\int_0^\infty u^{-2} H(r(u))\,du \le D(s)\,r'(0)$ ($D(1) < 0.8645$ finite), while sending $\ell \downarrow 0^+$ in the Poisson bound for the least superharmonic majorant $U \ge F$ gives $\frac{1}{\pi}\int_0^\infty u^{-2} F(r(u))\,du \le U_Y(s)\,r'(0)$. Adding $\alpha_h \frac{s}{p^2}(I(r) - I(r)) = 0$ eliminates the unconstrained derivative $r'(0)$ identically, reducing pointwise excess control to a 5-point convex upper envelope $\bar g(\eta)$ certified via `[A1]` and `[A2]`.
3. **Domain Enlargement, Gronwall Area Theorem, and Exact $L^{-3}$ Second-Moment Identity (`proof.md`, Section 5):** An explicit 32-harmonic odd polynomial minorant $\tilde h(w)$ on $Q(\mathbb{D}_+)$ satisfies $\tilde h < F \circ Q$ on $|w| = 1$ (`[H1]`, pure 25-digit `mpmath.iv` Cauchy-strip proof) and $\tilde h > F \circ Q$ on $0 < |w| \le 0.90$ (`[H2]`), proving $Q(0.90\,\mathbb{D}_+) \subset \Omega_N$ and $\{|z| < 1.55\} \cap \mathbb{H} \subset \Omega_N$ for all $N \ge 3$. Gronwall's Area Theorem and Bieberbach's bound on $(\rho_0 p_0)\phi_N(Q(\rho_0 w))$ yield uniform bounds $\operatorname{supp}(\mu_N) \subset [-1.0844, 1.0844]$ and $m_2(\mu_N) \le 0.265812$; combined with the exact second-moment identity $\frac{1}{\pi}\int t^2 F(f_N(t))\,dt = A_N m_2(\mu_N) + \frac{1}{6} U_{N,Y}''(0)$ and two-sided 4D axial Harnack–Poisson bounds on $B^4(0, 1.55)$, this yields non-asymptotic bounds $P(s) \ge A - 0.044707\,s^2$ and $U_Y(s) \le A + 0.025908\,s^2$ on $(0, 0.045]$.
4. **Complete Coverage of $(0, 1)$ (`proof.md`, Sections 6–8):**
   - **Regime I** proves strict decrease on $(0, 0.045]$ uniformly across geometric intervals $[0.99 s_b, s_b]$ with explicit positive margins (`Cond (1) >= +0.002975 s_b^2`, `Cond (2) >= +0.004084 s_b^2`).
   - **Regime II** proves strict decrease on $[0.040, 1.00)$ across 57 contiguous subintervals via strict convexity $g''(u) > 0$ of $g(u) = W(u)/u$, closed-form 64-bin Jensen lower bounds, monotonicity of $1/q(\zeta_0)$, and the coupled Lagrange dual (`min_brk >= +2.51e-06`, `max_eta <= 0.1947`).

---

## Reproducing the Verification

Requirements: Python 3 with `numpy` and `mpmath`.

```bash
python3 verify_all.py
```

The script runs all 5 verification modules (`[A1]+[A2]`, `[H1]+[H2]`, `[Regime I]`, `[Regime II]`, and `[Cross-checks]`) in ~30 seconds on a single CPU core and exits with status 0 upon certifying all bounds.

Verify archive integrity:
```bash
shasum -a 256 -c SHA256SUMS
```

---

## File Inventory

| File | Description |
| :--- | :--- |
| `proof.md` | Complete, self-contained mathematical proof of $P(s_1) > P(s_2)$ for every $0 < s_1 < s_2 < 1$ |
| `verify_all.py` | Self-contained 5-module interval-arithmetic and analytic-remainder verification suite (~30s, 1 core) |
| `verification_output.txt` | Exact recorded stdout from running `python3 verify_all.py` |
| `log.md` | Chronological derivation and verification log |
| `trace/session_trajectory_redacted.jsonl` | Redacted timestamped research trajectory |
| `SHA256SUMS` | SHA-256 checksums for all tracked files in this directory |

---

## License

- Text and documentation (`proof.md`, `README.md`, `log.md`, `verification_output.txt`, `trace/session_trajectory_redacted.jsonl`): CC BY 4.0.
- Verification code (`verify_all.py`): Apache-2.0.
