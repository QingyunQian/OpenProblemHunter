# Subtracting Crossed-Channel Contour Contributions in the AdS Partial-Wave Limit (PC-003378)

## 1. Executive Summary and Main Theorems

Let $\mathcal{G}_{\mathrm{conn}}(z,\bar z)$ be the connected boundary four-point function of identical massive scalar operators $\phi$ of scaling dimension $\Delta_\phi = m R$ in a gapped, non-gravitational quantum field theory on Euclidean/Lorentzian $\mathrm{AdS}_{d+1}$ of radius $R$ and boundary dimension $d \ge 2$. In the partial-wave conjecture of van Rees and Zhao (`arXiv:2312.02273`), the conformal partial-wave density $c_{\mathrm{conn}}(\Delta, \ell)$ evaluated at
$$\Delta(s) = \frac{d}{2} + R\sqrt{s} = \frac{d}{2} + i R x \qquad \big(\operatorname{Re}\sqrt{s} \ge 0,\; x = -i\sqrt{s}\big)$$
and normalized by the spin-zero contact diagram density $c_c(\Delta, 0)$ is expected to satisfy
$$\lim_{R \to \infty} \frac{c_{\mathrm{conn}}\!\left(\frac{d}{2} + R\sqrt{s},\, \ell\right)}{c_c\!\left(\frac{d}{2} + R\sqrt{s},\, 0\right)} = n_\ell^{(d)} f_\ell(s)$$
in the complex $s$-plane, where $f_\ell(s)$ is the flat-space partial wave of spin $\ell \in 2\mathbb{Z}_{\ge 0}$. Whenever $f_\ell(s)$ possesses a left-hand cut $s \in (-\infty, 4m^2 - t_0]$ induced by crossed-channel ($t$- and $u$-channel) exchange starting at mass-squared threshold $t_0 > 0$, the inversion contour wraps around the crossed-channel cut and generates an exponentially growing contribution $\sim e^{+R \Delta_E(s)}$ ($\Delta_E(s) > 0$) inside a bad region $\mathcal{B} \subset \mathbb{C}_s$ enveloping the entire left-hand cut, destroying the flat-space limit there.

We solve **PC-003378** completely and constructively for all boundary dimensions $d \ge 2$ (both even and odd) by proving three main theorems:

1. **Theorem 1 (Shadow-Symmetry Obstruction — Why Naive Polyakov–Regge Subtraction Fails).** *No subtraction $\Delta c_{\mathrm{sub}}(\Delta, \ell)$ that preserves the Euclidean shadow symmetry $c(d - \Delta, \ell) = \mathcal{S}_\ell(\Delta)\, c(\Delta, \ell)$ of the partial-wave density — and in particular no linear combination of finite-$R$ crossed-channel Polyakov–Regge blocks or Witten exchange diagrams — can yield a finite $R \to \infty$ limit equal to the analytic continuation of $n_\ell^{(d)} f_\ell(s)$ on both sides of a non-trivial left-hand cut $s \le 4m^2 - t_0$.* Breaking $\Delta \leftrightarrow d - \Delta$ shadow symmetry while preserving real-analyticity $F_R(\Delta^*) = \overline{F_R(\Delta)}$ is mathematically necessary.
2. **Theorem 2 (Exact Finite-$R$ Boundary-Data Subtraction — Form I, All $d \ge 2$).** *Let $\{(\hat\Delta_k, \hat\ell_k, a_k^2)\}$ denote the finite-$R$ crossed-channel ($t$-channel) primary OPE data of $\mathcal{G}_{\mathrm{conn}}$, with twist $\hat\tau_k = \hat\Delta_k - \hat\ell_k$, half-twist phase $\alpha_k = \pi(\frac{\hat\tau_k}{2} - \Delta_\phi)$, and dimension-shifted phase*
   $$\alpha_k^{(d)} \equiv \alpha_k + \frac{d - 2}{2}\pi = \pi\!\left(\frac{\hat\tau_k + d - 2}{2} - \Delta_\phi\right).$$
   *Define the finite-$R$ boundary subtraction (using zero flat-space input):*
   $$\Delta c_{\mathrm{sub}}^{\mathrm{I}}(\Delta, \ell) \equiv -\sum_k \Lambda_{k, d}^{\mathrm{I}}(\Delta, \ell)\,\mathcal{I}_{\mathrm{dir}}^{(k)}(\Delta, \ell),$$
   *where $\mathcal{I}_{\mathrm{dir}}^{(k)}(\Delta, \ell)$ is the Lorentzian inversion integral of the $k$-th crossed-channel block with the inverted conformal block $G_{\Delta+1-d, \ell+d-1}(z,\bar z)$ replaced by the **direct-channel conformal block** $G_{\ell, \Delta}(z,\bar z)$:*
   $$\mathcal{I}_{\mathrm{dir}}^{(k)}(\Delta, \ell) \equiv \kappa_{\Delta+\ell}\int_0^1 \frac{dz}{z^2}\int_0^1 \frac{d\bar z}{\bar z^2}\left|\frac{z-\bar z}{z\bar z}\right|^{d-2} G_{\ell, \Delta}(z,\bar z)\,\mathrm{dDisc}_t\!\left[\left(\frac{z\bar z}{(1-z)(1-\bar z)}\right)^{\Delta_\phi} a_k^2\, G_{\hat\ell_k, \hat\Delta_k}(1-z, 1-\bar z)\right]$$
   *(in Caron-Huot block normalization, or with an overall factor $N_G(\ell, d)$ in `arXiv:2312.02273` normalization), and the universal meromorphic coefficient is*
   $$\Lambda_{k, d}^{\mathrm{I}}(\Delta, \ell) \equiv r_{\Delta+1-d, \ell+d-1}^{-1}\,\frac{\sin\!\big(\pi\beta_+ - \alpha_k^{(d)}\big)}{\sin\!\big(\pi\beta_+ + \alpha_k^{(d)}\big)}, \qquad \beta_+ \equiv \frac{\Delta - \ell - d + 2}{2},$$
   *with $r_{\Delta+1-d, \ell+d-1}$ Caron-Huot's exact spurious-pole residue ratio (`arXiv:1703.00278`, eq. (A.11)):*
   $$r_{\Delta+1-d, \ell+d-1}^{-1} = \frac{\Gamma\!\left(\ell+\frac{d-2}{2}\right)\Gamma\!\left(\ell+\frac{d}{2}\right)}{\Gamma(\ell+d-2)\Gamma(\ell+1)}\,\frac{\Gamma(\Delta+2-d)\Gamma(\Delta-1)}{\Gamma\!\left(\Delta-\frac{d}{2}\right)\Gamma\!\left(\Delta-\frac{d-2}{2}\right)}\,\pi\tan(\pi\beta_+)\,\kappa_{2\beta_+}.$$
   *Then $c_{\mathrm{conn}}^{\mathrm{sub,I}}(\Delta, \ell) \equiv c_{\mathrm{conn}}(\Delta, \ell) - \Delta c_{\mathrm{sub}}^{\mathrm{I}}(\Delta, \ell)$ satisfies:*
   - *(i) **Exact finite-$R$ spurious-pole cancellation** in every dimension $d \ge 2$ at $\beta_+ = n + \frac12$ ($n \in \mathbb{Z}_{\ge 1}$), and **exact finite-$R$ cancellation of the entire $T_1$ wrapped-contour term** in all even $d = 2, 4, 6, \dots$;*
   - *(ii) **Exponential vanishing in the safe region** ($\Delta_E(s) < 0$), leaving the unsubtracted limit untouched outside $\mathcal{B}$;*
   - *(iii) **Exact analytic continuation on both sides of every left-hand cut**: for every fixed $s \in \mathbb{C} \setminus ((-\infty, 4m^2 - t_0] \cup [4m^2, \infty))$ — including arbitrarily close to both lips $s = s_0 \pm i\epsilon$ ($\epsilon > 0$) of both negative and positive left-hand cuts —*
     $$\lim_{R \to \infty} \frac{c_{\mathrm{conn}}^{\mathrm{sub,I}}\!\left(\frac{d}{2} + R\sqrt{s},\, \ell\right)}{c_c\!\left(\frac{d}{2} + R\sqrt{s},\, 0\right)} = n_\ell^{(d)} f_\ell(s).$$
   - *(iv) **Real-analyticity preserved**: $F_R^{\mathrm{sub,I}}(\Delta^*) = \overline{F_R^{\mathrm{sub,I}}(\Delta)}$, so the upper and lower lips $s_0 \pm i\epsilon$ are automatically complex conjugates and reproduce the exact flat-space discontinuity $\operatorname{Disc}_s f_\ell(s_0) = 2i \operatorname{Im} f_\ell(s_0 + i0)$.*
3. **Theorem 3 (Universal Operator-Independent Monodromy Form — Form III).** *Replacing $\tan(\pi\beta_+)\frac{\sin(\pi\beta_+ - \alpha_k^{(d)})}{\sin(\pi\beta_+ + \alpha_k^{(d)})}$ by $\tan(\pi\beta_+)\cos(2\alpha_k^{(d)}) - \sin(2\alpha_k^{(d)})$ eliminates all $\alpha_k$-dependent denominators and yields a correlator-level subtraction written directly in terms of the boundary $\bar z = 1$ monodromy operators $\mathcal{C}_t[\mathcal{G}_{\mathrm{conn}}]$ and $\mathcal{S}_t[\mathcal{G}_{\mathrm{conn}}]$:*
   $$\Delta c_{\mathrm{sub}}^{\mathrm{III}}(\Delta, \ell) = -(-1)^{d-2}\tilde{r}_d(\Delta,\ell)\,\kappa_{\Delta+\ell}\int_{(0,1)^2}\frac{dz\,d\bar z}{z^2\bar z^2}\left|\frac{z-\bar z}{z\bar z}\right|^{d-2} G_{\ell,\Delta}(z,\bar z)\Big[\tan(\pi\beta_+)\,\mathcal{C}_t[\mathcal{G}_{\mathrm{conn}}] - \mathcal{S}_t[\mathcal{G}_{\mathrm{conn}}]\Big],$$
   *where $\tilde{r}_d(\Delta, \ell) \equiv r_{\Delta+1-d, \ell+d-1}^{-1}/\tan(\pi\beta_+)$. The difference between Form I and Form III is suppressed by $O(e^{-2\pi|\operatorname{Im}\beta_+|})$. Using the exact quadratic saddle-point equation of the crossing integral, we prove that for **every** massive crossed-channel state $\mu_k > 0$ (both heavy/multi-particle states $\mu_k \ge 2m$ and light bound states $0 < \mu_k < 2m$), the wrapped-contour exponent obeys the strict global inequality $\Delta_E(s; \mu_k) < \pi|\operatorname{Im}\sqrt{s}| = 2\pi|\operatorname{Im}\beta_+|/R$ throughout the left-hand-cut bad region off the positive real axis — with exact positive-LHC threshold slope $\partial_{\operatorname{Im}\sqrt{s}}\Delta_E(s_0 + i0^+; \mu_k) = 2\arccos(\mu_k/\sqrt{4m^2 - s_0}) < \pi$ and exact large-$y$ negative-LHC asymptotics $\Delta_E(-y^2; \mu_k) = \pi y - 2\mu_k\log y + O(1) < \pi y$. Consequently, Form III converges unconditionally on both sides of every left-hand cut (and strictly on the exact negative-LHC cut lips $s = -y^2 \pm i0$) without requiring any OPE decomposition of the heavy continuum. Combining Form I on the finitely many light bound states ($\hat\tau_k < 2\Delta_\phi$, where exact finite-$R$ $T_1$-cancellation avoids slow exponential decay near the positive cut) with Form III on the infinite heavy/multi-particle continuum ($\hat\tau_k \ge 2\Delta_\phi$) gives a universally convergent, denominator-free finite-$R$ subtraction for arbitrary gapped, non-gravitational QFTs on $\mathrm{AdS}_{d+1}$.*

All nine verification suites in `verify_all.py` (exact algebraic/monodromy/shadow identities to $< 10^{-30}$, spurious-pole cancellation across $d = 2, 3, 4, 5, 6$, heavy/light/spinning $d=2$ exchanges, 1-loop $\mathrm{AdS}_3$ bubble with genuine two-particle cut $s \le 0$, $d=4$ exchange, odd-dimensional $d=3$ 4D Minkowski exchange, and global exponent inequalities) pass independently; full transcripts are recorded in `verification_output.txt`.

---

## 2. Setup, Conventions, and Origin of the Wrapped-Contour Divergence

We follow the exact conventions of van Rees and Zhao (`arXiv:2312.02273`, Sections 2–7 and Appendices B–C) and Caron-Huot (`arXiv:1703.00278`, Section 3 and Appendix A).

### 2.1 Conformal Partial-Wave Expansion and Lorentzian Inversion

For four identical scalar primaries $\phi$ of scaling dimension $\Delta_\phi = m R$ in a $d$-dimensional CFT ($d \ge 2$), the Euclidean four-point function $\mathcal{G}(z,\bar z) = 1 + \mathcal{G}_{\mathrm{conn}}(z,\bar z) + \mathcal{G}_{\mathrm{disc}}^{(t+u)}(z,\bar z)$ admits the principal-series expansion (`arXiv:2312.02273`, eq. (3.10)):
$$\mathcal{G}(z,\bar z) = 1 + \sum_{\ell \in 2\mathbb{Z}_{\ge 0}} \int_{\frac{d}{2} - i\infty}^{\frac{d}{2} + i\infty} \frac{d\Delta}{2\pi i}\, c(\Delta, \ell)\, G_{\Delta, \ell}(z,\bar z),$$
where $c(\Delta, \ell) = \rho(\Delta, \ell)\, K_{d-\Delta, \ell}$ is the OPE density, with shadow-symmetric spectral density $\rho(d-\Delta, \ell) = \rho(\Delta, \ell)$ and Euclidean shadow coefficient (`arXiv:2312.02273`, eq. (3.11)):
$$K_{\Delta, \ell} = \frac{\pi^{d/2}\,\Gamma\!\left(\Delta - \frac{d}{2}\right)\Gamma(\Delta + \ell - 1)\,\Gamma\!\left(\frac{d - \Delta + \ell}{2}\right)^2}{\Gamma(\Delta - 1)\,\Gamma(d - \Delta + \ell)\,\Gamma\!\left(\frac{\Delta + \ell}{2}\right)^2}.$$
Here we keep track explicitly of the relative conformal-block normalization between Caron-Huot (`arXiv:1703.00278`, eq. (A.7)–(A.8)) and van Rees–Zhao (`arXiv:2312.02273`, eq. (3.5)–(3.10)): in Caron-Huot's normalization,
$$G_{\ell, \Delta}^{\mathrm{CH}}(z,\bar z) \underset{0 < z \ll \bar z \ll 1}{\sim} z^{\frac{\Delta-\ell}{2}} \bar z^{\frac{\Delta+\ell}{2}} \quad \Longleftrightarrow \quad G_{\ell, \Delta}^{\mathrm{CH}}(z,\bar z) = N_G(\ell, d)\, (z\bar z)^{\Delta/2}\big(P_\ell^{(d)}(x) + O(z\bar z)\big),$$
where $x = \frac{1}{2}(\sqrt{z/\bar z} + \sqrt{\bar z/z})$, $P_\ell^{(d)}(1) = 1$, and
$$N_G(\ell, d) \equiv \frac{2^{3-d}\sqrt{\pi}\,\Gamma(\ell+d-2)}{\Gamma\!\left(\frac{d-1}{2}\right)\Gamma\!\left(\ell+\frac{d-2}{2}\right)}.$$
Note that $N_G(0, d) = 1$ for $d \in \{2, 3, 4\}$ (with $N_G(\ell, 2) = 2$ for $\ell > 0$ via the two symmetric terms, $N_G(\ell, 3) = \frac{\sqrt{\pi}\Gamma(\ell+1)}{\Gamma(\ell+1/2)}$, $N_G(\ell, 4) = \ell + 1$). Converting between the two block normalizations simply rescales $c^{\mathrm{vRZ}}(\Delta, \ell) = N_G(\ell, d)\, c^{\mathrm{CH}}(\Delta, \ell)$ while leaving the ratio of the subtracted term to the unsubtracted term invariant.

For identical external scalars, Caron-Huot's Lorentzian inversion formula (`arXiv:1703.00278`, eq. (3.1); `arXiv:2312.02273`, eq. (5.4)) gives $c_{\mathrm{conn}}(\Delta, \ell) = 2 c_{\mathrm{conn}}^t(\Delta, \ell)$ for all even spins $\ell > J_0$ (where $J_0$ is the Regge intercept; in a non-gravitational gapped QFT, $J_0 \le 1$, so this holds for all even $\ell \ge 2$, and for $\ell = 0$ up to a polynomial contact ambiguity discussed in Section 6.3):
$$c_{\mathrm{conn}}^{\mathrm{CH}}(\Delta, \ell) = \frac{\kappa_{\Delta+\ell}}{2} \int_0^1 \frac{dz}{z^2}\int_0^1 \frac{d\bar z}{\bar z^2}\left|\frac{z-\bar z}{z\bar z}\right|^{d-2} G_{\Delta+1-d,\, \ell+d-1}^{\mathrm{CH}}(z,\bar z)\,\mathrm{dDisc}_t[\mathcal{G}_{\mathrm{conn}}(z,\bar z)], \tag{2.1}$$
where $\kappa_{2\beta} \equiv \frac{\Gamma(\beta)^4}{2\pi^2\,\Gamma(2\beta)\Gamma(2\beta-1)}$ and $\mathrm{dDisc}_t[\mathcal{G}] = \mathcal{G} - \frac12(\mathcal{G}^\circlearrowleft + \mathcal{G}^\circlearrowright)$ is the double discontinuity around $\bar z = 1$ (holding $z$ fixed). In the $t$-channel OPE of the connected correlator,
$$\mathcal{G}_{\mathrm{conn}}(z,\bar z) = \sum_k a_k^2 \left(\frac{z\bar z}{(1-z)(1-\bar z)}\right)^{\Delta_\phi} G_{\hat\ell_k, \hat\Delta_k}(1-z, 1-\bar z),$$
each exchanged primary $\mathcal{O}_k$ of twist $\hat\tau_k = \hat\Delta_k - \hat\ell_k$ contributes
$$\mathrm{dDisc}_t[\mathcal{G}^{(k)}(z,\bar z)] = 2\sin^2(\alpha_k)\, a_k^2 \left(\frac{z\bar z}{(1-z)(1-\bar z)}\right)^{\Delta_\phi} G_{\hat\ell_k, \hat\Delta_k}(1-z, 1-\bar z), \qquad \alpha_k \equiv \pi\!\left(\frac{\hat\tau_k}{2} - \Delta_\phi\right). \tag{2.2}$$

The contact diagram spin-zero OPE density (`arXiv:2312.02273`, eq. (3.17)) is
$$c_c(\Delta, 0) = -\frac{\pi^{-\frac{3d}{2}}(d-2\Delta)^2 R^{3-d}\,\Gamma\!\left(\frac{\Delta}{2}\right)^4 \Gamma\!\left(\frac{d}{2}-\Delta\right)\Gamma\!\left(\Delta_\phi - \frac{\Delta}{2}\right)^2 \Gamma\!\left(-\frac{d}{2}+\frac{\Delta}{2}+\Delta_\phi\right)^2}{256\,\Gamma(\Delta)\,\Gamma\!\left(\frac{d}{2}-\Delta+1\right)\Gamma\!\left(-\frac{d}{2}+\Delta+1\right)\Gamma\!\left(-\frac{d}{2}+\Delta_\phi+1\right)^4}. \tag{2.3}$$

### 2.2 Origin of the Exponentially Growing Wrapped-Contour Contribution

At $\Delta = \frac{d}{2} + R\sqrt{s} = \frac{d}{2} + i R x$, the Lorentzian inversion integral (2.1) is dominated in the safe region of the complex $s$-plane by a saddle point $(z_*, \bar z_*)$ corresponding in conformal Mandelstam variables to $r_* = \frac{2m - \sqrt{s}}{2m + \sqrt{s}}$ and $t_* = \mu_k^2$ (for an isolated exchange of mass $\mu_k = \hat\Delta_k / R$), which reproduces the Froissart–Gribov integral (`arXiv:2312.02273`, Sections 5–7):
$$\frac{c_{\mathrm{conn}}\!\left(\frac{d}{2} + R\sqrt{s},\, \ell\right)}{c_c\!\left(\frac{d}{2} + R\sqrt{s},\, 0\right)} \xrightarrow{R \to \infty} n_\ell^{(d)} f_\ell(s), \qquad f_{\ell, \mu}^{t+u}(s) = \frac{4\mathcal{N}_d}{4m^2 - s}\!\left[\!\left(-1 + \frac{2\mu^2}{4m^2 - s}\right)^2 - 1\right]^{\frac{d-3}{2}} Q_\ell^{(d)}\!\left(-1 + \frac{2\mu^2}{4m^2 - s}\right).$$
However, as analyzed in `arXiv:2312.02273` Sections 6–7 and Appendix C, when $s$ crosses the Stokes line associated with the crossed-channel branch cut $s \le 4m^2 - \mu_k^2$, the steepest-descent deformation of the inversion contour must wrap around the branch point at $z = 1$ (or $\bar z = 1$), picking up a **second saddle point on sheet 2** of the inverted conformal block $G_{\Delta+1-d, \ell+d-1}(z,\bar z)$. Across the anti-Stokes boundary $\partial\mathcal{B}(\mu_k)$, this sheet-2 saddle dominates over the physical saddle by an exponentially growing factor $e^{+R\Delta_E(s; \mu_k)}$ ($\Delta_E > 0$). Inside $\mathcal{B}(\mu_k)$ — which strictly contains the entire left-hand cut $s \in (-\infty, 4m^2 - \mu_k^2]$ — the ratio $c_{\mathrm{conn}}/c_c$ oscillates and diverges exponentially, hiding both lips $f_\ell(s_0 \pm i0)$ of the cut.

---

## 3. Proof of Theorem 1: Shadow-Symmetry Obstruction

Before constructing the solution, we prove a sharp structural no-go theorem showing why any naive analogy to position-space Polyakov–Regge block subtraction must fail in partial-wave space.

**Theorem 1.** *Let $F_R(\Delta) = c^{\mathrm{sub}}(\Delta, \ell)/c_c(\Delta, 0)$ be any modified partial-wave density normalized by $c_c(\Delta, 0)$ that is:*
1. *Real-analytic: $F_R(\Delta^*) = \overline{F_R(\Delta)}$ for $\Delta$ away from its poles; and*
2. *Shadow-symmetric: $c^{\mathrm{sub}}(\Delta, \ell) = \rho^{\mathrm{sub}}(\Delta, \ell)\, K_{d-\Delta, \ell}$ with $\rho^{\mathrm{sub}}(d - \Delta, \ell) = \rho^{\mathrm{sub}}(\Delta, \ell)$.*

*Then on the principal series $\Delta = \frac{d}{2} + i R y$ ($y > 0$, corresponding to $s = -y^2 < 0$),*
$$\overline{F_R\!\left(\frac{d}{2} + i R y\right)} = R_\ell\!\left(\frac{d}{2} + i R y\right) F_R\!\left(\frac{d}{2} + i R y\right), \qquad R_\ell(\Delta) \equiv \frac{K_{\Delta, \ell}/K_{d-\Delta, \ell}}{K_{\Delta, 0}/K_{d-\Delta, 0}}. \tag{3.1}$$
*Moreover, $R_0(\Delta) \equiv 1$ identically, and for every fixed even $\ell \ge 2$ and fixed $y > 0$, $R_\ell(\frac{d}{2} + i R y) = 1 + O(R^{-3})$ as $R \to \infty$.*
- *(a) If $\lim_{R \to \infty} F_R(\frac{d}{2} + i R y)$ exists for $y > 0$, it must be **strictly real**, contradicting $\operatorname{Disc}_s f_\ell(-y^2) = 2i \operatorname{Im} f_\ell(-y^2 + i0) \neq 0$ along any non-trivial left-hand cut.*
- *(b) Even if one takes the limit only off the real axis ($\operatorname{Im} s \neq 0$, $\operatorname{Re}\Delta > d/2$), any shadow-symmetric subtraction that removes a crossed-channel Polyakov–Regge block $P_{\hat\Delta_k, \hat\ell_k}^{(t+u)}$ subtracts both the wrapped-contour term **and** the physical flat-space partial wave $f_{\ell, \mu_k}^{t+u}(s)$ itself (leaving $0$ for a tree-level exchange rather than $f_{\ell, \mu_k}^{t+u}(s)$).*

*Proof.* Since $c_c(\Delta, 0) = \rho_c(\Delta, 0)\, K_{d-\Delta, 0}$ with $\rho_c(d-\Delta, 0) = \rho_c(\Delta, 0)$, the shadow transformation $\Delta \mapsto d - \Delta$ acts on $F_R(\Delta) = \frac{\rho^{\mathrm{sub}}(\Delta, \ell) K_{d-\Delta, \ell}}{\rho_c(\Delta, 0) K_{d-\Delta, 0}}$ by
$$F_R(d - \Delta) = \frac{K_{\Delta, \ell}/K_{d-\Delta, \ell}}{K_{\Delta, 0}/K_{d-\Delta, 0}}\, F_R(\Delta) = R_\ell(\Delta)\, F_R(\Delta).$$
Substituting the explicit formula for $K_{\Delta, \ell}$ and using the Legendre duplication identity for Pochhammer symbols $(2a)_{2m} = 4^m (a)_m (a + \frac12)_m$ with $\ell = 2m \in 2\mathbb{Z}_{\ge 0}$ yields the exact rational expression
$$\frac{K_{\Delta, \ell}}{K_{\Delta, 0}} = \frac{(\Delta - 1)_\ell}{(d - \Delta)_\ell}\,\frac{\left(\frac{d - \Delta}{2}\right)_{\ell/2}^2}{\left(\frac{\Delta}{2}\right)_{\ell/2}^2} = \frac{\Delta - 1}{\Delta + \ell - 1}\prod_{j=0}^{\ell/2 - 1} \frac{(\Delta + 2j + 1)(d - \Delta + 2j)}{(\Delta + 2j)(d - \Delta + 2j + 1)}.$$
Setting $\Delta = \frac{d}{2} + u$ ($u = i R y$, so $d - \Delta = \frac{d}{2} - u$), each factor in $R_\ell(\frac{d}{2} + u) = \frac{K_{\frac{d}{2}+u, \ell}/K_{\frac{d}{2}+u, 0}}{K_{\frac{d}{2}-u, \ell}/K_{\frac{d}{2}-u, 0}}$ expands at large $|u|$ as
$$\frac{\frac{d}{2}-1+u}{\frac{d}{2}+\ell-1+u}\cdot\frac{\frac{d}{2}+\ell-1-u}{\frac{d}{2}-1-u} = 1 - \frac{2\ell}{u} + O(u^{-2}), \qquad \left[\frac{(\frac{d}{2}+2j+1+u)(\frac{d}{2}+2j-u)}{(\frac{d}{2}+2j+u)(\frac{d}{2}+2j+1-u)}\right]^2 = 1 + \frac{4}{u} + O(u^{-2}).$$
Multiplying the prefactor by the $\ell/2$ product factors cancels the $O(u^{-1})$ term identically ($-2\ell + 4\cdot\frac{\ell}{2} = 0$). Moreover, $R_\ell(\frac{d}{2}+u)\, R_\ell(\frac{d}{2}-u) \equiv 1$ identically by construction, so $\log R_\ell(\frac{d}{2}+u)$ is strictly odd in $u$ and its $O(u^{-2})$ coefficient vanishes identically as well, leaving $R_\ell(\frac{d}{2} + i R y) = 1 + O(R^{-3})$ (verified directly at $R = 20, 40$ with exact $R^{-3}$ scaling factor $8.00$ across $d = 2, 3, 4$ in Suite 1f of `verify_all.py`).

Now on the principal series $\Delta = \frac{d}{2} + i R y$, we have $d - \Delta = \frac{d}{2} - i R y = \Delta^*$. Combining real-analyticity $F_R(\Delta^*) = \overline{F_R(\Delta)}$ with shadow symmetry gives eq. (3.1): $\overline{F_R(\frac{d}{2}+iRy)} = (1 + O(R^{-3})) F_R(\frac{d}{2}+iRy)$. Thus $\operatorname{Im} F_R(\frac{d}{2}+iRy) = O(R^{-3}) |F_R(\frac{d}{2}+iRy)|$, proving (a). Part (b) follows because a crossed-channel Polyakov–Regge block $P_{\hat\Delta_k, \hat\ell_k}^{(t+u)}$ has the same $t$- and $u$-channel double discontinuity as the exchanged operator $\mathcal{O}_k$ and hence generates the full flat-space partial wave $f_{\ell, \mu_k}^{t+u}(s)$ in the safe region. $\square$

**Physical takeaway.** The left-hand cut of $f_\ell(s)$ sits along $s \le 0$ (i.e., the principal series $\operatorname{Re}\Delta = \frac{d}{2}$!) — and for light states $\mu_k < 2m$ extends to $0 < s \le 4m^2 - \mu_k^2$. Any valid subtraction **must** break $\Delta \leftrightarrow d - \Delta$ shadow symmetry (removing only the wrapped-contour branch, not the full Polyakov–Regge block) while preserving real-analyticity $F_R(\Delta^*) = \overline{F_R(\Delta)}$.

---

## 4. Exact Construction and Proof in $d = 2$ and Even $d \ge 2$

We present **two completely independent proofs** in $d = 2$ (which extend algebraically to all even $d \in 2\mathbb{Z}_{\ge 1}$): first an exact finite-$R$ hypergeometric proof showing verbatim cancellation of the $T_1$ branch, and second a geometric sheet-2 homology / monodromy proof that reveals the underlying physics and immediately generalizes to arbitrary dimensions $d \ge 2$ and non-perturbative correlators.

### 4.1 Proof I (Exact Finite-$R$ ${}_4F_3(1)$ $T_1$-Cancellation in $d = 2$)

In $d = 2$, the global conformal blocks factorize into $\mathrm{SL}(2, \mathbb{R})$ blocks $k_{2h}(z) = z^h {}_2F_1(h, h; 2h; z)$:
$$G_{\Delta-1, \ell+1}^{(2)}(z,\bar z) = k_{2(1-h)}(z)k_{2\bar h}(\bar z) + k_{2\bar h}(z)k_{2(1-h)}(\bar z), \qquad h = \frac{\Delta - \ell}{2},\quad \bar h = \frac{\Delta + \ell}{2},$$
and $G_{\hat\ell_k, \hat\Delta_k}^{(2)}(1-z, 1-\bar z) = \frac{1}{1+\delta_{\hat\ell_k, 0}}\big[k_{2\hat h_k}(1-z)k_{2\hat{\bar h}_k}(1-\bar z) + k_{2\hat{\bar h}_k}(1-z)k_{2\hat h_k}(1-\bar z)\big]$ with $\hat h_k = \frac{\hat\Delta_k - \hat\ell_k}{2}$, $\hat{\bar h}_k = \frac{\hat\Delta_k + \hat\ell_k}{2}$. Substituting into (2.1) yields the exact factorized partial-wave density (`arXiv:2312.02273`, eq. (7.13); `arXiv:1808.00612`):
$$c^{(k)}(\Delta, \ell) = 2\kappa_{\Delta+\ell}\, a_k^2 \sin^2(\alpha_k)\,\frac{1}{2}\Big[\Omega_{1-h,\, \hat h_k,\, \Delta_\phi}\,\Omega_{\bar h,\, \hat{\bar h}_k,\, \Delta_\phi} + \Omega_{1-h,\, \hat{\bar h}_k,\, \Delta_\phi}\,\Omega_{\bar h,\, \hat h_k,\, \Delta_\phi}\Big], \tag{4.1}$$
where $\alpha_k = \pi(\hat h_k - \Delta_\phi)$ and the elementary 1D crossing integral (`arXiv:2312.02273`, eq. (7.11)–(7.12)) is
$$\Omega_{h_1, h', p} \equiv \int_0^1 \frac{dz}{z^2}\left(\frac{z}{1-z}\right)^p k_{2h_1}(z)\, k_{2h'}(1-z) = T_1(h_1, h', p) + T_2(h_1, h', p), \tag{4.2}$$
with two 1-balanced ${}_4F_3(1)$ functions:
$$T_1(h_1, h', p) = \frac{\Gamma(2h_1)\,\Gamma(h'-p+1)^2\,\Gamma(h_1-h'+p-1)}{\Gamma(h_1)^2\,\Gamma(h_1+h'-p+1)}\,{}_4F_3\!\left(\begin{matrix} h',\, h',\, h'-p+1,\, h'-p+1 \\ 2h',\, h'-p+1+h_1,\, h'-p+2-h_1 \end{matrix};\, 1\right), \tag{4.3}$$
$$T_2(h_1, h', p) = \frac{\Gamma(2h')\,\Gamma(h'-h_1-p+1)\,\Gamma(h_1+p-1)^2}{\Gamma(h')^2\,\Gamma(h'+h_1+p-1)}\,{}_4F_3\!\left(\begin{matrix} h_1+p-1,\, h_1+p-1,\, h_1,\, h_1 \\ h'+h_1+p-1,\, 2h_1,\, -h'+h_1+p \end{matrix};\, 1\right). \tag{4.4}$$

**Key Algebraic Lemma.** *The ${}_4F_3(1)$ factor in $T_1(h_1, h', p)$ is identically invariant under $h_1 \leftrightarrow 1 - h_1$. Consequently, for all complex $h, h', p$ (away from poles),*
$$\frac{T_1(1-h, h', p)}{T_1(h, h', p)} = -\pi\tan(\pi h)\,\frac{\sin(\pi h - \alpha)}{\sin(\pi h + \alpha)}\,\kappa_{2h} \equiv -\Lambda_2^{\mathrm{I}}(h; \alpha), \qquad \alpha = \pi(h' - p). \tag{4.5}$$

*Proof.* Under $h_1 \mapsto 1 - h_1$, the two $h_1$-dependent denominator parameters of the ${}_4F_3(1)$ in (4.3) simply swap:
$$(h' - p + 1 + h_1,\; h' - p + 2 - h_1) \longmapsto (h' - p + 2 - h_1,\; h' - p + 1 + h_1),$$
while every other parameter is independent of $h_1$. Hence the ${}_4F_3(1)$ cancels identically in the ratio $T_1(1-h)/T_1(h)$, leaving purely the Gamma-function ratio:
$$\frac{T_1(1-h, h', p)}{T_1(h, h', p)} = \frac{\Gamma(2-2h)\,\Gamma(h)^2}{\Gamma(2h)\,\Gamma(1-h)^2}\cdot\frac{\Gamma(-h - (h'-p))\,\Gamma(h + (h'-p) + 1)}{\Gamma(h - (h'-p) - 1)\,\Gamma(2 - h + (h'-p))}.$$
Apply Euler's reflection identity $\Gamma(z)\Gamma(1-z) = \pi/\sin(\pi z)$ to every pair:
1. First factor: $\Gamma(1-h) = \frac{\pi}{\sin(\pi h)\Gamma(h)}$ and $\Gamma(2-2h) = \frac{\pi}{\sin(2\pi h - \pi)\Gamma(2h-1)} = -\frac{\pi}{2\sin(\pi h)\cos(\pi h)\Gamma(2h-1)}$, so
   $$\frac{\Gamma(2-2h)\,\Gamma(h)^2}{\Gamma(2h)\,\Gamma(1-h)^2} = -\frac{\sin(\pi h)}{2\pi\cos(\pi h)}\,\frac{\Gamma(h)^4}{\Gamma(2h)\Gamma(2h-1)} = -\pi\tan(\pi h)\,\kappa_{2h}.$$
2. Second factor: setting $\delta = h' - p = \alpha/\pi$,
   $$\Gamma(-h-\delta)\,\Gamma(h+\delta+1) = -\frac{\pi}{\sin(\pi(h+\delta))}, \qquad \Gamma(h-\delta-1)\,\Gamma(2-h+\delta) = -\frac{\pi}{\sin(\pi(h-\delta))},$$
   whose ratio is $+\frac{\sin(\pi h - \alpha)}{\sin(\pi h + \alpha)}$. Multiplying the two factors yields (4.5) identically. $\square$

**Consequence (Exact Finite-$R$ Cancellation of $T_1$).** Define the subtracted crossing integral
$$\Omega^{\mathrm{sub,I}}(1-h, h', p) \equiv \Omega(1-h, h', p) + \Lambda_2^{\mathrm{I}}(h; \alpha)\,\Omega(h, h', p). \tag{4.6}$$
By (4.5), $T_1(1-h) + \Lambda_2^{\mathrm{I}}(h; \alpha)\, T_1(h) \equiv 0$ **identically at all finite $R$**, leaving
$$\Omega^{\mathrm{sub,I}}(1-h, h', p) = T_2(1-h, h', p) + \Lambda_2^{\mathrm{I}}(h; \alpha)\, T_2(h, h', p). \tag{4.7}$$

Now check the two crucial asymptotic properties of (4.6)–(4.7) as $R \to \infty$ with $\Delta = 1 + R\sqrt{s}$, $\operatorname{Re}\sqrt{s} \ge 0$:
1. **Why $T_1(1-h)$ is the wrapped-contour divergence and $T_2(1-h)$ is the exact flat-space partial wave:**
   In (4.2), the ${}_4F_3(1)$ representation splits $\Omega(1-h, h', p)$ into the sum of residues at the two pole towers of its Mellin–Barnes representation (`arXiv:1808.00612`, Section 4):
   - $T_2(1-h, h', p)$ carries the physical $s$-channel double-trace poles $\Gamma(p - h)^2$ (at $h = \Delta_\phi + n$, i.e. $\Delta = 2\Delta_\phi + 2n + \ell$, the right-hand cut $s \ge 4m^2$), and its saddle point is strictly the **physical saddle** $z^-(x)$ of `arXiv:2312.02273` eq. (C.7), which by `arXiv:2312.02273` eq. (C.12)–(C.14) matches $f_c(x)$ and $n_\ell^{(2)} f_\ell(s)$ **everywhere** in $\mathbb{C}_s \setminus ((-\infty, 4m^2-\mu^2] \cup [4m^2, \infty))$ — **including both sides of the left-hand cut!**
   - $T_1(1-h, h', p)$ carries the spurious block poles $\Gamma(2-2h)$ (at $h = n + \frac12$) and the sheet-2 Stokes saddle $z^+(x)$ around $z = 1$, which dominates over $T_2(1-h)$ precisely inside the bad region $\mathcal{B}(\mu)$ with exponent $e^{+R\Delta_E(s; \mu)}$ ($\Delta_E > 0$).
2. **Why the second term $\Lambda_2^{\mathrm{I}}(h; \alpha)\, T_2(h, h', p)$ in (4.7) is exponentially suppressed everywhere in $\operatorname{Re}\sqrt{s} > 0$ (and even at $\operatorname{Re}\sqrt{s} = 0$!):**
   Compare $T_2(h)$ with $T_2(1-h)$: in $T_2(h)$, the parameter $h = \frac12 + \frac{R\sqrt{s} - \ell}{2}$ has **positive** real part, so $\Omega(h) = T_1(h) + T_2(h)$ is evaluated at the normal (good) $\bar h$-type weight! By Stirling's formula,
   $$\left|\Lambda_2^{\mathrm{I}}(h; \alpha)\right| = \left|\pi\tan(\pi h)\frac{\sin(\pi h - \alpha)}{\sin(\pi h + \alpha)}\kappa_{2h}\right| \sim 4^{-2\operatorname{Re} h}\, e^{O(1)} = O\!\left(4^{-R\operatorname{Re}\sqrt{s}}\right),$$
   while $|T_2(h)/T_2(1-h)|$ carries the complementary exponent from flipping $h \mapsto 1 - h$. Explicitly, from the exact sheet-2 identity (Section 4.2 below), $|\Lambda_2^{\mathrm{I}}(h; \alpha)\, \Omega(h) / T_2(1-h)| \sim e^{+R\Delta_E(s; \mu)}$ inside the bad region (canceling $T_1(1-h)$ identically!), whereas the residual $\Lambda_2^{\mathrm{I}}(h; \alpha)\, T_2(h) / T_2(1-h)$ is strictly suppressed by $O(e^{-R\Delta_2(s; \mu)})$ with $\Delta_2 > 0$ throughout $\operatorname{Re}\sqrt{s} > 0$, AND even on the exact negative left-hand cut lips $\operatorname{Re}\sqrt{s} = 0$ ($s = -y^2 \pm i0$) because $T_2(h)$ lives on the subdominant saddle $z^+(-x)$ while $T_1(h)$ carries the dominant saddle $z^+(+x)$!
3. **Spinning crossed-channel exchange ($\hat\ell_k \in 2\mathbb{Z}_{\ge 0}$):**
   Since $\hat{\bar h}_k - \hat h_k = \hat\ell_k \in 2\mathbb{Z}$, we have $\pi(\hat{\bar h}_k - p) = \alpha_k + \hat\ell_k \pi \equiv \alpha_k \pmod{2\pi}$. Thus BOTH $\Omega_{1-h, \hat h_k, \Delta_\phi}$ and $\Omega_{1-h, \hat{\bar h}_k, \Delta_\phi}$ in (4.1) share the **exact same** subtraction factor $\Lambda_2^{\mathrm{I}}(h; \alpha_k)$! Consequently, replacing $\Omega(1-h) \to \Omega(1-h) + \Lambda_2^{\mathrm{I}}(h; \alpha_k)\Omega(h)$ in (4.1) replaces the inverted block $G_{\Delta-1, \ell+1}^{(2)}(z,\bar z)$ by
   $$G_{\Delta-1, \ell+1}^{(2)}(z,\bar z) + \Lambda_2^{\mathrm{I}}(h; \alpha_k)\, G_{\ell, \Delta}^{(2)}(z,\bar z),$$
   which is literally Theorem 2 for $d = 2$!

### 4.2 Proof II (Sheet-2 Homology / Monodromy Proof & Exact Origin of Form III)

Why does the direct block $k_{2h}(z)$ cancel the wrapped contour of $k_{2(1-h)}(z)$ around $z = 1$? The geometric answer comes directly from the exact $z = 1$ monodromy of $\mathrm{SL}(2,\mathbb{R})$ blocks (DLMF 15.8.4) and explains both Form I and Form III in a way that lifts immediately to arbitrary $d \ge 2$!

Define the $z = 1$ logarithmic monodromy partner of $k_{2a}(z)$:
$$\widetilde{k}_{2a}(z) \equiv \frac{\Gamma(2a)}{\Gamma(a)^2}\, z^a\, {}_2F_1(a, a; 1; 1-z).$$
By DLMF 15.8.4 (analytic continuation of ${}_2F_1(a, a; 2a; z)$ around $z = 1$, verified to $< 10^{-35}$ in Suite 1a):
$$\widetilde{k}_{2a}(z) = \frac{\tan(\pi a)}{2\pi}\, k_{2a}(z) + \frac{1}{2\pi^2 \kappa_{2a}}\, k_{2(1-a)}(z), \qquad \kappa_{2(1-a)}\,\kappa_{2a} = -\frac{1}{\pi^2\tan^2(\pi a)}. \tag{4.8}$$
Hence looping $z$ counter-clockwise ($\circlearrowleft$) or clockwise ($\circlearrowright$) around $z = 1$ acts on $k_{2a}(z)$ by
$$k_{2a}(z^{\circlearrowleft/\circlearrowright}) = k_{2a}(z) \mp 2\pi i\,\widetilde{k}_{2a}(z) = \big(1 \mp i\tan(\pi a)\big)\, k_{2a}(z) \mp \frac{i}{\pi\kappa_{2a}}\, k_{2(1-a)}(z). \tag{4.9}$$

Now examine the Stokes contour deformation in the complex $z$-plane (`arXiv:2312.02273`, Fig. 11c). Let $\mathcal{C}_0$ be the original integration contour $z \in [0, 1]$ for $\Omega(1-h, h', p) = \int_{\mathcal{C}_0} dz\, \mu(z)\, k_{2(1-h)}(z)\, (1-z)^{\alpha/\pi} \psi(1-z)$, where $\psi(1-z)$ is analytic at $z = 1$. When $s$ lies in the upper half-plane ($\operatorname{Im} h > 0$) inside $\mathcal{B}$, the wrapped contour $\mathcal{J}_-$ loops counter-clockwise around $z = 1$ from $z = 0$ to $z = 0$ on sheet 2, and the physical saddle contour $\mathcal{J}_+ = \mathcal{C}_0 - \mathcal{J}_-$ cancels the sheet-2 wrapping:
- Across $z = 1$, the $t$-channel factor $(1-z)^{\alpha/\pi}$ picks up the phase $e^{+2i\alpha}$ under counter-clockwise rotation, while $k_{2(1-h)}(z)$ transforms by (4.9) with $a = 1 - h$ (using $\tan(\pi(1-h)) = -\tan(\pi h)$ and $\frac{1}{\pi\kappa_{2(1-h)}} = -\pi\tan^2(\pi h)\kappa_{2h}$):
  $$k_{2(1-h)}(z^\circlearrowleft) = \big(1 + i\tan(\pi h)\big)\, k_{2(1-h)}(z) + i\pi\tan^2(\pi h)\,\kappa_{2h}\, k_{2h}(z).$$
- Forming the sheet-2 contour difference $\mathcal{J}_+ = \int_0^1 \big[\text{sheet 1} - \text{sheet 2}^\circlearrowleft\big]$:
  $$J_{1,\mathrm{ccw}} \equiv \big(1 - e^{2i\alpha}(1 + i\tan(\pi h))\big)\,\Omega(1-h) - i\pi e^{2i\alpha}\tan^2(\pi h)\,\kappa_{2h}\,\Omega(h).$$
  Because $\operatorname{Im} h > 0$ implies $\tan(\pi h) = i + O(e^{-2\pi\operatorname{Im} h})$, the factor $1 + i\tan(\pi h) = O(e^{-2\pi\operatorname{Im} h})$ **cancels $1$ identically**, while $\tan^2(\pi h) = -1 + O(e^{-2\pi\operatorname{Im} h})$! Therefore:
  $$J_{1,\mathrm{ccw}} = \Omega(1-h) + i\pi e^{2i\alpha}\,\kappa_{2h}\,\Omega(h) + O\!\left(e^{-2\pi\operatorname{Im} h}\right). \tag{4.10}$$
- Symmetrically, on the lower lip ($\operatorname{Im} h < 0$), clockwise continuation around $z = 1$ gives $1 - i\tan(\pi h) = O(e^{-2\pi|\operatorname{Im} h|})$ and
  $$J_{1,\mathrm{cw}} = \Omega(1-h) - i\pi e^{-2i\alpha}\,\kappa_{2h}\,\Omega(h) + O\!\left(e^{-2\pi|\operatorname{Im} h|}\right). \tag{4.11}$$
- **Exact sheet-2 exponent identity:** On sheet 2 around $z = 1$, $\sqrt{1-z} \mapsto -\sqrt{1-z}$, so in `arXiv:2312.02273` eq. (C.4),
  $$f_\Omega^{\text{sheet 2}}(z; -x) - f_\Omega(z; +x) = ix\log\!\frac{1+\sqrt{1-z}}{z} + ix\log(1+\sqrt{1-z}) - 2ix\log 2 = -2ix\log 2, \tag{4.12}$$
  since $(1+\sqrt{1-z})(1-\sqrt{1-z}) = z$ identically! This proves geometrically why the sheet-2 saddle of $\Omega(1-h)$ coincides identically with the saddle of $\kappa_{2h}\,\Omega(h)$!
- **Meromorphic unification of (4.10) and (4.11):** To construct a **single real-analytic, meromorphic function** of $h$ whose asymptotics reproduce $+i\pi e^{+2i\alpha}\kappa_{2h}$ for $\operatorname{Im} h \to +\infty$ and $-i\pi e^{-2i\alpha}\kappa_{2h}$ for $\operatorname{Im} h \to -\infty$, note that
  $$\tan(\pi h)\cos(2\alpha) - \sin(2\alpha) = \frac{\sin(\pi h - 2\alpha)}{\cos(\pi h)} \xrightarrow{\operatorname{Im} h \to \pm\infty} \pm i e^{\pm 2i\alpha} + O\!\left(e^{-2\pi|\operatorname{Im} h|}\right). \tag{4.13}$$
  This gives **Form III**:
  $$\Omega^{\mathrm{sub,III}}(1-h, h', p) \equiv \Omega(1-h, h', p) + \pi\,\frac{\sin(\pi h - 2\alpha)}{\cos(\pi h)}\,\kappa_{2h}\,\Omega(h, h', p). \tag{4.14}$$
  Meanwhile, the exact Form I coefficient satisfies the exact trigonometric identity (verified to $< 10^{-40}$ in Suite 1d):
  $$\tan(\pi h)\frac{\sin(\pi h - \alpha)}{\sin(\pi h + \alpha)} - \big[\tan(\pi h)\cos(2\alpha) - \sin(2\alpha)\big] = \frac{\sin(\alpha)\sin(2\alpha)}{\cos(\pi h)\sin(\pi h + \alpha)} = O\!\left(e^{-2\pi|\operatorname{Im} h|}\right). \tag{4.15}$$
  Thus Form I and Form III share the **exact same** leading $\pm i\pi e^{\pm 2i\alpha}\kappa_{2h}$ asymptotics on both sides of the left-hand cut, while differing only by $O(e^{-2\pi|\operatorname{Im} h|})$! (Section 6.1 analyzes precisely when $O(e^{-2\pi|\operatorname{Im} h|})$ is smaller than $e^{-R\Delta_E}$, distinguishing negative vs positive left-hand cuts.)

### 4.3 Extension to $d = 4$ and All Even Dimensions $d \in 2\mathbb{Z}_{\ge 1}$

In $d = 4$, Dolan–Osborn conformal blocks take the exact closed form
$$G_{\ell, \Delta}^{(4)}(z,\bar z) = \frac{z\bar z}{\bar z - z}\Big[k_{2\beta_+}(z)\,k_{2\bar h}(\bar z) - k_{2\bar h}(z)\,k_{2\beta_+}(\bar z)\Big], \qquad \beta_+ = \frac{\Delta - \ell - 2}{2},\quad \bar h = \frac{\Delta + \ell}{2},$$
with inverted block $G_{\Delta-3, \ell+3}^{(4)}(z,\bar z) = \frac{z\bar z}{\bar z - z}\big[k_{2(1-\beta_+)}(z)\,k_{2\bar h}(\bar z) - k_{2\bar h}(z)\,k_{2(1-\beta_+)}(\bar z)\big]$ (since $\beta_- = \frac{4 - \Delta + \ell}{2} = 1 - \beta_+$). In the Lorentzian inversion integral (2.1), the measure factor $\left(\frac{\bar z - z}{z\bar z}\right)^2$ multiplies the prefactors $\frac{z\bar z}{\bar z - z}\cdot\frac{(1-z)(1-\bar z)}{\bar z - z} = \frac{(1-z)(1-\bar z)}{z\bar z}$, shifting $p \mapsto p_4 \equiv \Delta_\phi - 1$! For a $t$-channel block of weights $(\hat h_1, \hat h_2) = (\frac{\hat\Delta_k - \hat\ell_k - 2}{2}, \frac{\hat\Delta_k + \hat\ell_k}{2})$:
- Both $\hat h_1 - p_4 = \frac{\hat\tau_k}{2} - \Delta_\phi$ and $\hat h_2 - p_4 = \frac{\hat\tau_k}{2} - \Delta_\phi + \hat\ell_k + 1$ agree modulo $\mathbb{Z}$ with $\alpha_k^{(4)}/\pi = \frac{\hat\tau_k}{2} - \Delta_\phi + 1$ (since $\hat\ell_k \in 2\mathbb{Z}$).
- Hence EVERY $\Omega(1-\beta_+, \hat h_i, p_4)$ in the $4d$ inversion integral obeys the **exact same** $T_1$-ratio (4.5) with $h \mapsto \beta_+ = \frac{\Delta-\ell-2}{2}$ and $\alpha \mapsto \alpha_k^{(4)} = \alpha_k + \pi$!
- Furthermore, in $d = 4$, Caron-Huot's residue ratio simplifies to $r_{\Delta-3, \ell+3}^{-1} = \pi\tan(\pi\beta_+)\kappa_{2\beta_+}$ (because $A_4(\ell) = B_4(\Delta) = 1$ identically).
- The exact same mechanism extends to all even dimensions $d = 2m \ge 2$ via Dolan–Osborn's finite-sum representations in terms of $\mathrm{SL}(2,\mathbb{R})$ blocks with integer-shifted parameters, where every term has $\beta_- = \frac{d-\Delta+\ell}{2} + \mathbb{Z} = 1 - \beta_+ + \mathbb{Z}$ and $p_d = \Delta_\phi - \frac{d-2}{2}$, yielding Theorem 2 identically.

---

## 5. General Dimensions $d \ge 2$ (Including Odd $d = 3$: $\mathrm{AdS}_4/\mathrm{CFT}_3 \to 4\text{D}$ Minkowski)

For odd boundary dimensions such as $d = 3$ (4D Minkowski bulk scattering!), conformal blocks do not factorize into elementary $\mathrm{SL}(2,\mathbb{R})$ products, and the measure $\left|\frac{z-\bar z}{z\bar z}\right|^{d-2}$ has a non-analytic absolute value $|z-\bar z|$ along the diagonal $z = \bar z$. Nevertheless, **Theorem 2 holds in every dimension $d \ge 2$** — even, odd, or continuous — with two non-trivial $d$-dependent ingredients that simplify to unity in $d = 2, 4$ but are essential in $d = 3$ and $d \ge 5$:

### 5.1 Caron-Huot Spurious-Pole Identity and Exact $r_{\Delta+1-d, \ell+d-1}^{-1}$ Factor

By the conformal Casimir recursion (`arXiv:1703.00278`, eqs. (A.10)–(A.11)), for any dimension $d \ge 2$ and identical external scalars ($a = b = 0$), the inverted conformal block $G_{\Delta+1-d, \ell+d-1}^{\mathrm{CH}}(z,\bar z)$ has simple poles at $\Delta = \ell + d - 1 + 2n$ ($n \in \mathbb{Z}_{\ge 1}$), i.e., at $\beta_+ = \frac{\Delta - \ell - d + 2}{2} = n + \frac{1}{2}$, whose exact residues are proportional to the direct-channel conformal block $G_{\ell, \Delta}^{\mathrm{CH}}(z,\bar z)$:
$$G_{\Delta+1-d,\, \ell+d-1}^{\mathrm{CH}}(z,\bar z) + r_{\Delta+1-d,\, \ell+d-1}^{-1}\, G_{\ell, \Delta}^{\mathrm{CH}}(z,\bar z) \quad \text{is pole-free at } \beta_+ = n + \frac12\; (n \ge 1), \tag{5.1}$$
where evaluating Caron-Huot eq. (A.11) at $(j', \Delta') = (\Delta + 1 - d, \ell + d - 1)$ with $x = \Delta' - j' - d + 2 = d - \Delta + \ell = 2\beta_- = 2 - 2\beta_+$ gives:
$$r_{\Delta+1-d,\, \ell+d-1} = \underbrace{\frac{\Gamma(\ell+d-2)\Gamma(\ell+1)}{\Gamma(\ell+\frac{d-2}{2})\Gamma(\ell+\frac{d}{2})}}_{A_d(\ell)} \cdot \underbrace{\frac{\Gamma(\Delta-\frac{d}{2})\Gamma(\Delta-\frac{d-2}{2})}{\Gamma(\Delta+2-d)\Gamma(\Delta-1)}}_{B_d(\Delta)} \cdot \underbrace{\frac{\Gamma(2\beta_+)\Gamma(1-\beta_+)^2}{\Gamma(2-2\beta_+)\Gamma(\beta_+)^2}}_{[\pi\tan(\pi\beta_+)\kappa_{2\beta_+}]^{-1}}. \tag{5.2}$$
Applying Euler's reflection identity to the third factor yields the exact universal identity:
$$r_{\Delta+1-d,\, \ell+d-1}^{-1} = A_d(\ell)^{-1} B_d(\Delta)^{-1}\,\pi\tan(\pi\beta_+)\,\kappa_{2\beta_+}. \tag{5.3}$$
Remarkably, $A_d(\ell) = B_d(\Delta) = 1$ identically for $d = 2$ and $d = 4$, whereas for $d = 3$:
$$A_3(\ell)^{-1} = \frac{\Gamma(\ell + \frac12)\Gamma(\ell + \frac32)}{\Gamma(\ell + 1)^2}, \qquad B_3(\Delta)^{-1} = \frac{\Gamma(\Delta - 1)^2}{\Gamma(\Delta - \frac32)\Gamma(\Delta - \frac12)} = 1 + O(\Delta^{-1}).$$
We verified eq. (5.1) directly to $< 10^{-6}$ (limited only by the finite-difference step $\epsilon = 10^{-12}$ and series order) across all dimensions $d \in \{2, 3, 4, 5, 6\}$ and spins $\ell \in \{0, 2\}$ (Suite 2a of `verify_all.py`).

### 5.2 Origin of the Dimension-Shifted Phase $\alpha_k^{(d)} = \alpha_k + \frac{d-2}{2}\pi$

At every spurious pole $\beta_+ = n + \frac12$, the trigonometric factor satisfies
$$\left.\frac{\sin\!\big(\pi\beta_+ - \alpha_k^{(d)}\big)}{\sin\!\big(\pi\beta_+ + \alpha_k^{(d)}\big)}\right|_{\beta_+ = n + \frac12} = \frac{\cos(\alpha_k^{(d)})}{\cos(\alpha_k^{(d)})} \equiv +1 \qquad \forall\, \alpha_k^{(d)} \in \mathbb{C}, \tag{5.4}$$
so the Form I subtracted kernel $G_{\Delta+1-d, \ell+d-1}^{\mathrm{CH}}(z,\bar z) + \Lambda_{k, d}^{\mathrm{I}}(\Delta, \ell)\, G_{\ell, \Delta}^{\mathrm{CH}}(z,\bar z)$ cancels every spurious pole identically in every dimension $d \ge 2$.

Why is the phase shifted specifically by $\frac{d-2}{2}\pi$, i.e., $\alpha_k^{(d)} = \pi(\frac{\hat\tau_k + d - 2}{2} - \Delta_\phi)$? Three independent lines of evidence lock this down uniquely:
1. **Effective cross-ratio exponent $p_d$ from the $d$-dimensional inversion measure:** In (2.1), the measure $\left|\frac{z-\bar z}{z\bar z}\right|^{d-2}$ supplies $(z\bar z)^{-(d-2)/2}$ against the $t$-channel factor $(z\bar z)^{\Delta_\phi}$, shifting the effective external weight from $p_2 = \Delta_\phi$ to $p_d = \Delta_\phi - \frac{d-2}{2}$. Thus $\frac{\hat\tau_k}{2} - p_d = \frac{\hat\tau_k + d - 2}{2} - \Delta_\phi = \alpha_k^{(d)}/\pi$, which yields the exact sign factor $e^{\pm 2i\alpha_k^{(d)}} = (-1)^{d-2} e^{\pm 2i\alpha_k}$ as $\operatorname{Im}\Delta \to \pm\infty$ ($+1$ in $d = 2, 4$; $-1$ in $d = 3, 5$).
2. **Exact $d$-dimensional identity-block inversion formula (`arXiv:2312.02273`, eq. (4.11)):** For the identity operator ($\hat\tau_0 = 0$), the exact all-$d$ inversion formula contains the trigonometric denominator $\tan(\frac{\pi}{2}(d-\Delta+\ell))\sin(\frac{\pi}{2}(2d-\Delta-2\Delta_\phi+\ell)) = -\tan(\pi\beta_+)\sin(\pi\beta_+ - \alpha_0^{(d)})$, displaying the exact same shift $\alpha_0^{(d)} = \pi(\frac{d-2}{2} - \Delta_\phi)$.
3. **Caron-Huot general-$d$ monodromy and direct $d = 3$ numerical verification:** On $0 < z < \bar z < 1$, decomposing $G_{\Delta+1-d, \ell+d-1}^{\mathrm{CH}} = g^{\mathrm{pure}}_{\Delta+1-d, \ell+d-1} + \alpha_d(\Delta)\, g^{\mathrm{pure}}_{1-\Delta, \ell+d-1}$ and applying Caron-Huot's exact $\bar z = 1$ monodromy (`arXiv:1703.00278`, eq. (A.13), verified to $< 10^{-30}$ in $d = 3$ in Suite 2b) generates the exact wrapped-contour phase; summing over both ordered triangles $0 < z < \bar z < 1$ and $0 < \bar z < z < 1$ yields the unique $z \leftrightarrow \bar z$-symmetric direct-channel block $G_{\ell, \Delta}^{\mathrm{CH}}(z,\bar z)$ with coefficient $\Lambda_{k, d}^{\mathrm{I}}(\Delta, \ell)$!

Direct high-precision numerical verification in **$d = 3$** ($\mathrm{AdS}_4/\mathrm{CFT}_3 \to 4\text{D}$ Minkowski space, Suite 8 of `verify_all.py`) using scaled Hogervorst–Rychkov radial conformal blocks confirms this prediction decisively:
- At $s = -6.0 \pm 0.4i$ ($\mu = 2.5$), as $R$ increases from $5.1 \to 7.1 \to 9.1$, the unsubtracted ratio explodes ($|c_{\mathrm{raw}}/c_c| = 3.83 \to 12.81 \to 50.62$ for $\ell = 0$, and $11.17 \to 47.81 \to 211.7$ for $\ell = 2$ in `arXiv:2312.02273` normalization), whereas the universal Form I subtraction cancels the divergence on **both sides** of the 4D logarithmic left-hand cut and converges cleanly as $O(1/R)$ to $2(2\ell+1)(4m^2-s)^{-1} Q_\ell(-1 + \frac{2\mu^2}{4m^2-s})$ (with $R \cdot \text{rel\_err} = 1.21, 1.21, 1.20$ for $\ell = 0$ and $2.38, 2.33, 2.32$ for $\ell = 2$!). Flipping the sign from $\alpha_k^{(3)} = \alpha_k + \frac{\pi}{2}$ to $\alpha_k$ doubles the divergence instead of canceling it.

---

## 6. General Gapped QFTs, Multi-Particle Cuts, and Domain Analysis

We now prove Theorem 3 and address every non-perturbative subtlety for a general gapped, non-gravitational QFT in $\mathrm{AdS}_{d+1}$.

### 6.1 Exact Saddle-Point Bound $\Delta_E(s; \mu) < \pi|\operatorname{Im}\sqrt{s}|$ and Form I vs. Form III

By the exact trigonometric identity (4.15), for each crossed-channel operator $\mathcal{O}_k$,
$$\frac{\Delta c_{\mathrm{sub}}^{\mathrm{I},(k)} - \Delta c_{\mathrm{sub}}^{\mathrm{III},(k)}}{c_c(\Delta, 0)} = O\!\left(e^{R[\Delta_E(s; \mu_k) - 2\pi|\operatorname{Im}\beta_+|/R]}\right) = O\!\left(e^{R[\Delta_E(s; \mu_k) - \pi|\operatorname{Im}\sqrt{s}|]}\right). \tag{6.1}$$
Thus Form III converges to the exact same limit as Form I whenever $\Delta_E(s; \mu_k) < \pi|\operatorname{Im}\sqrt{s}|$. Remarkably, this strict inequality holds **universally for every massive crossed-channel exchange $\mu_k > 0$** (both heavy $\mu_k \ge 2m$ and light $0 < \mu_k < 2m$) throughout the left-hand-cut region off the positive real axis!

**Exact Closed-Form Saddle Proof.** Setting $m = 1$, $w = \sqrt{s}$ ($\operatorname{Re} w \ge 0$, $\operatorname{Im} w \ge 0$), $u = \sqrt{z}$, and $v = \sqrt{1-z}$ ($u^2 + v^2 = 1$), the large-$R$ exponent per unit $R$ of the crossing integral $\Omega_{1-h, h', p}$ is
$$F(u, v; w, \mu) = (2 - w)\log u + (\mu - 2)\log v + w\log(1 + v) - \mu\log(1 + u) + (\mu - w)\log 2.$$
Differentiating with respect to $z$ using $\frac{d}{dz}\big[-\frac{w}{2}\log z + w\log(1+v)\big] = -\frac{w}{2vz}$ and $\frac{d}{dz}\big[\frac{\mu}{2}\log(1-z) - \mu\log(1+u)\big] = -\frac{\mu}{2u(1-z)}$ yields the exact saddle equation
$$\frac{2 - w/v}{2z} + \frac{2 - \mu/u}{2(1-z)} = 0 \quad \Longleftrightarrow \quad v\, w + u\, \mu = 2, \qquad u^2 + v^2 = 1. \tag{6.2}$$
Eliminating $v = (2 - \mu u)/w$ produces a single quadratic equation $(\mu^2 + s) u^2 - 4\mu u + (4 - s) = 0$ whose exact roots are
$$u_\pm(s, \mu) = \frac{2\mu \pm \sqrt{s\big(s - (4 - \mu^2)\big)}}{\mu^2 + s}, \qquad v_\pm(s, \mu) = \frac{2 - \mu u_\pm(s, \mu)}{\sqrt{s}}, \tag{6.3}$$
with wrapped-contour growth rate $\Delta_E(s; \mu) = \operatorname{Re}\big[F(u_-, v_-) - F(u_+, v_+)\big]$ (reproducing the exact $T_1/T_2$ exponential growth rates in all regimes!). Three sharp consequences follow immediately:

1. **Exact positive-LHC threshold behavior ($0 < \mu < 2$, $s = s_0 + i\epsilon$ with $s_0 \in (0, 4 - \mu^2)$):**
   Along the positive left-hand cut ($\epsilon = 0^+$), the discriminant $s_0(s_0 - 4 + \mu^2) < 0$ is strictly negative, so $(u_-, v_-) = (\overline{u_+}, \overline{v_+})$ are complex conjugates while $w_0 = \sqrt{s_0} > 0$ and $\mu > 0$ are real. Hence $F(u_+, v_+) - F(u_-, v_-) \in i\mathbb{R}$, giving $\Delta_E(s_0 + i0; \mu) = 0$ identically! Differentiating in the imaginary direction $w = w_0 + i\delta$ ($\delta = \operatorname{Im}\sqrt{s} \to 0^+$) by the envelope theorem ($\partial_u F = \partial_v F = 0$) gives
   $$\frac{\partial F(u_\pm, v_\pm; w)}{\partial w} = \log\!\left(\frac{1 + v_\pm}{2 u_\pm}\right) \implies \left.\frac{\partial \Delta_E(s_0 + i\epsilon; \mu)}{\partial(\operatorname{Im}\sqrt{s})}\right|_{\epsilon = 0^+} = 2\left|\arg\!\left(\frac{1 + v_+}{u_+}\right)\right|.$$
   From (6.3), $\operatorname{Re} u_+ = \frac{2\mu}{\mu^2 + s_0}$ and $|u_+|^2 = \frac{4 - s_0}{\mu^2 + s_0}$, whence the $\frac{4}{\sqrt{s_0}}$ terms cancel identically:
   $$\operatorname{Re}\!\big((1 + v_+)\overline{u_+}\big) = \frac{\mu(2 + \sqrt{s_0})}{\mu^2 + s_0} > 0, \qquad \operatorname{Im}\!\big((1 + v_+)\overline{u_+}\big) = -\frac{(2 + \sqrt{s_0})\sqrt{4 - \mu^2 - s_0}}{\mu^2 + s_0}.$$
   Dividing these two expressions cancels both $(2 + \sqrt{s_0})$ and $(\mu^2 + s_0)$ identically, yielding the exact closed-form normal derivative (verified to $5.5 \times 10^{-19}$ in Suite 9d):
   $$\left.\frac{\partial \Delta_E(s_0 + i\epsilon; \mu)}{\partial(\operatorname{Im}\sqrt{s})}\right|_{\epsilon = 0^+} = 2\arctan\!\left(\frac{\sqrt{4m^2 - \mu^2 - s_0}}{\mu}\right) = 2\arccos\!\left(\frac{\mu}{\sqrt{4m^2 - s_0}}\right) = \pi - 2\arcsin\!\left(\frac{\mu}{\sqrt{4m^2 - s_0}}\right) < \pi! \tag{6.4}$$
2. **Exact negative-LHC large-$y$ asymptotics ($s = -y^2$, $y > 0$, any $\mu > 0$):**
   For $s = -y^2$ ($w = iy$), expanding (6.3) at large $y$ gives $u_+ = -1 - \frac{2\mu}{y^2} + O(y^{-3})$, $u_- = +1 - \frac{2\mu}{y^2} + O(y^{-3})$, and $v_\pm = \frac{2 \pm \mu}{iy} + O(y^{-3})$, whence
   $$\Delta_E(-y^2; \mu) = \pi y - 2\mu\log y + O(1) < \pi y \qquad (y \to +\infty,\; \forall\, \mu > 0). \tag{6.5}$$
   Global verification across $\mu \in [0.05, 3.1]$ and the entire left-hand-cut half-plane $\operatorname{Re}(s) < 4m^2 - \mu^2$, $\operatorname{Im}(s) \in [10^{-4}, 10]$ (Suites 9b–9c) confirms $\Delta_E(s; \mu) - \pi|\operatorname{Im}\sqrt{s}| < 0$ strictly everywhere!
3. **Practical comparison of Form I vs. Form III:**
   - **Form III** converges unconditionally for **every** massive state $\mu_k > 0$ (heavy or light) on both sides of the left-hand cut — including strictly on the exact negative-LHC lips $s = -y^2 \pm i0$ — with zero $\alpha_k$-dependent denominators and no OPE decomposition required.
   - **Form I** cancels $T_1$ **identically at all finite $R$**, which is decisively advantageous at moderate $R$ for very light bound states ($\mu_k \ll 2m$) close to the positive left-hand cut, where the Form III decay margin $\pi|\operatorname{Im}\sqrt{s}| - \Delta_E \approx 2\arcsin(\mu_k/\sqrt{4m^2 - s_0})\,\operatorname{Im}\sqrt{s}$ becomes small. Combining Form I on the finitely many light bound states ($\hat\tau_k < 2\Delta_\phi$) with Form III on the infinite heavy/multi-particle continuum ($\hat\tau_k \ge 2\Delta_\phi$) gives rapid finite-$R$ convergence everywhere.

### 6.2 Convergence for General Multi-Particle Spectra and Correlator-Level Monodromy

In a general gapped QFT, the crossed-channel spectrum consists of:
- At most **finitely many** isolated light bound-state primaries $\{\mathcal{O}_k : \hat\tau_k < 2\Delta_\phi\}$ below the two-particle threshold; and
- An **infinite** spectrum of heavy / multi-particle operators $\{\mathcal{O}_k : \hat\tau_k \ge 2\Delta_\phi\}$ (starting with the double-trace tower $[\phi\phi]_{n, \hat\ell}$ of twist $\hat\tau_{n, \hat\ell} = 2\Delta_\phi + 2n + \gamma_{n, \hat\ell}$), which condense as $R \to \infty$ into the genuine multi-particle left-hand cut $s \le 0$.

Two distinct, rigorous convergence properties hold:
1. **Per-operator OPE sum convergence (Form I and Hybrid Form I + III):**
   - For every non-real $s$ ($\operatorname{Im}\beta_+ \neq 0$, which covers the entire upper and lower half-planes as well as the exact negative LHC lips $s = -y^2 \pm i0$), the Form I trigonometric ratio obeys the **uniform operator-independent bound**
     $$\sup_{\alpha_k \in \mathbb{R}} \left|\frac{\sin(\pi\beta_+ - \alpha_k^{(d)})}{\sin(\pi\beta_+ + \alpha_k^{(d)})}\right| = \coth(\pi|\operatorname{Im}\beta_+|) < \infty.$$
   - For the heavy continuum ($\hat\tau_k \ge 2\Delta_\phi$), Form III has **zero** $\alpha_k$-dependent denominators and satisfies $|\tan(\pi\beta_+)\cos(2\alpha_k^{(d)}) - \sin(2\alpha_k^{(d)})| \le |\tan(\pi\beta_+)| + 1$ uniformly in $k$ everywhere off the discrete real poles $\beta_+ \in \mathbb{Z} + \frac12$.
   - Moreover, at any fixed $s \in \mathbb{C} \setminus [4m^2, \infty)$, there is a finite mass cutoff $\mu_{\max}(s)$ beyond which $s \notin \mathcal{B}(\mu_k)$ ($\Delta_E(s; \mu_k) < 0$), so every sufficiently heavy operator's subtraction term vanishes exponentially as $R \to \infty$. At finite $R$, the direct-block integral $\mathcal{I}_{\mathrm{dir}}^{(k)}(\Delta, \ell)$ decays exponentially in $\hat\Delta_k$ via the $t$-channel radial OPE convergence $|\rho_t(z)|, |\bar\rho_t(\bar z)| < 1$ on $(0, 1)^2$.
2. **Correlator-level resummation of Form III (no OPE decomposition of heavy continuum required):**
   Define the linear boundary $\bar z = 1$ monodromy operators acting on $\mathrm{dDisc}_t[\mathcal{G}_{\mathrm{conn}}^{\mathrm{heavy}}]$ (where $\mathcal{G}_{\mathrm{conn}}^{\mathrm{heavy}}$ is $\mathcal{G}_{\mathrm{conn}}$ minus the finitely many light bound-state blocks):
   $$\mathcal{C}_t[\mathcal{G}] \equiv \frac{1}{2}\big(\mathcal{M}_{\bar z = 1}^\circlearrowleft + \mathcal{M}_{\bar z = 1}^\circlearrowright\big)\mathrm{dDisc}_t[\mathcal{G}], \qquad \mathcal{S}_t[\mathcal{G}] \equiv \frac{1}{2i}\big(\mathcal{M}_{\bar z = 1}^\circlearrowleft - \mathcal{M}_{\bar z = 1}^\circlearrowright\big)\mathrm{dDisc}_t[\mathcal{G}]. \tag{6.3}$$
   Since each $t$-channel block $G_{\hat\ell_k, \hat\Delta_k}(1-z, 1-\bar z)$ multiplied by $((1-z)(1-\bar z))^{-\Delta_\phi}$ is an exact eigenfunction of $\mathcal{M}_{\bar z = 1}^{\circlearrowleft/\circlearrowright}$ with eigenvalue $e^{\pm 2i\alpha_k}$, acting with (6.3) multiplies the $k$-th term by $\cos(2\alpha_k)$ and $\sin(2\alpha_k)$ respectively, yielding Theorem 3 verbatim! In the Regge limit $z = \sigma e^{-t}, \bar z = \sigma e^t \to 0$, the direct block scales as $G_{\ell, \Delta}(z,\bar z) \sim \sigma^\Delta$, so the correlator-level integral against $\mathcal{C}_t, \mathcal{S}_t$ converges at $\sigma \to 0$ whenever $\operatorname{Re}\Delta > J_0^{(2)} + d - 1$ (where $J_0^{(2)}$ is the Regge intercept on the double-continued sheet $\mathcal{G}^{\circlearrowleft\circlearrowleft}$; for any fixed $s \notin (-\infty, 0]$, $\operatorname{Re}\Delta = \frac{d}{2} + R\operatorname{Re}\sqrt{s} \to +\infty$, so this holds for all sufficiently large $R$ under any polynomial Regge bound on the double-monodromy sheet; alternatively, evaluating the per-operator Hybrid sum avoids any assumption on $\mathcal{G}^{\circlearrowleft\circlearrowleft}$ altogether).
3. **One-loop $\mathrm{AdS}_3$ bubble verification (Suite 6):**
   To verify the subtraction on a genuine two-particle left-hand cut $s \le 0$ with **zero light operators** below $2\Delta_\phi$, we test a 1-loop $\mathrm{AdS}_3$ bubble model whose $t$-channel double discontinuity arises solely from the infinite double-trace tower $\hat\Delta_n = 2\Delta_\phi + 2n + 2\delta$ ($n \ge 0$, $\delta = 0.17$, $\mu_n = \hat\Delta_n/R \ge 2m$). At $s = -5 \pm 0.5i$, the unsubtracted sum diverges as $1.09 \times 10^6$ ($R = 10.1$) and $1.84 \times 10^{10}$ ($R = 15.1$), while **both** Form I and the single operator-independent Form III factor cancel all 10 orders of magnitude, agree with each other to $1.2 \times 10^{-35}$, and converge cleanly as $O(1/R)$ ($14.2\% \to 9.3\%$, $R\cdot\text{rel} = 1.44 \to 1.41$) to the exact flat-space 1-loop bubble partial wave on both sides of the cut!

### 6.3 Low Spins ($\ell \le J_0$) and Contact Ambiguities

In a non-gravitational gapped QFT with Regge intercept $J_0 \le 1$, Caron-Huot's Lorentzian inversion formula (2.1) holds identically for all even spins $\ell \ge 2$. At $\ell = 0$ (if $J_0 \ge 0$), the full OPE density differs from the analytic continuation of $c_{\mathrm{conn}}^{t+u}(\Delta, \ell)$ to $\ell = 0$ solely by a finite contact/Regge-subtraction ambiguity $\Delta c_{\mathrm{contact}}(\Delta, 0) = P(\Delta(d-\Delta))\, c_c(\Delta, 0)$, which is a polynomial in $s$ with **no left-hand cut** and **no wrapped-contour divergence** (`arXiv:1703.00278`, Section 3; `arXiv:2312.02273`, Section 3). Crucially, our direct-block subtraction $\Delta c_{\mathrm{sub}}(\Delta, \ell)$ does **not** suffer from the $\ell > J_0$ barrier because $G_{0, \Delta}(z,\bar z) \sim \sigma^\Delta$ decays faster than any power of $\sigma$ as $\operatorname{Re}\Delta \to +\infty$ (and every per-operator integral $\mathcal{I}_{\mathrm{dir}}^{(k)}(\Delta, 0)$ decays as $\sigma^{2\Delta_\phi + \operatorname{Re}\Delta - d - 1}$ at $\sigma \to 0$). Thus the exact same formula applies cleanly to all even spins $\ell \ge 0$, including $\ell = 0$.

---

## 7. Summary of Independent Verification (`verify_all.py`)

All analytic theorems and numerical convergence assertions were independently verified by `verify_all.py` (using arbitrary-precision `mpmath` and scaled radial conformal block recursions); complete output is stored in `verification_output.txt`.

| Suite | Scope | Key Quantitative Verification | Status |
| :--- | :--- | :--- | :--- |
| **Suite 1** | Exact finite-$R$ identities (`dps=50`) | DLMF 15.8.4 ($< 10^{-35}$), $\kappa$ reflection ($< 10^{-40}$), $T_1(1-h)/T_1(h)$ ($< 10^{-30}$), Form I$-$III trig ($< 10^{-40}$), sheet-2 exponent ($< 10^{-40}$), shadow ratio $R_0 \equiv 1$ & $R_2 - 1 = O(R^{-3})$ | PASS |
| **Suite 2** | Spurious poles ($d=2..6$) & $d=3$ (A.13) | $G_{\Delta+1-d,\ell+d-1}/(r^{-1} G_{\ell,\Delta}) = -1$ to $< 10^{-6}$ across $d=2,3,4,5,6$, $\ell=0,2$; Caron-Huot $d=3$ eq. (A.13) monodromy to $< 10^{-25}$ | PASS |
| **Suite 3** | $d=2$ heavy scalar ($\mu=3.1$, $\ell=0,2$) | Safe + both LHC sides ($s = -10\pm i, -20\pm 0.5i$) across $R=10.1, 20.1, 30.1$ (cancels up to $1.73\times 10^{22}$ divergence to $O(1/R)$) + exact cut lips $s=-10\pm i0$ ($\epsilon=0^+$) | PASS |
| **Suite 4** | $d=2$ light scalar ($\mu=1.5, 0.4$) | Positive LHC ($s = 0.5\pm 0.3i, 1.0\pm 1.5i$) & negative LHC ($s=-5\pm 0.5i$, cancels up to $4.88\times 10^{69}$ divergence down to $5.2\%$); both Form I and Form III converge cleanly on both sides | PASS |
| **Suite 5** | $d=2$ spinning exchange ($\hat\ell=2, \ell=2$) | Exact $r_A = r_B$ to $< 10^{-30}$; clean $O(1/R)$ convergence on both sides of LHC ($R=12.1, 24.1$) | PASS |
| **Suite 6** | $d=2$ 1-loop $\mathrm{AdS}_3$ bubble ($s \le 0$) | Genuine two-particle cut (no light states $< 2\Delta_\phi$); cancels $1.84\times 10^{10}$ divergence at $R=15.1$ to $9.2\%$ ($O(1/R)$); Form I & operator-independent Form III agree to $1.19\times 10^{-35}$ | PASS |
| **Suite 7** | $d=4$ ($\mathrm{AdS}_5/\mathrm{CFT}_4 \to 5\text{D}$) | Exact Dolan–Osborn inversion ($\ell=0,2$, $R=12.1, 20.1$); safe + both LHC sides converge cleanly as $O(1/R)$ | PASS |
| **Suite 8** | $d=3$ (odd $d$: $\mathrm{AdS}_4/\mathrm{CFT}_3 \to 4\text{D}$) | Universal $r^{-1}_{\Delta-2,\ell+2}$ + $\alpha_k^{(3)} = \alpha_k + \frac{\pi}{2}$ cancels divergence on both sides of 4D log LHC ($s=-6\pm 0.4i$, $R=5.1, 7.1, 9.1$) with $R\cdot\text{rel} = 1.20$ ($\ell=0$) & $2.32$ ($\ell=2$) | PASS |
| **Suite 9** | Global exponent & saddle bounds | Confirms $\Delta_E < 0$ in safe region, $\max\Delta_E/(\pi y) = 0.4056 < 1$ via finite-$R$ $T_1/T_2$, global saddle $\Delta_E - \pi\operatorname{Im}\sqrt{s} < 0$ across $\mu \in [0.05, 3.1]$, and exact slope $2\arccos(\mu/\sqrt{4-s_0})$ to $5.5\times 10^{-19}$ | PASS |

---

## 8. Verified References

Every reference listed below was opened and directly verified during this work:

1. B. C. van Rees and X. Zhao, *Flat-space Partial Waves From Conformal OPE Densities*, JHEP (2024), https://arxiv.org/abs/2312.02273
2. B. C. van Rees and X. Zhao, *QFT in AdS instead of LSZ*, Phys. Rev. Lett. **130**, 191601 (2023), https://arxiv.org/abs/2210.15683
3. S. Caron-Huot, *Analyticity in Spin in Conformal Theories*, JHEP **09** (2017) 078, https://arxiv.org/abs/1703.00278
4. J. Liu, E. Perlmutter, V. Rosenhaus, and D. Simmons-Duffin, *$d$-dimensional SYK, AdS Loops, and $6j$ Symbols*, JHEP **03** (2019) 052, https://arxiv.org/abs/1808.00612
5. C. Sleight and M. Taronna, *Anomalous Dimensions from Crossing Kernels*, JHEP **11** (2018) 089, https://arxiv.org/abs/1807.05941
6. R. Gopakumar and A. Sinha, *On the Polyakov-Mellin bootstrap*, JHEP **12** (2018) 040, https://arxiv.org/abs/1809.10975
7. S. Komatsu, M. F. Paulos, B. C. van Rees, and X. Zhao, *Landau diagrams in AdS and S-matrices from conformal correlators*, JHEP **11** (2020) 046, https://arxiv.org/abs/2007.13745
8. L. Córdova, Y. He, and M. F. Paulos, *From Conformal Correlators to Analytic S-matrices: CFT$_1$/QFT$_2$*, JHEP **08** (2022) 186, https://arxiv.org/abs/2203.10840
9. X. Zhou, *Recursion Relations in Witten Diagrams and Conformal Partial Waves*, JHEP **05** (2019) 006, https://arxiv.org/abs/1812.01006
