# Subtracting Crossed-Channel Contour Contributions in the AdS Partial-Wave Limit (PC-003378)

**Classification:** Partial result (exact proved finite-$R$ $T_1$-cancellation and monodromy constructions in $d = 2$ and $d = 4$, proved universal spurious-pole cancellation for all $d \ge 2$, restricted principal-series shadow-symmetry obstruction on $\operatorname{Re}\Delta = d/2$ with explicit off-cut counterexample, and conjectured / conditional / numerically supported extensions to odd $d$, even $d \ge 6$, non-integer $d$, and general gapped QFTs).

---

## 1. Executive Summary, Scope of Proved Results, and Conjectured Extensions

Let $\mathcal{G}_{\mathrm{conn}}(z,\bar z)$ be the connected boundary four-point function of identical massive scalar operators $\phi$ of scaling dimension $\Delta_\phi = m R$ in a gapped, non-gravitational quantum field theory on Euclidean/Lorentzian $\mathrm{AdS}_{d+1}$ of radius $R$ and boundary dimension $d \ge 2$. In the partial-wave conjecture of van Rees and Zhao (`arXiv:2312.02273`), the conformal partial-wave density $c_{\mathrm{conn}}(\Delta, \ell)$ evaluated at
$$\Delta(s) = \frac{d}{2} + R\sqrt{s} = \frac{d}{2} + i R x \qquad \big(\operatorname{Re}\sqrt{s} \ge 0,\; x = -i\sqrt{s}\big)$$
and normalized by the spin-zero contact diagram density $c_c(\Delta, 0)$ is expected to satisfy
$$\lim_{R \to \infty} \frac{c_{\mathrm{conn}}\!\left(\frac{d}{2} + R\sqrt{s},\, \ell\right)}{c_c\!\left(\frac{d}{2} + R\sqrt{s},\, 0\right)} = n_\ell^{(d)} f_\ell(s)$$
in the complex $s$-plane, where $f_\ell(s)$ is the flat-space partial wave of spin $\ell \in 2\mathbb{Z}_{\ge 0}$. Whenever $f_\ell(s)$ possesses a left-hand cut $s \in (-\infty, 4m^2 - t_0]$ induced by crossed-channel ($t$- and $u$-channel) exchange starting at mass-squared threshold $t_0 > 0$, the inversion contour wraps around the crossed-channel cut and generates an exponentially growing contribution $\sim e^{+R \Delta_E(s)}$ ($\Delta_E(s) > 0$) inside a bad region $\mathcal{B} \subset \mathbb{C}_s$ enveloping the entire left-hand cut, destroying the flat-space limit there.

This work establishes a **partial result** toward **PC-003378**, separating strictly what is **proved analytically** from what is **conjectured, assumed, or numerically supported**:

### 1.1 Proved Analytic Results

1. **Proposition 1 (Principal-Series Shadow-Symmetry Obstruction — Strictly on $\operatorname{Re}\Delta = d/2$).** *For any real-analytic modified partial-wave ratio $F_R(\Delta) = c^{\mathrm{sub}}(\Delta, \ell)/c_c(\Delta, 0)$ preserving the Euclidean shadow symmetry $c^{\mathrm{sub}}(d-\Delta, \ell) = \mathcal{S}_\ell(\Delta) c^{\mathrm{sub}}(\Delta, \ell)$, evaluation strictly **on** the principal series line $\Delta = \frac{d}{2} + i R y$ ($y > 0$) obeys $\overline{F_R(\frac{d}{2}+iRy)} = (1 + O(R^{-3})) F_R(\frac{d}{2}+iRy)$, so any pointwise limit taken **directly on** $\operatorname{Re}\Delta = d/2$ must be strictly real and cannot reproduce $\operatorname{Im} f_\ell(-y^2 \pm i0) \neq 0$.*
   - **Explicit withdrawal of any general off-cut no-go:** This obstruction applies **only** to limits taken directly on $\operatorname{Re}\Delta = d/2$. It does **not** forbid shadow-symmetric real-analytic subtractions when the limit $R \to \infty$ is taken first at fixed $s$ off the cut ($\operatorname{Re}\sqrt{s} > 0$) before approaching either lip $s \to s_0 \pm i0$, as demonstrated by the explicit counterexample $F_R(\Delta) = w\tanh(Rw)$ with $w = (\Delta - d/2)/R$ (Section 3.2, verified in Suite 1g). Separately, subtracting a full crossed-channel Polyakov–Regge block fails simply because it removes the crossed-channel double discontinuity and hence subtracts $f_{\ell, \mu_k}^{t+u}(s)$ itself even in the safe region.
2. **Theorem 2 (Exact Finite-$R$ Boundary-Data Subtraction in $d = 2$ and $d = 4$, and Universal Spurious-Pole Cancellation for All $d \ge 2$).** *Let $\{(\hat\Delta_k, \hat\ell_k, a_k^2)\}$ denote finite-$R$ crossed-channel ($t$-channel) primary OPE data of $\mathcal{G}_{\mathrm{conn}}$, with twist $\hat\tau_k = \hat\Delta_k - \hat\ell_k$ ($\hat\ell_k \in 2\mathbb{Z}_{\ge 0}$), half-twist phase $\alpha_k = \pi(\frac{\hat\tau_k}{2} - \Delta_\phi)$, and dimension-shifted phase*
   $$\alpha_k^{(d)} \equiv \alpha_k + \frac{d - 2}{2}\pi = \pi\!\left(\frac{\hat\tau_k + d - 2}{2} - \Delta_\phi\right).$$
   *Define the finite-$R$ boundary-data subtraction (using zero flat-space input):*
   $$\Delta c_{\mathrm{sub}}^{\mathrm{I}}(\Delta, \ell) \equiv -\sum_k \Lambda_{k, d}^{\mathrm{I}}(\Delta, \ell)\,\mathcal{I}_{\mathrm{dir}}^{(k)}(\Delta, \ell),$$
   *where $\mathcal{I}_{\mathrm{dir}}^{(k)}(\Delta, \ell)$ is the Lorentzian inversion integral of the $k$-th crossed-channel block with the inverted conformal block $G_{\Delta+1-d, \ell+d-1}(z,\bar z)$ replaced by the **direct-channel conformal block** $G_{\ell, \Delta}(z,\bar z)$:*
   $$\mathcal{I}_{\mathrm{dir}}^{(k)}(\Delta, \ell) \equiv \kappa_{\Delta+\ell}\int_0^1 \frac{dz}{z^2}\int_0^1 \frac{d\bar z}{\bar z^2}\left|\frac{z-\bar z}{z\bar z}\right|^{d-2} G_{\ell, \Delta}(z,\bar z)\,\mathrm{dDisc}_t\!\left[\left(\frac{z\bar z}{(1-z)(1-\bar z)}\right)^{\Delta_\phi} a_k^2\, G_{\hat\ell_k, \hat\Delta_k}(1-z, 1-\bar z)\right]$$
   *(in Caron-Huot block normalization, or rescaled by $N_G(\ell, d)$ in `arXiv:2312.02273` normalization), and*
   $$\Lambda_{k, d}^{\mathrm{I}}(\Delta, \ell) \equiv r_{\Delta+1-d, \ell+d-1}^{-1}\,\frac{\sin\!\big(\pi\beta_+ - \alpha_k^{(d)}\big)}{\sin\!\big(\pi\beta_+ + \alpha_k^{(d)}\big)}, \qquad \beta_+ \equiv \frac{\Delta - \ell - d + 2}{2},$$
   *with $r_{\Delta+1-d, \ell+d-1}$ Caron-Huot's exact spurious-pole residue ratio (`arXiv:1703.00278`, eq. (A.11)):*
   $$r_{\Delta+1-d, \ell+d-1}^{-1} = \frac{\Gamma\!\left(\ell+\frac{d-2}{2}\right)\Gamma\!\left(\ell+\frac{d}{2}\right)}{\Gamma(\ell+d-2)\Gamma(\ell+1)}\,\frac{\Gamma(\Delta+2-d)\Gamma(\Delta-1)}{\Gamma\!\left(\Delta-\frac{d}{2}\right)\Gamma\!\left(\Delta-\frac{d-2}{2}\right)}\,\pi\tan(\pi\beta_+)\,\kappa_{2\beta_+}.$$
   *Then $c_{\mathrm{conn}}^{\mathrm{sub,I}}(\Delta, \ell) \equiv c_{\mathrm{conn}}(\Delta, \ell) - \Delta c_{\mathrm{sub}}^{\mathrm{I}}(\Delta, \ell)$ satisfies:*
   - *(a) **Universal finite-$R$ spurious-pole cancellation (proved for all $d \ge 2$, even, odd, or continuous):** In every dimension $d \ge 2$, the subtracted kernel $G_{\Delta+1-d, \ell+d-1}^{\mathrm{CH}}(z,\bar z) + \Lambda_{k, d}^{\mathrm{I}}(\Delta, \ell) G_{\ell, \Delta}^{\mathrm{CH}}(z,\bar z)$ cancels every simple spurious pole at $\beta_+ = n + \frac12$ ($n \in \mathbb{Z}_{\ge 1}$) identically at finite $R$.*
   - *(b) **Exact finite-$R$ cancellation of the wrapped-contour $T_1$ branch (proved for $d = 2$ and $d = 4$, scalar and spinning crossed-channel primaries $\hat\ell_k \in 2\mathbb{Z}_{\ge 0}$, and finite sums thereof):** In $d = 2$ and $d = 4$, every 1D crossing integral $\Omega(1-\beta_+, \hat h, p_d) = T_1(1-\beta_+) + T_2(1-\beta_+)$ cancels its $T_1(1-\beta_+)$ term identically at all finite $R$, leaving $T_2(1-\beta_+) + \Lambda_{k,d}^{\mathrm{I}} T_2(\beta_+)$, while preserving real-analyticity $F_R^{\mathrm{sub,I}}(\Delta^*) = \overline{F_R^{\mathrm{sub,I}}(\Delta)}$.*
3. **Proposition 3 (Exact Algebraic Monodromy Form III Identities and Limiting Saddle Slopes in $d = 2, 4$).** *Replacing $\tan(\pi\beta_+)\frac{\sin(\pi\beta_+ - \alpha_k^{(d)})}{\sin(\pi\beta_+ + \alpha_k^{(d)})}$ by $\tan(\pi\beta_+)\cos(2\alpha_k^{(d)}) - \sin(2\alpha_k^{(d)})$ eliminates all $\alpha_k$-dependent denominators, satisfies the exact trigonometric difference identity (4.15) with $O(e^{-2\pi|\operatorname{Im}\beta_+|})$ suppression, and resums any finite crossed-channel sum into the correlator-level boundary $\bar z = 1$ monodromy operators $\mathcal{C}_t[\mathcal{G}_{\mathrm{conn}}]$ and $\mathcal{S}_t[\mathcal{G}_{\mathrm{conn}}]$:*
   $$\Delta c_{\mathrm{sub}}^{\mathrm{III}}(\Delta, \ell) = -(-1)^{d-2}\tilde{r}_d(\Delta,\ell)\,\kappa_{\Delta+\ell}\int_{(0,1)^2}\frac{dz\,d\bar z}{z^2\bar z^2}\left|\frac{z-\bar z}{z\bar z}\right|^{d-2} G_{\ell,\Delta}(z,\bar z)\Big[\tan(\pi\beta_+)\,\mathcal{C}_t[\mathcal{G}_{\mathrm{conn}}] - \mathcal{S}_t[\mathcal{G}_{\mathrm{conn}}]\Big],$$
   *where $\tilde{r}_d(\Delta, \ell) \equiv r_{\Delta+1-d, \ell+d-1}^{-1}/\tan(\pi\beta_+)$. For the exact quadratic saddle-point equation $v\sqrt{s} + u\mu = 2m$ ($u^2 + v^2 = 1$) of the crossing integral, we prove analytically in the two limiting regimes that (i) along the positive left-hand cut $s_0 \in (0, 4m^2 - \mu^2)$, $\Delta_E(s_0 + i0; \mu) = 0$ with exact normal derivative $\partial_{\operatorname{Im}\sqrt{s}}\Delta_E(s_0 + i0^+; \mu) = 2\arccos(\mu/\sqrt{4m^2 - s_0}) < \pi$; and (ii) on the negative left-hand cut $s = -y^2$ at large $y$, $\Delta_E(-y^2; \mu) = \pi y - 2\mu\log y + O(1) < \pi y$.*

### 1.2 Conjectures, Assumptions, and Numerically Supported Statements (Not Proved Theorems)

To maintain strict mathematical precision, the following extensions are **explicitly not proved theorems** here and are labeled as conjectures, assumptions, or numerically supported results:

1. **Conjecture 2.1 (Extension of Theorem 2(b) to Odd $d$, Even $d \ge 6$, and Non-Integer $d$):** Our exact algebraic $T_1$-cancellation proof relies on the cancellation of $(\bar z - z)$ factors in $d = 2$ and $d = 4$; for even $d = 2m \ge 6$, the inversion measure $(\bar z - z)^{2m-2}$ does not cancel the product of $(\bar z - z)^{-(2m-3)}$ denominators from both Dolan–Osborn blocks (leaving $(\bar z - z)^{4-2m}$), and for odd or non-integer $d$, blocks do not factorize into $\mathrm{SL}(2,\mathbb{R})$ products. That $\Delta c_{\mathrm{sub}}^{\mathrm{I}}$ (and $\Delta c_{\mathrm{sub}}^{\mathrm{III}}$) achieves wrapped-contour cancellation and recovers $n_\ell^{(d)} f_\ell(s)$ for odd $d$ (such as $d = 3$), even $d \ge 6$, and non-integer $d$ is therefore stated as a **conjecture**, supported by proved universal spurious-pole cancellation for all $d \ge 2$, the exact dimension-shifted phase $\alpha_k^{(d)}$ matching both the inversion measure and `arXiv:2312.02273` eq. (4.11), Caron-Huot's eq. (A.13) monodromy, and direct numerical $O(1/R)$ convergence in $d = 3$ ($\ell = 0, 2$, Suite 8).
2. **Assumption A (Two-Saddle Contour Dominance):** Even in $d = 2$ and $d = 4$, concluding that $\lim_{R\to\infty} c_{\mathrm{conn}}^{\mathrm{sub,I}}/c_c = n_\ell^{(d)} f_\ell(s)$ globally in the complex $s$-plane relies on the **assumption** (following `arXiv:2312.02273` Appendix C) that the large-$R$ asymptotics of $\Omega(1-\beta_+, \hat h, p_d)$ and $\Omega(\beta_+, \hat h, p_d)$ are governed by the two quadratic saddle points $u_\pm(s, \mu_k)$ with no competing saddle or endpoint contribution, so that $T_2(1-\beta_+)$ reproduces $n_\ell^{(d)} f_\ell(s)$ and $\Lambda_{k,d}^{\mathrm{I}} T_2(\beta_+)$ is exponentially subdominant. We do not give a global Lefschetz-thimble proof; this assumption is supported numerically across Suites 3–7 and 9.
3. **Numerically Supported Bound B (Global Inequality $\Delta_E(s; \mu) < \pi|\operatorname{Im}\sqrt{s}|$ Away from the Two Limiting Regimes):** Away from the proved positive-LHC threshold ($\operatorname{Im}\sqrt{s} \to 0^+$) and large-$y$ negative-LHC ($y \to \infty$) limits, the strict inequality $\Delta_E(s; \mu) < \pi|\operatorname{Im}\sqrt{s}|$ required for Form III to match Form I throughout the left-hand-cut bad region is **numerically supported** on a finite grid ($\mu \in [0.05, 3.1]$, $\operatorname{Re}(s) < 4m^2 - \mu^2$, $\operatorname{Im}(s) \in [10^{-4}, 10]$; Suite 9b–9c), rather than proved globally.
4. **Assumption C (Interchange of $R \to \infty$ with the Infinite Crossed-Channel Operator Sum):** For general gapped QFTs with an infinite multi-particle crossed-channel spectrum, interchanging $\lim_{R\to\infty}$ with $\sum_k$ (and justifying correlator-level resummation of $\mathcal{C}_t[\mathcal{G}_{\mathrm{conn}}], \mathcal{S}_t[\mathcal{G}_{\mathrm{conn}}]$ in Form III) is **assumed** rather than proved; we prove uniform operator-independent bounds on the trigonometric coefficients and verify convergence numerically on a 1-loop $\mathrm{AdS}_3$ bubble double-trace tower (Suite 6).

All nine verification suites in `verify_all.py` pass independently; full output is recorded in `verification_output.txt`.

---

## 2. Setup, Conventions, and Origin of the Wrapped-Contour Divergence

We follow the exact conventions of van Rees and Zhao (`arXiv:2312.02273`, Sections 2–7 and Appendices B–C) and Caron-Huot (`arXiv:1703.00278`, Section 3 and Appendix A).

### 2.1 Conformal Partial-Wave Expansion and Lorentzian Inversion

For four identical scalar primaries $\phi$ of scaling dimension $\Delta_\phi = m R$ in a $d$-dimensional CFT ($d \ge 2$), the Euclidean four-point function $\mathcal{G}(z,\bar z) = 1 + \mathcal{G}_{\mathrm{conn}}(z,\bar z) + \mathcal{G}_{\mathrm{disc}}^{(t+u)}(z,\bar z)$ admits the principal-series expansion (`arXiv:2312.02273`, eq. (3.10)):
$$\mathcal{G}(z,\bar z) = 1 + \sum_{\ell \in 2\mathbb{Z}_{\ge 0}} \int_{\frac{d}{2} - i\infty}^{\frac{d}{2} + i\infty} \frac{d\Delta}{2\pi i}\, c(\Delta, \ell)\, G_{\Delta, \ell}(z,\bar z),$$
where $c(\Delta, \ell) = \rho(\Delta, \ell)\, K_{d-\Delta, \ell}$ is the OPE density, with shadow-symmetric spectral density $\rho(d-\Delta, \ell) = \rho(\Delta, \ell)$ and Euclidean shadow coefficient (`arXiv:2312.02273`, eq. (3.11)):
$$K_{\Delta, \ell} = \frac{\pi^{d/2}\,\Gamma\!\left(\Delta - \frac{d}{2}\right)\Gamma(\Delta + \ell - 1)\,\Gamma\!\left(\frac{d - \Delta + \ell}{2}\right)^2}{\Gamma(\Delta - 1)\,\Gamma(d - \Delta + \ell)\,\Gamma\!\left(\frac{\Delta + \ell}{2}\right)^2}.$$
We track explicitly the relative conformal-block normalization between Caron-Huot (`arXiv:1703.00278`, eq. (A.7)–(A.8)) and van Rees–Zhao (`arXiv:2312.02273`, eq. (3.5)–(3.10)): in Caron-Huot's normalization,
$$G_{\ell, \Delta}^{\mathrm{CH}}(z,\bar z) \underset{0 < z \ll \bar z \ll 1}{\sim} z^{\frac{\Delta-\ell}{2}} \bar z^{\frac{\Delta+\ell}{2}} \quad \Longleftrightarrow \quad G_{\ell, \Delta}^{\mathrm{CH}}(z,\bar z) = N_G(\ell, d)\, (z\bar z)^{\Delta/2}\big(P_\ell^{(d)}(x) + O(z\bar z)\big),$$
where $x = \frac{1}{2}(\sqrt{z/\bar z} + \sqrt{\bar z/z})$, $P_\ell^{(d)}(1) = 1$, and
$$N_G(\ell, d) \equiv \frac{2^{3-d}\sqrt{\pi}\,\Gamma(\ell+d-2)}{\Gamma\!\left(\frac{d-1}{2}\right)\Gamma\!\left(\ell+\frac{d-2}{2}\right)}.$$
Note that $N_G(0, d) = 1$ for $d \in \{2, 3, 4\}$ (with $N_G(\ell, 2) = 2$ for $\ell > 0$ via the two symmetric terms, $N_G(\ell, 3) = \frac{\sqrt{\pi}\Gamma(\ell+1)}{\Gamma(\ell+1/2)}$, $N_G(\ell, 4) = \ell + 1$). Converting between the two block normalizations simply rescales $c^{\mathrm{vRZ}}(\Delta, \ell) = N_G(\ell, d)\, c^{\mathrm{CH}}(\Delta, \ell)$ while leaving the ratio of the subtracted term to the unsubtracted term invariant.

For identical external scalars, Caron-Huot's Lorentzian inversion formula (`arXiv:1703.00278`, eq. (3.1); `arXiv:2312.02273`, eq. (5.4)) gives $c_{\mathrm{conn}}(\Delta, \ell) = 2 c_{\mathrm{conn}}^t(\Delta, \ell)$ for all even spins $\ell > J_0$ (where $J_0$ is the Regge intercept; in a non-gravitational gapped QFT with $J_0 \le 1$, this holds for all even $\ell \ge 2$, and for $\ell = 0$ up to a polynomial contact ambiguity discussed in Section 6.3):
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
However, as analyzed in `arXiv:2312.02273` Sections 6–7 and Appendix C, when $s$ crosses the Stokes line associated with the crossed-channel branch cut $s \le 4m^2 - \mu_k^2$, the steepest-descent deformation of the inversion contour must wrap around the branch point at $z = 1$ (or $\bar z = 1$), picking up a **second saddle point on sheet 2** of the inverted conformal block $G_{\Delta+1-d, \ell+d-1}(z,\bar z)$. Across the anti-Stokes boundary $\partial\mathcal{B}(\mu_k)$, this sheet-2 saddle dominates over the physical saddle by an exponentially growing factor $e^{+R\Delta_E(s; \mu_k)}$ ($\Delta_E > 0$). Inside $\mathcal{B}(\mu_k)$ — which contains the entire left-hand cut $s \in (-\infty, 4m^2 - \mu_k^2]$ — the ratio $c_{\mathrm{conn}}/c_c$ oscillates and diverges exponentially, obscuring both lips $f_\ell(s_0 \pm i0)$ of the cut.

---

## 3. Principal-Series Shadow-Symmetry Obstruction (Restricted to $\operatorname{Re}\Delta = d/2$) and Off-Cut Counterexample

### 3.1 Proposition 1 (Obstruction Strictly on the Principal Series $\operatorname{Re}\Delta = d/2$)

**Proposition 1.** *Let $F_R(\Delta) = c^{\mathrm{sub}}(\Delta, \ell)/c_c(\Delta, 0)$ be any modified partial-wave density normalized by $c_c(\Delta, 0)$ that is:*
1. *Real-analytic: $F_R(\Delta^*) = \overline{F_R(\Delta)}$ for $\Delta$ away from its poles; and*
2. *Shadow-symmetric: $c^{\mathrm{sub}}(\Delta, \ell) = \rho^{\mathrm{sub}}(\Delta, \ell)\, K_{d-\Delta, \ell}$ with $\rho^{\mathrm{sub}}(d - \Delta, \ell) = \rho^{\mathrm{sub}}(\Delta, \ell)$.*

*Then strictly **on** the principal series line $\Delta = \frac{d}{2} + i R y$ ($y > 0$, corresponding to $s = -y^2 < 0$ directly on the negative real axis),*
$$\overline{F_R\!\left(\frac{d}{2} + i R y\right)} = R_\ell\!\left(\frac{d}{2} + i R y\right) F_R\!\left(\frac{d}{2} + i R y\right), \qquad R_\ell(\Delta) \equiv \frac{K_{\Delta, \ell}/K_{d-\Delta, \ell}}{K_{\Delta, 0}/K_{d-\Delta, 0}}. \tag{3.1}$$
*Moreover, $R_0(\Delta) \equiv 1$ identically, and for every fixed even $\ell \ge 2$ and fixed $y > 0$, $R_\ell(\frac{d}{2} + i R y) = 1 + O(R^{-3})$ as $R \to \infty$. Consequently, if the pointwise limit $\lim_{R \to \infty} F_R(\frac{d}{2} + i R y)$ exists directly on $\operatorname{Re}\Delta = d/2$, it must be **strictly real**, and therefore cannot equal a cut-lip value $n_\ell^{(d)} f_\ell(-y^2 \pm i0)$ with nonzero imaginary part.*

*Proof.* Since $c_c(\Delta, 0) = \rho_c(\Delta, 0)\, K_{d-\Delta, 0}$ with $\rho_c(d-\Delta, 0) = \rho_c(\Delta, 0)$, the shadow transformation $\Delta \mapsto d - \Delta$ acts on $F_R(\Delta) = \frac{\rho^{\mathrm{sub}}(\Delta, \ell) K_{d-\Delta, \ell}}{\rho_c(\Delta, 0) K_{d-\Delta, 0}}$ by
$$F_R(d - \Delta) = \frac{K_{\Delta, \ell}/K_{d-\Delta, \ell}}{K_{\Delta, 0}/K_{d-\Delta, 0}}\, F_R(\Delta) = R_\ell(\Delta)\, F_R(\Delta).$$
Substituting the explicit formula for $K_{\Delta, \ell}$ and using the Legendre duplication identity for Pochhammer symbols $(2a)_{2m} = 4^m (a)_m (a + \frac12)_m$ with $\ell = 2m \in 2\mathbb{Z}_{\ge 0}$ yields the exact rational expression
$$\frac{K_{\Delta, \ell}}{K_{\Delta, 0}} = \frac{(\Delta - 1)_\ell}{(d - \Delta)_\ell}\,\frac{\left(\frac{d - \Delta}{2}\right)_{\ell/2}^2}{\left(\frac{\Delta}{2}\right)_{\ell/2}^2} = \frac{\Delta - 1}{\Delta + \ell - 1}\prod_{j=0}^{\ell/2 - 1} \frac{(\Delta + 2j + 1)(d - \Delta + 2j)}{(\Delta + 2j)(d - \Delta + 2j + 1)}.$$
Setting $\Delta = \frac{d}{2} + u$ ($u = i R y$, so $d - \Delta = \frac{d}{2} - u$), each factor in $R_\ell(\frac{d}{2} + u) = \frac{K_{\frac{d}{2}+u, \ell}/K_{\frac{d}{2}+u, 0}}{K_{\frac{d}{2}-u, \ell}/K_{\frac{d}{2}-u, 0}}$ expands at large $|u|$ as
$$\frac{\frac{d}{2}-1+u}{\frac{d}{2}+\ell-1+u}\cdot\frac{\frac{d}{2}+\ell-1-u}{\frac{d}{2}-1-u} = 1 - \frac{2\ell}{u} + O(u^{-2}), \qquad \left[\frac{(\frac{d}{2}+2j+1+u)(\frac{d}{2}+2j-u)}{(\frac{d}{2}+2j+u)(\frac{d}{2}+2j+1-u)}\right]^2 = 1 + \frac{4}{u} + O(u^{-2}).$$
Multiplying the prefactor by the $\ell/2$ product factors cancels the $O(u^{-1})$ term identically ($-2\ell + 4\cdot\frac{\ell}{2} = 0$). Moreover, $R_\ell(\frac{d}{2}+u)\, R_\ell(\frac{d}{2}-u) \equiv 1$ identically by construction, so $\log R_\ell(\frac{d}{2}+u)$ is strictly odd in $u$ and its $O(u^{-2})$ coefficient vanishes identically as well, leaving $R_\ell(\frac{d}{2} + i R y) = 1 + O(R^{-3})$ (verified at $R = 20, 40$ across $d = 2, 3, 4$ in Suite 1f of `verify_all.py`).

On the principal series $\Delta = \frac{d}{2} + i R y$, we have $d - \Delta = \frac{d}{2} - i R y = \Delta^*$. Combining real-analyticity $F_R(\Delta^*) = \overline{F_R(\Delta)}$ with shadow symmetry gives eq. (3.1): $\overline{F_R(\frac{d}{2}+iRy)} = (1 + O(R^{-3})) F_R(\frac{d}{2}+iRy)$. Thus $\operatorname{Im} F_R(\frac{d}{2}+iRy) = O(R^{-3}) |F_R(\frac{d}{2}+iRy)|$, proving Proposition 1. $\square$

### 3.2 Scope Limitation and Explicit Off-Cut Counterexample ($F_R(\Delta) = w\tanh(Rw)$)

**Important clarification:** Proposition 1 does **not** constitute a general no-go theorem forbidding shadow-symmetric subtractions for the flat-space partial-wave limit. In the partial-wave limit of `arXiv:2312.02273`, the target is to fix $s \in \mathbb{C} \setminus (-\infty, 4m^2 - t_0]$ strictly **off** the cut (so $\operatorname{Re}\sqrt{s} > 0$, hence $\operatorname{Re}\Delta > d/2$), take $R \to \infty$ **first**, and only afterward approach either lip $s \to s_0 \pm i0$. In this order of limits ($\lim_{\epsilon \to 0^+} \lim_{R \to \infty}$), a real-analytic, shadow-symmetric family **can** converge to a function with a non-trivial left-hand cut across $s < 0$!

**Explicit Counterexample 1.1.** Define
$$F_R(\Delta) \equiv w\,\tanh(R w), \qquad w \equiv \frac{\Delta - d/2}{R}. \tag{3.2}$$
This family satisfies all hypotheses of Proposition 1 (for $\ell = 0$, where $R_0 \equiv 1$):
1. *Real-analyticity:* $F_R(\Delta^*) = w^*\tanh(R w^*) = \overline{F_R(\Delta)}$.
2. *Exact shadow symmetry:* Under $\Delta \mapsto d - \Delta$, we have $w \mapsto -w$, so $F_R(d - \Delta) = (-w)\tanh(-Rw) = w\tanh(Rw) = F_R(\Delta)$ identically.
3. *Off-cut $R \to \infty$ limit followed by $s \to s_0 \pm i0$:* For any fixed $s \in \mathbb{C} \setminus (-\infty, 0]$, $w = \sqrt{s}$ has $\operatorname{Re}(w) > 0$, so $\tanh(Rw) = 1 + O(e^{-2R\operatorname{Re}\sqrt{s}}) \to 1$ as $R \to \infty$. Thus $\lim_{R\to\infty} F_R(\frac{d}{2} + R\sqrt{s}) = \sqrt{s}$ everywhere off the cut $s \le 0$, and approaching either lip $s = -y^2 \pm i\epsilon$ ($\epsilon \to 0^+$) yields $\pm i y$ with nonzero discontinuity $\operatorname{Disc}_s(\sqrt{s})|_{s = -y^2} = 2iy \neq 0$ (verified numerically in Suite 1g of `verify_all.py`).
4. *Behavior directly on $\operatorname{Re}\Delta = d/2$:* Setting $\Delta = \frac{d}{2} + i R y$ ($w = iy$, $y > 0$) gives $F_R(\frac{d}{2} + iRy) = -y\tan(Ry) \in \mathbb{R}$, which is strictly real (consistent with Proposition 1) and oscillates with dense poles without converging to $\pm iy$ as $R \to \infty$.

**Contrast with full Polyakov–Regge subtraction and with Forms I & III:**
- Subtracting a full crossed-channel Polyakov–Regge block $P_{\hat\Delta_k, \hat\ell_k}^{(t+u)}$ fails for a separate, elementary reason unrelated to shadow symmetry: it has the same $t$- and $u$-channel double discontinuity as the exchanged operator $\mathcal{O}_k$, so subtracting it removes the physical flat-space partial wave $f_{\ell, \mu_k}^{t+u}(s)$ itself even in the safe region (leaving $0$ for a tree-level exchange).
- Our subtractions (Forms I and III below) break $\Delta \leftrightarrow d - \Delta$ shadow symmetry while preserving real-analyticity; as a consequence, they avoid poles along $\operatorname{Re}\Delta = d/2$ and converge not only off the cut ($\operatorname{Re}\sqrt{s} > 0$) but even directly on the negative-LHC cut lips $s = -y^2 \pm i0$ ($\operatorname{Re}\Delta = d/2$, Suite 3).

---

## 4. Exact Finite-$R$ Construction and Proofs in $d = 2$ and $d = 4$

We give two independent exact derivations in $d = 2$ (first an exact finite-$R$ hypergeometric cancellation proof of the $T_1$ branch, and second a geometric sheet-2 monodromy derivation yielding Form III) and then prove the exact extension to $d = 4$ (and identify precisely where the algebraic factorization stops at $d = 6$).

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

**Spinning crossed-channel exchange ($\hat\ell_k \in 2\mathbb{Z}_{\ge 0}$):** Since $\hat{\bar h}_k - \hat h_k = \hat\ell_k \in 2\mathbb{Z}$, we have $\pi(\hat{\bar h}_k - p) = \alpha_k + \hat\ell_k \pi \equiv \alpha_k \pmod{2\pi}$. Thus BOTH $\Omega_{1-h, \hat h_k, \Delta_\phi}$ and $\Omega_{1-h, \hat{\bar h}_k, \Delta_\phi}$ in (4.1) share the **exact same** subtraction factor $\Lambda_2^{\mathrm{I}}(h; \alpha_k)$. Replacing $\Omega(1-h) \to \Omega(1-h) + \Lambda_2^{\mathrm{I}}(h; \alpha_k)\Omega(h)$ in (4.1) therefore replaces the inverted block $G_{\Delta-1, \ell+1}^{(2)}(z,\bar z)$ by
$$G_{\Delta-1, \ell+1}^{(2)}(z,\bar z) + \Lambda_2^{\mathrm{I}}(h; \alpha_k)\, G_{\ell, \Delta}^{(2)}(z,\bar z),$$
which proves Theorem 2(b) verbatim in $d = 2$ for every scalar and spinning crossed-channel primary (and any finite sum thereof), preserving real-analyticity $F_R^{\mathrm{sub,I}}(\Delta^*) = \overline{F_R^{\mathrm{sub,I}}(\Delta)}$.

**Large-$R$ asymptotics (under Assumption A — two-saddle dominance):**
1. In (4.2), the ${}_4F_3(1)$ representation splits $\Omega(1-h, h', p)$ into the sum of residues at the two pole towers of its Mellin–Barnes representation (`arXiv:1808.00612`, Section 4): $T_2(1-h, h', p)$ carries the physical $s$-channel double-trace poles $\Gamma(p - h)^2$, whereas $T_1(1-h, h', p)$ carries the spurious block poles $\Gamma(2-2h)$ at $h = n + \frac12$. Assuming the large-$R$ asymptotics are controlled by the two saddle points $z^\pm(x)$ of `arXiv:2312.02273` Appendix C (Assumption A), $T_2(1-h)$ matches the physical saddle $z^-(x)$ and reproduces $n_\ell^{(2)} f_\ell(s)$ on both sides of the left-hand cut, while $T_1(1-h)$ carries the sheet-2 Stokes saddle $z^+(x)$ with growth $e^{+R\Delta_E(s;\mu)}$ inside $\mathcal{B}(\mu)$.
2. By Stirling's formula, $|\Lambda_2^{\mathrm{I}}(h; \alpha)| = O(4^{-R\operatorname{Re}\sqrt{s}})$. Under Assumption A, $|\Lambda_2^{\mathrm{I}}(h; \alpha)\, \Omega(h) / T_2(1-h)| \sim e^{+R\Delta_E(s; \mu)}$ (exponentially vanishing in the safe region $\Delta_E < 0$, and canceling $T_1(1-h)$ identically inside $\mathcal{B}$), while the residual $\Lambda_2^{\mathrm{I}}(h; \alpha)\, T_2(h) / T_2(1-h)$ is exponentially suppressed in $\operatorname{Re}\sqrt{s} > 0$ (and even on the exact negative-LHC cut lips $s = -y^2 \pm i0$, verified numerically in Suites 3–6).

### 4.2 Proof II (Sheet-2 Homology / Monodromy Derivation & Exact Origin of Form III)

The geometric origin of the direct-block subtraction follows directly from the exact $z = 1$ monodromy of $\mathrm{SL}(2,\mathbb{R})$ blocks (DLMF 15.8.4) and leads immediately to Form III.

Define the $z = 1$ logarithmic monodromy partner of $k_{2a}(z)$:
$$\widetilde{k}_{2a}(z) \equiv \frac{\Gamma(2a)}{\Gamma(a)^2}\, z^a\, {}_2F_1(a, a; 1; 1-z).$$
By DLMF 15.8.4 (verified to $< 10^{-35}$ in Suite 1a):
$$\widetilde{k}_{2a}(z) = \frac{\tan(\pi a)}{2\pi}\, k_{2a}(z) + \frac{1}{2\pi^2 \kappa_{2a}}\, k_{2(1-a)}(z), \qquad \kappa_{2(1-a)}\,\kappa_{2a} = -\frac{1}{\pi^2\tan^2(\pi a)}. \tag{4.8}$$
Hence looping $z$ counter-clockwise ($\circlearrowleft$) or clockwise ($\circlearrowright$) around $z = 1$ acts on $k_{2a}(z)$ by
$$k_{2a}(z^{\circlearrowleft/\circlearrowright}) = k_{2a}(z) \mp 2\pi i\,\widetilde{k}_{2a}(z) = \big(1 \mp i\tan(\pi a)\big)\, k_{2a}(z) \mp \frac{i}{\pi\kappa_{2a}}\, k_{2(1-a)}(z). \tag{4.9}$$

In the Stokes contour deformation of `arXiv:2312.02273` (Fig. 11c), let $\mathcal{C}_0$ be the original contour $z \in [0, 1]$ for $\Omega(1-h, h', p) = \int_{\mathcal{C}_0} dz\, \mu(z)\, k_{2(1-h)}(z)\, (1-z)^{\alpha/\pi} \psi(1-z)$, where $\psi(1-z)$ is analytic at $z = 1$. When $\operatorname{Im} h > 0$ inside $\mathcal{B}$, looping counter-clockwise around $z = 1$ multiplies $(1-z)^{\alpha/\pi}$ by $e^{+2i\alpha}$ and transforms $k_{2(1-h)}(z)$ by (4.9) with $a = 1 - h$:
$$k_{2(1-h)}(z^\circlearrowleft) = \big(1 + i\tan(\pi h)\big)\, k_{2(1-h)}(z) + i\pi\tan^2(\pi h)\,\kappa_{2h}\, k_{2h}(z).$$
Forming the sheet-2 contour difference $\mathcal{J}_+ = \int_0^1 \big[\text{sheet 1} - \text{sheet 2}^\circlearrowleft\big]$ yields
$$J_{1,\mathrm{ccw}} \equiv \big(1 - e^{2i\alpha}(1 + i\tan(\pi h))\big)\,\Omega(1-h) - i\pi e^{2i\alpha}\tan^2(\pi h)\,\kappa_{2h}\,\Omega(h).$$
Because $\operatorname{Im} h > 0$ implies $\tan(\pi h) = i + O(e^{-2\pi\operatorname{Im} h})$, we have $1 + i\tan(\pi h) = O(e^{-2\pi\operatorname{Im} h})$ and $\tan^2(\pi h) = -1 + O(e^{-2\pi\operatorname{Im} h})$, hence
$$J_{1,\mathrm{ccw}} = \Omega(1-h) + i\pi e^{2i\alpha}\,\kappa_{2h}\,\Omega(h) + O\!\left(e^{-2\pi\operatorname{Im} h}\right). \tag{4.10}$$
Symmetrically, on the lower lip ($\operatorname{Im} h < 0$), clockwise continuation gives
$$J_{1,\mathrm{cw}} = \Omega(1-h) - i\pi e^{-2i\alpha}\,\kappa_{2h}\,\Omega(h) + O\!\left(e^{-2\pi|\operatorname{Im} h|}\right). \tag{4.11}$$
Furthermore, on sheet 2 around $z = 1$ ($\sqrt{1-z} \mapsto -\sqrt{1-z}$), the exponent in `arXiv:2312.02273` eq. (C.4) satisfies the exact identity (verified to $< 10^{-40}$ in Suite 1e)
$$f_\Omega^{\text{sheet 2}}(z; -x) - f_\Omega(z; +x) = ix\log\!\frac{1+\sqrt{1-z}}{z} + ix\log(1+\sqrt{1-z}) - 2ix\log 2 = -2ix\log 2, \tag{4.12}$$
since $(1+\sqrt{1-z})(1-\sqrt{1-z}) = z$ identically.

Unifying (4.10) and (4.11) into a single real-analytic meromorphic function of $h$ gives **Form III**:
$$\tan(\pi h)\cos(2\alpha) - \sin(2\alpha) = \frac{\sin(\pi h - 2\alpha)}{\cos(\pi h)} \xrightarrow{\operatorname{Im} h \to \pm\infty} \pm i e^{\pm 2i\alpha} + O\!\left(e^{-2\pi|\operatorname{Im} h|}\right), \tag{4.13}$$
$$\Omega^{\mathrm{sub,III}}(1-h, h', p) \equiv \Omega(1-h, h', p) + \pi\,\frac{\sin(\pi h - 2\alpha)}{\cos(\pi h)}\,\kappa_{2h}\,\Omega(h, h', p). \tag{4.14}$$
The exact algebraic difference between Form I and Form III satisfies the identity (verified to $< 10^{-40}$ in Suite 1d)
$$\tan(\pi h)\frac{\sin(\pi h - \alpha)}{\sin(\pi h + \alpha)} - \big[\tan(\pi h)\cos(2\alpha) - \sin(2\alpha)\big] = \frac{\sin(\alpha)\sin(2\alpha)}{\cos(\pi h)\sin(\pi h + \alpha)} = O\!\left(e^{-2\pi|\operatorname{Im} h|}\right). \tag{4.15}$$

### 4.3 Exact Proof in $d = 4$ (and Why Even $d \ge 6$ Does Not Factorize the Same Way)

In $d = 4$, Dolan–Osborn conformal blocks take the exact closed form
$$G_{\ell, \Delta}^{(4)}(z,\bar z) = \frac{z\bar z}{\bar z - z}\Big[k_{2\beta_+}(z)\,k_{2\bar h}(\bar z) - k_{2\bar h}(z)\,k_{2\beta_+}(\bar z)\Big], \qquad \beta_+ = \frac{\Delta - \ell - 2}{2},\quad \bar h = \frac{\Delta + \ell}{2},$$
with inverted block $G_{\Delta-3, \ell+3}^{(4)}(z,\bar z) = \frac{z\bar z}{\bar z - z}\big[k_{2(1-\beta_+)}(z)\,k_{2\bar h}(\bar z) - k_{2\bar h}(z)\,k_{2(1-\beta_+)}(\bar z)\big]$ (since $\beta_- = \frac{4 - \Delta + \ell}{2} = 1 - \beta_+$). In the Lorentzian inversion integral (2.1) for any crossed-channel primary $(\hat\Delta_k, \hat\ell_k)$ ($\hat\ell_k \in 2\mathbb{Z}_{\ge 0}$), the $d = 4$ measure factor $\left(\frac{\bar z - z}{z\bar z}\right)^2$ multiplies the two block prefactors to give
$$\left(\frac{\bar z - z}{z\bar z}\right)^2 \cdot \frac{z\bar z}{\bar z - z}\cdot\frac{(1-z)(1-\bar z)}{\bar z - z} = \frac{(1-z)(1-\bar z)}{z\bar z},$$
canceling $(\bar z - z)$ **identically** and shifting the cross-ratio exponent from $p_2 = \Delta_\phi$ to $p_4 \equiv \Delta_\phi - 1$! Thus the entire 2D inversion integral factorizes verbatim into a linear combination of products of 1D integrals $\Omega(1-\beta_+, \hat h_i, p_4)\,\Omega(\bar h, \hat h_j, p_4)$ with $t$-channel weights $\hat h_1 = \frac{\hat\Delta_k - \hat\ell_k - 2}{2} = \frac{\hat\tau_k - 2}{2}$ and $\hat h_2 = \frac{\hat\Delta_k + \hat\ell_k}{2} = \frac{\hat\tau_k}{2} + \hat\ell_k$:
- Both $\hat h_1 - p_4 = \frac{\hat\tau_k}{2} - \Delta_\phi$ and $\hat h_2 - p_4 = \frac{\hat\tau_k}{2} - \Delta_\phi + \hat\ell_k + 1$ differ by an integer ($\hat\ell_k + 1 \in \mathbb{Z}$) and agree modulo $\mathbb{Z}$ with $\alpha_k^{(4)}/\pi = \frac{\hat\tau_k}{2} - \Delta_\phi + 1$.
- Hence EVERY $\Omega(1-\beta_+, \hat h_i, p_4)$ ($i = 1, 2$) in the 4D inversion integral obeys the **exact same** $T_1$-ratio (4.5) with $h \mapsto \beta_+ = \frac{\Delta-\ell-2}{2}$ and $\alpha \mapsto \alpha_k^{(4)} = \alpha_k + \pi$.
- Moreover, in $d = 4$, Caron-Huot's residue ratio (5.2) reduces to $r_{\Delta-3, \ell+3}^{-1} = \pi\tan(\pi\beta_+)\kappa_{2\beta_+}$ (since $A_4(\ell) = B_4(\Delta) = 1$ identically).
- Consequently, Theorem 2(b) holds **identically** at all finite $R$ in $d = 4$ for arbitrary scalar and spinning crossed-channel primaries $\hat\ell_k \in 2\mathbb{Z}_{\ge 0}$ and finite sums thereof (verified numerically in Suite 7 for $\ell = 0, 2$ on both sides of the 5D flat-space left-hand cut).

**Obstruction to immediate algebraic extension for even $d = 2m \ge 6$:** In even dimension $d = 2m$, the inversion measure contributes $(\bar z - z)^{2m-2}$, whereas Dolan–Osborn conformal blocks carry denominators $(\bar z - z)^{-(2m-3)}$ (for $d = 6$, $(\bar z - z)^{-3}$). The product of the measure with both the inverted block and the $t$-channel block therefore retains $(\bar z - z)^{(2m-2) - 2(2m-3)} = (\bar z - z)^{4 - 2m}$, which equals $1$ only for $d = 2, 4$ and leaves residual inverse powers $(\bar z - z)^{-2}, (\bar z - z)^{-4}, \dots$ for $d = 6, 8, \dots$. Thus the elementary 1D factorization proof of Section 4.1 does **not** directly prove exact $T_1$-cancellation for even $d \ge 6$; we therefore restrict Theorem 2(b) strictly to $d = 2$ and $d = 4$, and include even $d \ge 6$ in Conjecture 2.1 below.

---

## 5. General Dimensions $d \ge 2$: Proved Spurious-Pole Cancellation and Conjectured Extension

### 5.1 Proved Universal Spurious-Pole Cancellation (All $d \ge 2$)

By the conformal Casimir recursion (`arXiv:1703.00278`, eqs. (A.10)–(A.11)), for **any** boundary dimension $d \ge 2$ (even, odd, or continuous real $d \ge 2$) and identical external scalars ($a = b = 0$), the inverted conformal block $G_{\Delta+1-d, \ell+d-1}^{\mathrm{CH}}(z,\bar z)$ has simple poles at $\Delta = \ell + d - 1 + 2n$ ($n \in \mathbb{Z}_{\ge 1}$), i.e., at $\beta_+ = \frac{\Delta - \ell - d + 2}{2} = n + \frac{1}{2}$, whose exact residues are proportional to the direct-channel conformal block $G_{\ell, \Delta}^{\mathrm{CH}}(z,\bar z)$:
$$G_{\Delta+1-d,\, \ell+d-1}^{\mathrm{CH}}(z,\bar z) + r_{\Delta+1-d,\, \ell+d-1}^{-1}\, G_{\ell, \Delta}^{\mathrm{CH}}(z,\bar z) \quad \text{is pole-free at } \beta_+ = n + \frac12\; (n \ge 1), \tag{5.1}$$
where evaluating Caron-Huot eq. (A.11) at $(j', \Delta') = (\Delta + 1 - d, \ell + d - 1)$ with $x = \Delta' - j' - d + 2 = d - \Delta + \ell = 2\beta_- = 2 - 2\beta_+$ gives:
$$r_{\Delta+1-d,\, \ell+d-1} = \underbrace{\frac{\Gamma(\ell+d-2)\Gamma(\ell+1)}{\Gamma(\ell+\frac{d-2}{2})\Gamma(\ell+\frac{d}{2})}}_{A_d(\ell)} \cdot \underbrace{\frac{\Gamma(\Delta-\frac{d}{2})\Gamma(\Delta-\frac{d-2}{2})}{\Gamma(\Delta+2-d)\Gamma(\Delta-1)}}_{B_d(\Delta)} \cdot \underbrace{\frac{\Gamma(2\beta_+)\Gamma(1-\beta_+)^2}{\Gamma(2-2\beta_+)\Gamma(\beta_+)^2}}_{[\pi\tan(\pi\beta_+)\kappa_{2\beta_+}]^{-1}}. \tag{5.2}$$
Applying Euler's reflection identity to the third factor yields the exact universal formula
$$r_{\Delta+1-d,\, \ell+d-1}^{-1} = A_d(\ell)^{-1} B_d(\Delta)^{-1}\,\pi\tan(\pi\beta_+)\,\kappa_{2\beta_+}. \tag{5.3}$$
Note that $A_d(\ell) = B_d(\Delta) = 1$ identically for $d = 2$ and $d = 4$, whereas for $d = 3$:
$$A_3(\ell)^{-1} = \frac{\Gamma(\ell + \frac12)\Gamma(\ell + \frac32)}{\Gamma(\ell + 1)^2}, \qquad B_3(\Delta)^{-1} = \frac{\Gamma(\Delta - 1)^2}{\Gamma(\Delta - \frac32)\Gamma(\Delta - \frac12)} = 1 + O(\Delta^{-1}).$$
At every spurious pole $\beta_+ = n + \frac12$, the trigonometric factor satisfies
$$\left.\frac{\sin\!\big(\pi\beta_+ - \alpha_k^{(d)}\big)}{\sin\!\big(\pi\beta_+ + \alpha_k^{(d)}\big)}\right|_{\beta_+ = n + \frac12} = \frac{\cos(\alpha_k^{(d)})}{\cos(\alpha_k^{(d)})} \equiv +1 \qquad \forall\, \alpha_k^{(d)} \in \mathbb{C}. \tag{5.4}$$
Therefore, $G_{\Delta+1-d, \ell+d-1}^{\mathrm{CH}}(z,\bar z) + \Lambda_{k, d}^{\mathrm{I}}(\Delta, \ell)\, G_{\ell, \Delta}^{\mathrm{CH}}(z,\bar z)$ cancels every spurious pole at $\beta_+ = n + \frac12$ identically at finite $R$ in **every** dimension $d \ge 2$. This proves Theorem 2(a) (independently verified to $< 6.1 \times 10^{-8}$ across $d \in \{2, 3, 4, 5, 6\}$ and $\ell \in \{0, 2\}$ in Suite 2a of `verify_all.py`).

### 5.2 Conjecture 2.1 (Extension to Odd $d$, Even $d \ge 6$, and Non-Integer $d$) and Supporting Evidence

**Conjecture 2.1.** *For odd boundary dimensions ($d = 3, 5, \dots$), even dimensions $d \ge 6$, and non-integer $d > 2$, the universal subtraction $\Delta c_{\mathrm{sub}}^{\mathrm{I}}(\Delta, \ell)$ (and its monodromy partner $\Delta c_{\mathrm{sub}}^{\mathrm{III}}(\Delta, \ell)$) with $r_{\Delta+1-d, \ell+d-1}^{-1}$ from (5.3) and dimension-shifted phase $\alpha_k^{(d)} = \alpha_k + \frac{d-2}{2}\pi = \pi(\frac{\hat\tau_k + d - 2}{2} - \Delta_\phi)$ cancels the exponentially growing wrapped-contour divergence inside $\mathcal{B}$ and recovers $n_\ell^{(d)} f_\ell(s)$ on both sides of the left-hand cut as $R \to \infty$.*

While we do **not** have a complete analytic derivation of Conjecture 2.1 outside $d = 2, 4$, it is supported by three structural pieces of evidence and direct high-precision numerics in $d = 3$:
1. **Proved universal spurious-pole cancellation** for all $d \ge 2$ via (5.1)–(5.4) fixes the prefactor $r_{\Delta+1-d, \ell+d-1}^{-1}$ uniquely.
2. **Effective cross-ratio exponent and all-$d$ identity-block match:** In (2.1), the measure $\left|\frac{z-\bar z}{z\bar z}\right|^{d-2}$ contributes $(z\bar z)^{-(d-2)/2}$ against $(z\bar z)^{\Delta_\phi}$, shifting the effective external weight to $p_d = \Delta_\phi - \frac{d-2}{2}$ and giving $\frac{\hat\tau_k}{2} - p_d = \frac{\hat\tau_k + d - 2}{2} - \Delta_\phi = \alpha_k^{(d)}/\pi$ (producing $e^{\pm 2i\alpha_k^{(d)}} = (-1)^{d-2} e^{\pm 2i\alpha_k}$ as $\operatorname{Im}\Delta \to \pm\infty$: $+1$ in even $d$, $-1$ in odd $d$). Consistently, the exact all-$d$ identity-block inversion formula (`arXiv:2312.02273`, eq. (4.11)) contains $\tan(\frac{\pi}{2}(d-\Delta+\ell))\sin(\frac{\pi}{2}(2d-\Delta-2\Delta_\phi+\ell)) = -\tan(\pi\beta_+)\sin(\pi\beta_+ - \alpha_0^{(d)})$ with the exact same shift $\alpha_0^{(d)} = \pi(\frac{d-2}{2} - \Delta_\phi)$.
3. **Caron-Huot general-$d$ monodromy:** On $0 < z < \bar z < 1$, decomposing $G_{\Delta+1-d, \ell+d-1}^{\mathrm{CH}} = g^{\mathrm{pure}}_{\Delta+1-d, \ell+d-1} + \alpha_d(\Delta)\, g^{\mathrm{pure}}_{1-\Delta, \ell+d-1}$ obeys Caron-Huot's exact $\bar z = 1$ monodromy (`arXiv:1703.00278`, eq. (A.13), verified to $7.8 \times 10^{-36}$ in $d = 3$ in Suite 2b).
4. **Direct numerical verification in $d = 3$ ($\mathrm{AdS}_4/\mathrm{CFT}_3 \to 4\text{D}$ Minkowski, Suite 8):** Using scaled Hogervorst–Rychkov radial conformal blocks at $s = -6.0 \pm 0.4i$ ($\mu = 2.5$), as $R$ increases across $5.1 \to 7.1 \to 9.1$, the unsubtracted ratio explodes ($|c_{\mathrm{raw}}/c_c| = 3.83 \to 12.81 \to 50.62$ for $\ell = 0$, and $11.17 \to 47.81 \to 211.7$ for $\ell = 2$), whereas $\Delta c_{\mathrm{sub}}^{\mathrm{I}}$ cancels the divergence on **both sides** of the 4D logarithmic left-hand cut and exhibits clean monotonic $O(1/R)$ convergence toward $2(2\ell+1)(4m^2-s)^{-1} Q_\ell(-1 + \frac{2\mu^2}{4m^2-s})$ (with $R \cdot \text{rel\_err} = 1.21, 1.21, 1.20$ for $\ell = 0$ and $2.38, 2.33, 2.32$ for $\ell = 2$). Flipping $\alpha_k^{(3)} = \alpha_k + \frac{\pi}{2}$ to $\alpha_k$ doubles the divergence instead of canceling it.

---

## 6. Operator-Independent Monodromy Form III and Conditional General-QFT Convergence

We now prove the limiting saddle-point asymptotics of Proposition 3 and state explicitly the assumptions and numerical evidence underlying the extension to general gapped, non-gravitational QFTs on $\mathrm{AdS}_{d+1}$.

### 6.1 Saddle-Point Equations, Proved Limiting Slopes, and Numerically Supported Bound B

By the exact trigonometric identity (4.15), for each crossed-channel operator $\mathcal{O}_k$, the Form I $-$ Form III difference carries an extra suppression factor $O(e^{-2\pi|\operatorname{Im}\beta_+|}) = O(e^{-\pi R |\operatorname{Im}\sqrt{s}|})$. Under **Assumption A** (that the large-$R$ wrapped-contour growth is governed by the two quadratic saddle points $u_\pm(s, \mu_k)$ with growth rate $e^{+R\Delta_E(s; \mu_k)}$),
$$\frac{\Delta c_{\mathrm{sub}}^{\mathrm{I},(k)} - \Delta c_{\mathrm{sub}}^{\mathrm{III},(k)}}{c_c(\Delta, 0)} = O\!\left(e^{R[\Delta_E(s; \mu_k) - \pi|\operatorname{Im}\sqrt{s}|]}\right). \tag{6.1}$$
Thus, under Assumption A, Form III converges to the same limit as Form I whenever $\Delta_E(s; \mu_k) < \pi|\operatorname{Im}\sqrt{s}|$.

**Exact Quadratic Saddle-Point Equation and Proved Limiting Regimes.** Setting $m = 1$, $w = \sqrt{s}$ ($\operatorname{Re} w \ge 0$, $\operatorname{Im} w \ge 0$), $u = \sqrt{z}$, and $v = \sqrt{1-z}$ ($u^2 + v^2 = 1$), the large-$R$ exponent per unit $R$ of the crossing integral $\Omega_{1-h, h', p}$ is
$$F(u, v; w, \mu) = (2 - w)\log u + (\mu - 2)\log v + w\log(1 + v) - \mu\log(1 + u) + (\mu - w)\log 2.$$
Differentiating with respect to $z$ yields the exact saddle equation
$$\frac{2 - w/v}{2z} + \frac{2 - \mu/u}{2(1-z)} = 0 \quad \Longleftrightarrow \quad v\, w + u\, \mu = 2, \qquad u^2 + v^2 = 1. \tag{6.2}$$
Eliminating $v = (2 - \mu u)/w$ produces $(\mu^2 + s) u^2 - 4\mu u + (4 - s) = 0$ with exact roots
$$u_\pm(s, \mu) = \frac{2\mu \pm \sqrt{s\big(s - (4 - \mu^2)\big)}}{\mu^2 + s}, \qquad v_\pm(s, \mu) = \frac{2 - \mu u_\pm(s, \mu)}{\sqrt{s}}, \tag{6.3}$$
and saddle-difference rate $\Delta_E(s; \mu) = \operatorname{Re}\big[F(u_-, v_-) - F(u_+, v_+)\big]$. We prove the strict inequality $\Delta_E(s; \mu) < \pi|\operatorname{Im}\sqrt{s}|$ analytically in **two limiting regimes**:

1. **Proved positive-LHC threshold regime ($0 < \mu < 2$, $s = s_0 + i\epsilon$ with $s_0 \in (0, 4 - \mu^2)$, $\epsilon \to 0^+$):**
   Along the positive left-hand cut ($\epsilon = 0^+$), the discriminant $s_0(s_0 - 4 + \mu^2) < 0$ is strictly negative, so $(u_-, v_-) = (\overline{u_+}, \overline{v_+})$ are complex conjugates while $w_0 = \sqrt{s_0} > 0$ and $\mu > 0$ are real. Hence $F(u_+, v_+) - F(u_-, v_-) \in i\mathbb{R}$, giving $\Delta_E(s_0 + i0; \mu) = 0$ identically. Differentiating in the imaginary direction $w = w_0 + i\delta$ ($\delta = \operatorname{Im}\sqrt{s} \to 0^+$) by the envelope theorem ($\partial_u F = \partial_v F = 0$) gives
   $$\frac{\partial F(u_\pm, v_\pm; w)}{\partial w} = \log\!\left(\frac{1 + v_\pm}{2 u_\pm}\right) \implies \left.\frac{\partial \Delta_E(s_0 + i\epsilon; \mu)}{\partial(\operatorname{Im}\sqrt{s})}\right|_{\epsilon = 0^+} = 2\left|\arg\!\left(\frac{1 + v_+}{u_+}\right)\right|.$$
   From (6.3), $\operatorname{Re} u_+ = \frac{2\mu}{\mu^2 + s_0}$ and $|u_+|^2 = \frac{4 - s_0}{\mu^2 + s_0}$, whence
   $$\operatorname{Re}\!\big((1 + v_+)\overline{u_+}\big) = \frac{\mu(2 + \sqrt{s_0})}{\mu^2 + s_0} > 0, \qquad \operatorname{Im}\!\big((1 + v_+)\overline{u_+}\big) = -\frac{(2 + \sqrt{s_0})\sqrt{4 - \mu^2 - s_0}}{\mu^2 + s_0}.$$
   Dividing cancels both $(2 + \sqrt{s_0})$ and $(\mu^2 + s_0)$ identically, yielding the exact closed-form normal derivative (verified to $5.5 \times 10^{-19}$ in Suite 9d):
   $$\left.\frac{\partial \Delta_E(s_0 + i\epsilon; \mu)}{\partial(\operatorname{Im}\sqrt{s})}\right|_{\epsilon = 0^+} = 2\arctan\!\left(\frac{\sqrt{4m^2 - \mu^2 - s_0}}{\mu}\right) = 2\arccos\!\left(\frac{\mu}{\sqrt{4m^2 - s_0}}\right) = \pi - 2\arcsin\!\left(\frac{\mu}{\sqrt{4m^2 - s_0}}\right) < \pi. \tag{6.4}$$
2. **Proved negative-LHC large-$y$ regime ($s = -y^2$, $y \to +\infty$, any $\mu > 0$):**
   For $s = -y^2$ ($w = iy$), expanding (6.3) at large $y$ gives $u_+ = -1 - \frac{2\mu}{y^2} + O(y^{-3})$, $u_- = +1 - \frac{2\mu}{y^2} + O(y^{-3})$, and $v_\pm = \frac{2 \pm \mu}{iy} + O(y^{-3})$, whence
   $$\Delta_E(-y^2; \mu) = \pi y - 2\mu\log y + O(1) < \pi y \qquad (y \to +\infty,\; \forall\, \mu > 0). \tag{6.5}$$
3. **Intermediate complex-$s$ regime (Numerically Supported Bound B — not proved globally):**
   Away from the two limiting regimes (6.4) and (6.5), we do **not** give a global analytic proof of $\Delta_E(s; \mu) < \pi|\operatorname{Im}\sqrt{s}|$. Instead, Suites 9b–9c provide strong numerical support across the finite grid $\mu \in [0.05, 3.1]$, $\operatorname{Re}(s) < 4m^2 - \mu^2$, $\operatorname{Im}(s) \in [10^{-4}, 10]$ (giving $\max(\Delta_E - \pi\operatorname{Im}\sqrt{s}) = -2.50 \times 10^{-6} < 0$) and via finite-$R$ $T_1/T_2$ ratios on the negative LHC ($\max \Delta_E/(\pi y) = 0.4056 < 1$).
4. **Practical comparison of Form I vs. Form III:**
   Form III eliminates all $\alpha_k$-dependent denominators and (under Assumption A and Bound B) converges on both sides of the left-hand cut without requiring an OPE decomposition of the heavy continuum. Form I cancels $T_1$ **identically at all finite $R$** (proved in $d = 2, 4$), which is practically advantageous at moderate $R$ for very light bound states ($\mu_k \ll 2m$) close to the positive left-hand cut, where the margin $\pi|\operatorname{Im}\sqrt{s}| - \Delta_E \approx 2\arcsin(\mu_k/\sqrt{4m^2 - s_0})\,\operatorname{Im}\sqrt{s}$ becomes small. Combining Form I on the finitely many light bound states ($\hat\tau_k < 2\Delta_\phi$) with Form III on the heavy/multi-particle continuum ($\hat\tau_k \ge 2\Delta_\phi$) gives rapid finite-$R$ convergence in practice.

### 6.2 Conditional Extension to General Multi-Particle Spectra and Correlator-Level Monodromy

In a general gapped QFT, the crossed-channel spectrum consists of at most finitely many light bound states $\{\mathcal{O}_k : \hat\tau_k < 2\Delta_\phi\}$ and an infinite spectrum of heavy / multi-particle primaries $\{\mathcal{O}_k : \hat\tau_k \ge 2\Delta_\phi\}$ (starting with the double-trace tower $[\phi\phi]_{n, \hat\ell}$), which condense as $R \to \infty$ into the multi-particle left-hand cut $s \le 0$.

1. **Proved term-by-term coefficient bounds (finite-$R$ OPE sums):**
   - For every non-real $s$ ($\operatorname{Im}\beta_+ \neq 0$, covering both half-planes and the negative-LHC lips $s = -y^2 \pm i0$), the Form I trigonometric ratio obeys the exact uniform operator-independent bound
     $$\sup_{\alpha_k \in \mathbb{R}} \left|\frac{\sin(\pi\beta_+ - \alpha_k^{(d)})}{\sin(\pi\beta_+ + \alpha_k^{(d)})}\right| = \coth(\pi|\operatorname{Im}\beta_+|) < \infty.$$
   - Form III has zero $\alpha_k$-dependent denominators and satisfies $|\tan(\pi\beta_+)\cos(2\alpha_k^{(d)}) - \sin(2\alpha_k^{(d)})| \le |\tan(\pi\beta_+)| + 1$ uniformly in $k$ away from $\beta_+ \in \mathbb{Z} + \frac12$.
   - At finite $R$, each direct-block integral $\mathcal{I}_{\mathrm{dir}}^{(k)}(\Delta, \ell)$ decays exponentially in $\hat\Delta_k$ via $t$-channel radial OPE convergence $|\rho_t(z)|, |\bar\rho_t(\bar z)| < 1$ on $(0, 1)^2$.
2. **Correlator-level resummation of Form III (exact for finite sums; Assumption C for infinite multi-particle spectra):**
   Define the linear boundary $\bar z = 1$ monodromy operators acting on $\mathrm{dDisc}_t[\mathcal{G}_{\mathrm{conn}}^{\mathrm{heavy}}]$ (where $\mathcal{G}_{\mathrm{conn}}^{\mathrm{heavy}}$ is $\mathcal{G}_{\mathrm{conn}}$ minus the finitely many light bound-state blocks):
   $$\mathcal{C}_t[\mathcal{G}] \equiv \frac{1}{2}\big(\mathcal{M}_{\bar z = 1}^\circlearrowleft + \mathcal{M}_{\bar z = 1}^\circlearrowright\big)\mathrm{dDisc}_t[\mathcal{G}], \qquad \mathcal{S}_t[\mathcal{G}] \equiv \frac{1}{2i}\big(\mathcal{M}_{\bar z = 1}^\circlearrowleft - \mathcal{M}_{\bar z = 1}^\circlearrowright\big)\mathrm{dDisc}_t[\mathcal{G}]. \tag{6.6}$$
   Because each $t$-channel block $G_{\hat\ell_k, \hat\Delta_k}(1-z, 1-\bar z)$ multiplied by $((1-z)(1-\bar z))^{-\Delta_\phi}$ is an exact eigenfunction of $\mathcal{M}_{\bar z = 1}^{\circlearrowleft/\circlearrowright}$ with eigenvalue $e^{\pm 2i\alpha_k}$, applying (6.6) multiplies the $k$-th term by $\cos(2\alpha_k)$ and $\sin(2\alpha_k)$, yielding the correlator-level integral of Proposition 3 verbatim for any finite sum. For an infinite crossed-channel OPE in a general non-perturbative gapped QFT, **interchanging $\lim_{R\to\infty}$ with the infinite operator sum $\sum_k$** (and commuting the integral with the double-monodromy action $\mathcal{C}_t, \mathcal{S}_t$, which additionally requires a Regge bound $\operatorname{Re}\Delta > J_0^{(2)} + d - 1$ on the double-continued sheet $\mathcal{G}^{\circlearrowleft\circlearrowleft}$) is explicitly **assumed** (Assumption C), not proved from general QFT axioms.
3. **Numerical test on a one-loop $\mathrm{AdS}_3$ bubble (Suite 6):**
   To test the infinite-sum behavior on a genuine two-particle left-hand cut $s \le 0$ with zero light operators below $2\Delta_\phi$, Suite 6 evaluates a 1-loop $\mathrm{AdS}_3$ bubble model built from the double-trace tower $\hat\Delta_n = 2\Delta_\phi + 2n + 2\delta$ ($n \ge 0$, $\delta = 0.17$, $\mu_n = \hat\Delta_n/R \ge 2m$, truncated at $\mu_{\max} = 4m$). At $s = -5 \pm 0.5i$, the unsubtracted sum diverges as $1.09 \times 10^6$ ($R = 10.1$) and $1.84 \times 10^{10}$ ($R = 15.1$), while both Form I and the single operator-independent Form III factor cancel all 10 orders of magnitude, agree with each other to $1.2 \times 10^{-35}$, and converge cleanly as $O(1/R)$ ($14.2\% \to 9.2\%$) to the flat-space 1-loop bubble partial wave on both sides of the cut.

### 6.3 Low Spins ($\ell \le J_0$) and Contact Ambiguities

In a non-gravitational gapped QFT with Regge intercept $J_0 \le 1$, Caron-Huot's Lorentzian inversion formula (2.1) holds identically for all even spins $\ell \ge 2$. At $\ell = 0$ (if $J_0 \ge 0$), the full OPE density differs from the analytic continuation of $c_{\mathrm{conn}}^{t+u}(\Delta, \ell)$ to $\ell = 0$ solely by a finite contact/Regge-subtraction ambiguity $\Delta c_{\mathrm{contact}}(\Delta, 0) = P(\Delta(d-\Delta))\, c_c(\Delta, 0)$, which is a polynomial in $s$ with no left-hand cut and no wrapped-contour divergence (`arXiv:1703.00278`, Section 3; `arXiv:2312.02273`, Section 3). Because $G_{0, \Delta}(z,\bar z) \sim \sigma^\Delta$ decays faster than any power of $\sigma$ as $\operatorname{Re}\Delta \to +\infty$, each per-operator direct-block integral $\mathcal{I}_{\mathrm{dir}}^{(k)}(\Delta, 0)$ converges at $\sigma \to 0$ without requiring $\ell > J_0$, so the same subtraction formula applies cleanly to all even spins $\ell \ge 0$.

---

## 7. Summary of Independent Verification (`verify_all.py`)

All proved identities, $d = 2, 4$ exact subtractions, universal spurious-pole cancellations, the off-cut shadow-symmetry counterexample, and the conjectured/numerically supported extensions were verified by `verify_all.py`; full output is stored in `verification_output.txt`.

| Suite | Scope & Status | Key Quantitative Verification | Result |
| :--- | :--- | :--- | :--- |
| **Suite 1** | Proved identities & counterexample (`dps=50`) | DLMF 15.8.4 ($< 10^{-35}$), $\kappa$ reflection ($< 10^{-40}$), $T_1(1-h)/T_1(h)$ ($< 10^{-30}$), Form I$-$III trig ($< 10^{-40}$), sheet-2 exponent ($< 10^{-40}$), shadow ratio $R_0 \equiv 1$ & $R_2 - 1 = O(R^{-3})$, and off-cut counterexample $F_R = w\tanh(Rw)$ (shadow/real-analytic to $< 10^{-45}$, real on $\operatorname{Re}\Delta = d/2$, $\to \sqrt{s}$ off cut with $\operatorname{Disc} \approx 2iy$) | PASS |
| **Suite 2** | Proved spurious poles ($d=2..6$) & $d=3$ (A.13) | $G_{\Delta+1-d,\ell+d-1}/(r^{-1} G_{\ell,\Delta}) = -1$ to $< 6.1\times 10^{-8}$ across $d=2,3,4,5,6$, $\ell=0,2$; Caron-Huot $d=3$ eq. (A.13) monodromy to $7.8\times 10^{-36}$ | PASS |
| **Suite 3** | Proved $d=2$ subtraction (heavy $\mu=3.1$, $\ell=0,2$) | Safe + both LHC sides ($s = -10\pm i, -20\pm 0.5i$) across $R=10.1, 20.1, 30.1$ (cancels up to $1.73\times 10^{22}$ divergence to $O(1/R)$) + exact cut lips $s=-10\pm i0$ ($\epsilon=0^+$) | PASS |
| **Suite 4** | Proved $d=2$ subtraction (light $\mu=1.5, 0.4$) | Positive LHC ($s = 0.5\pm 0.3i, 1.0\pm 1.5i$) & negative LHC ($s=-5\pm 0.5i$, cancels up to $4.88\times 10^{69}$ divergence down to $5.2\%$); both Form I and Form III converge cleanly | PASS |
| **Suite 5** | Proved $d=2$ spinning exchange ($\hat\ell=2, \ell=2$) | Exact $r_A = r_B$ to $< 10^{-64}$; clean $O(1/R)$ convergence on both sides of LHC ($R=12.1, 24.1$) | PASS |
| **Suite 6** | Numerical test: $d=2$ 1-loop $\mathrm{AdS}_3$ bubble ($s \le 0$) | Truncated double-trace two-particle cut (no light states $< 2\Delta_\phi$); cancels $1.84\times 10^{10}$ divergence at $R=15.1$ to $9.2\%$; Form I & Form III agree to $1.19\times 10^{-35}$ | PASS |
| **Suite 7** | Proved $d=4$ subtraction ($\mathrm{AdS}_5/\mathrm{CFT}_4 \to 5\text{D}$) | Exact Dolan–Osborn inversion ($\ell=0,2$, $R=12.1, 20.1$); safe + both LHC sides converge cleanly as $O(1/R)$ | PASS |
| **Suite 8** | Numerical support for Conjecture 2.1 ($d=3$: 4D bulk) | Universal $r^{-1}_{\Delta-2,\ell+2}$ + $\alpha_k^{(3)} = \alpha_k + \frac{\pi}{2}$ cancels divergence on both sides of 4D log LHC ($s=-6\pm 0.4i$, $R=5.1, 7.1, 9.1$) with $R\cdot\text{rel} = 1.20$ ($\ell=0$) & $2.32$ ($\ell=2$) | PASS |
| **Suite 9** | Proved slope + numerical grid check (Bound B) | Safe-region decay ($\Delta_E < 0$), finite-$R$ negative-LHC $\max\Delta_E/(\pi y) = 0.4056 < 1$, finite-grid saddle check $\max(\Delta_E - \pi\operatorname{Im}\sqrt{s}) = -2.50\times 10^{-6} < 0$ across $\mu \in [0.05, 3.1]$, and exact positive-LHC slope $2\arccos(\mu/\sqrt{4-s_0})$ to $5.5\times 10^{-19}$ | PASS |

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
