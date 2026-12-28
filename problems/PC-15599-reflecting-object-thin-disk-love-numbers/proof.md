# Static Gravitational Love Numbers of a Reflecting Horizonless Object Inside a Light Self-Gravitating Thin Disk (`PC-15599`)

## Executive Summary & Main Verdict

We compute the static ($\omega = 0$) gravitational (spin-2) tidal Love numbers — in **both** the polar (even-parity / gravitoelectric) and axial (odd-parity / gravitomagnetic) sectors, for general multipole $(\ell, m)$ with $\ell \ge 2$ and arbitrary surface reflectivity $\mathcal{R}$ at $r_0 = 2M(1+\tilde\varepsilon)$ ($0 < \tilde\varepsilon \ll 1$) — of a static reflecting ultracompact horizonless object of mass $M$ surrounded by a razor-thin, axisymmetric, self-gravitating equatorial disk of mass $M_d = \varepsilon M$ ($\varepsilon \ll 1$) and characteristic radius $b = \mathbb{b} M \gg M$. The disk is the static Weyl-class inverted Kuzmin–Toomre ($m_{\mathrm{KT}}=0, n_{\mathrm{KT}}=1$) solution supported by two counter-rotating streams of pressureless dust on circular geodesics, treated consistently to first order in $\varepsilon$ by solving the full linearized Einstein equations coupled to the perturbed disk stress-energy tensor:
$$\delta G_{\mu\nu} = 8\pi\,\delta T_{\mu\nu}^{\mathrm{disk}}.$$

Our complete analytic and numerical solution settles **both** open questions of **PC-15599** decisively:

1. **Additive $O(\varepsilon)$ Decomposition — YES (for every non-resonant mode in both polar and axial sectors).**
   Because time-reversal invariance ($\mathcal{T}: t \to -t$, exchanging the two counter-rotating dust streams) strictly decouples static polar and static axial gravitational perturbations to all orders in $\varepsilon$, while axisymmetry conserves $m$ and equatorial reflection ($\mathcal{P}_z: \theta \to \pi - \theta$) restricts multipole mixing to $\ell' - \ell \in 2\mathbb{Z}$, the $O(\varepsilon)$ linearized Einstein–dust system decomposes into decoupled sourced static Schwarzschild Regge–Wheeler (axial) and Zerilli / horizon-regular $\widetilde H_0 = \frac{1}{2}(H_0 + H_2)$ (polar) master ODEs. By exact Wronskian Green's-function perturbation theory, the static tidal response matrix splits additively to first order in $\varepsilon$:
   $$k_{\ell'\ell, m}^{E/B}(\varepsilon, \tilde\varepsilon, \mathbb{b}; r) = k_\ell^{E/B,\mathrm{iso}}(\tilde\varepsilon)\,\delta_{\ell'\ell} + \varepsilon\,\Delta k_{\ell'\ell, m}^{E/B,\mathrm{BH}}(\mathbb{b}; r) + \varepsilon\,\Delta k_{\ell'\ell, m}^{E/B,\mathrm{cross}}(\tilde\varepsilon, \mathbb{b}; r) + O(\varepsilon^2),$$
   where for diagonal responses ($\ell' = \ell$) the boundary-dependent disk correction factors as
   $$\Delta k_{\ell m}^{E/B,\mathrm{cross}}(\tilde\varepsilon, \mathbb{b}; r) = \alpha_{\ell m}^{E/B}(\mathbb{b}; r)\,k_\ell^{E/B,\mathrm{iso}}(\tilde\varepsilon) + O\!\left(\mathbb{b}^{-2}\big(k_\ell^{E/B,\mathrm{iso}}\big)^2\right).$$
   In particular, for a perfectly reflecting Dirichlet surface ($\mathcal{R}=+1$), the logarithmic compactness dependence $k_\ell^{E/B,\mathrm{iso}}(\tilde\varepsilon) \propto -1/\ln\tilde\varepsilon$ survives at $O(\varepsilon)$ with a **strictly $\tilde\varepsilon$-independent** cross-term coefficient $\alpha_{\ell m}^{E/B}(\mathbb{b}; r)$ (once the boundary condition is imposed on the horizon-regular variable $\widetilde H_0 = \frac{1}{2}(H_0 + H_2)$ in the polar sector, eliminating a spurious $1/\tilde\varepsilon$ tidal-shear coordinate pole in $H_0$ and $\Psi_{\mathrm{ZM}}$).

2. **Large-$\mathbb{b}$ Suppression of the Boundary-Dependent Disk Correction — NO (Falsified in BOTH Sectors!).**
   Unlike the scalar ($s=0$) $j_t = 0$ test-field result of Chowdhury, Singha, Bamba, and Chakraborty (`arXiv:2607.24938`), where the relative boundary-dependent disk correction is suppressed as $\Delta k_{\ell m}^{\mathrm{cross}} / k_\ell^{\mathrm{iso}} = O(\varepsilon \mathbb{b}^{-2})$, **consistent metric–matter coupling ($\delta T_{\mu\nu}^{\mathrm{disk}}$) and equatorial multipole mixing completely destroy the $\mathbb{b}^{-2}$ suppression across the gravitational spectrum**:
   - **Polar generic non-resonant modes** ($\ell+m$ even with $|m| \ge 2$, and $\ell+m$ odd with $m \neq \pm 1$; plus adiabatic $m=0$ for $r>6M$): the relative boundary-dependent cross term approaches a **nonzero $\mathbb{b}$-independent $O(1)$ constant** as $\mathbb{b} \to \infty$, i.e. $\alpha_{\ell m}^E(\mathbb{b}) = O(\mathbb{b}^0)$! For the dominant quadrupolar gravitational-wave mode $(\ell=2, m=\pm 2)$:
     $$\Delta k_{2,\pm 2}^{E,\mathrm{BH}}(\mathbb{b}; r) = \left[\frac{9071}{1024} - \frac{1995}{256}\ln\!\left(\frac{2r}{b}\right)\right]\mathbb{b}^5, \qquad \alpha_{2,\pm 2}^E(\mathbb{b}) = +\frac{1}{4} + O(\mathbb{b}^{-1}).$$
   - **Polar apsidal near-resonant modes** ($\ell$ odd, $m = \pm 1$, where the radial epicyclic denominator $\Delta_{\mathrm{rad}} = 1 - m^2 - 6M/r = -6M/r$ produces an $O(\mathbb{b})$ dynamical enhancement): the boundary-dependent cross term **grows linearly with $\mathbb{b}$ and exhibits logarithmic running**! For $(\ell=3, m=\pm 1)$:
     $$\Delta k_{3,\pm 1}^{E,\mathrm{BH}}(\mathbb{b}) = -\frac{50}{7}\mathbb{b}^8, \qquad \alpha_{3,\pm 1}^E(\mathbb{b}; r) = \left[-\frac{71}{64} + \frac{15}{16}\ln\!\left(\frac{2r}{b}\right)\right]\mathbb{b}^{+1} + O(\mathbb{b}^0).$$
   - **Axial apsidal near-resonant modes** ($\ell$ even, $m = \pm 1$): the cross term is **unsuppressed $O(\mathbb{b}^0)$**! For $(\ell=2, m=\pm 1)$:
     $$\Delta k_{2,\pm 1}^{B,\mathrm{BH}}(\mathbb{b}; r) = \left[\frac{529}{128} - \frac{105}{32}\ln\!\left(\frac{2r}{b}\right)\right]\mathbb{b}^5, \qquad \alpha_{2,\pm 1}^B(\mathbb{b}) = -2 + O(\mathbb{b}^{-1}).$$
   - **Axial generic non-resonant modes** ($m \neq \pm 1$): both geometric coupling $\mathcal{E}^{(1)}$ and disk matter perturbation $\delta T^{(1)}$ contribute at leading order; the black-hole Love number scales as $\varepsilon\mathbb{b}^{2\ell}$ with **zero** leading logarithmic running, while the cross term decays only as **$\mathbb{b}^{-1}$** (strictly slower than the scalar $\mathbb{b}^{-2}$)! For $(\ell=2, m=0)$ and $(\ell=2, m=\pm 2)$:
     $$\Delta k_{2,0}^{B,\mathrm{BH}} = \frac{115}{7}\mathbb{b}^4\ \text{(gauge-inv. Weyl)}\ \Big[\frac{328}{21}\mathbb{b}^4\ \text{(RW)}\Big], \qquad \alpha_{2,0}^B = -\frac{11}{2}\mathbb{b}^{-1},$$
     $$\Delta k_{2,\pm 2}^{B,\mathrm{BH}} = -\frac{221}{42}\mathbb{b}^4\ \text{(gauge-inv. Weyl)}\ \Big[-\frac{340}{63}\mathbb{b}^4\ \text{(RW)}\Big], \qquad \alpha_{2,\pm 2}^B = +\frac{15}{4}\mathbb{b}^{-1}.$$
   - **Off-diagonal multipole mixing** ($\ell \to \ell' = \ell + 2k$, $k \ge 1$): the boundary-dependent cross response **grows as a positive power of $\mathbb{b}$**: $\Delta k_{\ell'\leftarrow\ell, m}^{E,\mathrm{cross}} / k_\ell^{E,\mathrm{iso}} \propto \mathbb{b}^{\ell'-\ell}$ in the polar sector (e.g. $+\frac{5\sqrt{3}}{12}\mathbb{b}^{+2}$ for $4 \leftarrow 2, m=2$) and $\propto \mathbb{b}^{\ell'-\ell-1}$ (or $\mathbb{b}^{\ell'-\ell}$ for $m=\pm 1$) in the axial sector!
   - **Exact vertical nodal resonances** ($\ell$ even, $m = \pm 1$ polar such as $(2,\pm 1)$; $\ell$ odd, $m = \pm 1$ axial such as $(3,\pm 1)$): the vertical epicyclic frequency equals the orbital frequency ($\Omega_\theta = \Omega$) in Schwarzschild, so $\Delta_{\mathrm{vert}}(m=\pm 1) = 1 - m^2 = 0$; static $m=\pm 1$ vertical tides drive a non-perturbative $O(1)$ tilt of the equatorial disk and possess no perturbative $O(\varepsilon)$ static equilibrium without finite frequency $\omega \neq 0$, central spin $a \neq 0$, or nonlinear inclination realignment.

| Mode $(\ell, m)$ | Parity | $\Delta k_{\ell m}^{\mathrm{BH}} / \varepsilon$ (leading large-$\mathbb{b}$) | $\alpha_{\ell m} \equiv \Delta k_{\ell m}^{\mathrm{cross}}/(\varepsilon k_\ell^{\mathrm{iso}})$ | $\mathbb{b}$-scaling of $\alpha_{\ell m}$ |
| :--- | :--- | :--- | :--- | :--- |
| $(2, \pm 2)$ | Polar | $\left[\frac{9071}{1024} - \frac{1995}{256}\ln\!\left(\frac{2r}{b}\right)\right]\mathbb{b}^5$ | $+\frac{1}{4}$ | **$O(\mathbb{b}^0)$ — unsuppressed!** |
| $(2, 0)$ [adiab. $r>6M$] | Polar | $\left[-\frac{7515}{512} + \frac{1575}{128}\ln\!\left(\frac{2r}{b}\right)\right]\mathbb{b}^5$ | $-\frac{5}{2}$ | **$O(\mathbb{b}^0)$ — unsuppressed!** |
| $(2, 0)$ [fixed $\tilde\mu$] | Polar | $O(\mathbb{b}^4)$ | $O(\mathbb{b}^{-1})$ | $O(\mathbb{b}^{-1})$ |
| $(2, \pm 1)$ | Polar | Nodal resonance ($\Delta_{\mathrm{vert}}=0$) | Non-perturbative $O(1)$ tilt | Resonant |
| $(3, \pm 3)$ | Polar | $\left[-\frac{212505}{32768} + \frac{51975}{8192}\ln\!\left(\frac{2r}{b}\right)\right]\mathbb{b}^7$ | $+\frac{5}{32}$ | **$O(\mathbb{b}^0)$ — unsuppressed!** |
| $(3, \pm 2)$ | Polar | $\left[-\frac{5485}{2048} + \frac{1575}{512}\ln\!\left(\frac{2r}{b}\right)\right]\mathbb{b}^7$ | $-\frac{5}{4}$ | **$O(\mathbb{b}^0)$ — unsuppressed!** |
| $(3, \pm 1)$ | Polar | $-\frac{50}{7}\mathbb{b}^8$ (zero log at $\mathbb{b}^8$) | $\left[-\frac{71}{64} + \frac{15}{16}\ln\!\left(\frac{2r}{b}\right)\right]\mathbb{b}^{+1}$ | **$O(\mathbb{b}^{+1}\ln(r/b))$ — GROWS!** |
| $(3, 0)$ | Polar | $\left[\frac{9873}{1024} - \frac{2835}{256}\ln\!\left(\frac{2r}{b}\right)\right]\mathbb{b}^7$ | $+\frac{9}{2}$ | **$O(\mathbb{b}^0)$ — unsuppressed!** |
| $(4 \leftarrow 2, \pm 2)$ | Polar mix | $\sqrt{3}\left[\frac{19255}{4096} - \frac{4725}{1024}\ln\!\left(\frac{2r}{b}\right)\right]\mathbb{b}^7$ | $+\frac{5\sqrt{3}}{12}\,\mathbb{b}^{+2}$ | **$O(\mathbb{b}^{+2})$ — GROWS!** |
| $(2, 0)$ | Axial | $+\frac{115}{7}\mathbb{b}^4$ (Weyl) / $+\frac{328}{21}\mathbb{b}^4$ (RW) | $-\frac{11}{2}\mathbb{b}^{-1}$ | $O(\mathbb{b}^{-1})$ (slower than $\mathbb{b}^{-2}$) |
| $(2, \pm 1)$ | Axial | $\left[\frac{529}{128} - \frac{105}{32}\ln\!\left(\frac{2r}{b}\right)\right]\mathbb{b}^5$ | $-2$ | **$O(\mathbb{b}^0)$ — unsuppressed!** |
| $(2, \pm 2)$ | Axial | $-\frac{221}{42}\mathbb{b}^4$ (Weyl) / $-\frac{340}{63}\mathbb{b}^4$ (RW) | $+\frac{15}{4}\mathbb{b}^{-1}$ | $O(\mathbb{b}^{-1})$ (slower than $\mathbb{b}^{-2}$) |
| $(3, 0)$ [fixed $\tilde\mu$] | Axial | $+\frac{9319}{2145}\mathbb{b}^6$ (RW) | $+\frac{3}{16}\mathbb{b}^{-1}$ | $O(\mathbb{b}^{-1})$ |
| $(3, \pm 1)$ | Axial | Nodal resonance ($\Delta_{\mathrm{vert}}=0$) | Non-perturbative $O(1)$ tilt | Resonant |
| $(3, \pm 2)$ | Axial | $+\frac{4331}{286}\mathbb{b}^6$ (RW) | $-\frac{5}{2}\mathbb{b}^{-1}$ | $O(\mathbb{b}^{-1})$ |
| $(3, \pm 3)$ | Axial | $+\frac{8825}{1716}\mathbb{b}^6$ (RW) | $+\frac{5}{2}\mathbb{b}^{-1}$ | $O(\mathbb{b}^{-1})$ |
| $(4, \pm 1)$ | Axial | $\left[\frac{430995}{32768} - \frac{51975}{4096}\ln\!\left(\frac{2r}{b}\right)\right]\mathbb{b}^9$ | $-\frac{15}{4}$ | **$O(\mathbb{b}^0)$ — unsuppressed!** |

All analytical closed-form theorems are independently verified in `verify_all.py` via: (i) exact symbolic tensor algebra & Bianchi identities, (ii) full-relativity finite-$\mathbb{b}$ Wronskian quadrature ($\mathbb{b} = 20 \dots 500$, $\tilde\varepsilon = 10^{-4} \dots 10^{-8}$), and (iii) completely independent direct forward+backward `DOP853` ODE shooting matching Wronskian quadrature to $10^{-14}$–$10^{-12}$ on the BH amplitudes and $10^{-7}$–$10^{-6}$ on the cross terms.

---

## 1. Exact $O(\varepsilon)$ Weyl Background and Counter-Rotating Dust Disk

### 1.1 Metric and Weyl Potentials
We work in geometric units $G = c = 1$ with signature $(-,+,+,+)$, Schwarzschild coordinates $(t, r, \theta, \phi)$, $f(r) \equiv 1 - 2M/r$, $x \equiv \cos\theta$, and dimensionless disk-scale ratio
$$\mathbb{b} \equiv \frac{b}{M} \gg 1.$$
*(Remark on conventions in `arXiv:2607.24938`: Eq. (35) of Chowdhury et al. introduces $\mathbb{b}_{\mathrm{Eq.(35)}} = b/(2M)$, whereas Sec. V defines $\mathbb{b} = b/M$. Here we consistently use $\mathbb{b} \equiv b/M$, so $\mathbb{b}_{\mathrm{Eq.(35)}} = \mathbb{b}/2$.)*

A general static, axisymmetric Weyl spacetime is described by the line element
$$ds^2 = -e^{2\nu}\,dt^2 + e^{2(\lambda - \nu)}\left(d\rho^2 + dz^2\right) + \rho^2 e^{-2\nu}\,d\phi^2,$$
where the Schwarzschild + disk potentials superpose linearly for $\nu = \nu_{\mathrm{BH}} + \varepsilon V$ while $\lambda = \lambda_{\mathrm{BH}} + \varepsilon L + O(\varepsilon^2)$ is quadratic in $\nu$ (hence linear in $\varepsilon$ to first order in the disk mass $M_d = \varepsilon M$). Transforming from Weyl cylindrical coordinates $(\rho, z)$ to Schwarzschild coordinates via
$$\rho = \sqrt{r(r-2M)}\sin\theta, \qquad z = (r-M)\cos\theta,$$
gives the exact $O(\varepsilon)$ background metric of Kotlařík & Kofroň (`arXiv:2211.04823`) and Chowdhury et al. (`arXiv:2607.24938`, Eqs. (24)–(33)):
$$g_{\mu\nu} = g^{(0)}_{\mu\nu} + \varepsilon\,g^{(1)}_{\mu\nu} + O(\varepsilon^2),$$
$$g^{(0)}_{\mu\nu} = \mathrm{diag}\!\left(-f,\ f^{-1},\ r^2,\ r^2\sin^2\theta\right),$$
$$g^{(1)}_{\mu\nu} = \mathrm{diag}\!\left(-2fV,\ 2f^{-1}(L-V),\ 2r^2(L-V),\ -2r^2\sin^2\theta\,V\right). \tag{1.1}$$

For the inverted (Kelvin-transformed) Kuzmin–Toomre disk of indices $(m_{\mathrm{KT}}=0, n_{\mathrm{KT}}=1)$ — whose equatorial surface density vanishes at the center so the disk avoids horizon contact — we define for $x = \cos\theta$:
$$r_b(r, |x|) \equiv \sqrt{\rho^2 + (|z| + b)^2} = \sqrt{r(r-2M)(1-x^2) + \big((r-M)|x| + b\big)^2},$$
$$d_1(r, |x|) \equiv \sqrt{\rho^2 + (|z| - M)^2} = r - M - M|x|, \qquad d_2(r, |x|) \equiv \sqrt{\rho^2 + (|z| + M)^2} = r - M + M|x|.$$
Starting from the $(0,0)$ Kuzmin–Toomre potentials
$$V^{(0,0)} = -\frac{M}{r_b}, \qquad L^{(0,0)} = -\frac{M}{r_b}\!\left(\frac{d_1}{b+M} - \frac{d_2}{b-M}\right) - \frac{2M^2}{b^2 - M^2},$$
the $(0,1)$ inverted Kuzmin–Toomre potentials are obtained by the exact operator $\mathcal{D}_b \equiv 1 + \frac{b}{2}\partial_b$:
$$V(r, |x|) \equiv V^{(0,1)} = -\frac{M}{r_b} + \frac{Mb(|z|+b)}{2r_b^3}, \qquad L(r, |x|) \equiv L^{(0,1)} = \left(1 + \frac{b}{2}\partial_b\right)L^{(0,0)}. \tag{1.2}$$
Note that at $x = 0$, $L(r, 0)$ coincides identically with Eq. (33) of `arXiv:2607.24938` (verified in `verify_all.py` to $3.5 \times 10^{-18}$):
$$L(r, 0) = \frac{b^4 M^2(M-r) + b^2 M^4\big(2\sqrt{b^2+r(r-2M)} + M - r\big) + 2M^4 r(r-2M)\big(\sqrt{b^2+r(r-2M)} + M - r\big)}{(b^2 - M^2)^2\,\big(b^2 + r(r-2M)\big)^{3/2}}.$$
For $r \gg b$, the potentials have exact multipole expansions:
$$V(r, x) = -\frac{M}{r} + O(r^{-2}), \qquad L(r, x) = O(r^{-2}),$$
confirming that the total ADM mass is $M_{\mathrm{ADM}} = M(1+\varepsilon)$ and that the spacetime is asymptotically flat with elementary flatness on the axis ($\lim_{\theta\to 0,\pi} L = 0$).

### 1.2 Off-Equator Vacuum Equations and Exact Israel Equatorial Jump
Direct evaluation of the $O(\varepsilon)$ Einstein tensor $G^{(1)}_{\mu\nu}$ for metric (1.1) confirms:
1. **Off-equator vacuum ($\theta \neq \pi/2$):** $G^{(1)}_{\mu\nu}(r, \theta) \equiv 0$ identically for all components (verified in `verify_all.py` to $< 10^{-15}$). Notice an immediate structural consequence: any near-equatorial truncation $V(r, |x|) \approx \sum_{j=0}^{j_t} V_j(r)|x|^j$ with finite $j_t$ (such as the $j_t = 0$ truncation used for test fields in `arXiv:2607.24938`) **violates the off-equator vacuum Einstein equations** $G^{(1)}_{\mu\nu} = 0$, and hence breaks the linearized Bianchi identity $\nabla^{(0)\mu}\mathcal{E}^{(1)}_{\mu\nu} = 0$ for gravitational perturbations. Consistent spin-2 perturbation theory therefore *must* keep the exact full-angle $(r, \theta)$ Weyl potentials (1.2).
2. **Exact equatorial Israel jump ($x = \cos\theta = 0$):** Because $V$ and $L$ depend on $|x|$, their second angular derivatives carry distributional jumps $\partial_\theta^2 |x| = 2\delta(x)$ at $\theta = \pi/2$. Evaluating the exact derivatives at $x = 0^+$:
   $$\left.\partial_x V\right|_{x=0^+} = \frac{3Mb(r-M)}{2\big(r(r-2M)+b^2\big)^{5/2}}, \qquad \left.\partial_x L\right|_{x=0^+} = \frac{3M^2 b}{2\big(r(r-2M)+b^2\big)^{5/2}},$$
   and reading off the coefficients of $\partial_\theta^2 V$ and $\partial_\theta^2 L$ in $G^{(1)}_{\mu\nu}$ yields the exact equatorial surface stress-energy tensor:
   $$\bar T^t{}_t = -\frac{f(r)\,w(r)}{r}\,\delta(\cos\theta), \qquad \bar T^\phi{}_\phi = \frac{M\,w(r)}{r^2}\,\delta(\cos\theta), \qquad \bar T^r{}_r = \bar T^\theta{}_\theta = 0, \tag{1.3}$$
   where the disk weight function is
   $$w(r) = \frac{3\varepsilon M b}{4\pi}\frac{r(r-2M)}{\big(r(r-2M)+b^2\big)^{5/2}}. \tag{1.4}$$
   Its $r \gg M$ Newtonian surface mass density is $\Sigma_{\mathrm{Newt}}(r) = \frac{3\varepsilon M b r^2}{4\pi(r^2+b^2)^{5/2}}$, which vanishes as $r^2$ at the origin, peaks at $r = \sqrt{2/3}\,b$, and integrates to total mass $\int_0^\infty 2\pi r \Sigma_{\mathrm{Newt}}(r)\,dr = \varepsilon M = M_d$.

### 1.3 Two-Stream Counter-Rotating Dust Interpretation and Regularity
Because $\bar T^\phi{}_\phi / (-\bar T^t{}_t) = M / (r f(r)) = v_{\mathrm{circ}}^2(r)$ equals the squared orbital speed of equatorial circular geodesics in Schwarzschild, the background stress-energy tensor (1.3) is realized **identically** by two equal-density counter-rotating streams of pressureless dust moving on equatorial circular geodesics:
$$\bar T^{\mu\nu} = \frac{1}{2}\tilde\mu(r)\,\delta(\cos\theta)\,\big(k_+^\mu k_+^\nu + k_-^\mu k_-^\nu\big), \tag{1.5}$$
where
$$k_\pm^\mu = \big(1,\ 0,\ 0,\ \pm\Omega(r)\big), \qquad \Omega(r) \equiv \sqrt{\frac{M}{r^3}}, \qquad \tilde\mu(r) \equiv \frac{w(r)}{r} = \frac{3\varepsilon M b}{4\pi}\frac{r-2M}{\big(r(r-2M)+b^2\big)^{5/2}}. \tag{1.6}$$
Here $k_\pm^\mu = \gamma^{-1} u_\pm^\mu$ with $\gamma(r) = (1 - 3M/r)^{-1/2}$ is the $t$-normalized circular geodesic tangent ($k_\pm^\alpha \nabla^{(0)}_\alpha k_\pm^\mu = 0$), and $\tilde\mu(r) = \sigma_{\mathrm{prop}}(r)\,\gamma^2(r)$.

**Physical and mathematical regularity remark:** While individual timelike circular orbits exist only outside the photon sphere $r > 3M$ (where $\sigma_{\mathrm{prop}} = \tilde\mu(1-3M/r) > 0$), the $k_\pm^\mu$-parametrization (1.5)–(1.6) satisfies $\nabla^{(0)}_\mu \bar T^{\mu\nu} \equiv 0$ identically and smoothly for **all** $r > 2M$, vanishing linearly as $(r-2M)$ at the horizon. Moreover, for $\mathbb{b} \gg 1$, the disk mass and all leading gravitational tidal responses are supported at $r \sim b \gg 6M > 3M$ where the orbits are strictly timelike, stable, and nonrelativistic ($v_{\mathrm{circ}} \sim \mathbb{b}^{-1/2} \ll 1$); the inner region $2M < r < 6M$ carries only $O(\mathbb{b}^{-4})$ of the disk mass.

---

## 2. Linearized Einstein–Disk System to $O(\varepsilon)$

### 2.1 Perturbative Expansion and Exact Parity / Time-Reversal Decoupling
Consider a static ($\partial_t = 0$) gravitational perturbation $h_{\mu\nu} = h^{(0)}_{\mu\nu} + \varepsilon\,h^{(1)}_{\mu\nu} + O(\varepsilon^2)$ around the $O(\varepsilon)$ background metric $g_{\mu\nu} = g^{(0)}_{\mu\nu} + \varepsilon\,g^{(1)}_{\mu\nu}$. Because $\bar T_{\mu\nu} = O(\varepsilon)$ already carries one power of $\varepsilon$, the linearized Einstein equations $\delta G_{\mu\nu}[g; h] = 8\pi\,\delta T_{\mu\nu}^{\mathrm{disk}}[g; h]$ expand as:
- **$O(\varepsilon^0)$ (vacuum Schwarzschild static tidal perturbation):**
  $$\mathcal{E}^{(0)}_{\mu\nu}\big[h^{(0)}\big] = 0. \tag{2.1}$$
- **$O(\varepsilon^1)$ (sourced static Schwarzschild linear operator):**
  $$\mathcal{E}^{(0)}_{\mu\nu}\big[h^{(1)}\big] = 8\pi\,\mathcal{T}^{\mathrm{eff}}_{\mu\nu} \equiv 8\pi\,\delta T^{(1)}_{\mu\nu}\big[h^{(0)}\big] - \mathcal{E}^{(1)}_{\mu\nu}\big[g^{(1)}, h^{(0)}\big]. \tag{2.2}$$
Here $\mathcal{E}^{(0)}_{\mu\nu}$ is the exact spherically symmetric linearized Einstein operator of Schwarzschild, $\mathcal{E}^{(1)}_{\mu\nu}[g^{(1)}, h^{(0)}]$ is the bilinear geometric coupling between the $O(\varepsilon)$ background metric perturbation $g^{(1)}_{\mu\nu}$ and the $O(\varepsilon^0)$ tidal field $h^{(0)}_{\mu\nu}$, and $\delta T^{(1)}_{\mu\nu}[h^{(0)}]$ is the $O(\varepsilon)$ perturbation of the counter-rotating disk stress-energy tensor induced by $h^{(0)}_{\mu\nu}$.

**Proposition 2.1 (Exact Symmetry Selection Rules).**
1. *Exact polar–axial decoupling:* The background $(g_{\mu\nu}, \bar T_{\mu\nu})$ is invariant under time reversal $\mathcal{T}: t \to -t$ (which swaps the two equal-density streams $k_+^\mu \leftrightarrow k_-^\mu$). For static ($\omega = 0$) metric perturbations in Regge–Wheeler gauge, polar components $(h_{tt}, h_{rr}, h_{\theta\theta}, h_{\phi\phi})$ are $\mathcal{T}$-even while axial components $(h_{t\theta}, h_{t\phi})$ are $\mathcal{T}$-odd. Therefore **static polar and static axial gravitational perturbations decouple identically to all orders in $\varepsilon$**.
2. *Azimuthal and equatorial-parity selection rules:* Axisymmetry ($\partial_\phi = 0$ on the background) conserves the azimuthal number $m$. Equatorial reflection symmetry $\mathcal{P}_z: \theta \to \pi - \theta$ preserves $(-1)^{\ell+m}$ for polar modes and $(-1)^{\ell+m+1}$ for axial modes; hence an incident $(\ell, m)$ tidal field mixes strictly with multipoles $\ell'$ of the **same parity** and **same $m$** satisfying
   $$\ell' - \ell \in 2\mathbb{Z} \qquad (\ell' = \ell,\ \ell \pm 2,\ \ell \pm 4,\ \dots). \tag{2.3}$$
3. *Contracted Bianchi Identity:* By diffeomorphism invariance of the Einstein–dust system, the effective source satisfies the exact $O(\varepsilon^0)$ Schwarzschild conservation identity
   $$\nabla^{(0)\mu}\mathcal{T}^{\mathrm{eff}}_{\mu\nu} \equiv 0 \tag{2.4}$$
   **both** pointwise off the equator ($x \neq 0$) and distributionally across the equatorial plane ($x = 0$, for both $\delta(x)$ and $\delta'(x)$ terms).

### 2.2 Perturbed Counter-Rotating Thin-Disk Stress-Energy Tensor $\delta T^{(1)}_{\mu\nu}[h^{(0)}]$
We derive $\delta T^{(1)\mu\nu}$ covariantly for the two pressureless dust streams $a \in \{+, -\}$ perturbed around equatorial circular geodesics by a static Schwarzschild tidal perturbation $h^{(0)}_{\mu\nu}$ in Regge–Wheeler gauge (which has $h_{tr} = h_{r\theta} = h_{r\phi} = h_{\theta\phi} = 0$, $h_{\phi\phi} = \sin^2\theta\,h_{\theta\theta}$).

For each stream $a = \pm$ with unperturbed tangent $k_a^\mu = (1, 0, 0, a\Omega)$ and unperturbed dust density $\frac{1}{2}\tilde\mu(r)\delta(x)$, let the static linear perturbations of the stream be:
- Stream tangent shift $\delta k_a^\mu = (0,\ \delta k_a^r,\ \delta k_a^\theta,\ \delta k_a^\phi)$ (we fix the affine $t$-normalization $\delta k_a^t = 0$, absorbing time-dilation shifts into $\delta\tilde\mu_a$);
- Equatorial surface-density perturbation $\frac{1}{2}\delta\tilde\mu_a(r, \phi)\,\delta(x)$;
- Vertical equatorial displacement $\delta z_a(r, \phi)$ of the thin sheet, represented distributionally by $\delta(x - \delta x_a) = \delta(x) - \delta x_a\,\delta'(x)$ where $\delta x_a = -\delta\theta_a$ at $\theta = \pi/2$ (with $k_a^\mu\partial_\mu \delta\theta_a = a\Omega\,\partial_\phi \delta\theta_a = \delta k_a^\theta$).

Let $\delta T^{\mu\nu}_a$ denote the perturbation of stream $a$'s contravariant stress-energy tensor:
$$\delta T^{\mu\nu}_a = \frac{1}{2}\left[\delta\tilde\mu_a\,k_a^\mu k_a^\nu + \tilde\mu\big(\delta k_a^\mu k_a^\nu + k_a^\mu \delta k_a^\nu\big)\right]\delta(x) - \frac{1}{2}\tilde\mu\,\delta x_a\,k_a^\mu k_a^\nu\,\delta'(x). \tag{2.5}$$
Imposing covariant conservation $\nabla_\mu (T_a^{\mu\nu}) = 0$ to linear order in $h^{(0)}$ on the Schwarzschild background gives, for each stream $a = \pm$ independently:
$$\nabla^{(0)}_\mu \delta T_a^{\mu\nu} + \delta\Gamma^\mu_{\mu\alpha}\,\bar T_a^{\alpha\nu} + \delta\Gamma^\nu_{\alpha\beta}\,\bar T_a^{\alpha\beta} = 0, \tag{2.6}$$
where $\delta\Gamma^\lambda_{\alpha\beta}[h^{(0)}]$ are the exact linearized Christoffel symbols of $h^{(0)}_{\mu\nu}$. Expanding (2.6) in the harmonic factor $e^{im\phi}$ ($\partial_\phi \to im$, $\partial_t = 0$), the $r$, $\theta$, $\phi$, and $t$ components of (2.6) separate cleanly into exact algebraic equations for $(\delta k_a^r, \delta k_a^\theta, \delta k_a^\phi, \delta x_a, \delta\tilde\mu_a)$!

#### Exact Static Perturbed Stream Solution: Polar Sector
In Regge–Wheeler gauge, the static polar perturbation has $h^{(0)}_{tt} = f H_0 Y_{\ell m}$, $h^{(0)}_{rr} = f^{-1} H_2 Y_{\ell m}$, $h^{(0)}_{\theta\theta} = r^2 K Y_{\ell m}$, $h^{(0)}_{\phi\phi} = r^2\sin^2\theta\, K Y_{\ell m}$, where vacuum Schwarzschild enforces $H_2 = H_0$ and
$$K' = H_0' + \frac{2M}{r^2 f} H_0, \qquad \frac{\ell(\ell+1)-2}{2r^2} K = \frac{f}{r} H_0' + \left(\frac{\ell(\ell+1)}{2r^2} - \frac{f}{r^2} + \frac{M^2}{r^4 f}\right)H_0. \tag{2.7}$$
Evaluating $\delta\Gamma^\nu_{\alpha\beta} k_a^\alpha k_a^\beta$ at $\theta = \pi/2$ ($x = 0$) gives two completely decoupled parity sub-cases:

- **Case P1: Equatorial-even polar modes ($\ell + m$ even: $Y_{\ell m}(\frac{\pi}{2}, \phi) \neq 0$, $\partial_\theta Y_{\ell m}(\frac{\pi}{2}, \phi) = 0$).**
  Here $\delta k_a^\theta = \delta x_a = 0$ (purely in-plane perturbations). In Schwarzschild coordinates, the exact coordinate-time geodesic equation for $k_a^\mu = dx^\mu/dt$ (avoiding $\gamma = (1-3M/r)^{-1/2}$ completely and remaining smooth for all $r > 2M$) is
  $$\frac{dk_a^\mu}{dt} + \left(\Gamma^\mu_{\alpha\beta} - k_a^\mu \Gamma^t_{\alpha\beta}\right) k_a^\alpha k_a^\beta = 0. \tag{2.8}$$
  Linearizing (2.8) around $k_a^\mu = (1, 0, 0, a\Omega)$ with $\frac{d}{dt} = im a\Omega$ and writing $\delta k_a^r = im a\Omega\,\xi_r^E$ gives:
  1. **Azimuthal component ($\mu = \phi$):** Using $\delta\Gamma^t_{t\phi} = -\frac{im}{2}H_0 Y$, $\delta\Gamma^\phi_{tt} = -\frac{im f}{2r^2}H_0 Y$, $\delta\Gamma^\phi_{\phi\phi} = +\frac{im}{2}K Y$, and the radial advection + Christoffel coefficient $(-\frac{3}{2r} + \frac{2}{r} - \frac{2M}{r^2 f})a\Omega = \frac{r - 6M}{2r(r-2M)}a\Omega$ (proportional to the Schwarzschild circular-orbit angular-momentum gradient, vanishing at the ISCO $r = 6M$):
     $$\frac{\delta k_a^\phi}{a\Omega} = -\frac{r - 6M}{2r(r-2M)}\,\xi_r^E + \frac{1}{2M}\Big((r - 4M)H_0 - M K\Big)\,Y. \tag{2.9}$$
  2. **Radial component ($\mu = r$):** Using $\delta\Gamma^r_{tt} + \Omega^2\delta\Gamma^r_{\phi\phi} = -\frac{f^2}{2}H_0' - \frac{Mf}{r^2}H_0 - \frac{Mf}{2r^3}(r^2 K)'$ (with $H_2 = H_0$ in vacuum) and substituting (2.9) into $-m^2\Omega^2\xi_r^E - 2rf\Omega^2\frac{\delta k_a^\phi}{a\Omega} + \delta\Gamma^r_{tt} + \Omega^2\delta\Gamma^r_{\phi\phi} = 0$ produces the exact radial epicyclic denominator
     $$\Delta_{\mathrm{rad}}(r; m) \equiv 1 - m^2 - \frac{6M}{r}, \tag{2.10}$$
     and the exact closed-form radial geodesic displacement
     $$\xi_r^E(r) = \frac{r^2}{2M\,\Delta_{\mathrm{rad}}(r;m)}\left[r f^2 H_0' + 2f(r - 3M) H_0 + M f\,r K'\right]Y\!\left(\tfrac{\pi}{2},\phi\right). \tag{2.11}$$
     In the Newtonian limit ($M/r \to 0$, $f \to 1$, $K = H_0 = -2\Phi_N$), (2.11) reduces identically to the standard forced Keplerian epicyclic response $\xi_r^E \to -\frac{1}{\Omega^2(1-m^2)}(\Phi_N' + \frac{2}{r}\Phi_N)Y$.
  3. **Continuity equation ($\mu = t$ of (2.6)):** Expanding $\nabla_\mu(\bar T_a^{\mu t} + \delta T_a^{\mu t}) = 0$ with $\delta k_a^r = im a\Omega\,\xi_r^E$ (noting carefully that $\Omega(r) = \sqrt{M/r^3}$ lies *inside* $\partial_r$, so $\frac{1}{r^2\Omega}\partial_r(r^2\tilde\mu\Omega\,\xi_r^E) = \frac{1}{r^{1/2}}\partial_r(r^{1/2}\tilde\mu\,\xi_r^E)$) yields
     $$\frac{\delta\tilde\mu_a}{\tilde\mu} = -\frac{1}{r^{1/2}\tilde\mu}\partial_r\!\left(r^{1/2}\tilde\mu\,\xi_r^E\right) - \frac{\delta k_a^\phi}{a\Omega} - \left(H_0 + K\right)Y + \frac{2M}{r^2 f}\,\xi_r^E. \tag{2.12}$$
     Summing the two equal streams $a = \pm$ cancels $\delta T^{(1)tr} = 0$ (preserving $\mathcal{T}$-evenness) while producing nonzero $\delta T^{(1)tt}$, $\delta T^{(1)\phi\phi}$, and $\delta T^{(1)r\phi} = im\Omega^2\tilde\mu\,\xi_r^E\,\delta(x)$, satisfying the covariant conservation identity (2.6) identically (verified symbolically in `verify_all.py` Part 3).
  4. **Remark on the $m = 0$ axisymmetric mode:** Setting $m = 0$ in (2.10) gives $\Delta_{\mathrm{rad}}(r; 0) = 1 - 6M/r$, which has a simple pole at the Schwarzschild ISCO $r = 6M$ (where circular geodesics become radially marginally unstable). In the exterior stable region $r > 6M$ — which includes the entire disk scale $r \sim b \gg 6M$ — equations (2.9)–(2.12) define the unique adiabatic perturbed disk equilibrium. Alternatively, if radial redistribution across orbits is frozen ($\delta\tilde\mu = 0, \xi_r = 0$), the ISCO pole disappears and the $m = 0$ polar response drops by one power of $\mathbb{b}$ to $\Delta k_{2,0}^{E,\mathrm{BH}} = O(\mathbb{b}^4)$ and $\alpha_{2,0}^E = O(\mathbb{b}^{-1})$. Both regimes are reported in the Executive Summary table.

- **Case P2: Equatorial-odd polar modes ($\ell + m$ odd: $Y_{\ell m}(\frac{\pi}{2}, \phi) = 0$, $\partial_\theta Y_{\ell m}(\frac{\pi}{2}, \phi) \neq 0$).**
  Here all in-plane perturbations vanish ($\xi_r^E = \delta k_a^\phi = \delta\tilde\mu_a = 0$), and the only perturbation is a **pure vertical warp** $\delta x_a = -\delta\theta_a$ of the equatorial sheet! Evaluating the $\mu = \theta$ component of (2.9) at $\theta = \pi/2$ ($\delta\Gamma^\theta_{tt} = -\frac{f}{2r^2}\partial_\theta H_0\,Y$, $\delta\Gamma^\theta_{\phi\phi} = -\frac{1}{2}\partial_\theta K\,Y$, and background restoring force $\Gamma^\theta_{\phi\phi}\Omega^2 = \Omega^2\,\delta\theta_a$):
  $$\Omega^2\,\Delta_{\mathrm{vert}}(m)\,\delta\theta_a = \frac{1}{2r^2}\!\left(f H_0 + \frac{M}{r} K\right)\partial_\theta Y_{\ell m}\!\left(\tfrac{\pi}{2},\phi\right), \qquad \Delta_{\mathrm{vert}}(m) \equiv 1 - m^2. \tag{2.16}$$
  Since $\delta\theta_+ = \delta\theta_- \equiv \delta\theta^E$ is identical for both streams (while $\delta k_a^\theta = im a\Omega\,\delta\theta^E$ cancels in $\delta T^{(1)t\theta} = 0$, preserving $\mathcal{T}$-evenness, and adds in $\delta T^{(1)\theta\phi}$), the perturbed contravariant stress-energy tensor is:
  $$\delta T^{(1)tt} = \tilde\mu\,\delta\theta^E\,\delta'(x), \qquad \delta T^{(1)\phi\phi} = \tilde\mu\Omega^2\,\delta\theta^E\,\delta'(x), \qquad \delta T^{(1)\theta\phi} = im\Omega^2\tilde\mu\,\delta\theta^E\,\delta(x). \tag{2.14}$$
  Notice the exact vertical epicyclic denominator $\Delta_{\mathrm{vert}}(m) = 1 - m^2$:
  - For $m = 0$ and $|m| \ge 2$, $\Delta_{\mathrm{vert}}(m) \neq 0$ for all $r > 2M$ (completely regular everywhere, no ISCO pole!).
  - For $|m| = 1$ ($\ell$ even, e.g. $(\ell=2, m=\pm 1)$), $\Delta_{\mathrm{vert}}(\pm 1) = 0$ identically at every radius: this is the **exact Schwarzschild nodal resonance** ($\Omega_\theta = \Omega$, reflecting the $SO(3)$ rotational degeneracy of inclined circular geodesics). A static $m = \pm 1$ vertical tidal field cannot be balanced at $O(\varepsilon)$ by a small tilt; the disk undergoes a non-perturbative $O(1)$ inclination realignment (or requires $\omega \neq 0$ or central spin $a \neq 0$ to lift the nodal degeneracy).

#### Exact Static Perturbed Stream Solution: Axial Sector
In Regge–Wheeler gauge, the static axial perturbation has only $h^{(0)}_{t\theta} = -\frac{h_0(r)}{\sin\theta}\partial_\phi Y_{\ell m}$ and $h^{(0)}_{t\phi} = h_0(r)\sin\theta\,\partial_\theta Y_{\ell m}$, where $h_0(r)$ satisfies the vacuum static Regge–Wheeler ODE
$$h_0'' + \frac{4M - \ell(\ell+1)r}{r^2(r-2M)}\,h_0 = 0. \tag{2.17}$$
Since $h^{(0)}_{tA}$ is $\mathcal{T}$-odd, the two counter-rotating streams respond with **opposite** parity relative to the polar case: $\delta\tilde\mu_+ = -\delta\tilde\mu_-$, $\delta k_+^\phi = +\delta k_-^\phi$, $\delta k_+^r = +\delta k_-^r$, and $\delta\theta_+ = -\delta\theta_-$! Consequently, summing the two streams yields ONLY $\mathcal{T}$-odd stress-energy components $\delta T^{(1)}_{t\nu}$ (zero $\delta T^{(1)}_{tt}, \delta T^{(1)}_{rr}, \delta T^{(1)}_{AB}$), confirming exact decoupling! Evaluating (2.9) and (2.6) at $\theta = \pi/2$:

- **Case A1: Equatorial-odd axial modes ($\ell + m$ odd: $Y_{\ell m}(\frac{\pi}{2},\phi) = 0$, $\partial_\theta Y_{\ell m}(\frac{\pi}{2},\phi) \neq 0$; includes $(2,\pm 1)$, $(3,0)$, $(3,\pm 2)$, $(4,\pm 1)$).**
  Here $h^{(0)}_{t\theta}|_{x=0} = 0$ and $h^{(0)}_{t\phi}|_{x=0} = h_0(r)\,\partial_\theta Y_{\ell m}(\frac{\pi}{2},\phi) \neq 0$, driving purely **in-plane** counter-opposed radial/azimuthal/density perturbations ($\delta\theta_a = 0$):
  $$\xi_r^B(r) \equiv \frac{\delta k_+^r + \delta k_-^r}{2im\Omega} = \frac{f}{\Omega\,\Delta_{\mathrm{rad}}(r;m)}\left(\frac{h_0'}{2} - \frac{h_0}{r}\right)\partial_\theta Y_{\ell m}\!\left(\tfrac{\pi}{2},\phi\right), \tag{2.18}$$
  $$\delta k_+^\phi = \delta k_-^\phi = -\frac{r - 6M}{2r(r-2M)}\,\Omega\,\xi_r^B - \frac{h_0}{r^2}\,\partial_\theta Y_{\ell m}\!\left(\tfrac{\pi}{2},\phi\right), \tag{2.19}$$
  $$\frac{\delta\tilde\mu_+ - \delta\tilde\mu_-}{2\tilde\mu} = -\frac{1}{r^{1/2}\tilde\mu}\partial_r\!\left(r^{1/2}\tilde\mu\,\xi_r^B\right) - \frac{\delta k_+^\phi}{\Omega} + \frac{2M}{r^2 f}\,\xi_r^B. \tag{2.19b}$$
  Notice the remarkable factor $(\frac{1}{2}h_0' - \frac{h_0}{r}) = \frac{1}{2r}\Psi_{\mathrm{RW}}(r)$ in (2.18) (the gravitomagnetic radial Lorentz force vanishes for a rigid frame-dragging rotation $h_0 \propto r^2$!), AND notice the **apsidal near-resonance** for $|m| = 1$ ($\ell$ even, e.g. $(2,\pm 1), (4,\pm 1)$):
  $$\Delta_{\mathrm{rad}}(r; \pm 1) = -\frac{6M}{r} \implies \xi_r^B \propto \frac{r}{6M}\cdot\frac{h_0' - 2h_0/r}{\Omega},$$
  which boosts the gravitomagnetic disk response by an entire extra power of $r/M \sim \mathbb{b}$!
  Meanwhile, for $m = 0$ ($\ell$ odd, e.g. $(3,0)$), the azimuthal continuity equation decouples ($\xi_r^B = 0$ at fixed density, or has the $r=6M$ ISCO pole in the adiabatic limit), and the direct metric coupling + azimuthal shift $\delta k_\pm^\phi = -h_0/r^2\,\partial_\theta Y$ still yields a nonzero, regular gravitomagnetic disk response!

- **Case A2: Equatorial-even axial modes ($\ell + m$ even: $Y_{\ell m}(\frac{\pi}{2},\phi) \neq 0$, $\partial_\theta Y_{\ell m}(\frac{\pi}{2},\phi) = 0$; includes $(2,0)$, $(2,\pm 2)$, $(3,\pm 1)$, $(3,\pm 3)$).**
  Here $h^{(0)}_{t\phi}|_{x=0} = 0$, $h^{(0)}_{t\theta}|_{x=0} = -im h_0(r) Y_{\ell m}(\frac{\pi}{2},\phi)$, and $\partial_\theta h^{(0)}_{t\phi}|_{x=0} = (m^2 - \ell(\ell+1))h_0(r)Y_{\ell m}(\frac{\pi}{2},\phi)$. Hence $\delta\Gamma^\theta_{t\phi}|_{x=0} = \frac{1}{2r^2}(\partial_\phi h_{t\theta} - \partial_\theta h_{t\phi})|_{x=0} = +\frac{\ell(\ell+1)}{2r^2}h_0(r)Y_{\ell m}(\frac{\pi}{2},\phi)$ for **all** $m$ (including $m = 0$). The gravitomagnetic force acts purely **vertically**, splitting the two counter-rotating streams in opposite directions ($\delta\theta_+ = -\delta\theta_-$):
  $$\Omega^2(1 - m^2)\,\delta\theta_a = -2a\Omega\,\delta\Gamma^\theta_{t\phi}\Big|_{x=0} \quad\Longrightarrow\quad \delta\theta_a = -\frac{a}{\Omega(1-m^2)}\frac{\ell(\ell+1)}{r^2}\,h_0(r)\,Y_{\ell m}\!\left(\tfrac{\pi}{2},\phi\right). \tag{2.20}$$
  **Crucial physical feature of (2.20):** Even for the **axisymmetric $m = 0$ gravitomagnetic quadrupole** $(\ell=2, m=0)$, $\delta\theta_a = \mp \frac{6}{\Omega r^2} h_0 Y_{20}(\frac{\pi}{2}) \neq 0$ is strictly nonzero (a physical Lense–Thirring vertical splitting of the counter-rotating streams), while for $|m|=1$ ($\ell$ odd, e.g. $(3,\pm 1)$), $\Delta_{\mathrm{vert}}(\pm 1) = 1 - m^2 = 0$ yields the exact vertical nodal resonance. Summing the two streams gives the contravariant perturbations
  $$\delta T^{(1)t\phi} = +\tilde\mu\Omega\,\delta\theta_+\,\delta'(x), \qquad \delta T^{(1)t\theta} = im\tilde\mu\Omega\,\delta\theta_+\,\delta(x), \tag{2.21}$$
  and lowering indices via $\delta T^{(1)}_{tA} = g^{(0)}_{tt} g^{(0)}_{AB} \delta T^{(1)tB} + g^{(0)}_{tt}\bar T^{tt} h^{(0)}_{tA} + \delta^\phi_A g^{(0)}_{\phi\phi}\bar T^{\phi\phi} h^{(0)}_{t\phi}$ satisfies the distributional axial Bianchi identity $\nabla^{(0)\mu}(8\pi\delta T^{(1)}_{\mu t} - \mathcal{E}^{(1)}_{\mu t}) \equiv 0$ identically for both $\delta'(x)$ and $\delta(x)$ (verified symbolically in `verify_all.py` Part 3).

---

## 3. Exact Sourced Master Equations, Horizon Regularity, and Additive Decomposition

### 3.1 Sourced Static Schwarzschild Master ODEs and Exact Horizon-Regular Polar Variable
Decomposing the effective $O(\varepsilon)$ source $e_{\mu\nu} \equiv 8\pi\mathcal{T}^{\mathrm{eff}}_{\mu\nu} = 8\pi\delta T^{(1)}_{\mu\nu} - \mathcal{E}^{(1)}_{\mu\nu}$ into tensor spherical harmonics $(\ell', m)$ (with orthonormal $Y_{\ell' m}$, $\int |Y_{\ell' m}|^2 d\Omega = 1$):

#### Axial Master Equation
Expand the odd-parity effective source as
$$e_{t\theta} = -\sum_{\ell'} e^{\mathrm{ax}}_{\ell' m}(r)\,\frac{\partial_\phi Y_{\ell' m}}{\sin\theta}, \qquad e_{t\phi} = +\sum_{\ell'} e^{\mathrm{ax}}_{\ell' m}(r)\,\sin\theta\,\partial_\theta Y_{\ell' m}, \tag{3.1}$$
where by orthogonality of vector spherical harmonics,
$$e^{\mathrm{ax}}_{\ell' m}(r) = \frac{1}{\ell'(\ell'+1)}\int d\Omega\left(-\frac{\partial_\phi Y_{\ell' m}^*}{\sin\theta}\,e_{t\theta} + \sin\theta\,\partial_\theta Y_{\ell' m}^*\,e_{t\phi}\right). \tag{3.2}$$
Note that the axial contracted Bianchi identity $\nabla^{(0)\mu} e_{\mu t} = 0$ is **automatically** satisfied by any vector harmonic of the form (3.1) because $\partial_\theta(\sin\theta\,e_{t\theta}) + \partial_\phi(e_{t\phi}/\sin\theta) = 0$ for axial vectors; conversely, verifying $\nabla^{(0)\mu} e_{\mu t} \equiv 0$ guarantees that no polar-vector component leaks into $e_{tA}$. Projecting $\mathcal{E}^{(0)}_{tA}[h^{(1)}] = e_{tA}$ yields the exact sourced static Regge–Wheeler ODE:
$$\mathcal{D}_{\ell'}^B\big[h_0^{(1)}\big] \equiv h_0^{(1)''} + \frac{4M - \ell'(\ell'+1)r}{r^2(r-2M)}\,h_0^{(1)} = \mathcal{S}^B_{\ell' m}(r) \equiv -\frac{2}{f(r)}\,e^{\mathrm{ax}}_{\ell' m}(r). \tag{3.3}$$
The homogeneous solutions of $\mathcal{D}_{\ell'}^B[u] = 0$ normalized asymptotically at $r \to \infty$ as $u_1^B(r) = r^{\ell'+1} + \dots$ (horizon-regular polynomial, $u_1^B(2M) = 0$) and $u_2^B(r) = r^{-\ell'} + \dots$ (decaying at $\infty$, logarithmically divergent derivative at $r \to 2M$) have constant Wronskian
$$W\big[u_1^B, u_2^B\big] \equiv u_1^B u_2^{B'} - u_1^{B'} u_2^B = -(2\ell'+1). \tag{3.4}$$
Explicitly, for $\ell' = 2$:
$$u_1^B(r) = r^2(r - 2M), \qquad u_2^B(r) = -\frac{5}{8M^5}\left[r^2(r-2M)\ln\!\left(1 - \frac{2M}{r}\right) + 2M r^2 - 2M^2 r - \frac{4}{3}M^3\right] = r^{-2} + \frac{10M}{7}r^{-3} + \dots \tag{3.5}$$

#### Polar Master Equation and Discovery of the Horizon-Regular Variable $\widetilde H_0$
Expand the static even-parity effective source $e_{\mu\nu}$ in scalar/vector/tensor spherical harmonics:
$$e_{tt} = \sum e_{tt,\ell' m} Y_{\ell' m}, \qquad e_{rr} = \sum e_{rr,\ell' m} Y_{\ell' m}, \qquad e_{rA} = \sum e_{r,\ell' m} \nabla_A Y_{\ell' m},$$
$$e_{AB} = \sum \left[r^2 e_{K,\ell' m}\,\gamma_{AB} Y_{\ell' m} + r^2 e_{G,\ell' m}\,\left(\nabla_A\nabla_B + \tfrac{1}{2}\ell'(\ell'+1)\gamma_{AB}\right)Y_{\ell' m}\right], \tag{3.6}$$
where $\gamma_{AB} = \mathrm{diag}(1, \sin^2\theta)$ is the unit $S^2$ metric and $\nabla_A$ its covariant derivative. The two static polar Bianchi identities ($\nu = r$ and $\nu = A$) relate the six source components identically:
$$\frac{2}{r} e_K = \frac{1}{r^2}\partial_r(r^2 f e_{rr}) + \frac{M}{r^2 f^2} e_{tt} + \frac{M}{r^2} e_{rr} - \frac{\ell'(\ell'+1)}{r^2} e_r, \tag{3.7a}$$
$$e_K = \frac{1}{r^2}\partial_r(r^2 f e_r) + \frac{\ell'(\ell'+1)-2}{2}\,e_G. \tag{3.7b}$$
From the trace-free angular Einstein equation $\mathcal{E}^{(0)\,\mathrm{TF}}_{AB}[h^{(1)}] = e^{\mathrm{TF}}_{AB}$, the effective anisotropic stress $e_G$ directly splits $H_0^{(1)}$ and $H_2^{(1)}$:
$$H_0^{(1)} - H_2^{(1)} = 2r^2\,e_G(r). \tag{3.8}$$
Eliminating $K^{(1)}$ and $H_2^{(1)}$ using (3.7)–(3.8) yields the exact sourced static polar master ODE for $H_0^{(1)}$ (verified symbolically in `verify_all.py` Part 3!):
$$\mathcal{D}_{\ell'}^E\big[H_0^{(1)}\big] \equiv H_0^{(1)''} + \frac{2(r-M)}{r(r-2M)}\,H_0^{(1)'} - \frac{\ell'(\ell'+1)r(r-2M) + 4M^2}{r^2(r-2M)^2}\,H_0^{(1)} = \mathcal{S}^E_{\ell' m}(r), \tag{3.9}$$
where the exact source is
$$\mathcal{S}^E_{\ell' m}(r) = -\frac{e_{tt}}{f^2} - e_{rr} - \frac{2}{f} e_K - \frac{4M}{r^2 f} e_r + \frac{2M}{f} e_G' - \frac{4M^2}{r^2 f^2} e_G. \tag{3.10}$$
Its homogeneous solutions normalized as $u_1^E(r) = r^{\ell'} + \dots$ (horizon-regular: $u_1^E(2M) = 0$) and $u_2^E(r) = r^{-\ell'-1} + \dots$ satisfy the weighted Wronskian identity
$$r(r - 2M)\,W\big[u_1^E, u_2^E\big] = -(2\ell'+1). \tag{3.11}$$
In terms of the associated Legendre functions $P_{\ell'}^2(z)$ and $Q_{\ell'}^2(z)$ with $z \equiv r/M - 1$, $u_1^E(r) \propto P_{\ell'}^2(z)$ and $u_2^E(r) \propto Q_{\ell'}^2(z)$; explicitly for $\ell' = 2$:
$$u_1^E(r) = r(r - 2M), \qquad u_2^E(r) = -\frac{15}{16M^5}\left[r(r-2M)\ln\!\left(1 - \frac{2M}{r}\right) + \frac{2M(r-M)\big(r^2 - 2Mr - \frac{2}{3}M^2\big)}{r(r-2M)}\right] = r^{-3} + \frac{3M}{r^4} + \dots \tag{3.12}$$
Note the crucial near-horizon singular behavior of $u_2^E(r)$:
$$u_2^E(r) \sim \frac{5}{4M^3\,\tilde\varepsilon} \qquad \text{as } r = 2M(1+\tilde\varepsilon) \to 2M! \tag{3.13}$$

**Theorem 3.1 (Horizon-Regular Polar Master Variable $\widetilde H_0$ and Cancellation of the $1/\tilde\varepsilon$ Shear Pole).**
Because the background Weyl disk tidally deforms the horizon geometry at $O(\varepsilon)$, the geometric effective anisotropic shear $e_G(r)$ is **finite and nonzero at the horizon**, $e_G(2M) = O(\mathbb{b}^{-3}) \neq 0$. Consequently, the last term $-\frac{4M^2}{r^2 f^2} e_G(r)$ in (3.10) has a double pole $(r-2M)^{-2}$, forcing any horizon-regular black-hole solution $H_0^{(1)}$ to satisfy the **nonzero** horizon value
$$H_0^{(1)}(2M) = +4M^2\,e_G(2M) \neq 0, \qquad H_2^{(1)}(2M) = -4M^2\,e_G(2M) \neq 0. \tag{3.14}$$
Equivalently, introducing the **average metric potential** (horizon-regular polar master variable)
$$\widetilde H_0^{(1)}(r) \equiv \frac{1}{2}\big(H_0^{(1)}(r) + H_2^{(1)}(r)\big) = H_0^{(1)}(r) - r^2 e_G(r), \tag{3.15}$$
transforms the ODE (3.9) identically into
$$\mathcal{D}_{\ell'}^E\big[\widetilde H_0^{(1)}\big] = \widetilde{\mathcal{S}}^E_{\ell' m}(r) \equiv \mathcal{S}^E_{\ell' m}(r) - \mathcal{D}_{\ell'}^E\big[r^2 e_G\big], \tag{3.16}$$
in which **every** $(r-2M)^{-2}$ pole cancels identically! Specifically:
$$\mathcal{D}_{\ell'}^E\big[r^2 e_G\big] = -\frac{4M^2}{r^2 f^2}\,e_G + \frac{2r - 2M}{r-2M} \cdot 2 e_G + \frac{4r^2 - 6Mr}{r-2M} e_G' + r^2 e_G'' - \frac{\ell'(\ell'+1)}{f} e_G,$$
whose $(r-2M)^{-2}$ pole $-\frac{4M^2}{r^2 f^2}e_G$ cancels that of $\mathcal{S}^E$ identically! In the far zone $r \gg b$, because the monopole part $-M/r$ of $V$ preserves spherical symmetry (contributing zero to $e_G$), the leading anisotropic shear $r^2 e_G$ is strictly subleading relative to the $O(\mathbb{b}^{2\ell+1})$ polar matter response (and is retained explicitly when reconstructing $H_0^{(1)} = \widetilde H_0^{(1)} + r^2 e_G$ at finite $\mathbb{b}$). At the horizon $r_0 = 2M(1+\tilde\varepsilon)$, $\widetilde H_0^{(1)}(2M) = 0$ identically for a regular black hole, and the horizon-regular Zerilli–Moncrief variable is completely free of the $1/\tilde\varepsilon$ tidal-shear coordinate artifact. Imposing the physical reflecting boundary condition $\mathcal{B}_{\mathcal{R}}[\widetilde H_0] = 0$ at $r_0 = 2M(1+\tilde\varepsilon)$ (which coincides with $\mathcal{B}_{\mathcal{R}}[H_0] = 0$ for the isolated object since $e_G^{(0)} = 0$) cancels the $1/\tilde\varepsilon$ pole identically, yielding a completely $\tilde\varepsilon$-independent cross-term coefficient $\alpha_{\ell m}^E(\mathbb{b})$ down to $\tilde\varepsilon = 10^{-8}$ (verified numerically to 6+ digits in `verify_all.py` Part 6).

### 3.2 Exact Love Number Normalization and Isolated Reflecting ECO Benchmark
Following Binnington–Poisson and Cardoso et al. (`arXiv:1701.01116`, Table I), for a static exterior multipole with far-zone ($r \gg b \gg M$) expansion
$$H_0(r) = c_1^E\,r^\ell\big(1 + O(M/r)\big) + c_2^E\,r^{-\ell-1}\big(1 + O(M/r)\big),$$
$$h_0(r) = c_1^B\,r^{\ell+1}\big(1 + O(M/r)\big) + c_2^B\,r^{-\ell}\big(1 + O(M/r)\big), \tag{3.17}$$
the dimensionless static electric (polar) and magnetic (axial) Love numbers are normalized as:
$$k_\ell^E = +\frac{1}{2M^{2\ell+1}}\frac{c_2^E}{c_1^E}, \qquad k_\ell^B = -\frac{\ell}{2(\ell+1)M^{2\ell+1}}\frac{c_2^B}{c_1^B}. \tag{3.18}$$
*(Remark: For a Schwarzschild black hole in vacuum, regularity at $r = 2M$ forces $c_2^{E/B} = 0$, so $k_\ell^{E/B,\mathrm{BH}} = 0$.)*

For an isolated reflecting horizonless ultracompact object with surface at $r_0 = 2M(1+\tilde\varepsilon)$ ($0 < \tilde\varepsilon \ll 1$), a general linear reflecting boundary condition with reflectivity $\mathcal{R} \in [-1, +1]$ imposed on the master variable $\Psi \in \{\Psi_{\mathrm{RW}}, \Psi_{\mathrm{ZM}}\}$ in tortoise coordinate $r_* = r + 2M\ln(r/(2M)-1)$ takes the Robin form
$$\cos\Theta_{\mathcal{R}}\,\Psi(r_0) + \sin\Theta_{\mathcal{R}}\,2M\left.\frac{d\Psi}{dr_*}\right|_{r_0} = 0, \qquad \Psi(r) = \Psi_1(r) + \kappa_\ell^{\mathrm{iso}}(\tilde\varepsilon;\mathcal{R})\,\Psi_2(r), \tag{3.19}$$
where Dirichlet ($\mathcal{R} = +1$: $\Psi(r_0) = 0$) and Neumann ($\mathcal{R} = -1$: $\partial_{r_*}\Psi(r_0) = 0$) are the two mirror-surface limits. Solving (3.19) gives
$$\kappa_\ell^{\mathrm{iso}}(\tilde\varepsilon;\mathcal{R}) = -\frac{\mathcal{B}_{\mathcal{R}}[\Psi_1]}{\mathcal{B}_{\mathcal{R}}[\Psi_2]}. \tag{3.20}$$
For the perfectly reflecting Dirichlet mirror ($\mathcal{R} = +1$, $\Psi_{\mathrm{RW}}(r_0) = 0$ and $\Psi_{\mathrm{ZM}}(r_0) = 0$), expanding (3.20) as $\tilde\varepsilon \to 0$ reproduces Table I of Cardoso et al. (`arXiv:1701.01116`) identically (verified to 30-digit precision in `verify_all.py` Part 2):
$$k_2^{E,\mathrm{iso}} = \frac{8}{5(7 + 3\ln\tilde\varepsilon)}, \qquad k_3^{E,\mathrm{iso}} = \frac{8}{35(10 + 3\ln\tilde\varepsilon)},$$
$$k_2^{B,\mathrm{iso}} = \frac{32}{5(25 + 12\ln\tilde\varepsilon)}, \qquad k_3^{B,\mathrm{iso}} = \frac{32}{7(197 + 60\ln\tilde\varepsilon)}. \tag{3.21}$$
Notice that for **both** polar and axial Dirichlet mirrors, $k_\ell^{\mathrm{iso}}(\tilde\varepsilon) = O(-1/\ln\tilde\varepsilon)$ is logarithmically small as $\tilde\varepsilon \to 0$; for Neumann mirrors ($\mathcal{R} = -1$), $\partial_{r_*}\Psi_1(r_0) = O(\tilde\varepsilon)$ while $\partial_{r_*}\Psi_2(r_0) = O(1)$, so $k_\ell^{\mathrm{iso}}(\tilde\varepsilon) = O(\tilde\varepsilon)$ is polynomially small with no logarithm.

### 3.3 Theorem 3.2: Exact $O(\varepsilon)$ Additive Decomposition via Wronskian Perturbation Theory
We now prove the exact $O(\varepsilon)$ additive decomposition for **both** polar and axial sectors, **any** $(\ell, m) \to (\ell', m)$, and **any** linear reflecting boundary condition $\mathcal{B}_{\mathcal{R}}$ at $r_0 = 2M(1+\tilde\varepsilon)$.

Let $u(r)$ denote either $h_0(r)$ (axial, weight $p(r) \equiv 1$) or $\widetilde H_0(r)$ (polar, weight $p(r) \equiv r(r-2M)$), satisfying the Sturm–Liouville ODE
$$\frac{d}{dr}\!\left(p(r)\frac{du}{dr}\right) + q_{\ell'}(r)\,u(r) = p(r)\,\mathcal{S}_{\ell' m}(r), \qquad p(r)\,W[u_1, u_2] = -(2\ell'+1). \tag{3.22}$$
At $O(\varepsilon^0)$, an incident $(\ell, m)$ tidal field on the isolated reflecting object has the exact linear combination
$$u^{(0)}_{\ell m}(r) = u_{1,\ell}(r) + \kappa_\ell^{\mathrm{iso}}(\tilde\varepsilon)\,u_{2,\ell}(r), \tag{3.23}$$
where $\kappa_\ell^{\mathrm{iso}}(\tilde\varepsilon) = \mathcal{N}_\ell\,M^{2\ell+1} k_\ell^{\mathrm{iso}}(\tilde\varepsilon)$ with $\mathcal{N}_\ell^E = 2$ and $\mathcal{N}_\ell^B = -\frac{2(\ell+1)}{\ell}$.

Because the $O(\varepsilon)$ source $\mathcal{S}_{\ell'\ell, m}[u^{(0)}]$ is **strictly linear** in $u^{(0)}$, it splits identically into two pieces:
$$\mathcal{S}_{\ell'\ell, m}\big[u^{(0)}\big](r) = \mathcal{S}_{\ell'\ell, m}^{\mathrm{BH}}(r) + \kappa_\ell^{\mathrm{iso}}(\tilde\varepsilon)\,\mathcal{S}_{\ell'\ell, m}^{\mathrm{dec}}(r), \tag{3.24}$$
where $\mathcal{S}^{\mathrm{BH}} \equiv \mathcal{S}[u_{1,\ell}]$ is the source generated by the black-hole growing mode $u_{1,\ell}(r) \sim r^{\ell}$ (or $r^{\ell+1}$), and $\mathcal{S}^{\mathrm{dec}} \equiv \mathcal{S}[u_{2,\ell}]$ is the source generated by the decaying ECO mode $u_{2,\ell}(r) \sim r^{-\ell-1}$ (or $r^{-\ell}$).

By variation of parameters using the exact Wronskian (3.22), the general solution of the sourced $O(\varepsilon)$ ODE for mode $\ell'$ is
$$u^{(1)}_{\ell'}(r) = \big(C_1^{\mathrm{hom}} + I_1(r)\big)\,u_{1,\ell'}(r) + \big(C_2^{\mathrm{hom}} + I_2(r)\big)\,u_{2,\ell'}(r), \tag{3.25}$$
where the regularized Wronskian integrals are defined from the surface $r_0$ upward:
$$I_1(r) = \frac{1}{2\ell'+1}\int_{r_0}^r p(r')\,u_{2,\ell'}(r')\,\mathcal{S}_{\ell'\ell, m}(r')\,dr', \qquad I_2(r) = -\frac{1}{2\ell'+1}\int_{r_0}^r p(r')\,u_{1,\ell'}(r')\,\mathcal{S}_{\ell'\ell, m}(r')\,dr'. \tag{3.26}$$
Note that at $r = r_0$, $I_1(r_0) = I_2(r_0) = 0$ and $I_1'(r_0) u_1(r_0) + I_2'(r_0) u_2(r_0) = 0$ (by construction of variation of parameters!), so the inhomogeneous particular solution $u_{\mathrm{part}}^{(1)} = I_1 u_1 + I_2 u_2$ satisfies **both** $u_{\mathrm{part}}^{(1)}(r_0) = 0$ AND $u_{\mathrm{part}}^{(1)'}(r_0) = 0$ identically!

Imposing the linear reflecting boundary condition at $r_0 = 2M(1+\tilde\varepsilon)$ — including any $O(\varepsilon)$ perturbation $\delta\mathcal{B}_{\mathcal{R}}$ of the boundary operator itself caused by the background Weyl shift $g^{(1)}_{\mu\nu}(r_0)$ (such as the tortoise shift $\delta r_*$ or local curvature shift, all of size $O(V(r_0), L(r_0)) = O(\mathbb{b}^{-1})$ to $O(\mathbb{b}^{-2})$) — gives:
$$\mathcal{B}_{\mathcal{R}}\big[u^{(1)}_{\ell'}\big] + \delta\mathcal{B}_{\mathcal{R}}\big[u^{(0)}_{\ell}\big]\,\delta_{\ell'\ell} = 0 \quad\Longrightarrow\quad C_2^{\mathrm{hom}} = \kappa_{\ell'}^{\mathrm{iso}}(\tilde\varepsilon)\,C_1^{\mathrm{hom}} + \delta\kappa_{\ell}^{\mathrm{BC}}(\tilde\varepsilon, \mathbb{b})\,\delta_{\ell'\ell}, \tag{3.27}$$
where $\delta\kappa_\ell^{\mathrm{BC}} = -\frac{\delta\mathcal{B}_{\mathcal{R}}[u^{(0)}_\ell]}{\mathcal{B}_{\mathcal{R}}[u_{2,\ell}]}$.

Extracting the far-zone ($r \gg b \gg M$) ratio of the decaying coefficient $c_2(r) = \kappa_\ell^{\mathrm{iso}}\delta_{\ell'\ell} + \varepsilon(C_2^{\mathrm{hom}} + I_2(r))$ to the growing tidal coefficient $c_1(r) = 1 + \varepsilon(C_1^{\mathrm{hom}} + I_1(r))$ (setting $C_1^{\mathrm{hom}} = -I_1^{\mathrm{ren}}(\infty)$ so that the external tidal field is normalized to unit amplitude $c_1 = 1 + O(\varepsilon^2)$ at $r \to \infty$, after subtracting any algebraic $r^k$ background-tail terms into the asymptotic definition of the tidal field — see Sec. 4.1 below!) yields the **exact $O(\varepsilon)$ Love number response**:

**Theorem 3.2 (Exact $O(\varepsilon)$ Additive Decomposition Theorem).**
*For every non-resonant gravitational multipole $(\ell, m) \to (\ell', m)$ in either the polar ($E$) or axial ($B$) sector and every linear reflecting boundary condition $\mathcal{B}_{\mathcal{R}}$ at $r_0 = 2M(1+\tilde\varepsilon)$, the static tidal response splits additively to $O(\varepsilon)$ as:*
$$\kappa_{\ell'\ell, m}(\varepsilon, \tilde\varepsilon, \mathbb{b}; r) = \kappa_\ell^{\mathrm{iso}}(\tilde\varepsilon)\,\delta_{\ell'\ell} + \varepsilon\,\Delta\kappa_{\ell'\ell, m}^{\mathrm{BH}}(\mathbb{b}; r) + \varepsilon\,\Delta\kappa_{\ell'\ell, m}^{\mathrm{cross}}(\tilde\varepsilon, \mathbb{b}; r) + O(\varepsilon^2), \tag{3.28}$$
*with the exact Wronskian formulas:*
1. **Accreting Black-Hole Love Number (independent of $\tilde\varepsilon$ and $\mathcal{R}$):**
   $$\Delta\kappa_{\ell'\ell, m}^{\mathrm{BH}}(\mathbb{b}; r) = -\frac{1}{2\ell'+1}\int_{2M}^{r} p(r')\,u_{1,\ell'}(r')\,\mathcal{S}_{\ell'\ell, m}^{\mathrm{BH}}(r')\,dr'\ \Big|_{\mathrm{ren}} \quad \text{(plus any far-zone } r^2 e_G \text{ shift in polar)}, \tag{3.29}$$
   where the subscript $\mathrm{ren}$ denotes the standard analytic-continuation / Hadamard finite part subtracting the polynomial $r^k$ ($k \ge 1$) tidal-field tail at $r \gg b$ (leaving any $\ln(r/b)$ logarithmic running explicitly intact!).
2. **Boundary-Dependent Disk Cross Term:**
   $$\Delta\kappa_{\ell'\ell, m}^{\mathrm{cross}}(\tilde\varepsilon, \mathbb{b}; r) = \kappa_\ell^{\mathrm{iso}}(\tilde\varepsilon)\,I_{2,\ell'\ell}^{\mathrm{dec}}(r)\Big|_{\mathrm{ren}} - \kappa_{\ell'}^{\mathrm{iso}}(\tilde\varepsilon)\,I_{1,\ell'\ell}^{\mathrm{BH}}(r)\Big|_{\mathrm{ren}} - \kappa_{\ell'}^{\mathrm{iso}}(\tilde\varepsilon)\,\kappa_\ell^{\mathrm{iso}}(\tilde\varepsilon)\,I_{1,\ell'\ell}^{\mathrm{dec}}\,\delta_{\ell'\ell} + \delta\kappa_\ell^{\mathrm{BC}}(\tilde\varepsilon, \mathbb{b})\,\delta_{\ell'\ell}, \tag{3.30}$$
   where
   $$I_{2,\ell'\ell}^{\mathrm{dec}}(r) = -\frac{1}{2\ell'+1}\int_{r_0}^{r} p(r')\,u_{1,\ell'}(r')\,\mathcal{S}_{\ell'\ell, m}^{\mathrm{dec}}(r')\,dr', \qquad I_{1,\ell'\ell}^{\mathrm{BH}}(r) = +\frac{1}{2\ell'+1}\int_{r_0}^{r} p(r')\,u_{2,\ell'}(r')\,\mathcal{S}_{\ell'\ell, m}^{\mathrm{BH}}(r')\,dr'. \tag{3.31}$$

**Corollary 3.3 (Exact Origin of the Large-$\mathbb{b}$ Breakdown of $\mathbb{b}^{-2}$ Suppression!).**
Look immediately at the **diagonal** ($\ell' = \ell$) linear-in-$k_\ell^{\mathrm{iso}}$ cross-term coefficient in (3.30)–(3.31):
$$\alpha_{\ell m}(\mathbb{b}; r) \equiv \left.\frac{\Delta k_{\ell m}^{\mathrm{cross}}(\tilde\varepsilon, \mathbb{b}; r)}{\varepsilon\,k_\ell^{\mathrm{iso}}(\tilde\varepsilon)}\right|_{\text{leading in } k_\ell^{\mathrm{iso}}} = -\frac{1}{2\ell+1}\int_{r_0}^{r} p(r')\Big[u_{1,\ell}(r')\,\mathcal{S}_{\ell\ell, m}^{\mathrm{dec}}(r') + u_{2,\ell}(r')\,\mathcal{S}_{\ell\ell, m}^{\mathrm{BH}}(r')\Big]dr' + \frac{\delta\kappa_\ell^{\mathrm{BC}}}{\kappa_\ell^{\mathrm{iso}}}. \tag{3.32}$$
*Why did the scalar $j_t = 0$ test field in `arXiv:2607.24938` decay as $\mathbb{b}^{-2}$, whereas consistent gravity does NOT?*
- For the scalar $j_t = 0$ test field, the perturbation potential is purely $L(r, 0)$ (no matter perturbation $\delta T_{\mu\nu}$!), which scales as $L(r, 0) \sim M^2/(r^2+b^2)^{1/2} \sim O(\mathbb{b}^{-2})$ at $r \sim b$. In the cross integral $\int u_1(r) u_2(r)\,L(r, 0)\,dr$, since $u_1(r) u_2(r) \sim r^\ell \cdot r^{-\ell-1} = r^{-1}$, the $r \sim b$ region contributes $\int (dr/r) \cdot (M^2/b^2) \sim O(\mathbb{b}^{-2})$!
- **For self-gravitating spin-2 perturbations, the disk matter perturbation $\delta T^{(1)}_{\mu\nu}$ scales as the Newtonian surface density $\tilde\mu(r) \sim \varepsilon M b / (r^2 + b^2)^{5/2} \sim \varepsilon M / b^4$ multiplied by the dynamical disk susceptibility $\propto 1/\Omega^2 = r^3/M$.**
  Evaluating the exact power counting at the disk scale $r \sim b$:
  - **Polar matter source:** $\mathcal{S}^E_{\mathrm{mat}}[u] \sim \delta\tilde\mu \sim \frac{r\tilde\mu}{M}\,u \sim \frac{1}{b^3}\,u$, so with $p(r) \sim r^2 \sim b^2$ every factor of $M$ cancels in the Newtonian limit:
    - **BH integral** (dimension $L^{2\ell+1}$): $\Delta\kappa_\ell^{E,\mathrm{BH}} \sim \int r^2\,dr \cdot r^\ell \cdot \frac{r\tilde\mu}{M} \cdot r^\ell \sim \varepsilon\,b^{2\ell+1} \implies \Delta k_\ell^{E,\mathrm{BH}} \sim \varepsilon\,\mathbb{b}^{2\ell+1}$ (e.g. $\varepsilon\,\mathbb{b}^5$ for $\ell = 2$).
    - **Cross integral** (dimensionless): $\alpha_{\ell m}^E \sim \int r^2\,dr \cdot u_1(r) \cdot \frac{r\tilde\mu}{M} \cdot u_2(r) \sim \int \frac{r^2\tilde\mu}{M}\,dr \sim \frac{b^2}{b^4}\cdot b^2 \sim \mathbb{b}^0 = O(1)$!
    Both $M$ and $b$ cancel identically in the polar cross integral: in Newtonian gravity, a tidal field $r^\ell$ and the central object's induced multipole $k_\ell^{\mathrm{iso}} M^{2\ell+1} r^{-\ell-1}$ both polarize the self-gravitating disk at $r \sim b$ by a dimensionless fraction $\sim \varepsilon = M_d/M$ completely independent of $b/M$.
  - **Polar apsidal near-resonance ($|m|=1$, $\ell$ odd):** Because $\Delta_{\mathrm{rad}} = -6M/r$ introduces an extra factor $r/(6M) \sim \mathbb{b}$ from relativistic pericenter precession, both terms are boosted by $O(\mathbb{b})$: $\Delta k_\ell^{E,\mathrm{BH}} \propto \varepsilon\mathbb{b}^{2\ell+2}$ and $\alpha_{\ell,\pm 1}^E \propto \mathbb{b}^{+1}\ln(2r/b)$.
  - **Axial generic ($m \neq \pm 1$):** Gravitomagnetic coupling carries one power of $v_{\mathrm{circ}}^2 \sim M/r \sim \mathbb{b}^{-1}$ relative to the polar sector, giving $\Delta k_\ell^{B,\mathrm{BH}} \propto \varepsilon\mathbb{b}^{2\ell}$ and $\alpha_{\ell m}^B \propto \mathbb{b}^{-1}$.
  - **Axial apsidal near-resonance ($|m|=1$, $\ell$ even):** The apsidal $O(\mathbb{b})$ boost cancels the gravitomagnetic $\mathbb{b}^{-1}$ factor, yielding $\Delta k_\ell^{B,\mathrm{BH}} \propto \varepsilon\mathbb{b}^{2\ell+1}$ and unsuppressed $\alpha_{\ell,\pm 1}^B = O(\mathbb{b}^0)$.
  - **Off-diagonal multipole mixing ($\ell \to \ell' = \ell + 2k$, $k \ge 1$):** Replacing $u_{1,\ell} \to u_{1,\ell'} \sim r^{\ell'}$ while keeping $u_{2,\ell} \sim r^{-\ell-1}$ multiplies the cross integral by $r^{\ell'-\ell} \sim \mathbb{b}^{\ell'-\ell}$, so off-diagonal cross terms grow as $\mathbb{b}^{\ell'-\ell}$ (polar) and $\mathbb{b}^{\ell'-\ell-1}$ (axial, or $\mathbb{b}^{\ell'-\ell}$ for $m=\pm 1$).

Meanwhile, the boundary-operator perturbation term $\delta\kappa_\ell^{\mathrm{BC}}/\kappa_\ell^{\mathrm{iso}}$ in (3.32) is evaluated strictly at $r_0 \approx 2M$, where $V(2M, x) = -\frac{M}{2b} + O(\mathbb{b}^{-3})$ is a **pure constant** (a pure redshift rescaling of $t$ that leaves static spatial boundary conditions invariant!) and the first nontrivial gradient/tidal distortion of the background at the horizon is $L(2M, x) = O(\mathbb{b}^{-2})$ and $\partial_r V(2M, x) = O(\mathbb{b}^{-3})$. Thus $\delta\kappa_\ell^{\mathrm{BC}}/\kappa_\ell^{\mathrm{iso}} = O(\mathbb{b}^{-2})$ is strictly subleading compared to the $O(\mathbb{b}^0)$, $O(\mathbb{b}^{+1})$, and $O(\mathbb{b}^{-1})$ disk-scale Wronskian integrals!

---

## 4. Exact Closed-Form Large-$\mathbb{b}$ Theorems (Polar & Axial Sectors)

We now compute the **exact rational closed-form** coefficients of $\Delta k_{\ell'\ell, m}^{\mathrm{BH}}$ and $\alpha_{\ell'\ell, m}$ at leading order in $\mathbb{b} \gg 1$ for both sectors, including all logarithmic running terms and off-diagonal multipole mixing. All integrals are evaluated analytically using the exact rational master integral recurrence
$$J(k, n) \equiv \int_0^\infty \frac{u^k}{(u^2 + 1)^{n/2}}\,du = \frac{\Gamma\!\left(\frac{k+1}{2}\right)\Gamma\!\left(\frac{n-k-1}{2}\right)}{2\,\Gamma\!\left(\frac{n}{2}\right)} \qquad (k < n - 1), \tag{4.1}$$
and, for divergent large-$u$ ($u \equiv r/b \gg 1$) integrals generating $\ln(2r/b)$ running, the exact asymptotic expansion of the cutoff integral $\int_0^U \frac{u^k}{(u^2+1)^{n/2}}\,du$ as $U = r/b \to \infty$:
$$\int_0^U \frac{u^{n-1}}{(u^2+1)^{n/2}}\,du = \ln(2U) - \frac{1}{2}\left(H_{(n-2)/2}\ \text{or}\ \psi\!\left(\tfrac{n}{2}\right) + \gamma_E\right) + O(U^{-2}), \tag{4.2}$$
where explicitly for odd $n = 2p + 1$: $\int_0^U \frac{u^{2p}}{(u^2+1)^{p+1/2}}\,du = \ln(2U) - \sum_{j=1}^p \frac{1}{2j - 1} + O(U^{-2})$ (and higher powers $u^{2p+2q}/(u^2+1)^{p+1/2}$ yield pure polynomials in $U$ plus an exact rational coefficient of $\ln(2U)$ plus an exact rational constant!). Notice that the polynomial $U^{2q}$ terms in $I_2(r)$ multiply $u_{2,\ell'}(r) \sim r^{-\ell'-1}$ to produce $r^{-\ell'-1+2q}$ ($-\ell'-1+2q > -\ell'-1$), which are the standard **far-zone power-law corrections to the growing tidal field** $r^{\ell'}$ induced by the $1/r^3$ disk tail (analogous to the $1/r$ Schwarzschild PN corrections inside $u_1$), whereas the $r^0$ and $\ln(2r/b)$ terms in $I_2(r)$ sit directly on the $r^{-\ell'-1}$ response multipole and define the physical (renormalized) tidal Love number and its RG beta function!

### 4.1 Exact Polar Sector Closed-Form Formulas (Arbitrary $\ell, \ell', m$)
In the disk-scale region $r = b u$ ($u = O(1)$, $\mathbb{b} \gg 1$), the background metric has $f = 1 + O(\mathbb{b}^{-1})$, the homogeneous solutions approach $u_{1,\ell}(r) = b^\ell u^\ell$ and $u_{2,\ell}(r) = b^{-\ell-1} u^{-\ell-1}$, and the dimensionless disk surface density is
$$\tilde\mu(b u) = \frac{3\varepsilon M}{4\pi b^4}\,g(u), \qquad g(u) \equiv \frac{u}{(u^2 + 1)^{5/2}}. \tag{4.3}$$
By exact power counting, the geometric coupling $\mathcal{E}^{(1)}_{\mu\nu}[g^{(1)}, h^{(0)}]$ in the polar sector is $O(\mathbb{b}^{-1})$ smaller than $\delta T^{(1)}_{\mu\nu}[h^{(0)}]$ for all non-resonant modes (since $V \sim M/b \sim \mathbb{b}^{-1}$, whereas $\delta T^{(1)}_{tt} \sim \tilde\mu/\Omega^2 \sim M^0 b^{-1}$!). Let us define the normalized associated Legendre amplitudes at the equator ($\int_{-1}^1 \tilde P_{\ell m}(x)^2\,dx = 1$):
$$A_{\ell m} \equiv \tilde P_{\ell m}(0) \quad (\ell+m\text{ even}), \qquad B_{\ell m} \equiv \left.\partial_\theta \tilde P_{\ell m}(\cos\theta)\right|_{\theta=\pi/2} = -\tilde P'_{\ell m}(0) \quad (\ell+m\text{ odd}). \tag{4.4}$$
(Since $Y_{\ell m}(\theta, \phi) = \frac{1}{\sqrt{2\pi}}\tilde P_{\ell m}(\cos\theta)e^{im\phi}$, the azimuthal integral $\int_0^{2\pi} e^{-im\phi} e^{im\phi}\,d\phi = 2\pi$ cancels $(1/\sqrt{2\pi})^2$ identically!)

#### Theorem 4.1 (Exact Universal Polar Large-$\mathbb{b}$ Formulas — In-Plane Modes, $\ell + m$ Even, $m^2 \neq 1$)
For any polar mode with $\ell + m$ even and $m^2 \neq 1$ (valid for $|m| \ge 2$ on all $r > 2M$, and for adiabatic $m = 0$ on $r > 6M$), substituting the leading Newtonian limit of (2.9)–(2.12) into the polar source (3.10) gives $\mathcal{S}^E_{\ell'\ell, m}[u](r) = -8\pi A_{\ell' m} A_{\ell m}\,\delta\tilde\mu_{\mathrm{in}}(r)$ where, for a power-law profile $u(r) = r^\alpha$ ($\alpha = \ell$ for $u_{1,\ell}$, $\alpha = -\ell-1$ for $u_{2,\ell}$):
$$\xi_r^E = \frac{\alpha + 2}{2M(1-m^2)}\,r^{\alpha+2}, \qquad \frac{\delta k_a^\phi}{a\Omega} = -\frac{1}{2r}\,\xi_r^E + \frac{r^{\alpha+1}}{2M}, \qquad \delta\tilde\mu_{\mathrm{in}} = -\frac{1}{r^{1/2}}\partial_r\!\left(r^{1/2}\tilde\mu\,\xi_r^E\right) - \tilde\mu\,\frac{\delta k_a^\phi}{a\Omega}.$$
Integrating by parts directly inside the exact Wronskian integral against $r^\beta$ yields a **manifestly $(\alpha \leftrightarrow \beta)$-symmetric bilinear form** plus an exact asymptotic boundary term:
$$\int_0^R r^{\beta+2}\,\delta\tilde\mu_{\mathrm{in}}[r^\alpha]\,dr = \frac{1}{2M}\left(\frac{(\alpha+2)(\beta+2)}{1-m^2} - 1\right)\int_0^R r^{\alpha+\beta+3}\,\tilde\mu(r)\,dr - \Big[r^{\beta+2}\tilde\mu(r)\,\xi_r^E(r)\Big]_0^R. \tag{4.5}$$
Evaluating the exact finite-part integral functional
$$\mathcal{I}_{2q}(U) \equiv \mathrm{FP}\!\int_0^U \frac{u^{2q}}{(u^2+1)^{5/2}}\,du = c_{\log}^{(2q)}\ln(2U) + c_0^{(2q)}, \qquad c_{\log}^{(2q)} = (-1)^{q-2}\binom{-5/2}{q-2} = \frac{(2q-1)!!}{3\cdot 2^{q-2}(q-2)!}\quad (q \ge 2) \tag{4.6}$$
(where e.g. $\mathcal{I}_8(U) = \frac{35}{8}\ln(2U) - \frac{389}{96}$) and including the finite boundary piece $-\frac{\alpha+2}{1-m^2}\,c_{\log}^{(\alpha+\beta+4)}$ for even $\alpha + \beta + 4 \ge 4$ yields the **exact universal closed-form polar in-plane theorem** for all $\ell, \ell' \ge 2$ with $\ell \equiv \ell' \equiv m \pmod 2$ and $m^2 \neq 1$:
$$\Delta k_{\ell'\ell, m}^{E,\mathrm{BH}}(\mathbb{b}; r) = \frac{3\,A_{\ell' m} A_{\ell m}}{2(2\ell'+1)}\,\varepsilon\,\mathbb{b}^{\ell+\ell'+1}\left[\left(\frac{(\ell+2)(\ell'+2)}{1-m^2} - 1\right)\mathcal{I}_{\ell+\ell'+4}\!\left(\frac{r}{b}\right) - \frac{\ell+2}{1-m^2}\,c_{\log}^{(\ell+\ell'+4)}\right], \tag{4.7}$$
and for the diagonal ($\ell' = \ell$) cross term (where $\alpha + \beta = -1$, the boundary term vanishes as $O(U^{-2})$, both $I_2^{\mathrm{dec}}$ and $-I_1^{\mathrm{BH}}$ contribute equally by $(\alpha \leftrightarrow \beta)$ symmetry, and $\int_0^\infty \frac{u^3}{(u^2+1)^{5/2}}\,du = \frac{2}{3}$):
$$\lim_{\mathbb{b}\to\infty} \alpha_{\ell m}^E(\mathbb{b}) = \frac{4\big(\ell(\ell+1) - m^2 - 1\big)}{(2\ell+1)(m^2 - 1)}\,\big|\tilde P_{\ell m}(0)\big|^2 \qquad \big(\text{strictly nonzero } O(\mathbb{b}^0)\big), \tag{4.8}$$
while for off-diagonal multipole mixing ($\ell' = \ell + 2k$, $k \ge 1$, where $I_{2,\ell'\ell}^{\mathrm{dec}} \propto \mathbb{b}^{2k}$ dominates over $I_{1,\ell'\ell}^{\mathrm{BH}} \propto \mathbb{b}^{-2k}$, the integrand $u^{2k+3}/(u^2+1)^{5/2}$ is odd in $u$ with zero logarithm and zero $U^0$ boundary term):
$$\frac{\Delta k_{\ell+2k \leftarrow \ell, m}^{E,\mathrm{cross}}(\tilde\varepsilon, \mathbb{b})}{\varepsilon\,k_\ell^{E,\mathrm{iso}}(\tilde\varepsilon)} = \frac{3\,A_{\ell+2k, m} A_{\ell m}}{2(\ell+2k)+1}\,\mathbb{b}^{2k}\left(\frac{(1-\ell)(\ell+2k+2)}{1-m^2} - 1\right)\mathrm{FP}\!\int_0^U \frac{u^{2k+3}}{(u^2+1)^{5/2}}\,du. \tag{4.9}$$
Specializing (4.7)–(4.9) immediately gives every polar in-plane entry in the Executive Summary table:
- $(\ell=2, m=\pm 2)$ ($A_{2,2}^2 = \frac{15}{16}$): $\Delta k_{2,\pm 2}^{E,\mathrm{BH}} = \varepsilon\big[\frac{9071}{1024} - \frac{1995}{256}\ln(2r/b)\big]\mathbb{b}^5$, $\alpha_{2,\pm 2}^E = +\frac{1}{4}$.
- $(\ell=2, m=0)$ [adiabatic $r>6M$, $A_{2,0}^2 = \frac{5}{8}$]: $\Delta k_{2,0}^{E,\mathrm{BH}} = \varepsilon\big[-\frac{7515}{512} + \frac{1575}{128}\ln(2r/b)\big]\mathbb{b}^5$, $\alpha_{2,0}^E = -\frac{5}{2}$.
- $(\ell=3, m=\pm 3)$ ($A_{3,3}^2 = \frac{35}{32}$): $\Delta k_{3,\pm 3}^{E,\mathrm{BH}} = \varepsilon\big[-\frac{212505}{32768} + \frac{51975}{8192}\ln(2r/b)\big]\mathbb{b}^7$, $\alpha_{3,\pm 3}^E = +\frac{5}{32}$.
- Off-diagonal $(4 \leftarrow 2, m=\pm 2)$ ($A_{4,2} A_{2,2} = -\frac{15\sqrt{3}}{32}$, $\mathrm{FP}\int_0^U \frac{u^5}{(u^2+1)^{5/2}}du = -\frac{8}{3}$): $\Delta k_{4\leftarrow 2, \pm 2}^{E,\mathrm{BH}} = \varepsilon\sqrt{3}\big[\frac{19255}{4096} - \frac{4725}{1024}\ln(2r/b)\big]\mathbb{b}^7$, $\Delta k_{4\leftarrow 2, \pm 2}^{E,\mathrm{cross}} / (\varepsilon k_2^{E,\mathrm{iso}}) = +\frac{5\sqrt{3}}{12}\,\mathbb{b}^{+2}$.

#### Theorem 4.2 (Exact Universal Polar Large-$\mathbb{b}$ Formulas — Vertical-Warp Modes, $\ell + m$ Odd, $m^2 \neq 1$)
For any polar mode with $\ell + m$ odd and $m^2 \neq 1$ (e.g. $(3,0)$, $(3,\pm 2)$, $(4,\pm 2)$, $(4,0)$), the vertical warp (2.16) gives $\delta\theta^E = \frac{r}{2M(1-m^2)} H_0\,\partial_\theta Y_{\ell m}|_{\pi/2}$ at leading order ($r \gg M$). Because $\delta T^{(1)}_{tt} = \tilde\mu\,\delta\theta^E\,\delta'(x)$, integrating against $Y_{\ell' m}^*(x)$ by parts puts $\partial_x Y_{\ell' m}^*|_{x=0} = -\partial_\theta Y_{\ell' m}^*|_{\pi/2}$ on the test harmonic! Thus the leading polar source is strictly algebraic (NO radial integration by parts and NO boundary term!):
$$\mathcal{S}^E_{\ell'\ell, m}[u](r) = +\frac{4\pi B_{\ell' m} B_{\ell m}}{M(1-m^2)}\,r\,\tilde\mu(r)\,u(r). \tag{4.10}$$
Substituting (4.10) into (3.29) and (3.32) immediately gives the **exact universal closed-form laws**:
$$\Delta k_{\ell'\ell, m}^{E,\mathrm{BH}}(\mathbb{b}; r) = -\frac{3\,B_{\ell' m} B_{\ell m}}{2(2\ell'+1)(1-m^2)}\,\varepsilon\,\mathbb{b}^{\ell+\ell'+1}\,\mathcal{I}_{\ell+\ell'+4}\!\left(\frac{r}{b}\right), \tag{4.11}$$
$$\lim_{\mathbb{b}\to\infty} \alpha_{\ell m}^E(\mathbb{b}) = \frac{4}{(2\ell+1)(1 - m^2)}\,\big|\partial_\theta\tilde P_{\ell m}(\tfrac{\pi}{2})\big|^2 \quad \text{(STRICTLY NONZERO } O(\mathbb{b}^0)\text{!)}. \tag{4.12}$$
Evaluating (4.11)–(4.12) yields:
- $(\ell=3, m=0)$ ($B_{3,0}^2 = \frac{63}{8}$): $\Delta k_{3,0}^{E,\mathrm{BH}} = \varepsilon\big[\frac{9873}{1024} - \frac{2835}{256}\ln(2r/b)\big]\mathbb{b}^7$, $\alpha_{3,0}^E = +\frac{9}{2}$.
- $(\ell=3, m=\pm 2)$ ($B_{3,2}^2 = \frac{105}{16}$): $\Delta k_{3,\pm 2}^{E,\mathrm{BH}} = \varepsilon\big[-\frac{5485}{2048} + \frac{1575}{512}\ln(2r/b)\big]\mathbb{b}^7$, $\alpha_{3,\pm 2}^E = -\frac{5}{4}$.

#### Theorem 4.3 (Polar Apsidal Near-Resonance: $\ell$ Odd, $m = \pm 1$ — Linear Growth $\alpha^E \propto \mathbb{b}^{+1}\ln(r/b)$!)
For $\ell$ odd and $m = \pm 1$ (e.g. $(3,\pm 1)$, $(5,\pm 1)$), $\ell + m$ is even so the perturbation is in-plane, and the radial epicyclic denominator reduces to the purely relativistic pericenter precession term:
$$\Delta_{\mathrm{rad}}(r; \pm 1) = -\frac{6M}{r}. \tag{4.13}$$
Replacing $1 - m^2 \to -\frac{6M}{r} = -\frac{6}{\mathbb{b} u}$ inside (2.14)–(2.15) boosts BOTH the BH response and the cross term by an entire extra factor of $\mathbb{b} u / 6$:
$$\xi_r^E[r^\alpha] = -\frac{\alpha+2}{12M^2}\,r^{\alpha+3}, \qquad \int_0^R r^{\beta+2}\delta\tilde\mu[r^\alpha]\,dr = -\frac{(\alpha+2)(\beta+2)}{12M^2}\int_0^R r^{\alpha+\beta+4}\tilde\mu(r)\,dr - \Big[r^{\beta+2}\tilde\mu\,\xi_r^E\Big]_0^R. \tag{4.14}$$
Notice the parity flip in the $u$-exponent! Because of the extra power of $u$:
- For the **BH Love number** ($\alpha = \beta = \ell$): the integrand is $u^{2\ell+5}/(u^2+1)^{5/2}$, which is **ODD** in $u$! Therefore the leading $\mathbb{b}^{2\ell+2}$ BH Love number has **ZERO** logarithmic running and is a pure rational multiple of $\mathbb{b}^{2\ell+2}$:
  $$\Delta k_{\ell,\pm 1}^{E,\mathrm{BH}}(\mathbb{b}) = -\frac{(\ell+2)^2 A_{\ell,1}^2}{4(2\ell+1)}\,\varepsilon\,\mathbb{b}^{2\ell+2}\,\mathrm{FP}\!\int_0^U \frac{u^{2\ell+5}}{(u^2+1)^{5/2}}\,du. \tag{4.15}$$
  For $(\ell=3, m=\pm 1)$ ($A_{3,1}^2 = \frac{21}{32}$, $\mathrm{FP}\int_0^U \frac{u^{11}}{(u^2+1)^{5/2}}du = +\frac{256}{21}$), $\Delta k_{3,\pm 1}^{E,\mathrm{BH}} = -\frac{50}{7}\varepsilon\mathbb{b}^8$; for $(\ell=5, m=\pm 1)$, $\Delta k_{5,\pm 1}^{E,\mathrm{BH}} = -\frac{490}{33}\varepsilon\mathbb{b}^{12}$.
- For the **boundary-dependent cross term** ($\alpha = -\ell-1, \beta = \ell$ and $\alpha = \ell, \beta = -\ell-1$): the integrand is $u^4/(u^2+1)^{5/2}$, which is **even** in $u$ and exhibits logarithmic running $\mathcal{I}_4(U) = \ln(2U) - \frac{4}{3}$, while the boundary term $-[r^{\beta+2}\tilde\mu\,\xi_r^E]_0^R$ contributes a finite rational shift $+\frac{3}{2}$ inside the bracket! Thus, in the polar apsidal near-resonant channel ($\ell = 3, 5, 7, \dots$, $m = \pm 1$), the boundary-dependent cross correction **grows linearly with $\mathbb{b}$ and runs logarithmically with $r/b$**:
  $$\alpha_{\ell,\pm 1}^E(\mathbb{b}; r) = \frac{|\tilde P_{\ell 1}(0)|^2}{2\ell+1}\,\mathbb{b}\left[\big(\ell(\ell+1)-2\big)\left(\ln\!\frac{2r}{b} - \frac{4}{3}\right) + \frac{3}{2}\right] + O(\mathbb{b}^0). \tag{4.16}$$
  Explicitly: $\alpha_{3,\pm 1}^E = \big[-\frac{71}{64} + \frac{15}{16}\ln(2r/b)\big]\mathbb{b}^{+1}$ and $\alpha_{5,\pm 1}^E = \big[-\frac{1075}{512} + \frac{105}{64}\ln(2r/b)\big]\mathbb{b}^{+1}$.

### 4.2 Exact Axial Sector Closed-Form Formulas (Matter + Full-Angle Geometric Coupling)
In the axial sector, the leading large-$\mathbb{b}$ behavior splits cleanly into two regimes:

#### Theorem 4.4 (Axial Apsidal Near-Resonance: $\ell$ Even, $m = \pm 1$ — Unsuppressed $O(\mathbb{b}^0)$ Cross Term!)
For $\ell$ even and $m = \pm 1$ (e.g. $(2,\pm 1)$, $(4,\pm 1)$), $\ell + m$ is odd, so the gravitomagnetic tide drives an in-plane perturbation with radial epicyclic denominator $\Delta_{\mathrm{rad}}(r; \pm 1) = -6M/r$. The $O(\mathbb{b})$ apsidal enhancement completely dominates over the geometric coupling $\mathcal{E}^{(1)}$ (by a full power of $\mathbb{b}$!). From (2.18)–(2.19), for $h_0(r) = r^\alpha$ ($\alpha = \ell+1$ for $u_{1,\ell}^B$, $\alpha = -\ell$ for $u_{2,\ell}^B$):
$$\xi_r^B[r^\alpha] = -\frac{\alpha - 2}{12M^{3/2}}\,r^{\alpha+3/2}, \qquad e^{\mathrm{ax}}_{\ell'\ell, \pm 1}[r^\alpha](r) = \frac{4\pi B_{\ell' 1} B_{\ell 1}}{\ell'(\ell'+1)}\,\delta T_{t\phi}[r^\alpha].$$
Integrating by parts inside the Wronskian integrals (3.29) and (3.32) gives the exact closed-form rational formulas in terms of $\mathcal{I}_{k,7}(U) \equiv \mathrm{FP}\int_0^U \frac{u^k}{(u^2+1)^{7/2}}\,du$ (with $B_{\ell,1}^2 = |\partial_\theta\tilde P_{\ell 1}(\frac{\pi}{2})|^2$, e.g. $B_{2,1}^2 = \frac{15}{4}$, $B_{4,1}^2 = \frac{405}{32}$):
$$\Delta k_{\ell,\pm 1}^{B,\mathrm{BH}}(\mathbb{b}; r) = \frac{|\partial_\theta\tilde P_{\ell 1}(\tfrac{\pi}{2})|^2}{(\ell+1)(2\ell+1)}\,\varepsilon\,\mathbb{b}^{2\ell+1}\Big[(\ell-1)\,\mathcal{I}_{2\ell+6, 7}\!\left(\frac{r}{b}\right) + (\ell+4)\,\mathcal{I}_{2\ell+4, 7}\!\left(\frac{r}{b}\right)\Big]. \tag{4.17}$$
Evaluating explicitly (verified identically in `verify_all.py` Parts 4, 6, and 7):
- **$(\ell=2, m=\pm 1)$:**
  $$\Delta k_{2,\pm 1}^{B,\mathrm{BH}}(\mathbb{b}; r) = \varepsilon\left[\frac{529}{128} - \frac{105}{32}\ln\!\left(\frac{2r}{b}\right)\right]\mathbb{b}^5, \qquad \lim_{\mathbb{b}\to\infty}\alpha_{2,\pm 1}^B(\mathbb{b}) = -2! \tag{4.18}$$
- **$(\ell=4, m=\pm 1)$:**
  $$\Delta k_{4,\pm 1}^{B,\mathrm{BH}}(\mathbb{b}; r) = \varepsilon\left[\frac{430995}{32768} - \frac{51975}{4096}\ln\!\left(\frac{2r}{b}\right)\right]\mathbb{b}^9, \qquad \lim_{\mathbb{b}\to\infty}\alpha_{4,\pm 1}^B(\mathbb{b}) = -\frac{15}{4}! \tag{4.19}$$
In general, for every even $\ell \ge 2$, the cross-term integral combines $B_5 \int_0^\infty \frac{u^5}{(u^2+1)^{7/2}}du + B_3 \int_0^\infty \frac{u^3}{(u^2+1)^{7/2}}du = \frac{4}{3}\ell(\ell+1)$ (cancelling the $\ell(\ell+1)$ normalization identically!) to yield the **strictly nonzero, negative $O(\mathbb{b}^0)$ universal constant**:
$$\lim_{\mathbb{b}\to\infty}\alpha_{\ell,\pm 1}^B(\mathbb{b}) = -\frac{8}{3(2\ell+1)}\,\big|\partial_\theta\tilde P_{\ell 1}(\tfrac{\pi}{2})\big|^2 \quad \text{(unsuppressed } O(\mathbb{b}^0)\text{)}. \tag{4.20}$$

#### Theorem 4.5 (Axial Generic Non-Resonant Modes, $m \neq \pm 1$: Matter + Exact Geometric Coupling and Gauge-Invariant Magnetic Weyl Curvature)
For axial modes with $m \neq \pm 1$ (e.g. $(2,0)$, $(2,\pm 2)$, $(3,0)$, $(3,\pm 2)$, $(3,\pm 3)$), **BOTH** the perturbed disk matter $\delta T^{(1)}_{tA}$ AND the full-angle geometric coupling $\mathcal{E}^{(1)}_{tA}[g^{(1)}, h^{(0)}]$ contribute at the **exact same leading order**:
$$\Delta k_{\ell m}^{B,\mathrm{BH}}(\mathbb{b}) = \left(c_{\ell m}^{\mathrm{geom}} + c_{\ell m}^{\mathrm{mat}}\right)\varepsilon\,\mathbb{b}^{2\ell} + O(\varepsilon\mathbb{b}^{2\ell-1}), \qquad \alpha_{\ell m}^B(\mathbb{b}) = \left(a_{\ell m}^{\mathrm{geom}} + a_{\ell m}^{\mathrm{mat}}\right)\mathbb{b}^{-1} + O(\mathbb{b}^{-2}). \tag{4.21}$$
Notice **two crucial structural features** of (4.21):
1. **Zero leading logarithmic running** in $\Delta k_{\ell m}^{B,\mathrm{BH}}$ (the $u$-integrands have odd asymptotic parity at $u \to \infty$!).
2. **Exact Euler-substitution evaluation of the geometric cross integral:** Because $V(bu, x) = -\frac{M}{b}\big(\frac{1}{R} - \frac{|x|u+1}{2R^3}\big)$ with $R = \sqrt{u^2 + 2|x|u + 1}$ depends on BOTH $u$ and $|x|$ (while $L = O(\mathbb{b}^{-2})$ is subleading!), the geometric cross-term coefficients $a_{\ell m}^{\mathrm{geom}}$ reduce via the Euler substitution $w = R - u \iff u = \frac{1-w^2}{2(w-|x|)}$ to **exact elementary rational integrals over $x \in [0, 1]$**!
   For $\ell = 2$:
   - **$(\ell=2, m=0)$:**
     - Matter part: $c_{2,0}^{\mathrm{mat}} = +16$, $a_{2,0}^{\mathrm{mat}} = -6$.
     - Geometric part (in Regge–Wheeler metric $h_0^{(1)}$): $c_{2,0}^{\mathrm{geom,RW}} = -\frac{8}{21}$, $a_{2,0}^{\mathrm{geom}} = +\frac{1}{2}$.
     - Total (RW metric): $\Delta k_{2,0}^{B,\mathrm{BH,RW}} = +\frac{328}{21}\varepsilon\mathbb{b}^4$, $\alpha_{2,0}^B = -\frac{11}{2}\mathbb{b}^{-1}$.
   - **$(\ell=2, m=\pm 2)$:**
     - Matter part: $c_{2,\pm 2}^{\mathrm{mat}} = -\frac{16}{3}$, $a_{2,\pm 2}^{\mathrm{mat}} = +2$.
     - Geometric part (in Regge–Wheeler metric $h_0^{(1)}$): $c_{2,\pm 2}^{\mathrm{geom,RW}} = -\frac{4}{63}$, $a_{2,\pm 2}^{\mathrm{geom}} = +\frac{7}{4}$.
     - Total (RW metric): $\Delta k_{2,\pm 2}^{B,\mathrm{BH,RW}} = -\frac{340}{63}\varepsilon\mathbb{b}^4$, $\alpha_{2,\pm 2}^B = +\frac{15}{4}\mathbb{b}^{-1}$.

3. **Theorem 4.6 (Exact Gauge-Invariant Orthonormal-Tetrad Magnetic Weyl Curvature Extraction $\delta B_{\hat r\hat r}$).**
   In a non-vacuum or nonspherical background, a metric component $h_0^{(1)}$ can mix with background multipole tails ($V_4 \propto b^4 P_4(x)/r^5$) at the exact $r^{-\ell}$ response order, raising a fundamental gauge-invariance question (cf. `arXiv:2604.08653`, `arXiv:2408.14208`). We therefore extract the **gauge-invariant gravitomagnetic tidal response** directly from the perturbed orthonormal-tetrad magnetic Weyl curvature component
   $$\delta B_{\hat r\hat r} \equiv \delta C_{\hat 0\hat 1\hat 2\hat 3}, \tag{4.22}$$
   which is identically invariant under all static infinitesimal diffeomorphisms (since the unperturbed Weyl background has $B_{\hat r\hat r} \equiv 0$ identically!).
   For a vacuum Schwarzschild axial mode $h_0(r) = c_1 r^{\ell+1} + c_2 r^{-\ell}$,
   $$\delta B_{\hat r\hat r}^{(0)} = -\frac{\ell(\ell+1)}{2r^3}\,f(r)^{1/2}\left(\frac{h_0}{r}\right)' Y_{\ell m} \sim -\frac{\ell(\ell+1)}{2}\left[\ell\,c_1\,r^{\ell-3} - (\ell+1)\,c_2\,r^{-\ell-4}\right]Y_{\ell m}. \tag{4.23}$$
   Computing the exact $O(\varepsilon)$ bilinear metric-background correction $\delta B_{\hat r\hat r}^{(1)}[g^{(1)}, h^{(0)}]$ in the far zone $r \gg b \gg M$ where
   $$V(r, x) = -\frac{M}{r} + \frac{M b^2}{2r^3} P_2(x) - \frac{3M b^4}{8r^5} P_4(x) + O(r^{-7}), \qquad L(r, x) = O(r^{-2}), \tag{4.24}$$
   we find:
   - The **hexadecapole background Weyl potential** $V_4 = -\frac{3M b^4}{8r^5} P_4(x)$ mixes directly with the growing quadrupole $h_0^{(0)} = r^3$ inside $\delta C_{\hat 0\hat 1\hat 2\hat 3}$ at order $r^{-6}$ (the exact order of the decaying $\ell = 2$ response!), producing a **purely geometric gauge-invariant Weyl shift** between the RW metric coefficient and the orthonormal-tetrad Weyl curvature coefficient:
     $$\Delta k_{2,0}^{B,\mathrm{Weyl}} - \Delta k_{2,0}^{B,\mathrm{RW}} = +\frac{17}{21}\,\varepsilon\mathbb{b}^4 \quad\Longrightarrow\quad \Delta k_{2,0}^{B,\mathrm{BH,Weyl}} = \left(\frac{3}{7} + 16\right)\varepsilon\mathbb{b}^4 = +\frac{115}{7}\,\varepsilon\mathbb{b}^4, \tag{4.25a}$$
     $$\Delta k_{2,\pm 2}^{B,\mathrm{Weyl}} - \Delta k_{2,\pm 2}^{B,\mathrm{RW}} = +\frac{17}{126}\,\varepsilon\mathbb{b}^4 \quad\Longrightarrow\quad \Delta k_{2,\pm 2}^{B,\mathrm{BH,Weyl}} = \left(\frac{1}{14} - \frac{16}{3}\right)\varepsilon\mathbb{b}^4 = -\frac{221}{42}\,\varepsilon\mathbb{b}^4. \tag{4.25b}$$
   - Crucially, this shift is **completely independent of the inner boundary condition** (it depends solely on the growing mode $u_1$ and far-zone $V_4$, NOT on $u_2$!), so the **boundary-dependent cross term $\alpha_{\ell m}^B$ is 100% invariant** between the Regge–Wheeler metric extraction and the gauge-invariant Weyl curvature extraction! Similarly, in all polar modes and in the axial apsidal near-resonant modes ($m = \pm 1$), the matter response is $O(\mathbb{b}^{2\ell+1})$ or $O(\mathbb{b}^{2\ell+2})$ whereas the $V_4$ hexadecapole Weyl shift is only $O(\mathbb{b}^{2\ell})$, so both extractions agree identically at leading order in $\mathbb{b}$!

---

## 5. Comparison with Scalar & Maxwell Test Fields (`arXiv:2607.24938`)

Our exact gravitational results illuminate every feature of the scalar ($s=0$) and Maxwell ($s=1$) test-field study of Chowdhury, Singha, Bamba, and Chakraborty (`arXiv:2607.24938`):

1. **Exact reproduction of the scalar $j_t = 0$ benchmark:** Setting $\delta T_{\mu\nu} = 0$ and restricting the background potential to $L(r, 0)$ in the static scalar equation reproduces both the exact $k_{2,2}^{\mathrm{BH}} \sim \frac{2}{3}\varepsilon(\frac{b}{2M})^3 = \frac{1}{12}\varepsilon\mathbb{b}^3$ (scaling as $\mathbb{b}^{2\ell-1}$) and the exact cross term $\alpha_{2,2}^{\mathrm{scalar}} = +4\mathbb{b}^{-2}$ (verified to $< 5\times 10^{-4}$ at $\mathbb{b} = 500$ in `verify_all.py` Part 2).
2. **Why $m = 0$ does NOT decouple in gravity:** In `arXiv:2607.24938`, axisymmetric ($m = 0$) massless scalar modes decouple from the disk at $O(\varepsilon)$ because the scalar wave equation in Weyl coordinates depends on the background disk ONLY through $\lambda_d$ multiplied by $\partial_\phi^2 \to -m^2$ (as $\nu_d$ cancels out of $\sqrt{-g} g^{AB}$ in Weyl $(\rho, z)$ coordinates!). In spin-2 gravity, **neither** the background Weyl curvature coupling $\mathcal{E}^{(1)}_{\mu\nu}$ **nor** the perturbed counter-rotating dust tensor $\delta T^{(1)}_{\mu\nu}$ vanishes at $m = 0$: both polar $(2,0)$ (in-plane radial/density shift for $r>6M$, or fixed-density direct coupling) and axial $(2,0)$ (counter-opposed vertical Lense–Thirring splitting $\delta\theta_\pm \propto \mp h_0/(\Omega r^2)$ plus geometric Weyl coupling!) couple strongly to the disk!
3. **Why the BH $\mathbb{b}$-exponent jumps from $\mathbb{b}^{2\ell-1}$ to $\mathbb{b}^{2\ell}$ / $\mathbb{b}^{2\ell+1}$ / $\mathbb{b}^{2\ell+2}$:** In the scalar $j_t = 0$ test field, only the quadratic relativistic metric potential $L \sim M^2/b^2$ couples to the field, costing two extra powers of $M/b = \mathbb{b}^{-1}$ relative to Newtonian gravity ($V \sim M/b$). Consistent gravitational perturbations couple directly to the Newtonian disk mass density ($\tilde\mu/\Omega^2 \sim M^0 b^{-1}$), raising the black-hole Love number by $\mathbb{b}^2$ in the polar sector ($\mathbb{b}^{2\ell+1}$, and $\mathbb{b}^{2\ell+2}$ for apsidal $m=\pm 1$) and by $\mathbb{b}^1$ in the axial sector ($\mathbb{b}^{2\ell}$, and $\mathbb{b}^{2\ell+1}$ for apsidal $m=\pm 1$). Notably, this exact $\varepsilon\mathbb{b}^{2\ell+1} \sim (M_d/M)(b/M)^{2\ell+1}$ polar scaling matches the Newtonian/relativistic environmental scaling estimates of Cannizzaro, De Luca & Pani (`arXiv:2408.14208`) and the review `arXiv:2604.08653`, now derived with exact rational prefactors and RG log coefficients!
4. **Why logarithmic running appears already at leading order in polar & axial $m=\pm 1$:** Even without truncating in $|\cos\theta|^j$, the $r^{-3}$ power-law decay of the inverted Kuzmin–Toomre surface density $\tilde\mu(r) \propto r^{-4}$ at $r \gg b$ induces $r^{-1}$ tails in the $O(\varepsilon)$ source integrals for every even-power polar BH mode ($\ell + \ell' + 4$ even), every polar apsidal cross term ($\ell$ odd, $m=\pm 1$), and every axial apsidal BH mode ($\ell$ even, $m=\pm 1$), generating exact universal RG logarithms $\ln(2r/b)$ with rational beta-function coefficients.
5. **Why the $\mathbb{b}^{-2}$ cross-term suppression fails completely:** Because the self-gravitating disk responds dynamically to the object's induced $r^{-\ell-1}$ multipole field at $r \sim b$ with dimensionless amplitude $O(\varepsilon)$ (independent of $b/M$ in the polar sector, and boosted to $O(\varepsilon \mathbb{b}^{+1}\ln(r/b))$ for polar apsidal $m=\pm 1$ and $O(\varepsilon \mathbb{b}^{\ell'-\ell})$ for off-diagonal multipole mixing!), the cross-term correction to the isolated horizonless-object Love number **never decouples as $\mathbb{b} \to \infty$** in the polar sector or in the axial $m=\pm 1$ sector, and even in the non-resonant axial sector decays only as $\mathbb{b}^{-1}$.

---

## 6. Independent Numerical & Direct-ODE Cross-Verification

All analytical results in Sections 1–5 are verified independently in `verify_all.py` across seven self-contained suites (with full verbatim output in `verification_output.txt`):
1. **Exact $O(\varepsilon)$ Background Einstein Equations:** Symbolic + numerical verification of off-equator vacuum $G^{(1)}_{\mu\nu} = 0$ ($< 10^{-15}$), exact agreement of $L(r,0)$ with `arXiv:2607.24938` Eq. (33) ($3.5\times 10^{-18}$), and exact symbolic Israel equatorial jump matching (1.3)–(1.6).
2. **Literature Calibration Benchmarks:** Exact reproduction of `arXiv:2607.24938` scalar $j_t = 0$ BH ($\frac{2}{3}(b/2M)^3$) and cross ($+4\mathbb{b}^{-2}$) terms, plus 30-digit reproduction of Cardoso et al. (`arXiv:1701.01116`, Table I) isolated Dirichlet mirror gravitational Love numbers $k_2^E, k_3^E, k_2^B, k_3^B$.
3. **Symbolic Linearized Master ODEs, Horizon-Regular $\widetilde H_0$, & Distributional Bianchi Identities:** Symbolic verification of the sourced axial ODE (3.3), polar ODE (3.9)–(3.10), exact $(r-2M)^{-2}$ pole cancellation in $\widetilde H_0 = H_0 - r^2 e_G$, exact symbolic distributional Bianchi identities ($\delta'(x)$ and $\delta(x)$) for both polar and axial perturbed dust + background coupling, and full-relativity projected polar Bianchi identities to $\sim 10^{-11}$.
4. **Closed-Form Rational Large-$\mathbb{b}$ Suite:** Exact rational verification (via `fractions.Fraction` and 35-digit `mpmath` Cauchy-FFT / Euler substitution) of every polar, axial, apsidal-resonant, and off-diagonal multipole-mixing coefficient listed in the Executive Summary table.
5. **Gauge-Invariant Magnetic Weyl Curvature Verification:** Direct symbolic tensorial extraction of $\delta B_{\hat r\hat r} = \delta C_{\hat 0\hat 1\hat 2\hat 3}$ confirming exact hexadecapole Weyl shifts $+17/21$ for $(2,0)$ and $+17/126$ for $(2,\pm 2)$, plus invariance of $\alpha_{\ell m}^B$.
6. **Full-Relativity Finite-$\mathbb{b}$ Convergence & $\tilde\varepsilon$-Independence:** Full relativistic Wronskian quadrature (including all $O(M/r)$ terms and exact $(r, \theta)$ Weyl potentials $V, L$ with no large-$\mathbb{b}$ approximation) for $\mathbb{b} \in \{20, 50, 100, 200, 500\}$ and $\tilde\varepsilon \in \{10^{-4}, 10^{-6}, 10^{-8}\}$, confirming clean $O(\mathbb{b}^{-1})$ convergence to all exact rational asymptotics and 6+ digit $\tilde\varepsilon$-independence of $\alpha_{\ell m}^{E/B}$ across four orders of magnitude in $\tilde\varepsilon$.
7. **Independent Method #2 (Direct Forward + Backward `DOP853` ODE Shooting):** Direct numerical integration of the sourced static ODEs (3.3) and (3.16) — integrating forward from $r_0$ to $R_{\mathrm{end}} \gg b$ to extract $C_1$ and backward from $R_{\mathrm{end}}$ to $r_0$ to extract $C_2$ without roundoff swamping — confirming exact agreement with Wronskian quadrature to $10^{-14}$–$10^{-12}$ on the BH amplitudes and $10^{-7}$–$10^{-6}$ on $\alpha_{\ell m}^{E/B}$ for both axial $(2,0),(2,1),(2,2)$ and polar $(2,2)$!

---

## 7. References (All Directly Opened and Verified)

1. A. Chowdhury, C. Singha, K. Bamba, and S. Chakraborty, *"Tidal deformation of an accreting compact object"*, Phys. Rev. D **114**, 124016 (2026), `https://arxiv.org/abs/2607.24938`.
2. M. J. Rodríguez, L. Santoni, and A. R. Solomon, *"Love numbers of black holes and compact objects"* (2026), `https://arxiv.org/abs/2604.08653`.
3. E. Cannizzaro, V. De Luca, and P. Pani, *"Tidal deformability of black holes surrounded by thin accretion disks"*, Phys. Rev. D **110**, 123004 (2024), `https://arxiv.org/abs/2408.14208`.
4. P. Kotlařík and D. Kofroň, *"Black hole encircled by a thin disk: fully relativistic solution"*, Astrophys. J. **941**, 25 (2022), `https://arxiv.org/abs/2211.04823`.
5. V. Cardoso, E. Franzin, A. Maselli, P. Pani, and G. Raposo, *"Testing strong-field gravity with tidal Love numbers"*, Phys. Rev. D **95**, 084014 (2017), `https://arxiv.org/abs/1701.01116`.
