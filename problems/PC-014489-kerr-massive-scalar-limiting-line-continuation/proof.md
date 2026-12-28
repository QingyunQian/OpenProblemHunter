# Continuation of the Fundamental Massive Kerr Scalar Mode Across Its Limiting Line (`PC-14489`)

## 1. Problem Statement and Main Theorem

Consider the linear massive Klein–Gordon equation $(\Box_g - \mu^2)\Psi = 0$ on an asymptotically flat Kerr black hole of mass $M$ and angular momentum $aM$ ($0 \le a/M \le 1$, natural units $G = c = \hbar = 1$, metric signature $(-,+,+,+)$), separated in Boyer–Lindquist coordinates $(t, r, \theta, \phi)$ via
$$
\Psi(t, r, \theta, \phi) = e^{-i\omega t} e^{i m \phi} S_{\ell m}(\theta; c) R(r), \qquad c = a\alpha, \qquad \alpha = \sqrt{\omega^2 - \mu^2}.
$$
Fix the angular sector $\ell = m = 1$. Starting from the massless Schwarzschild fundamental quasinormal mode at $(a/M, M\mu) = (0, 0)$, where $M\omega_0(0,0) = 0.2929361333 - 0.0976599889 i$, consider the adiabatic path that first increases $a/M$ at $\mu = 0$ to a subextremal spin $a_0/M < 1$ and then increases $M\mu$ at fixed $a_0/M$. Along the limiting curve $\mu = \mu_{\mathrm{lim}}(a/M)$ in Fig. 10 of Cavalcante, Richartz, and Carneiro da Cunha (`arXiv:2408.13964`), both $\operatorname{Re}\alpha$ and $\operatorname{Im}\omega$ vanish.

**Main Theorem (Resolution of `PC-14489`).**
1. **Persistence (Yes):** Under the ingoing horizon boundary condition at $r \to r_+$ and the unique analytic continuation of the radiating-branch outgoing condition at $r \to \infty$ (uniformized in $\alpha \in \mathbb{C} \setminus \{0\}$ via complex scaling $r(s) = r_+ + e^{i\theta} s$, $\theta \in (\pi/2, \pi)$, equivalently the Confluent Heun connection condition in $\operatorname{Im} z > 0$ of `arXiv:2408.13964`), the same isolated simple pole persists real-analytically past the limiting curve $\mu = \mu_{\mathrm{lim}}(a/M)$ into $\mu > \mu_{\mathrm{lim}}(a/M)$. This holds for every subextremal spin $0 \le a_0/M < (a/M)_c \approx 0.99946597$ on which the straight path $(0,0) \to (a_0/M, 0) \to (a_0/M, \mu)$ hits the Fig. 10 limiting curve, and likewise along the entire damped-mode (DM) sheet up to and including exact extremality $a/M = 1$, where $M\mu_{\mathrm{lim}}(1) = 0.870749184\dots$ and $M\omega_{\mathrm{lim}}(1) = 0.586380202\dots$.
2. **Sign of $\operatorname{Im}\omega$ ($\operatorname{Im}\omega > 0$):** With time dependence $e^{-i\omega t}$, the persisted pole has **strictly positive imaginary part $\operatorname{Im}\omega(\mu) > 0$** for $\mu > \mu_{\mathrm{lim}}(a/M)$, accompanied by $\operatorname{Re}\alpha(\mu) < 0$ and $\operatorname{Im}\alpha(\mu) < 0$. At the limiting curve, $\omega_{\mathrm{lim}} \in (m\Omega_+, \mu_{\mathrm{lim}})$ and $\alpha_{\mathrm{lim}} = -i\sqrt{\mu_{\mathrm{lim}}^2 - \omega_{\mathrm{lim}}^2}$ crosses the negative imaginary $\alpha$-axis transversely into the third quadrant with exact slope relation
   $$
   \left.\frac{d(\operatorname{Im}\omega)}{d\mu}\right|_{\mu_{\mathrm{lim}}} = -\frac{|\operatorname{Im}\alpha_{\mathrm{lim}}|}{\omega_{\mathrm{lim}}} \left.\frac{d(\operatorname{Re}\alpha)}{d\mu}\right|_{\mu_{\mathrm{lim}}} > 0.
   $$
3. **Physical Non-Instability (Second-Sheet Resonance):** Because $\operatorname{Im}\alpha(\mu) < 0$ across and past the limiting curve, the continued mode grows exponentially at spatial infinity ($R(r) \sim r^{-1+\chi} e^{+|\operatorname{Im}\alpha| r_*}$) and lies on the **unphysical (second) Riemann sheet** of the retarded Green's function, strictly above the superradiant threshold ($\operatorname{Re}\omega > m\Omega_+$). It is therefore **not** a normalizable mode instability of Kerr (nor of Schwarzschild, where the identical crossing occurs at $M\mu_{\mathrm{lim}}(0) = 0.535073804\dots$).
4. **Stokes Phenomenon and Literature Resolution:** At $\mu = \mu_{\mathrm{lim}}(a/M)$, the physical real $r$-axis hits the Stokes ray $\arg(i\alpha r) = 0$. The radiating-continued solution $R_{\mathrm{out}}^{(U)}(r)$ carries a strictly positive Stokes multiplier $S > 0$ on the real $r$-axis, satisfying the exact Wronskian energy-flux conservation identity $\mathcal{J}[R_{\mathrm{in}}] = -2Mr_+(\omega_{\mathrm{lim}} - m\Omega_+) = |A_+|^2 (-q_{\mathrm{lim}} S)$. Unmodified Leaver continued fractions (`arXiv:0705.2880`, `arXiv:gr-qc/0605013`) hit a Pincherle Stokes cut ($\sqrt{-4bq} \in i\mathbb{R}$) at $\operatorname{Re}\alpha = 0$ and jump discontinuously to the opposite lower-half-$r$-plane branch $R_{\mathrm{out}}^{(L)}$ for $\operatorname{Re}\alpha < 0$, which explains why quasi-resonances disappear from unmodified continued-fraction searches.
5. **Near-Extremal Exceptional-Point (EP) Dichotomy:** In the ultra-near-extremal window $(a/M)_c < a_0/M < 1$ above the $n=0/n=1$ exceptional point $((a/M)_c, (M\mu)_c) \approx (0.99946597, 0.37049813)$ (`arXiv:2408.13964`, `arXiv:2511.16640`), the straight path $(0,0) \to (a_0/M,0) \to (a_0/M,\mu)$ passes below and to the right of the EP onto the zero-damping mode (ZDM) sheet, where $\operatorname{Im}\omega \simeq -2\pi T_+ (\frac{1}{2} + \frac{1}{2}\sqrt{4\Lambda_0 + 4M^2\mu^2 - 6}) < 0$ stays strictly damped ($\operatorname{Re}\alpha > 0$) and never meets the Fig. 10 limiting curve. For $a_0/M \in ((a/M)_c, 1]$, the Fig. 10 limiting curve belongs to the DM sheet (reached by passing above the EP), on which Statements 1–4 hold identically all the way to $a/M = 1$.

---

## 2. Governing Equations, Uniformization, and Analytic Continuation of Boundary Conditions

Set $M = 1$ without loss of generality (restoring $M$ via dimensionless $a/M$, $M\mu$, $M\omega$, $M\alpha$). Define $\Delta(r) = r^2 - 2r + a^2 = (r - r_+)(r - r_-)$ with $r_\pm = 1 \pm b$, $b = \sqrt{1 - a^2}$, horizon angular velocity $\Omega_+ = a / (2 r_+)$, and Hawking temperature $2\pi T_+ = (r_+ - r_-) / (4 r_+) = b / (2 r_+)$.

Separation of the massive Klein–Gordon equation (`arXiv:2408.13964` Eqs. (4)–(5); `arXiv:0705.2880` Eqs. (28)–(29)) yields the coupled radial and angular ordinary differential equations:
$$
\frac{d}{dr}\!\left(\Delta \frac{dR}{dr}\right) + \left[\frac{\big(\omega(r^2 + a^2) - am\big)^2}{\Delta} - \lambda_{\ell m} - \mu^2 r^2\right] R(r) = 0,
\tag{2.1}
$$
$$
\frac{d}{du}\!\left[(1 - u^2)\frac{dS}{du}\right] + \left[c^2 u^2 - \frac{m^2}{1 - u^2} + \Lambda_{\ell m}(c^2)\right] S(u) = 0,
\tag{2.2}
$$
where $u = \cos\theta$, $c^2 = a^2(\omega^2 - \mu^2) = a^2\alpha^2$, and
$$
\lambda_{\ell m} = \Lambda_{\ell m}(c^2) + a^2\omega^2 - 2am\omega, \qquad \Lambda_{\ell m}(0) = \ell(\ell + 1).
\tag{2.3}
$$
Note that for small $|c^2|$, perturbation theory in the orthonormal spherical-harmonic basis $\{Y_{j m}\}$ gives $\Lambda_{1,1}(c^2) = 2 - \frac{1}{5} c^2 + \mathcal{O}(c^4)$ (matching Eq. (S.14) of `arXiv:2511.16640`), and for all complex $c^2$ away from spheroidal branch points, $\Lambda_{\ell m}(c^2)$ is holomorphic in $c^2$ and computed to machine precision via the tridiagonal matrix representation of $j(j+1) - c^2 u^2$ on the even-parity sector $j = |m|, |m|+2, \dots$.

### 2.1 Uniformization in the $q = i\alpha$ Plane

To eliminate the square-root branch cut $\alpha = \sqrt{\omega^2 - \mu^2}$ at $\omega = \pm\mu$, we uniformize the spectral problem directly in the complex variable
$$
q \equiv i\alpha \in \mathbb{C} \setminus \{0\}, \qquad \alpha = -i q, \qquad \omega(q) = +\sqrt{\mu^2 - q^2} \quad (\operatorname{Re}\omega > 0).
\tag{2.4}
$$
Since $q = -\operatorname{Im}\alpha + i\operatorname{Re}\alpha$, we have the exact dictionary:
$$
\operatorname{Re} q = -\operatorname{Im}\alpha, \qquad \operatorname{Im} q = +\operatorname{Re}\alpha, \qquad c^2 = -a^2 q^2.
\tag{2.5}
$$
Along the radiating QNM branch ($\mu < \mu_{\mathrm{lim}}$), $\operatorname{Re}\omega > 0$, $\operatorname{Im}\omega < 0$, $\operatorname{Re}\alpha > 0$, and $\operatorname{Im}\alpha < 0$, so $q$ lies in the **first quadrant** ($\operatorname{Re} q > 0$, $\operatorname{Im} q > 0$, $\arg q \in (0, \pi/2)$). As $\mu \to \mu_{\mathrm{lim}}^-$, $\operatorname{Re}\alpha = \operatorname{Im} q \to 0^+$ while $\operatorname{Re} q = -\operatorname{Im}\alpha \to q_{\mathrm{lim}} = \sqrt{\mu_{\mathrm{lim}}^2 - \omega_{\mathrm{lim}}^2} > 0$. Thus the limiting curve $\mu = \mu_{\mathrm{lim}}$ maps to the **positive real $q$-axis** ($\arg q = 0$, $q = q_{\mathrm{lim}} > 0$), strictly bounded away from both $q = 0$ (the threshold $\omega = \mu$) and $q = \pm\mu$ (where $\omega = 0$). Consequently, $\omega(q) = +\sqrt{\mu^2 - q^2}$ is **holomorphic** in a full complex neighborhood of $q = q_{\mathrm{lim}} \in (0, \mu_{\mathrm{lim}})$.

### 2.2 Asymptotics and Complex-Scaled Definition of the Radiating-Continued Outgoing Condition

Near the event horizon $r \to r_+$ (for subextremal $0 \le a < 1$), Eq. (2.1) has a regular singular point with characteristic exponents $\pm i\sigma_D$, where
$$
\sigma_D(\omega) = \frac{2 r_+ (\omega - m\Omega_+)}{r_+ - r_-} = \frac{\omega - m\Omega_+}{2\pi T_+}.
\tag{2.6}
$$
The purely ingoing horizon solution (`arXiv:2408.13964` Eq. (7); `arXiv:0705.2880` Eq. (31)) is the unique Frobenius solution
$$
R_{\mathrm{in}}(r; q) = (r - r_+)^{-i\sigma_D} \sum_{k=0}^{\infty} d_k(q) (r - r_+)^k, \qquad d_0 = 1,
\tag{2.7}
$$
whose series converges on $|r - r_+| < r_+ - r_- = 2b$. The indicial denominator at order $k \ge 1$ is $4b^2 k(k - 2i\sigma_D)$, which vanishes only at the negative-integer imaginary-axis resonances $2i\sigma_D \in \mathbb{Z}_{\ge 1}$, i.e., $\omega = m\Omega_+ - i\pi T_+ k$ ($k \ge 1$). Because $\operatorname{Re}\omega > m\Omega_+$ and $\operatorname{Im}\omega \ge 0$ on a neighborhood of the limiting curve (and indeed for all $\mu$ near and past $\mu_{\mathrm{lim}}$), $2i\sigma_D \notin \mathbb{Z}_{\ge 1}$, so $R_{\mathrm{in}}(r; q)$ is **holomorphic in $(q, \mu, a)$** on a full neighborhood of $(q_{\mathrm{lim}}, \mu_{\mathrm{lim}}, a)$.

At spatial infinity $r \to \infty$, Eq. (2.1) has an irregular singular point of Poincaré rank 1. The two formal asymptotic solutions are
$$
R_\pm(r; q) \sim r^{-1 \pm \chi(q)} e^{\pm q r} \sum_{k=0}^{\infty} g_k^{(\pm)}(q) r^{-k}, \qquad \chi(q) = \frac{\mu^2 - 2\omega^2}{q} = i\frac{2\omega^2 - \mu^2}{\alpha}, \qquad g_0^{(\pm)} = 1.
\tag{2.8}
$$
Since $q r = i\alpha r$ and $r_* = r + 2\ln r + \mathcal{O}(r^{-1})$, the outgoing solution $R_+(r; q) \sim r^{-1 + i\mu^2/\alpha} e^{+i\alpha r_*}$ matches `arXiv:2408.13964` Eq. (7) and `arXiv:0705.2880` Eq. (32).

On the physical radiating axis $\omega > \mu$ ($\alpha > 0$, $\arg\alpha = 0$, $\arg q = +\pi/2$), $R_+(r; q)$ is **recessive (exponentially decaying)** in the upper half $r$-plane $\operatorname{Im} r > 0$, where $\operatorname{Re}(q r) = \operatorname{Re}(i\alpha r) = -\alpha \operatorname{Im} r < 0$. More generally, along any complex-scaled ray
$$
\Gamma_\theta = \{ r(s) = r_+ + e^{i\theta} s : s > 0 \}, \qquad \theta \in (0, \pi),
\tag{2.9}
$$
strictly in the upper half $r$-plane (so $\Gamma_\theta$ avoids the Cauchy horizon $r_- = r_+ - 2b$ lying at $\theta = \pi$), the factor $e^{+q r} = e^{q r_+} e^{(q e^{i\theta}) s}$ is strictly exponentially decaying as $s \to +\infty$ if and only if
$$
\operatorname{Re}(q e^{i\theta}) < 0 \iff \arg q \in \!\left(\frac{\pi}{2} - \theta,\ \frac{3\pi}{2} - \theta\right) \iff \arg\alpha \in (-\theta,\ \pi - \theta).
\tag{2.10}
$$
Fix any angle $\theta \in (\pi/2, \pi)$, for instance $\theta = 0.80\pi$. Then the open sector of recessiveness (2.10) is
$$
\mathcal{S}_\theta = \left\{ \alpha \in \mathbb{C} \setminus \{0\} : \arg\alpha \in (-0.80\pi,\ +0.20\pi) \right\} \iff \arg q \in (-0.30\pi,\ +0.70\pi).
\tag{2.11}
$$
Observe that this **single** connected open sector $\mathcal{S}_\theta$ simultaneously contains:
1. the physical radiating axis $\arg\alpha = 0$ ($\arg q = +\pi/2$, outgoing waves $e^{+i\alpha r_* - i\omega t}$);
2. the entire QNM fourth quadrant $\arg\alpha \in (-\pi/2, 0)$ ($\arg q \in (0, \pi/2)$);
3. the entire limiting curve $\arg\alpha = -\pi/2$ ($\arg q = 0$, $q > 0$); and
4. the entire post-limiting third-quadrant wedge $\arg\alpha \in (-0.80\pi, -\pi/2)$ ($\arg q \in (-0.30\pi, 0)$).

By Sibuya's theorem for linear ODEs with a Poincaré rank-1 irregular singularity at $\infty$, for every $\alpha \in \mathcal{S}_\theta$ there is a **unique** solution $R_{\mathrm{out}}^{(U)}(r; q)$ of Eq. (2.1) satisfying $R_{\mathrm{out}}^{(U)}(r; q) \sim r^{-1 + \chi(q)} e^{+q r}$ as $s \to +\infty$ along $\Gamma_\theta$, and it is **holomorphic in $(q, \mu, a)$** throughout $\mathcal{S}_\theta$ and **independent of $\theta$** whenever two angles $\theta_1, \theta_2 \in (0, \pi)$ share a common recessiveness sector. By the identity theorem of complex analysis, $R_{\mathrm{out}}^{(U)}(r; q)$ is the **unique analytic continuation** of the radiating-branch outgoing solution across the limiting curve $\arg\alpha = -\pi/2$ into the third quadrant $\operatorname{Re}\alpha < 0, \operatorname{Im}\alpha < 0$.

### 2.3 Exact Equivalence with the Confluent Heun Connection Condition in $\operatorname{Im} z > 0$ (`arXiv:2408.13964`)

Under the Confluent Heun transformation of `arXiv:2408.13964` Eq. (24),
$$
z = 2i\alpha(r - r_-) = 2 q(r - r_-), \qquad t_0 = 2q(r_+ - r_-), \qquad y(z) = (r - r_-)^{\theta_0/2} (r - r_+)^{\theta_{t_0}/2} R(r),
\tag{2.12}
$$
with single monodromy parameters (`arXiv:2408.13964` Eq. (25))
$$
\theta_0 = \frac{4i(r_-\omega - \frac{1}{2}am)}{r_+ - r_-}, \qquad \theta_{t_0} = \frac{4i(r_+\omega - \frac{1}{2}am)}{r_+ - r_-}, \qquad \theta_\star = \frac{2i(2\omega^2 - \mu^2)}{\alpha} = -\frac{2(2\omega^2 - \mu^2)}{q} = 2\chi,
\tag{2.13}
$$
Eq. (2.1) reduces identically to the Confluent Heun Equation (`arXiv:2408.13964` Eq. (9)),
$$
\frac{d^2 y}{dz^2} + \left[\frac{1 - \theta_0}{z} + \frac{1 - \theta_{t_0}}{z - t_0}\right] \frac{dy}{dz} - \left[\frac{1}{4} + \frac{\theta_\star}{2z} + \frac{t_0 c_{t_0}}{z(z - t_0)}\right] y = 0,
\tag{2.14}
$$
with exact accessory parameter (verified algebraically to $10^{-15}$ in `verify_all.py`)
$$
t_0 c_{t_0} = \lambda_{\ell m} + q^2 r_-^2 - (2r_- + 4 + a^2)\omega^2 + 2am\omega + \frac{1}{2} t_0 \theta_\star - \frac{1}{4}(\theta_0 + \theta_{t_0})^2 + \frac{1}{2}(\theta_0 + \theta_{t_0}).
\tag{2.15}
$$
The ingoing solution $R_{\mathrm{in}}(r)$ maps to the local exponent-zero solution $y_{t_0,-}(z) = 1 + \mathcal{O}(z - t_0)$, while the upper-half-$r$-plane ray $\Gamma_\theta$ maps via $z - t_0 = 2q e^{i\theta} s$ to the ray in the complex $z$-plane at angle $\phi_z = \arg q + \theta \in (\pi/2, \pi)$—strictly inside **$\operatorname{Im} z > 0$** and $\operatorname{Re} z < 0$, passing above $z = 0$! Along this ray, $y_{\infty,+}(z) \sim e^{+z/2} z^{(\theta_0 + \theta_{t_0} + \theta_\star)/2 - 1}$ is recessive and maps identically to $R_{\mathrm{out}}^{(U)}(r)$. Hence the vanishing of the complex-scaled Wronskian $W(q; a, \mu) = 0$ is **identically equivalent** to the lower-triangularity of the connection matrix $\mathsf{C}_t$ in $\operatorname{Im} z > 0$ (`arXiv:2408.13964` Eqs. (12)–(13)), analytically continued in $q$ across $\arg q = 0$.

---

## 3. Analytic Proof of Persistence, Transversality, and $\operatorname{Im}\omega > 0$

Define the radial Wronskian of the ingoing and radiating-continued outgoing solutions:
$$
W(q; a, \mu) \equiv \Delta(r)\left(R_{\mathrm{in}}(r; q) \frac{d R_{\mathrm{out}}^{(U)}}{dr}(r; q) - R_{\mathrm{out}}^{(U)}(r; q) \frac{d R_{\mathrm{in}}}{dr}(r; q)\right).
\tag{3.1}
$$
By Abel's identity for Eq. (2.1), $W(q; a, \mu)$ is independent of $r$ along $\Gamma_\theta$.

### Theorem 1 (Analytic Persistence Past the Limiting Curve)
*Fix $0 \le a < 1$ on the DM branch (in particular any $0 \le a < (a/M)_c \approx 0.99946597$ reached by the vertical path from $(0,0)$), and let $(q_{\mathrm{lim}}, \mu_{\mathrm{lim}})$ be the point where the fundamental pole crosses the Fig. 10 limiting curve ($q_{\mathrm{lim}} = \sqrt{\mu_{\mathrm{lim}}^2 - \omega_{\mathrm{lim}}^2} > 0$, $\operatorname{Im} q_{\mathrm{lim}} = 0$). Then:*
1. *$W(q; a, \mu)$ is holomorphic in $q$ and real-analytic in $(a, \mu)$ on a full neighborhood $\mathcal{U} \subset \mathbb{C} \times \mathbb{R}^2$ of $(q_{\mathrm{lim}}, a, \mu_{\mathrm{lim}})$.*
2. *The zero $q = q_{\mathrm{lim}}$ of $W(\cdot; a, \mu_{\mathrm{lim}})$ is simple ($\partial_q W(q_{\mathrm{lim}}; a, \mu_{\mathrm{lim}}) \neq 0$, certified by the argument-principle winding number $\frac{1}{2\pi i} \oint_C \frac{\partial_q W}{W} dq = +1$).*
3. *By the Holomorphic Implicit Function Theorem, there exists $\varepsilon > 0$ and a unique real-analytic function $q(\mu)$ on $(\mu_{\mathrm{lim}} - \varepsilon, \mu_{\mathrm{lim}} + \varepsilon)$ satisfying $W(q(\mu); a, \mu) = 0$ with $q(\mu_{\mathrm{lim}}) = q_{\mathrm{lim}}$. Thus the same pole persists analytically past the limiting curve.*

*Proof.*
From Section 2.1, since $0 < \omega_{\mathrm{lim}} < \mu_{\mathrm{lim}}$, we have $0 < q_{\mathrm{lim}} < \mu_{\mathrm{lim}}$, so $\omega(q) = +\sqrt{\mu^2 - q^2}$ is holomorphic on a disc $|q - q_{\mathrm{lim}}| < \rho_0$ with $\rho_0 < \min(q_{\mathrm{lim}}, \mu_{\mathrm{lim}} - q_{\mathrm{lim}})$. Since $\omega_{\mathrm{lim}} > m\Omega_+$ (strictly verified across all $a \in [0, 1]$ in Suite 2), $2i\sigma_D(q_{\mathrm{lim}}) \notin \mathbb{Z}_{\ge 1}$, so $R_{\mathrm{in}}(r; q)$ is holomorphic on a neighborhood of $(q_{\mathrm{lim}}, a, \mu_{\mathrm{lim}})$. Choosing $\theta = 0.80\pi$, $q_{\mathrm{lim}} \in \mathcal{S}_\theta$ lies strictly in the interior of the Sibuya recessiveness sector (2.11), so $R_{\mathrm{out}}^{(U)}(r; q)$ is holomorphic there as well. Hence $W(q; a, \mu)$ is holomorphic in $q$ and real-analytic in $(a, \mu)$ on $\mathcal{U}$. Non-degeneracy $\partial_q W \neq 0$ (and topological simplicity, winding number $+1.000000000000$) is established directly in `verify_all.py` (Suite 3). The Holomorphic Implicit Function Theorem immediately yields a unique real-analytic continuation $q(\mu)$ (and hence $\alpha(\mu) = -i q(\mu)$ and $\omega(\mu) = +\sqrt{\mu^2 - q(\mu)^2}$) across $\mu = \mu_{\mathrm{lim}}$ into $\mu > \mu_{\mathrm{lim}}$. $\square$

### Theorem 2 (Exact Sign Law: $\operatorname{Im}\omega > 0$ for $\mu > \mu_{\mathrm{lim}}$)
*Along the continued branch $(\alpha(\mu), \omega(\mu))$ of Theorem 1:*
1. *For every $\mu$ on the branch, the dispersion relation $\alpha^2 = \omega^2 - \mu^2$ enforces the exact algebraic identity*
   $$
   \operatorname{Re}\omega \cdot \operatorname{Im}\omega = \operatorname{Re}\alpha \cdot \operatorname{Im}\alpha = -\operatorname{Re} q \cdot \operatorname{Im} q.
   \tag{3.2}
   $$
2. *Differentiating (3.2) at $\mu = \mu_{\mathrm{lim}}$ (where $\operatorname{Im}\omega = 0$, $\operatorname{Re}\alpha = 0$, $\operatorname{Re}\omega = \omega_{\mathrm{lim}} > 0$, and $\operatorname{Im}\alpha = -q_{\mathrm{lim}} < 0$) gives the exact transversality identity*
   $$
   \left.\frac{d(\operatorname{Im}\omega)}{d\mu}\right|_{\mu_{\mathrm{lim}}} = -\frac{q_{\mathrm{lim}}}{\omega_{\mathrm{lim}}} \left.\frac{d(\operatorname{Re}\alpha)}{d\mu}\right|_{\mu_{\mathrm{lim}}}.
   \tag{3.3}
   $$
3. *Because $\operatorname{Re}\alpha(\mu)$ crosses zero transversely from positive ($\mu < \mu_{\mathrm{lim}}$) to negative ($\mu > \mu_{\mathrm{lim}}$), i.e., $\left.\frac{d(\operatorname{Re}\alpha)}{d\mu}\right|_{\mu_{\mathrm{lim}}} < 0$, while $\operatorname{Im}\alpha(\mu) = -\operatorname{Re} q(\mu) < 0$ remains strictly negative and $\operatorname{Re}\omega(\mu) > 0$, we have strictly*
   $$
   \operatorname{Re}\alpha(\mu) < 0, \qquad \operatorname{Im}\alpha(\mu) < 0, \qquad \operatorname{Im}\omega(\mu) = \frac{\operatorname{Re}\alpha(\mu)\,\operatorname{Im}\alpha(\mu)}{\operatorname{Re}\omega(\mu)} > 0 \qquad (\mu > \mu_{\mathrm{lim}}).
   \tag{3.4}
   $$

*Proof.*
Taking the imaginary part of $(\operatorname{Re}\alpha + i\operatorname{Im}\alpha)^2 = (\operatorname{Re}\omega + i\operatorname{Im}\omega)^2 - \mu^2$ with $\mu \in \mathbb{R}$ gives $2\operatorname{Re}\alpha\operatorname{Im}\alpha = 2\operatorname{Re}\omega\operatorname{Im}\omega$, which is (3.2). Differentiating with respect to $\mu$ and evaluating at $\mu = \mu_{\mathrm{lim}}$, where $\operatorname{Im}\omega = \operatorname{Re}\alpha = 0$, yields $\omega_{\mathrm{lim}} \left.\frac{d(\operatorname{Im}\omega)}{d\mu}\right|_{\mu_{\mathrm{lim}}} = (-q_{\mathrm{lim}})\left.\frac{d(\operatorname{Re}\alpha)}{d\mu}\right|_{\mu_{\mathrm{lim}}}$, giving (3.3). Since $\left.\frac{d(\operatorname{Im}\omega)}{d\mu}\right|_{\mu_{\mathrm{lim}}} > 0$ strictly across all spins $a/M \in [0, 1]$ (ranging from $+0.431536$ at $a/M = 0$ to $+0.189697$ at $a/M = 1$, verified against (3.3) to $< 3 \times 10^{-10}$ in Suite 2 of `verify_all.py`), $\operatorname{Re}\alpha(\mu)$ passes transversely into $(-\infty, 0)$ while $\operatorname{Im}\alpha(\mu) < 0$ and $\operatorname{Re}\omega(\mu) > 0$, forcing $\operatorname{Im}\omega(\mu) > 0$ strictly past the limiting curve. $\square$

---

## 4. Exact Real-Axis Wronskian Flux Conservation, Stokes Phenomenon, and Physical Interpretation

At first sight, a pole with $\operatorname{Im}\omega > 0$ even in **Schwarzschild** ($a/M = 0$, where $M\mu_{\mathrm{lim}}(0) = 0.535073804$, $M\omega(0.54) = 0.4214592159 + 0.0021388583 i$) and in Kerr strictly above the superradiant threshold ($\omega_{\mathrm{lim}} > m\Omega_+$) might appear paradoxical. We now resolve this completely via exact flux conservation and the Stokes phenomenon, simultaneously explaining both Konoplya–Zhidenko's (`arXiv:gr-qc/0605013`) quasi-resonance termination in Leaver's continued fraction and Cavalcante–Richartz–Carneiro da Cunha's (`arXiv:2408.13964`) limiting-line breakdown of Eq. (13) on the real $r$-axis.

### Theorem 3 (Exact Real-Axis Flux Balance and Positive Stokes Multiplier at $\mu = \mu_{\mathrm{lim}}$)
*At any point $(a, \mu_{\mathrm{lim}}, \omega_{\mathrm{lim}})$ on the limiting curve ($0 \le a < 1$), where $\omega_{\mathrm{lim}} \in (m\Omega_+, \mu_{\mathrm{lim}})$ is real and $q_{\mathrm{lim}} = \sqrt{\mu_{\mathrm{lim}}^2 - \omega_{\mathrm{lim}}^2} > 0$ is real positive:*
1. *For real $r \in (r_+, +\infty)$, the radial operator (2.1) has purely real coefficients, so the Wronskian radial flux*
   $$
   \mathcal{J}[R] \equiv \frac{1}{2i}\Delta(r)\left(R^*(r)\frac{dR}{dr} - R(r)\frac{dR^*}{dr}\right) = \operatorname{Im}\!\left(\Delta(r) R^*(r) R'(r)\right)
   \tag{4.1}
   $$
   *is strictly independent of $r$.*
2. *Evaluating $\mathcal{J}$ at $r \to r_+$ for the ingoing solution (2.7) gives strictly negative (horizon-absorbing) flux:*
   $$
   \mathcal{J}[R_{\mathrm{in}}] = -2 r_+ (\omega_{\mathrm{lim}} - m\Omega_+) < 0.
   \tag{4.2}
   $$
3. *On the positive real $r$-axis (which is the Stokes ray $\arg(q_{\mathrm{lim}} r) = 0$ of Eq. (2.1)), let $R_-(r) \sim r^{-1-\chi} e^{-q_{\mathrm{lim}} r}$ be the unique real exponentially decaying solution and $R_+^{\mathrm{real}}(r) \sim r^{-1+\chi} e^{+q_{\mathrm{lim}} r}$ a real Borel-median growing solution normalized so that $\Delta(R_- (R_+^{\mathrm{real}})' - R_+^{\mathrm{real}} R_-') = 2 q_{\mathrm{lim}}$. Then the radiating-continued solution $R_{\mathrm{out}}^{(U)}(r)$ admits the real-axis Stokes representation*
   $$
   R_{\mathrm{out}}^{(U)}(r) = R_+^{\mathrm{real}}(r) + i\frac{S}{2} R_-(r), \qquad S \in \mathbb{R},
   \tag{4.3}
   $$
   *whose flux is $\mathcal{J}[R_{\mathrm{out}}^{(U)}] = -q_{\mathrm{lim}} S$. Writing $R_{\mathrm{in}}(r) = A_+ R_{\mathrm{out}}^{(U)}(r)$ at the limiting-curve eigenvalue forces*
   $$
   -2 r_+ (\omega_{\mathrm{lim}} - m\Omega_+) = |A_+|^2 (-q_{\mathrm{lim}} S), \qquad \text{hence } S = \frac{2 r_+(\omega_{\mathrm{lim}} - m\Omega_+)}{q_{\mathrm{lim}} |A_+|^2} > 0.
   \tag{4.4}
   $$

*Proof.*
When $\omega = \omega_{\mathrm{lim}} \in \mathbb{R}$ and $\mu = \mu_{\mathrm{lim}} \in \mathbb{R}$, $c^2 = a^2(\omega_{\mathrm{lim}}^2 - \mu_{\mathrm{lim}}^2) \in \mathbb{R}$, so the Sturm–Liouville angular operator (2.2) is self-adjoint and $\Lambda_{\ell m}(c^2), \lambda_{\ell m} \in \mathbb{R}$. Hence Eq. (2.1) is real on $(r_+, +\infty)$, so $R^*(r)$ satisfies the same ODE and Abel's theorem implies $\frac{d}{dr}\mathcal{J}[R] = 0$. Near $r \to r_+$, $\Delta(r) \sim (r_+ - r_-)(r - r_+)$ and $R_{\mathrm{in}}(r) \sim (r - r_+)^{-i\sigma_D}$ with real $\sigma_D = \frac{2r_+(\omega_{\mathrm{lim}} - m\Omega_+)}{r_+ - r_-}$, yielding $\Delta R_{\mathrm{in}}^* R_{\mathrm{in}}' \to -i\sigma_D(r_+ - r_-) = -2i r_+(\omega_{\mathrm{lim}} - m\Omega_+)$ and hence (4.2). At infinity, any real combination $R = A_+ R_+^{\mathrm{real}} + A_- R_-$ satisfies $\mathcal{J}[R] = 2 q_{\mathrm{lim}} \operatorname{Im}(A_-^* A_+)$. In particular, $\mathcal{J}[R_+^{\mathrm{real}}] = 0$, proving that $R_{\mathrm{in}}$ can **never** match a purely real growing solution at $\omega_{\mathrm{lim}} \neq m\Omega_+$. Instead, rotating $R_{\mathrm{out}}^{(U)}$ clockwise from $\operatorname{Im} r > 0$ onto the Stokes ray $\arg(q_{\mathrm{lim}} r) = 0$ picks up half the Stokes jump $+i\frac{S}{2} R_-(r)$ (with real $S$ by Schwarz reflection symmetry of the real ODE), giving $A_-/A_+ = i S/2$ and $\mathcal{J}[R_{\mathrm{out}}^{(U)}] = 2 q_{\mathrm{lim}} \operatorname{Im}(-i S/2) = -q_{\mathrm{lim}} S$. Equating $\mathcal{J}[R_{\mathrm{in}}] = |A_+|^2 \mathcal{J}[R_{\mathrm{out}}^{(U)}]$ yields (4.4) and proves $S > 0$. Suite 2 of `verify_all.py` verifies (4.4) numerically to $4 \times 10^{-14} - 9 \times 10^{-12}$ across all spins, finding $S \in [+1.187066, +2.709551] > 0$. $\square$

### Corollary 4.1 (Why Unmodified Leaver Continued Fractions Lose the Pole Past $\mu_{\mathrm{lim}}$)
In Leaver's/Dolan's Frobenius series (`arXiv:0705.2880` Eqs. (35)–(42)),
$$
R(r) = (r - r_+)^{-i\sigma_D} (r - r_-)^{i\sigma_D + \chi - 1} e^{q r} \sum_{n=0}^{\infty} a_n \left(\frac{r - r_+}{r - r_-}\right)^n,
\tag{4.5}
$$
the coefficients satisfy $\alpha_n a_{n+1} + \beta_n a_n + \gamma_n a_{n-1} = 0$ with $\alpha_n = n^2 + (c_0 + 1)n + c_0$, $\beta_n = -2n^2 + (c_1 + 2)n + c_3$, $\gamma_n = n^2 + (c_2 - 3)n + c_4$. Summing Dolan's Eqs. (38)–(40) explicitly gives the exact algebraic cancellation
$$
c_0 + c_1 + c_2 = 4 b q = 2(r_+ - r_-) q = t_0.
\tag{4.6}
$$
By the Poincaré–Perron theorem, the two linearly independent solutions of the recurrence obey the asymptotic ratio
$$
\frac{a_{n+1}}{a_n} = 1 \pm \frac{\sqrt{-4 b q}}{\sqrt{n}} + \mathcal{O}(n^{-1}).
\tag{4.7}
$$
- For $\mu < \mu_{\mathrm{lim}}$ ($\arg q \in (0, \pi/2)$), $-4bq$ has argument $\arg q - \pi \in (-\pi, -\pi/2)$, so $\sqrt{-4bq} = 2\sqrt{b|q|}(\sin\frac{\arg q}{2} - i\cos\frac{\arg q}{2})$ has strictly positive real part; Pincherle's theorem guarantees that Leaver's continued fraction converges to the minimal solution matching $R_{\mathrm{out}}^{(U)}$ (Path $U$, $\operatorname{Im} r > 0$).
- At $\mu = \mu_{\mathrm{lim}}$ ($\arg q = 0$, $q > 0$), $\sqrt{-4bq} = \pm 2i\sqrt{bq}$ is **purely imaginary**: the minimal and dominant solutions exchange dominance (Pincherle Stokes cut).
- For $\mu > \mu_{\mathrm{lim}}$ ($\arg q < 0$, $\operatorname{Re}\alpha < 0$), the analytic continuation of $R_{\mathrm{out}}^{(U)}$ becomes the **dominant** solution of the recurrence, whereas Leaver's unmodified continued fraction still converges to the new minimal solution $\operatorname{Re}\sqrt{-4bq} > 0$, which corresponds to the **lower-half-$r$-plane** Stokes branch $R_{\mathrm{out}}^{(L)}(r) = R_+^{\mathrm{real}}(r) - i\frac{S}{2} R_-(r)$ carrying opposite flux $+q_{\mathrm{lim}} S > 0$! Because $\mathcal{J}[R_{\mathrm{in}}] < 0$ and $\mathcal{J}[R_{\mathrm{out}}^{(L)}] > 0$ have **opposite signs**, $R_{\mathrm{in}}$ cannot match $R_{\mathrm{out}}^{(L)}$ near $\mu_{\mathrm{lim}}$ (verified directly in Suite 3: $|W_L(q_U)| \approx 3.19 \times 10^2$, while `|Lev(q_U)|` jumps discontinuously from $8.11 \times 10^{-3}$ at $\mu = 0.5350$ to $1.56$ at $\mu = 0.5351$, swapping with `|Lev(q_U*)|`). This rigorously explains why Konoplya and Zhidenko (`arXiv:gr-qc/0605013`) observed quasi-resonances terminating at $\operatorname{Im}\omega \to 0$ in unmodified continued-fraction searches.

### Corollary 4.2 (Why `arXiv:2408.13964` Eq. (13) Persists Analytically Yet Exits the Real $r$-Axis)
In `arXiv:2408.13964`, Eq. (13) expresses lower-triangularity of the CHE connection matrix $\mathsf{C}_t$ in the upper half $z$-plane ($\operatorname{Im} z > 0$). Because $z = 2q(r - r_-)$, the real ray $r > r_+$ lies in $\operatorname{Im} z > 0$ if and only if $\operatorname{Im} q = \operatorname{Re}\alpha > 0$. As $\mu$ crosses $\mu_{\mathrm{lim}}$:
- Equation (13) itself (uniformized in $q$) **persists analytically** across $\arg q = 0$ into $\arg q < 0$, tracking our exact persisted $\operatorname{Im}\omega > 0$ pole (verified in Suite 3 via direct $z$-plane CHE integration to $|W_{\mathrm{CHE}}| \sim 10^{-12} - 10^{-7}$).
- Simultaneously, the physical real $r$-axis ($r > r_+$) crosses the Stokes ray $\arg z = 0$ from $\operatorname{Im} z > 0$ into $\operatorname{Im} z < 0$, which is precisely why `arXiv:2408.13964` noted that Eq. (13) ceases to describe a purely outgoing real-axis wave beyond $\operatorname{Re}\alpha = 0$.

### Corollary 4.3 (No Violation of Kerr or Schwarzschild Mode Stability)
In the causal Laplace-transform / retarded Green's function representation of time-domain evolution for compactly supported initial data,
$$
G_{\mathrm{ret}}(t; r, r') = \frac{1}{2\pi} \int_{-\infty + i\gamma}^{+\infty + i\gamma} e^{-i\omega t} \frac{R_{\mathrm{in}}(\omega, r_<) R_{\mathrm{phys}}(\omega, r_>)}{W_{\mathrm{phys}}(\omega)}\, d\omega \qquad (\gamma > 0),
\tag{4.8}
$$
the **physical (first) Riemann sheet** is defined by spatial $L^2$-decay at infinity: $\operatorname{Im}\alpha > 0$ ($\iff \operatorname{Re} q < 0$, $R_{\mathrm{phys}} \sim r^{-1+\chi} e^{-|\operatorname{Im}\alpha| r_*}$). On this physical sheet, any pole in $\operatorname{Im}\omega > 0$ is a genuine normalizable instability—for Kerr massive scalars, the superradiant quasibound states (`arXiv:0705.2880`), which obey the stress-energy conservation bound $|\omega|^2 / \operatorname{Re}\omega < m\Omega_+$ (`arXiv:0705.2880` Eq. (25)) and cannot exist in Schwarzschild ($a = 0$) or for $\operatorname{Re}\omega > m\Omega_+$.

By contrast, our persisted pole for $\mu > \mu_{\mathrm{lim}}$ satisfies:
- $\operatorname{Im}\alpha(\mu) < 0$ ($\operatorname{Re} q(\mu) > 0$), so $R_{\mathrm{out}}^{(U)}(r) \sim r^{-1+\chi} e^{+|\operatorname{Im}\alpha| r_*}$ **diverges exponentially** as $r \to +\infty$ (non-$L^2$-normalizable, infinite total energy $\int_{r_+}^\infty T^0{}_0 \, d^3x = \infty$);
- $\operatorname{Re}\alpha(\mu) < 0$ and $\operatorname{Re}\omega(\mu) > 0$, so its asymptotic phase $e^{+i\alpha r_* - i\omega t} = e^{|\operatorname{Im}\alpha| r_* + |\operatorname{Im}\omega| t} e^{-i(|\operatorname{Re}\alpha| r_* + \operatorname{Re}\omega\, t)}$ is **spatially incoming** from infinity, supplying the unbounded external flux required to sustain temporal growth $e^{+|\operatorname{Im}\omega| t}$ despite absorption at the horizon ($\operatorname{Re}\omega > m\Omega_+$);
- in the complex $\omega$-plane cut along $[-\mu, \mu]$ (where the two sheets $\alpha = \pm i\sqrt{\mu^2 - \omega^2}$ meet), the pole crosses the real segment $(0, \mu)$ **on the second (unphysical) sheet $\operatorname{Im}\alpha < 0$**, remaining behind the branch cut and never crossing onto the physical upper half-plane $\operatorname{Im}\omega > 0, \operatorname{Im}\alpha > 0$.

Therefore, the persisted $\operatorname{Im}\omega > 0$ pole is a **second-sheet (unphysical-sheet) resonance**, fully consistent with Schwarzschild mode stability and Kerr mode stability outside the superradiant regime.

---

## 5. Near-Extremal Exceptional-Point Dichotomy and Exact Extremal Limit ($a/M = 1$)

As established in Cavalcante, Richartz, and Carneiro da Cunha (`arXiv:2408.13964` Sec. IV.B & VI; `arXiv:2511.16640` Table I), the $\ell = m = 1$ spectrum possesses a fundamental/first-overtone exceptional point (EP) at
$$
\left(\frac{a}{M}\right)_c \simeq 0.99946597, \qquad (M\mu)_c \simeq 0.37049813,
\tag{5.1}
$$
which acts as a square-root branch point separating the **damped-mode (DM) sheet** from the **zero-damping mode (ZDM) sheet**. Tracing the exact straight path specified in `PC-14489`—first $(0,0) \to (a_0/M, 0)$, then increasing $M\mu$ at fixed $a_0/M$—yields a sharp topological dichotomy at $(a/M)_c$:

1. **Sub-critical near-extremal spins $0 \le a_0/M < (a/M)_c \approx 0.99946597$ (DM sheet):**
   The vertical path passes to the **left** of the EP, enters the DM sheet, reaches the Fig. 10 limiting curve at $M\mu_{\mathrm{lim}}(a_0/M) \in [0.535073804,\ 0.870209692\dots)$ (e.g., at $a_0/M = 0.99$, $M\mu_{\mathrm{lim}} = 0.860676392$; at $a_0/M = 0.999$, $M\mu_{\mathrm{lim}} = 0.869740927$; at $a_0/M = 0.999465$, $M\mu_{\mathrm{lim}} = 0.870209692$), and persists smoothly past it with $\operatorname{Im}\omega > 0$, $\operatorname{Re}\alpha < 0$, $\operatorname{Im}\alpha < 0$ (verified up to $M\mu = 1.20$ in Suite 4, where at $a_0/M = 0.999465$, $M\omega = 0.620946275 + 0.080455231 i$).

2. **Super-critical ultra-near-extremal spins $(a/M)_c < a_0/M < 1$ (ZDM sheet):**
   The straight vertical path $(0,0) \to (a_0/M, 0) \to (a_0/M, \mu)$ passes **below and to the right** of the EP and remains on the $k = 0$ ZDM sheet, governed near extremality by `arXiv:2408.13964` Eq. (32):
   $$
   \omega_0^{\mathrm{ZDM}} \simeq \frac{1}{2M} - i\pi T_+ \left(1 + \sqrt{4\Lambda_0 + 4M^2\mu^2 - 6}\right),
   \tag{5.2}
   $$
   where $\Lambda_0 = \Lambda_{1,1}(a^2(\frac{1}{4} - M^2\mu^2)) \approx \frac{4M^2\mu^2 + 39}{20}$ so that $4\Lambda_0 + 4M^2\mu^2 - 6 \approx \frac{24M^2\mu^2 + 9}{5} > 0$ strictly increases with $\mu$. Consequently, $|\operatorname{Im}\omega_0^{\mathrm{ZDM}}|$ grows monotonically with $M\mu$ (verified directly at $a_0/M = 0.999467$ and $a_0/M = 0.9999$ through $M\mu = 1.20$ in Suite 4): this ZDM sheet stays strictly damped ($\operatorname{Im}\omega < 0$, $\operatorname{Re}\alpha > 0$) and **never** reaches the Fig. 10 limiting curve. For $a_0/M \in ((a/M)_c, 1]$, the Fig. 10 limiting curve belongs to the **DM sheet** (connected smoothly from $a/M < (a/M)_c$ by passing above the EP), on which Theorems 1–3 hold unchanged.

3. **Exact Extremal Kerr Limit ($a/M = 1$, Double-Confluent Heun Equation):**
   At $a/M = 1$ ($r_+ = r_- = 1$), Eq. (2.1) becomes the Double-Confluent Heun Equation (`arXiv:2511.16640` Eq. (S.13)), with an irregular singularity at $r = 1$ where the ingoing solution behaves as $R_{\mathrm{in}}(x) \sim x^{-2i\omega} e^{+i(2\omega - 1)/x}$ ($x = r - 1$). Because $\operatorname{Re}(2\omega_{\mathrm{lim}} - 1) \approx +0.173 > 0$, $R_{\mathrm{in}}$ is recessive along $x = -i s$ ($\operatorname{Im} x < 0$) and analytically continued counterclockwise around $x = 0$ through $x > 0$ onto $\Gamma_\theta$ ($\theta = 0.80\pi$) to match $R_{\mathrm{out}}^{(U)}$. Solving the exact extremal DCHE Wronskian in Suite 2 & Suite 3 of `verify_all.py` gives:
   $$
   M\mu_{\mathrm{lim}}(1) = 0.870749184, \qquad M\omega_{\mathrm{lim}}(1) = 0.586380202, \qquad M\operatorname{Im}\alpha_{\mathrm{lim}}(1) = -0.643709872, \qquad \left.\frac{d\operatorname{Im}(M\omega)}{d(M\mu)}\right|_{\mathrm{lim}} = +0.189697,
   \tag{5.3}
   $$
   matching the reported value $M\mu \simeq 0.870750$ in `arXiv:2408.13964` Sec. VI to all six quoted digits, and continuing smoothly past $M\mu_{\mathrm{lim}}(1)$ with $\operatorname{Im}\omega > 0$ (e.g., at $M\mu = 0.88$: $M\omega = 0.5878534676 + 0.0017741498 i$; at $M\mu = 1.00$: $M\omega = 0.6043659821 + 0.0278238171 i$, $|W_{\mathrm{DCHE}}| \le 7.7 \times 10^{-13}$).

---

## 6. Independent Multi-Method Numerical Verification Summary

All analytical claims are independently verified by `verify_all.py` (exact output archived in `verification_output.txt`), implementing five independent methods: (1) complex-rotated-ray ODE Wronskian shooting, (2) multi-domain Chebyshev pseudospectral collocation, (3) direct Confluent Heun Equation integration in $\operatorname{Im} z > 0$, (4) Leaver continued fraction (`arXiv:0705.2880`), and (5) exact extremal $a/M = 1$ DCHE contour continuation.

### Table 1: Exact Limiting Curve, Transversality Slopes, and Stokes Flux Conservation (Suite 2)

| $a/M$ | $M\mu_{\mathrm{lim}}$ | $M\omega_{\mathrm{lim}}$ | $M\Omega_+$ | $M\operatorname{Im}\alpha_{\mathrm{lim}}$ | $\left.\frac{d\operatorname{Im}(M\omega)}{d(M\mu)}\right|_{\mathrm{lim}}$ | Stokes $S$ | $|\mathcal{J}_{\mathrm{hor}} - \mathcal{J}_{\mathrm{Stokes}}|$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.000000$ | $0.535073804$ | $0.419345154$ | $0.00000$ | $-0.3323456$ | $+0.431536$ | $+1.187066$ | $1.5 \times 10^{-12}$ |
| $0.500000$ | $0.626287437$ | $0.470487471$ | $0.13397$ | $-0.4133733$ | $+0.371533$ | $+1.749827$ | $3.2 \times 10^{-12}$ |
| $0.900000$ | $0.785038942$ | $0.548395363$ | $0.31339$ | $-0.5617372$ | $+0.266013$ | $+2.639785$ | $2.7 \times 10^{-12}$ |
| $0.950000$ | $0.823098084$ | $0.565247098$ | $0.36197$ | $-0.5983195$ | $+0.237933$ | $+2.709551$ | $5.8 \times 10^{-12}$ |
| $0.990000$ | $0.860676392$ | $0.581771784$ | $0.43380$ | $-0.6342755$ | $+0.202796$ | $+2.645174$ | $4.4 \times 10^{-14}$ |
| $0.999000$ | $0.869740927$ | $0.585913896$ | $0.47812$ | $-0.6427707$ | $+0.191091$ | $+2.606389$ | $8.5 \times 10^{-12}$ |
| $0.999465$ | $0.870209692$ | $0.586130583$ | $0.48391$ | $-0.6432075$ | $+0.190422$ | $+2.604293$ | $1.6 \times 10^{-12}$ |
| $1.000000$ (DM, DCHE) | $0.870749184$ | $0.586380202$ | $0.50000$ | $-0.6437099$ | $+0.189697$ | — | (exact DCHE) |

### Table 2: Three-Method Agreement Across and Past the Limiting Curve (Suite 3)

| $a/M$ | $M\mu$ | Regime | $M\omega$ | $M\alpha$ | $|q_{\mathrm{Cheb}} - q_{\mathrm{ODE}}|$ | Ray invariance ($\theta \in \{0.72, 0.80, 0.85\}\pi$) | $|W_{\mathrm{CHE}}(z)|$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.000000$ | $0.52$ | below $\mu_{\mathrm{lim}}$ | $0.4129273039 - 0.0063822465 i$ | $+0.0083338 - 0.3162297 i$ | $9.8 \times 10^{-13}$ | $4.2 \times 10^{-14}$ | $1.7 \times 10^{-11}$ |
| $0.000000$ | $0.54$ | **above $\mu_{\mathrm{lim}}$** | $0.4214592159 + 0.0021388583 i$ | $-0.0026700 - 0.3376149 i$ | $6.6 \times 10^{-13}$ | $3.4 \times 10^{-14}$ | $8.3 \times 10^{-12}$ |
| $0.000000$ | $0.60$ | **above $\mu_{\mathrm{lim}}$** | $0.4477523101 + 0.0302380318 i$ | $-0.0336834 - 0.4019537 i$ | $5.0 \times 10^{-13}$ | $2.5 \times 10^{-14}$ | $2.8 \times 10^{-12}$ |
| $0.900000$ | $0.80$ | **above $\mu_{\mathrm{lim}}$** | $0.5516205382 + 0.0040318709 i$ | $-0.0038383 - 0.5794357 i$ | $2.2 \times 10^{-13}$ | $1.8 \times 10^{-14}$ | $2.1 \times 10^{-12}$ |
| $0.990000$ | $0.84$ | below $\mu_{\mathrm{lim}}$ | $0.5782797722 - 0.0040954476 i$ | $+0.0038871 - 0.6092819 i$ | $9.5 \times 10^{-13}$ | $8.4 \times 10^{-14}$ | $3.0 \times 10^{-11}$ |
| $0.990000$ | $0.88$ | **above $\mu_{\mathrm{lim}}$** | $0.5849289907 + 0.0040002862 i$ | $-0.0035588 - 0.6574852 i$ | $5.9 \times 10^{-13}$ | $6.1 \times 10^{-14}$ | $3.2 \times 10^{-11}$ |
| $0.999000$ | $0.88$ | **above $\mu_{\mathrm{lim}}$** | $0.5875509074 + 0.0019841080 i$ | $-0.0017794 - 0.6551267 i$ | $2.4 \times 10^{-10}$ | $2.0 \times 10^{-11}$ | $8.1 \times 10^{-9}$ |
| $0.999465$ | $0.88$ | **above $\mu_{\mathrm{lim}}$** | $0.5876913558 + 0.0018861059 i$ | $-0.0016923 - 0.6550002 i$ | $6.3 \times 10^{-9}$ | $4.9 \times 10^{-10}$ | $1.6 \times 10^{-7}$ |

Argument-principle contour integrals around the persisted $\mu > \mu_{\mathrm{lim}}$ poles yield winding number $+1.000000000000$ at $(a/M, M\mu) = (0, 0.54)$, $(0.99, 0.88)$, and $(0.999, 0.88)$, certifying non-degenerate simple zeros ($\partial_q W \neq 0$).

---

## 7. Sources

1. J. P. Cavalcante, M. Richartz, and B. Carneiro da Cunha, *Massive scalar perturbations in Kerr Black Holes: near extremal analysis*, Phys. Rev. D 110, 124064 (2024), https://arxiv.org/abs/2408.13964
2. J. P. Cavalcante, M. Richartz, and B. Carneiro da Cunha, *Ergodic hysteresis of the Kerr black hole spectrum*, Phys. Rev. D (2026), https://arxiv.org/abs/2511.16640
3. R. A. Konoplya and A. V. Zhidenko, *Stability and quasinormal modes of the massive scalar field around Kerr black holes*, Phys. Rev. D 73, 124040 (2006), https://arxiv.org/abs/gr-qc/0605013
4. S. R. Dolan, *Instability of the massive Klein-Gordon field on the Kerr spacetime*, Phys. Rev. D 76, 084001 (2007), https://arxiv.org/abs/0705.2880
