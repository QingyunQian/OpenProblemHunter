# PC-91091: Disproof of Light-Speed Sound Minimizing Radial Instability per Unit Central Redshift

**Answer:** **NO.** Light-speed sound ($z = d\rho/dp \equiv 1$) does **not** minimize the asymptotic radial-pulsation Morse index per unit central logarithmic redshift. Specifically,
$$\alpha := \lim_{h\to\infty}\ \inf_{\text{allowed stars with } H \ge h}\frac{N}{H} \le \frac{1}{H_{\text{sh}}} < 0.54217007 < 0.5513288954\ldots = \frac{\sqrt{3}}{\pi},$$
strictly below $\sqrt{3}/\pi$ by a certified margin exceeding $0.0091588$ (more than $1.66\%$).

We construct an explicit, self-similar family of regular static spherical isotropic perfect-fluid stars $\{\mathcal{S}_M\}_{M \ge 2}$ in general relativity ($G = c = 1$) with $C^2$ causal equations of state $\rho_M(p)$ satisfying $\rho_M(0) = 1$ and $z_M(p) = \rho_M'(p) \ge 1$ on $[0, p_{c,M}]$. Each star consists of $M$ nested light-speed ($z = 1$) near-maximal-compactness shells separated by sharp $C^2$ density drops of scale factor $\Lambda = 10^{10}$ across pressure intervals of relative width $\varepsilon = 1/100$. Across each near-vacuum Schwarzschild gap between consecutive shells, the star accumulates extra gravitational redshift $-\frac{1}{2}\log(1 - 2u_*)$ while resetting the radial displacement back to the regular growing mode of the next shell with only one phase winding ($\Delta\theta = \pi$). We prove rigorously that for every integer $M \ge 2$:
1. $\mathcal{S}_M$ is a globally regular allowed star ($0 < 2m/r < 0.73 < 1$ on $(0, R_M]$, finite surface radius $R_M$ with $4\pi R_M^2 \in [0.62854, 0.62857]$);
2. its central logarithmic redshift satisfies $H_M > H_{\text{core}} + H_{\text{outer}} + (M - 2)H_{\text{sh}}$, where
   $$H_{\text{sh}} := \frac{1}{2}\log\!\left(\frac{1 + 2p_*}{1 + 2p_*(1+\varepsilon)/\Lambda}\right) = \frac{1}{2}\log\!\left(\frac{40}{1 + 3.939\times 10^{-9}}\right) \in [1.84443972508746816,\; 1.84443972508746817];$$
3. its radial-pulsation Morse index satisfies $N_M \le M + 2$.

Taking $M \to \infty$ yields $H_M \to \infty$ and $\alpha \le \lim_{M\to\infty} \frac{M+2}{(M-2)H_{\text{sh}} + H_{\text{core}} + H_{\text{outer}}} = \frac{1}{H_{\text{sh}}} \le 0.5421700619 < \frac{\sqrt{3}}{\pi}$.

All symbolic identities are verified in SymPy and all ODE enclosures are proved via outward-rounded interval arithmetic (`mpmath.iv`, Lohner doubleton propagation) in [verify_all.py](verify_all.py) (reproduced verbatim in [verification_output.txt](verification_output.txt)). Direct integration of the unmodified Tolman–Oppenheimer–Volkoff (TOV) and second-order pulsation equations independently confirms $K_M = M - 1$ literal radial zeros for $M = 2, 5, 10, 20, 50$, with the single concrete star $M = 50$ ($H_{50} \approx 91.573$, $K_{50} = 49$, $N_{50} \le 50$) already satisfying $N_{50}/H_{50} \le 0.546014 < \sqrt{3}/\pi$.

---

## 1. Problem Statement and Physical Mechanism

In units $G = c = 1$, an **allowed star** consists of a $C^2$ equation of state $\rho : [0, p_c] \to [1, \infty)$ with $\rho(0) = 1$, $z(p) := d\rho/dp \ge 1$ on $[0, p_c]$, and a regular solution $(m, \nu, p)$ on $(0, R]$ of the TOV equations
$$m_r = 4\pi r^2 \rho, \qquad \nu_r = \frac{m + 4\pi r^3 p}{r(r - 2m)}, \qquad p_r = -(\rho + p)\nu_r, \qquad e^{-2\lambda} = 1 - \frac{2m}{r},$$
satisfying $m(0) = 0$, $0 < p(0) = p_c < \infty$, $0 < e^{\nu(0)} < \infty$, $2m(r) < r$ for $0 < r \le R$, first pressure zero at finite $R > 0$, and $e^{2\nu(R)} = 1 - 2m(R)/R$. Its central logarithmic redshift relative to the surface is
$$H = \nu(R) - \nu(0) = \int_0^{p_c} \frac{dp}{\rho(p) + p}.$$
With $x = \log r \in (-\infty, x_R]$ ($x_R := \log R$) and $f := d\nu/dx = \frac{u + v}{1 - 2u}$, where $(u, v, w) := (m/r, 4\pi r^2 p, 4\pi r^2 \rho)$, the radial pulsation quadratic form is
$$\mathcal{Q}[\zeta] = \int_{-\infty}^{x_R} B(x)\left[\frac{(\partial_x \zeta)^2}{z} - h_0(x)\,\zeta^2\right]dx,$$
where
$$B(x) := \frac{(\rho + p)e^{\lambda + 3\nu}}{r^3} > 0, \qquad h_0(x) := f^2 + 4f - 8\pi r^2 p\,e^{2\lambda} = f^2 + (4 - 2j)f, \qquad j := \frac{v}{u+v}.$$
Let $\mathcal{D}$ be the real vector space of continuous, piecewise-$C^1$ functions $\zeta : (-\infty, x_R] \to \mathbb{R}$ vanishing for sufficiently negative $x$, with arbitrary value $\zeta(x_R)$ at the surface. The radial instability index $N$ is the supremum of $\dim W$ over subspaces $W \subset \mathcal{D}$ on which $\mathcal{Q}[\zeta] < 0$ for all $\zeta \in W \setminus \{0\}$.

**Why light-speed sound fails to minimize $N/H$.** Zhang and Cui (2026) proved that for every constant sound speed $z \ge 1$, $N/H \to \frac{\sqrt{7z^2 + 42z - 1}}{4\pi}$, minimized at $z = 1$ with value $\sqrt{3}/\pi \approx 0.5513289$, and that the lower rate $\sqrt{3}/\pi$ persists locally in a neighborhood of the scale-invariant stiff interior $(f, j, A) = (1, 1/2, 1)$ (where $A := (3u - w)/(u + v)$). However, away from the stiff interior—specifically in the low-redshift vacuum regime $f \to 0, j \to 0$ where a dense inner core is surrounded by a tenuous envelope ($w, v \ll u$)—the star can execute a large-amplitude relaxation cycle:
- Inside a stiff ($z = 1$) inner core of compactness $u_* \approx 0.364$, a regular perturbation $\zeta \propto r^3$ develops almost no extra phase winding while pressure drops from $p_{\text{core}} \approx 4.957$ down to near zero, gaining internal redshift $\approx 1.195$.
- At a sharp $C^2$ density drop $\rho \mapsto \rho / \Lambda$ ($\Lambda = 10^{10}$), the sound speed temporarily drops ($z \gg 1$), but the $z$-independent phase variable $\theta$ (Section 3) is essentially frozen over the tiny logarithmic radial width $\Delta x = O(\Lambda^{-1})$.
- Outside the core, the metric approximates an exterior Schwarzschild geometry ($m \approx \text{const}$, $u \propto e^{-x}$) until $4\pi r^2 \Lambda^{k-1}$ grows back to $O(1)$ and triggers the next stiff shell. Across this vacuum gap, the metric climbs out of the inner core's potential well, contributing an extra redshift $\Delta H_{\text{gap}} \approx -\frac{1}{2}\log(1 - 2u_*) \approx 0.650$, while the radial perturbation relaxes back into the regular growing mode $\zeta \propto r^3$ of the outer shell with only **one** radial zero per shell.
- The total redshift per shell is $H_{\text{sh}} \approx 1.195 + 0.650 \approx 1.84444 > \pi/\sqrt{3} \approx 1.81380$, strictly beating $\sqrt{3}/\pi$.

---

## 2. Explicit Self-Similar $C^2$ Multi-Shell Equation of State

Fix exact rational parameters:
$$p_* := \frac{39}{2} = 19.5, \qquad p_{\text{core}} := \frac{4957}{1000} = 4.957, \qquad \Lambda := 10^{10}, \qquad \varepsilon := \frac{1}{100}.$$
Define the quintic Hermite ramp $\phi : \mathbb{R} \to [0, 1]$ by
$$\phi(r) := \begin{cases} 0, & r \le 0, \\ 10 r^3 - 15 r^4 + 6 r^5, & 0 < r < 1, \\ 1, & r \ge 1. \end{cases}$$

### Lemma 1 (Regularity, causality, self-similarity, and redshift lower bound)
*For every integer $M \ge 2$, define $p_{c,M} := p_{\text{core}}\Lambda^{M-1}$, $p_k := \Lambda^{k-1} p_*$ ($k = 1, \dots, M-1$), and*
$$\rho_M(p) := 1 + p + \sum_{k=1}^{M-1} (\Lambda^k - \Lambda^{k-1})\,\phi\!\left(\frac{p - p_k}{\varepsilon p_k}\right), \qquad p \in [0, p_{c,M}].$$
*Then:*
1. *$\phi \in C^2(\mathbb{R})$ with $\phi'(r) = 30r^2(1-r)^2 \ge 0$ on $[0, 1]$ and $\phi'(0)=\phi'(1)=\phi''(0)=\phi''(1)=0$.*
2. *The transition intervals $I_k := [p_k, p_k(1 + \varepsilon)]$ ($k = 1, \dots, M-1$) are pairwise disjoint and contained in $(0, p_{c,M})$.*
3. *$\rho_M \in C^2([0, p_{c,M}])$, $\rho_M(0) = 1$, and $z_M(p) = \rho_M'(p) \ge 1$ everywhere on $[0, p_{c,M}]$.*
4. *On each plateau $p \in [p_k(1+\varepsilon), p_{k+1}]$ ($1 \le k \le M-2$), on the core plateau $p \in [p_{M-1}(1+\varepsilon), p_{c,M}]$, and on the outer plateau $p \in [0, p_1]$, we have $\rho_M(p) = \Lambda^k + p$ (with $k = M-1$ on the core and $k = 0$ on the outer plateau). Moreover, exact self-similarity holds:*
   $$\rho_M(\Lambda p) = \Lambda \rho_M(p) \qquad \forall\, p \in [p_1, p_{M-1}/\Lambda] \text{ (when } M \ge 3\text{)},$$
   *and on each transition interval $p \in I_k$ ($k = 1, \dots, M-1$) with $r = \frac{p - p_k}{\varepsilon p_k} \in [0, 1]$,*
   $$\frac{\rho_M(p)}{\Lambda^k} = \frac{1 + (\Lambda - 1)\phi(r)}{\Lambda} + \frac{p}{\Lambda^k}.$$
5. *The central logarithmic redshift $H_M = \int_0^{p_{c,M}} \frac{dp}{\rho_M(p) + p}$ satisfies the exact lower bound*
   $$H_M > H_{\text{core}} + H_{\text{outer}} + (M - 2)H_{\text{sh}},$$
   *where*
   $$H_{\text{outer}} := \frac{1}{2}\log(1 + 2p_*), \qquad H_{\text{sh}} := \frac{1}{2}\log\!\left(\frac{1 + 2p_*}{1 + 2p_*(1+\varepsilon)/\Lambda}\right), \qquad H_{\text{core}} := \frac{1}{2}\log\!\left(\frac{1 + 2p_{\text{core}}}{1 + 2p_*(1+\varepsilon)/\Lambda}\right).$$

**Proof.**
(1) On $(0, 1)$, $\phi'(r) = 30r^2 - 60r^3 + 30r^4 = 30r^2(1-r)^2 \ge 0$ and $\phi''(r) = 60r(1-r)(1-2r)$, which vanish at $r = 0, 1$, matching $\phi \equiv 0$ on $(-\infty, 0]$ and $\phi \equiv 1$ on $[1, \infty)$ to second order (verified in SymPy, Section 1.1).

(2) For $1 \le k \le M-2$, $p_k(1 + \varepsilon) = \Lambda^{k-1}(19.695) < \Lambda^k(19.5) = p_{k+1}$. For $k = M-1$, $p_{M-1}(1+\varepsilon) = 19.695\,\Lambda^{M-2} = 1.9695\times 10^{-9}\Lambda^{M-1} < 4.957\,\Lambda^{M-1} = p_{c,M}$, and $p_1 = 19.5 > 0$.

(3) Since the supports of $\phi'\big((p-p_k)/(\varepsilon p_k)\big)$ are disjoint and lie strictly inside $(0, p_{c,M})$, $\rho_M \in C^2([0, p_{c,M}])$, $\rho_M(0) = 1 + 0 = 1$, and $z_M(p) = 1 + \sum_{k=1}^{M-1}\frac{\Lambda^k - \Lambda^{k-1}}{\varepsilon p_k}\phi'\big(\frac{p-p_k}{\varepsilon p_k}\big) \ge 1$.

(4) Below $p_1$, every $\phi$ term is $0$, so $\rho_M(p) = 1 + p$. Between $p_k(1+\varepsilon)$ and $p_{k+1}$ (or $p_{c,M}$ for $k = M-1$), the terms $j = 1, \dots, k$ equal $1$ and telescope: $1 + \sum_{j=1}^k (\Lambda^j - \Lambda^{j-1}) = \Lambda^k$, while $j > k$ vanish; hence $\rho_M(p) = \Lambda^k + p$. On $I_k$, terms $j < k$ telescope to $\Lambda^{k-1}$, term $k$ gives $(\Lambda^k - \Lambda^{k-1})\phi(r)$, and terms $j > k$ vanish, yielding $\rho_M(p) = \Lambda^{k-1}(1 + (\Lambda - 1)\phi(r)) + p$. Dividing by $\Lambda^k$ yields the displayed formula and exact self-similarity across all shells.

(5) Since $\rho_M(p) + p > 0$ everywhere, discarding the strictly positive contributions from the $M - 1$ transition intervals $I_1, \dots, I_{M-1}$ yields
$$H_M > \int_0^{p_1}\frac{dp}{1 + 2p} + \sum_{k=1}^{M-2} \int_{p_k(1+\varepsilon)}^{p_{k+1}}\frac{dp}{\Lambda^k + 2p} + \int_{p_{M-1}(1+\varepsilon)}^{p_{c,M}}\frac{dp}{\Lambda^{M-1} + 2p}.$$
Evaluating each elementary logarithm $\int_a^b \frac{dp}{\Lambda^k + 2p} = \frac{1}{2}\log\frac{1 + 2b/\Lambda^k}{1 + 2a/\Lambda^k}$ gives $H_{\text{outer}} + (M-2)H_{\text{sh}} + H_{\text{core}}$. $\square$

---

## 3. Elementary Picone and Alternating-Pole Reduction

Consider any allowed star with regular zero-frequency radial displacement $\zeta_{\text{reg}} \in C^2((-\infty, x_R])$ solving the Euler–Lagrange equation of $\mathcal{Q}$,
$$\frac{d}{dx}\!\left(P(x)\,\dot\zeta_{\text{reg}}\right) + Q(x)\,\zeta_{\text{reg}} = 0, \qquad P(x) := \frac{B(x)}{z(x)} > 0, \qquad Q(x) := B(x)\,h_0(x),$$
with regular central behavior $\zeta_{\text{reg}}(r) = r^3(1 + O(r^2))$ as $r = e^x \downarrow 0$ (rigorously constructed on $(0, r_0]$ in Section 5). Note that because $\rho \in C^2([0, p_c])$ and $\rho(0) = 1 > 0$, both $P \in C^1((-\infty, x_R])$ and $Q \in C^1((-\infty, x_R])$ are continuous up to $x_R$, with $P(x) > 0$ on $(-\infty, x_R]$.

### Lemma 2 (Elementary Picone index bound)
*Suppose $\zeta_{\text{reg}}(x) > 0$ on $(-\infty, a]$ for some $a < x_R$, and let $K \ge 0$ be the number of zeros of $\zeta_{\text{reg}}$ in the open interval $(a, x_R)$. Then the radial-pulsation Morse index satisfies*
$$N \le K + 1.$$

**Proof.** Because $P(x) > 0$ and $P, Q$ are continuous up to $x_R$, uniqueness of the linear initial-value problem ensures every zero of $\zeta_{\text{reg}}$ in $(-\infty, x_R]$ is simple ($\dot\zeta_{\text{reg}}(x_i) \ne 0$) and isolated; hence there are only finitely many interior zeros $a < x_1 < \dots < x_K < x_R$. Define the linear evaluation map $\Phi : \mathcal{D} \to \mathbb{R}^{K+1}$ by $\Phi(\eta) := (\eta(x_1), \dots, \eta(x_K), \eta(x_R))$ and put $\mathcal{V}_0 := \ker(\Phi)$.

Take any $\eta \in \mathcal{V}_0$. By definition of $\mathcal{D}$, there exists $x_0 < a$ such that $\eta(x) = 0$ for all $x \le x_0$. Partition $(x_0, x_R)$ into the $K + 1$ open subintervals $I_0 = (x_0, x_1), \dots, I_K = (x_K, x_R)$ (or $I_0 = (x_0, x_R)$ if $K = 0$), on each of which $\zeta_{\text{reg}} \ne 0$. On every compact subinterval $[a'+\delta, b'-\delta] \subset I_j = (a', b')$, the exact Picone identity (verified in SymPy, Section 1.3)
$$P\dot\eta^2 - Q\eta^2 = P\left(\dot\eta - \frac{\dot\zeta_{\text{reg}}}{\zeta_{\text{reg}}}\eta\right)^2 + \frac{d}{dx}\!\left(P\,\frac{\dot\zeta_{\text{reg}}}{\zeta_{\text{reg}}}\,\eta^2\right)$$
holds pointwise away from the finitely many corners of $\eta$. Since $P(\dot\zeta_{\text{reg}}/\zeta_{\text{reg}})\eta^2$ is continuous and piecewise $C^1$ on $[a'+\delta, b'-\delta]$ and $P > 0$, integrating gives
$$\int_{a'+\delta}^{b'-\delta} (P\dot\eta^2 - Q\eta^2)\,dx \ge \left[P(x)\,\frac{\dot\zeta_{\text{reg}}(x)}{\zeta_{\text{reg}}(x)}\,\eta(x)^2\right]_{a'+\delta}^{b'-\delta}.$$
As $\delta \downarrow 0$, the boundary term vanishes at every endpoint $c \in \{x_0, x_1, \dots, x_K, x_R\}$:
- at $c = x_0$, $\eta(x_0) = 0$ and $\zeta_{\text{reg}}(x_0) > 0$;
- at any $c \in \{x_1, \dots, x_K, x_R\}$, $\eta$ is continuous and piecewise $C^1$ with $\eta(c) = 0$, so $|\eta(x)| \le L|x - c|$ near $c$; if $\zeta_{\text{reg}}(c) \ne 0$ the term is $O((x-c)^2)$, while if $\zeta_{\text{reg}}(c) = 0$ simplicity gives $|\zeta_{\text{reg}}(x)| \ge \frac{1}{2}|\dot\zeta_{\text{reg}}(c)|\,|x - c|$ near $c$, so $|P(\dot\zeta_{\text{reg}}/\zeta_{\text{reg}})\eta^2| = O(|x - c|) \to 0$.

Since $P\dot\eta^2 - Q\eta^2$ is bounded on $[x_0, x_R]$, letting $\delta \downarrow 0$ and summing over $j = 0, \dots, K$ yields $\mathcal{Q}[\eta] \ge 0$ for all $\eta \in \mathcal{V}_0$. Therefore, if $W \subset \mathcal{D}$ is any subspace on which $\mathcal{Q} < 0$ away from $0$, then $W \cap \ker(\Phi) = \{0\}$, so $\Phi|_W : W \to \mathbb{R}^{K+1}$ is injective and $\dim W \le K + 1$. Taking the supremum over $W$ yields $N \le K + 1$. $\square$

---

Following Zhang and Cui (2026), define the auxiliary homology quantities
$$f = \frac{u+v}{1-2u}, \qquad j = \frac{v}{u+v}, \qquad k = \frac{w+v}{u+v},$$
and the $z$-independent phase variable
$$y := \frac{\dot\zeta_{\text{reg}}}{z\,\zeta_{\text{reg}}}, \qquad Z := \frac{k y}{y - f}, \qquad \tan\theta := \sqrt{3}\,(Z - 1),$$
with $\theta(x)$ lifted continuously to $\mathbb{R}$ from a base value $\theta(a) \in (-\frac{\pi}{2}, \frac{\pi}{2})$.

### Lemma 3 (Sound-speed-independent phase ODE and alternating-pole zero bound)
*On every interval where the star is regular ($0 < u < 1/2$, $p > 0$), the lifted phase $\theta(x)$ satisfies the sound-speed-independent ODE (with $z$ cancelling identically):*
$$\dot\theta = a_0(u, v, w) + a_c(u, v, w)\cos(2\theta) + a_s(u, v, w)\sin(2\theta),$$
*where*
$$a_0 = \frac{1 + 2f + 6k(1-j)}{2\sqrt{3}}, \qquad a_c = \frac{-1 - 2f + 6k(1-j)}{2\sqrt{3}}, \qquad a_s = \frac{1 - 2k + (2 - k)f}{2}.$$
*In particular, at every pole $\theta \in \frac{\pi}{2} + \pi\mathbb{Z}$ (where $y = f$),*
$$\dot\theta\Big|_{\theta \in \frac{\pi}{2} + \pi\mathbb{Z}} = a_0 - a_c = \frac{1 + 2f}{\sqrt{3}} > 0.$$
*Consequently, if $\zeta_{\text{reg}} > 0$ on $(-\infty, a]$ and $\theta(x_R) - \theta(a) > -\pi$, then the number $K$ of zeros of $\zeta_{\text{reg}}$ in $(a, x_R)$ satisfies*
$$K < \frac{\theta(x_R) - \theta(a)}{\pi} + 2.$$

**Proof.** From the TOV equations we have $\dot u = w - u$, $\dot v = 2v - (w + v)f$, $\dot w = 2w - z(w + v)f$, and $\dot B / B = -3 + (1 + k - z)f$. The pulsation equation $(B y \zeta_{\text{reg}})^{\cdot} + B h_0 \zeta_{\text{reg}} = 0$ (where $y = \dot\zeta_{\text{reg}} / (z\zeta_{\text{reg}})$) therefore yields the Riccati equation
$$\dot y = -h_0 + \big(3 - (1 + k)f\big)y + z y (f - y).$$
Differentiating $Z = \frac{k y}{y - f}$ using the background rates $\dot f = f(k(1+f) - 1 + 2j - 2f)$, $\dot j = j A - (1 - j)k f$, and $\dot k = -2\dot j - \dot A$ (with $A := (3u - w)/(u + v) = 3 - 2j - k$ and $\dot A = -(3 - A)A + k f(z + A)$), every term multiplying $z$ cancels identically, yielding
$$\dot Z = Z(Z - 1) + 2k(2 - j - Z) + f(2Z - k)(Z - 1).$$
Substituting $Z = 1 + \frac{1}{\sqrt{3}}\tan\theta$ gives $\dot\theta = \sqrt{3}\cos^2\theta\,\dot Z = a_0 + a_c\cos(2\theta) + a_s\sin(2\theta)$ identically for all $z$ (all identities verified symbolically in SymPy, Section 1.2 of [verify_all.py](verify_all.py)), with $a_0 - a_c = (1 + 2f)/\sqrt{3} > 0$.

Now suppose $K \ge 2$ and let $a < x_1 < \dots < x_K < x_R$ be the zeros of $\zeta_{\text{reg}}$ in $(a, x_R)$ (if $K \le 1$, the bound holds trivially since $\theta(x_R) - \theta(a) > -\pi \ge (K-2)\pi$). Because each zero is simple, $y(x) = \dot\zeta_{\text{reg}}/(z\zeta_{\text{reg}})$ tends to $+\infty$ as $x \downarrow x_i$ and to $-\infty$ as $x \uparrow x_{i+1}$. By the intermediate value theorem, on each $(x_i, x_{i+1})$ ($i = 1, \dots, K-1$) there exists $t_i \in (x_i, x_{i+1})$ where $y(t_i) = f(t_i)$, i.e., $\theta(t_i) = \frac{\pi}{2} + n_i\pi$ for a unique integer $n_i \in \mathbb{Z}$.

Because $\dot\theta > 0$ strictly whenever $\theta \in \frac{\pi}{2} + \pi\mathbb{Z}$, the continuous function $\theta(x)$ can never cross any level $\frac{\pi}{2} + n\pi$ downward, and can cross each level at most once. Therefore:
1. $n_1 < n_2 < \dots < n_{K-1}$, so $n_{K-1} - n_1 \ge K - 2$;
2. $\theta(a) < \theta(t_1) = \frac{\pi}{2} + n_1\pi$ (since $a < t_1$);
3. $\theta(x_R) > \theta(t_{K-1}) = \frac{\pi}{2} + n_{K-1}\pi$ (since $x_R > t_{K-1}$).

Subtracting (2) from (3) gives $\theta(x_R) - \theta(a) > (n_{K-1} - n_1)\pi \ge (K - 2)\pi$. $\square$

---

## 4. Non-Stiff $z$-Free 3-Phase Shell Map

On shell $k \in \{0, 1, \dots, M-1\}$ (scale $\Lambda^k$), introduce uniformly $O(1)$ dimensionless coordinates:
$$y_u := \log u = \log\!\left(\frac{m}{r}\right), \qquad \hat{p} := \frac{p}{\Lambda^k}, \qquad y_d := \log d_k := \log(4\pi r^2 \Lambda^k), \qquad \theta,$$
so $u = e^{y_u}$, $d_k = e^{y_d}$, $v = d_k\hat{p}$, $w = d_k\hat{\rho}$ where $\hat\rho := \rho_M / \Lambda^k$. Notice that $z_M(p)$ does **not** appear anywhere in the evolution of $(y_u, \hat{p}, y_d, \theta)$! To integrate each shell without stiffness across the ramp of width $\Delta x = O(\Lambda^{-1})$, we split a single shell from $\hat{p} = p_*$ (or $\hat{p} = \hat{p}(\sigma_0)$ for Core Shell 1) down to $\hat{p} = p_*/\Lambda$ into three exact analytic phases:

- **Phase 1 (Upper plateau, $\hat\rho = 1 + \hat{p}$, independent variable $x = \log r$):**
  $$\frac{dy_u}{dx} = e^{y_d - y_u}(1 + \hat{p}) - 1, \qquad \frac{d\hat{p}}{dx} = -(1 + 2\hat{p})f, \qquad \frac{dy_d}{dx} = 2, \qquad \frac{d\theta}{dx} = \dot\theta(u, v, w, \theta),$$
  integrated until the center pressure drops below $0.15$. We then project the 4D state onto the fixed Poincaré hyperplane $\hat{p} = p_{\text{sw}}$ (where $p_{\text{sw}}$ is the exact midpoint of the center state) along the Phase-2 flow $\Psi(y_u, \hat{p}, y_d, \theta) := \Phi_2(-p_{\text{sw}}; -\hat{p}, (y_u, y_d, \theta))$. Letting $v_1, v_2, v_3$ denote the columns of $V_{\text{proj}} := D_{(y_u, y_d, \theta)}\Phi_2$, the exact chain rule gives $D\Psi = \big[v_1,\; V_{\text{proj}} G_2,\; v_2,\; v_3\big]$ (since $\partial_{\hat{p}}\Psi = -\partial_{q_1}\Phi_2 = +V_{\text{proj}} G_2$).
- **Phase 2 (Lower plateau tail, $\hat\rho = 1 + \hat{p}$, independent variable $q = -\hat{p}$ increasing from $-p_{\text{sw}}$ to $-p_*(1+\varepsilon)/\Lambda$, or to $0$ on the outermost shell):**
  Since $\dot q = (1 + 2\hat{p})f > 0$, we change variables to $q$ with $\frac{dx}{dq} = \frac{1}{(1+2\hat{p})f}$:
  $$\frac{dy_u}{dq} = \big(e^{y_d - y_u}(1 + \hat{p}) - 1\big)\frac{dx}{dq}, \qquad \frac{dy_d}{dq} = 2\frac{dx}{dq}, \qquad \frac{d\theta}{dq} = \dot\theta\,\frac{dx}{dq}.$$
- **Phase 3 (Quintic $C^2$ ramp $I_k$, independent variable $\tau_r := 1 - r \in [0, 1]$):**
  Here $\hat{p}(\tau_r) = \frac{p_*}{\Lambda}(1 + \varepsilon(1 - \tau_r))$ and $\hat\rho(\tau_r) = \Lambda^{-1}(1 + (\Lambda - 1)\phi(1 - \tau_r)) + \hat{p}(\tau_r)$, with $\frac{dx}{d\tau_r} = \frac{\varepsilon p_* / \Lambda}{(\hat\rho + \hat{p})f} > 0$:
  $$\frac{dy_u}{d\tau_r} = \big(e^{y_d - y_u}\hat\rho - 1\big)\frac{dx}{d\tau_r}, \qquad \frac{dy_d}{d\tau_r} = 2\frac{dx}{d\tau_r}, \qquad \frac{d\theta}{d\tau_r} = \dot\theta\,\frac{dx}{d\tau_r}.$$
  Since $\phi'(r) = 30r^2(1-r)^2 \ge 0$, $\phi$ is globally monotone nondecreasing, eliminating interval dependency on $\phi(1 - \tau_r)$.
- **Exact shell rescaling ($\tau_r = 1$, $p = p_k = \Lambda^{k-1}p_*$):** Passing from scale $\Lambda^k$ to $\Lambda^{k-1}$ resets $\hat{p} = p_*$ identically and maps
  $$(y_u, y_d, \theta) \longmapsto (y_u,\; y_d - \log\Lambda,\; \theta).$$

Denote the resulting exact 3D Poincaré return map on the section $\hat{p} = p_*$ by $\mathcal{F}(y_u, y_d, \theta)$. Because $\dot\theta$ is $\pi$-periodic in $\theta$ and $(y_u, \hat{p}, y_d)$ are independent of $\theta$, $\mathcal{F}$ commutes with $\pi$-shifts in $\theta$:
$$\mathcal{F}(y_u, y_d, \theta + m\pi) = \mathcal{F}(y_u, y_d, \theta) + (0, 0, m\pi) \qquad \forall\, m \in \mathbb{Z}.$$

---

## 5. Rigorous Computer-Assisted Certification (`mpmath.iv` Lohner Doubleton)

All ODE steps in Section 2 of [verify_all.py](verify_all.py) use 18-digit outward-rounded interval arithmetic (`mpmath.iv`), with **every** matrix norm, radius sum, and containment test performed in outward-rounded interval arithmetic. Each step propagates a **Lohner doubleton** enclosure
$$Y(t_n) \in c_n + C_n[-r_0, r_0] + Q_n[-r_n, r_n]$$
via order-6 Taylor integration:
1. A priori Picard–Lindelöf enclosures $Y_c$ (for the center point) and $Y_B$ (for the full box $B_n$) are rigorously certified on $[t_n, t_n + h]$; simultaneously $u = e^{y_u} < 0.45 < 1/2$ and $\hat{p} > 0$ are verified on the entire continuous time interval $[t_n, t_n + h]$.
2. The center flow is enclosed using order-6 scalar Taylor coefficients at $t_n$ plus the order-7 Lagrange remainder evaluated over $[t_n, t_n + h] \times Y_c$.
3. The variational matrix $V(t; y_0) = D_{y_0}\Phi(t; t_n, y_0)$ over $B_n$ is enclosed via Schwarz's theorem and the chain rule: order-6 first-order jet Taylor coefficients at $t_n$ plus the order-7 remainder $D_y F^{[7]}([t_n, t_n+h], Y_B) \cdot V_{\text{rough}}$, where $V_{\text{rough}}$ is a certified Picard enclosure of the variational ODE $\dot V = J(t, Y)V$. All scalar and jet Taylor coefficients are cross-checked up to order 4 against central finite differences (`[1.5]` in [verify_all.py](verify_all.py)).
4. Block-diagonal QR frames $Q_n$ (decoupling $\theta$ from background coordinates in Phase 1; $Q_n = I_3$ in Phases 2–3) are inverted rigorously via the certified columnwise Neumann bound $\|(Q^{-1} - Q^T)e_j\|_\infty \le \frac{\|E\|_\infty}{1 - \|E\|_\infty}\|Q^T e_j\|_1$ with $E = I - Q^T Q$.

### Certified Lemma 4 (Trapping Box $\mathcal{B}$ — `[CERT 1]`)
*Define the trapping box $\mathcal{B} := [y_{u,*} - r_{y_u},\, y_{u,*} + r_{y_u}] \times [y_{d,*} - r_{y_d},\, y_{d,*} + r_{y_d}] \times [\theta_* - r_\theta,\, \theta_* + r_\theta]$ with exact midpoint center*
$$(y_{u,*}, y_{d,*}, \theta_*) = (-1.0113383206,\; -23.4901662145,\; 3.0943666024)$$
*and radii $(r_{y_u}, r_{y_d}, r_\theta) = (3.5\times 10^{-5},\; 4.0\times 10^{-4},\; 8.0\times 10^{-4})$. Then for every initial state in $\mathcal{B}$ at $\hat{p} = p_*$, the shell flow exists without singularity, satisfies $0 < u < 0.36442 < 0.45 < 1/2$ and $\hat{p} > 0$ throughout all three phases, and obeys*
$$\mathcal{F}(\mathcal{B}) \subset \operatorname{int}(\mathcal{B}) + (0, 0, \pi),$$
*with certified output radii around $(y_{u,*}, y_{d,*}, \theta_* + \pi)$ bounded by $(2.136\times 10^{-5},\; 6.162\times 10^{-5},\; 4.993\times 10^{-4})$.*

### Certified Lemma 5 (Outermost Shell to Exact Surface $p = 0$ — `[CERT 2]`)
*Starting from any state in $\mathcal{B}$ at $\hat{p} = p_*$ on the outermost shell $k = 0$ ($\rho = 1 + p$ all the way to $p = 0$, omitting Phase 3), the solution remains strictly regular ($0 < u \le 0.36442 < 0.45 < 1/2$), hits its first pressure zero $p = 0$ at finite surface radius satisfying*
$$4\pi R^2 = e^{y_d(R)} \in [0.62854,\; 0.62857],$$
*and exits at surface phase $\theta(x_R) \in [6.235464,\; 6.236456]$, advancing $\theta$ by at most $1.00041\pi$.*

### Certified Lemma 6 (Regular Center & Core Shell 1 Entry into $\mathcal{B}$ — `[CERT 3]`)
*On the core plateau $\rho_M(p) = \Lambda^{M-1} + p$, introduce the rescaled central coordinate $\sigma := \sqrt{4\pi p_{\text{core}}\Lambda^{M-1}}\,r$, $\eta := 1/p_{\text{core}}$, $P(\sigma) := \hat{p}/p_{\text{core}}$, $U(\sigma) := u/\sigma^2$, and $\zeta_{\text{reg}}(\sigma) := \sigma^3\psi(\sigma)$ with $\psi'(\sigma) = \sigma Q(\sigma)$.*
1. *The regular-center TOV and pulsation equations are equivalent to the nonsingular integral fixed-point equations on $[0, \sigma_0]$ ($\sigma_0 := 3\times 10^{-4}$):*
   $$U(\sigma) = \frac{1}{\sigma^3}\int_0^\sigma s^2(\eta + P(s))\,ds, \qquad P(\sigma) = 1 - \int_0^\sigma s\,\frac{(\eta + 2P)(U + P)}{1 - 2s^2 U}\,ds,$$
   $$\psi(\sigma) = 1 + \int_0^\sigma s\,Q(s)\,ds, \qquad Q(\sigma) = -\frac{1}{\sigma^5}\int_0^\sigma s^4 G_0(s)\,\psi(s)\,ds - \frac{1}{\sigma^5}\int_0^\sigma s^6 k(s)F_0(s)\,Q(s)\,ds,$$
   *where $F_0 := (U+P)/(1 - 2\sigma^2 U)$ and $G_0 := 3kF_0 + \sigma^2 F_0^2 + (4-2j)F_0$ (exact ODE equivalence and integral weights $\frac{1}{\sigma^5}\int_0^\sigma s^4 ds = \frac{1}{5}$, $\frac{1}{\sigma^5}\int_0^\sigma s^6 ds = \frac{\sigma^2}{7}$ verified in SymPy Section 1.4).*
2. *On $[0, \sigma_0]$, the background operator is a Banach contraction on $C([0, \sigma_0])$ with Lipschitz constant $\le 2.58\times 10^{-7} < 10^{-5}$, and the pulsation operator is a Banach contraction on $C([0, \sigma_0])^2$ (with weighted norm $\max(\sigma_0^{-1}\|\delta\psi\|_\infty, \|\delta Q\|_\infty)$) with Lipschitz constant $\le 6.1248\times 10^{-4} < 0.01$. Hence a unique regular central solution exists on $[0, \sigma_0]$ satisfying $0 < u \le 3.61\times 10^{-8} < 1/2$, $P > 0.99999 > 0$, $\psi(\sigma) \ge 0.99999991 > 0$ (zero radial nodes on $(0, \sigma_0]$), and $\theta(\sigma_0) \in [0.780759, 0.780759]$.*
3. *Propagating the certified enclosure at $\sigma_0$ through Core Shell 1 ($k = M-1$, Phases 1–3 and rescaling $y_d \mapsto y_d - \log\Lambda$) remains strictly regular ($0 < u \le 0.36457 < 0.45 < 1/2$) and lands **strictly inside** $\operatorname{int}(\mathcal{B})$ at $p = p_{M-1}$ with distances to the center of $\mathcal{B}$ bounded by $(2.60\times 10^{-5},\; 2.58\times 10^{-4},\; 4.59\times 10^{-4})$ and exit phase $\theta \in [3.093908, 3.094563]$.*

---

## 6. Proof of the Main Theorem (Disproof)

### Theorem (Disproof of PC-91091)
*For every integer $M \ge 2$, the equation of state $\rho_M$ with central pressure $p_{c,M} = p_{\text{core}}\Lambda^{M-1}$ defines an allowed regular star $\mathcal{S}_M$ with*
$$H_M > H_{\text{core}} + H_{\text{outer}} + (M - 2)H_{\text{sh}}, \qquad N_M \le M + 2.$$
*Consequently, $H_M \to \infty$ as $M \to \infty$, and*
$$\alpha = \lim_{h\to\infty}\ \inf_{\text{allowed stars with } H \ge h}\frac{N}{H} \le \frac{1}{H_{\text{sh}}} \le 0.5421700619 < 0.5513288954 \le \frac{\sqrt{3}}{\pi}.$$

**Proof.** Fix any integer $M \ge 2$. By Lemma 1, $\rho_M \in C^2([0, p_{c,M}])$ satisfies $\rho_M(0) = 1$ and $z_M \ge 1$.
1. **Regular center and Core Shell 1 ($k = M-1$):** By Certified Lemma 6, the unique regular central TOV solution and regular radial mode $\zeta_{\text{reg}}$ exist on $[0, \sigma_0]$ with $u < 10^{-7}$, $p > 0$, $\zeta_{\text{reg}} > 0$ on $(0, \sigma_0]$ (zero nodes on $(-\infty, a]$ where $a := \log r_0$), and $\theta(a) \in [0.780759, 0.780759]$. Continuing through Core Shell 1 maintains $0 < u < 0.365 < 1/2$ and lands at $p = p_{M-1}$ strictly inside $\mathcal{B}$ in scale-$\Lambda^{M-2}$ variables.
2. **Induction across the $M - 2$ interior shells ($k = M-2, \dots, 1$):** By exact self-similarity (Lemma 1(4)), $\pi$-periodicity of $\mathcal{F}$ in $\theta$, and Certified Lemma 4 ($\mathcal{F}(\mathcal{B}) \subset \operatorname{int}(\mathcal{B}) + (0, 0, \pi)$), induction over $M - 2$ applications of $\mathcal{F}$ proves that the solution stays regular ($0 < u < 0.365 < 1/2$, $p > 0$) through every interior shell and arrives at $p = p_1 = p_*$ inside $\mathcal{B} + (0, 0, (M-2)\pi)$ in scale-$\Lambda^0$ variables (for $M = 2$, $M - 2 = 0$ shells are traversed, so this holds directly from Step 1).
3. **Outermost shell ($k = 0$) and boundary normalization:** By Certified Lemma 5 and $\pi$-periodicity of $\dot\theta$, the outermost shell stays strictly regular ($0 < u < 0.365 < 1/2$), hits its first pressure zero $p = 0$ at finite radius $R_M$ with $4\pi R_M^2 \in [0.62854, 0.62857]$, and exits with
   $$\theta(x_{R_M}) \le (M - 2)\pi + 6.236456.$$
   Setting $\nu(R_M) := \frac{1}{2}\log(1 - 2u(R_M))$ fixes $e^{2\nu(R_M)} = 1 - 2m(R_M)/R_M > 0.27 > 0$ and $0 < e^{\nu(0)} = e^{\nu(R_M) - H_M} < \infty$ without changing $\nu_r$, $H_M$, or $N_M$. Thus $\mathcal{S}_M$ is an allowed star for every $M \ge 2$.
4. **Uniform bound on $N_M$:** Subtracting the certified lower bound on $\theta(a)$ (`[CERT 4]` in [verify_all.py](verify_all.py)) gives, for every $M \ge 2$,
   $$\theta(x_{R_M}) - \theta(a) \le (M - 2)\pi + (6.236456 - 0.780759) \le (M - 2)\pi + 1.73660\,\pi < M\pi.$$
   By Lemma 3, the number $K_M$ of zeros of $\zeta_{\text{reg}}$ in $(a, x_{R_M})$ satisfies $K_M < M + 2$; since $K_M$ and $M$ are integers, $K_M \le M + 1$. By Lemma 2, $N_M \le K_M + 1 \le M + 2$.
5. **Asymptotic limit:** By Lemma 1(5) and `[CERT 4]`, $H_{\text{sh}} \in [1.84443972508746816, 1.84443972508746817]$, $H_{\text{core}} \ge 1.195023$, and $H_{\text{outer}} \ge 1.844440$, so $H_M \to \infty$ linearly in $M$, and
   $$\alpha \le \lim_{M \to \infty} \frac{N_M}{H_M} \le \lim_{M \to \infty} \frac{M + 2}{H_{\text{core}} + H_{\text{outer}} + (M - 2)H_{\text{sh}}} = \frac{1}{H_{\text{sh}}} \le 0.5421700619 < 0.5513288954 \le \frac{\sqrt{3}}{\pi},$$
   with certified strict gap $\frac{\sqrt{3}}{\pi} - \frac{1}{H_{\text{sh}}} \ge 0.00915883 > 0.00915$. $\square$

---

## 7. Independent Literal-Star Confirmation

As an independent non-interval cross-check (Section 3 of [verify_all.py](verify_all.py)), we directly integrate the **unmodified** TOV system together with the literal second-order pulsation equation $(B\dot\zeta/z)^{\cdot} + B h_0 \zeta = 0$ (using $\tau = -\log p$ with state $[u, \log(r^2 p), \zeta, \dot\zeta/z, h]$, DOP853 on plateaus and Radau on ramps), count literal sign changes $K$ of $\zeta$ via event detection, and compare the ODE redshift $H$ against high-accuracy 1D quadrature $H_{\text{quad}} = \int_0^{p_{c,M}} \frac{dp}{\rho_M(p)+p}$:

| Shells $M$ | Central Redshift $H_M$ | $|H_M - H_{\text{quad}}|$ | Literal Zeros $K_M$ | Picone Bound $N_M \le K_M + 1$ | Surface $u(R_M)$ | $(K_M + 1)/H_M$ |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 3.03947 | $2.4\times 10^{-12}$ | 1 | 2 | 0.36373 | 0.658010 |
| 5 | 8.57280 | $2.2\times 10^{-12}$ | 4 | 5 | 0.36373 | 0.583240 |
| 10 | 17.79502 | $1.7\times 10^{-12}$ | 9 | 10 | 0.36373 | 0.561955 |
| 20 | 36.23946 | $7.0\times 10^{-13}$ | 19 | 20 | 0.36373 | 0.551885 |
| **50** | **91.57278** | **$1.2\times 10^{-12}$** | **49** | **50** | **0.36373** | **0.546014** ($< \sqrt{3}/\pi$) |

Every star exhibits exactly $K_M = M - 1$ interior radial zeros, surface compactness $u(R_M) \approx 0.36373$, and redshift matching 1D quadrature to $10^{-12}$, with $M = 50$ already strictly below $\sqrt{3}/\pi \approx 0.551329$.

---

## 8. Sources Used

1. X. Zhang and Z. Cui, *Does light-speed sound minimize radial instability per unit central redshift?*, Physics Commons problem PC-91091, GitHub issue `#9604`: https://github.com/OpenRSI-Foundation/physics-commons/issues/9604
2. X. Zhang and Z. Cui, *Radial instability per unit central redshift* (research note `proof.tex`, symbolic checker `certify.py`, independent verifier `independent.py`, and benchmark data `bench.json`, pinned commit `93df5ac8525c8c6ce435f970c93ffff7607c8060`): https://github.com/DelicateNorman/radial-instability-redshift/tree/93df5ac8525c8c6ce435f970c93ffff7607c8060
