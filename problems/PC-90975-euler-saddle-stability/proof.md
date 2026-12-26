# Sharp Conservation-Law Coefficient for 2D Euler Evolution Near a Cellular Flow (PC-90975)

**Answer:** **YES.** In fact, the full limit exists and equals the sharp conservation-law benchmark:
$$
  \lim_{\epsilon \downarrow 0} \frac{M(\epsilon)}{\epsilon^{2/3}[\log(1/\epsilon)]^{1/3}} = 2^{1/3}.
$$

---

## 1. Problem Statement and Main Theorem

Let $\mathbb{T}^2 = (\mathbb{R}/2\pi\mathbb{Z})^2$ be equipped with the normalized probability measure $d\mu = \frac{dx\,dy}{(2\pi)^2}$, inner product $\langle f, g\rangle = \int_{\mathbb{T}^2} f g\,d\mu$, and norm $\|f\|_p = (\int_{\mathbb{T}^2} |f|^p\,d\mu)^{1/p}$. Consider smooth, real, mean-zero solutions $\omega(t, x, y)$ of the two-dimensional incompressible Euler equations on $\mathbb{T}^2$:
$$
  \partial_t \omega + u \cdot \nabla \omega = 0, \qquad u = \nabla^\perp G\omega, \qquad G = (-\Delta)^{-1}, \qquad \nabla^\perp = (\partial_y, -\partial_x),
$$
where $G$ is the inverse Laplacian on mean-zero functions, so $u$ has zero spatial mean. By classical global regularity for 2D Euler on $\mathbb{T}^2$, every smooth mean-zero initial datum $\omega(0) \in C^\infty(\mathbb{T}^2)$ generates a unique global solution $\omega \in C^\infty(\mathbb{R} \times \mathbb{T}^2)$.

Define the cellular first Laplacian eigenfunction and its orthogonal companion
$$
  H(x, y) = \cos x + \cos y, \qquad V(x, y) = \cos x - \cos y,
$$
the translation-invariant orbital distance
$$
  d(w) = \min_{\alpha,\beta \in \mathbb{R}} \|w - H(\cdot - \alpha, \cdot - \beta)\|_2,
$$
and for $0 < \epsilon < 1/2$,
$$
  D_\epsilon = \epsilon^{2/3} [\log(1/\epsilon)]^{1/3}, \qquad M(\epsilon) = \sup\big\{ d(\omega(t)) : t \ge 0,\ d(\omega(0)) \le \epsilon \big\},
$$
where the supremum ranges over all smooth real mean-zero solutions of 2D Euler, with no uniform bound on higher norms and no bound on the observation time $t$.

**Theorem 1 (Main Result).**
$$
  \lim_{\epsilon \downarrow 0} \frac{M(\epsilon)}{\epsilon^{2/3}[\log(1/\epsilon)]^{1/3}} = 2^{1/3}.
$$
In particular, $\limsup_{\epsilon \downarrow 0} M(\epsilon)/D_\epsilon = 2^{1/3}$, resolving PC-90975 in the affirmative.

### Overview of the Proof

1. **Upper bound (§§2–3):** We give a self-contained derivation of the sharp conservation-law ceiling $\limsup_{\epsilon \downarrow 0} M(\epsilon)/D_\epsilon \le \limsup_{\epsilon \downarrow 0} S(\epsilon)/D_\epsilon = 2^{1/3}$ using the exact elliptic-integral density of $W_s = H + sV$, its saddle-splitting profile $B(z)$, and localized Casimir tests.
2. **Effective double-well potential (§4):** When the conserved vorticity distribution matches the static midpoint interpolation $Q = \frac{1}{2}(Q_0 + Q_{s_*})$ between $H$ and $W_{s_*}$, the minimum high-mode enstrophy defect at intermediate splitting $s = \theta s_*$ ($\theta \in [0, 1]$) forms an exact cubic double-well potential
   $$
     V_{\mathrm{prof}}(\theta) = \frac{1}{\pi^2}\int_{\mathbb{R}} \left[\frac{1}{2}B(y) - \theta B(y/\theta)\right]^2 dy = \frac{1}{3}(1 - 6\theta^2 + 6\theta^3),
   $$
   which drops from $1/3$ at $\theta = 0$ to $1/27$ at $\theta = 2/3$ and returns to $1/3$ at $\theta = 1$. Its derivative pairs directly with the limiting streamline average $g(z) = \log\left|\frac{z+2}{z-2}\right| = B(z) - zB'(z)$.
3. **Hilbert-space projection killing orthogonal odd-odd modes (§5):** On the inversion-symmetric subspace, the linearized high-mode operator $\mathcal{S} = A^{1/2} D_H A^{1/2}$ maps even-even modes into odd-odd modes with one-dimensional cokernel spanned solely by $A^{1/2} U = A^{-1/2} F_*$, where $F_* = \log|\cos\frac{x+y}{2}| - \log|\cos\frac{x-y}{2}|$ solves $D_H F_* = V$. By Hilbert-space density, for every $\delta > 0$ there is a fixed smooth even-even $\phi_\delta$ such that the modified splitting coordinate $\tilde s(t) = b(t) - \langle r(t), \phi_\delta\rangle = b(t) + O_\delta(\epsilon)$ satisfies
   $$
     \frac{d\tilde s}{dt} = -\frac{1}{\|U\|_A^2}\langle r(t), F_*\rangle + O(\delta\epsilon) + O_\delta(s_*\epsilon),
   $$
   completely absorbing all high modes orthogonal to $U$ into a negligible $O_\delta(\epsilon)$ total time derivative.
4. **Exact streamline-averaged moving test (§6):** Subtracting the exact streamline average $\overline{V}^{W_s}(W_s)$ removes the $O(\sqrt{s/L_s})$ solvability obstruction of $D_{W_s} F = V$. We construct the exact smooth solution $F_s^{\mathrm{exact}}$ of $D_{W_s} F_s^{\mathrm{exact}} = V - \overline{V}^{W_s}(W_s)$ explicitly via regular polar coordinates on the two cells and a $y$-integral on the channel, and cut it off along level sets of $W_s$ at scale $\eta = \theta_0 s_*/L_*^4$. Because $D_{W_s}\chi_\eta(W_s) \equiv 0$, the cutoff produces zero derivative error in transport, while the exact pairing $-\langle Ar(t), \chi_\eta(W_s)\overline{V}^{W_s}(W_s)\rangle$ evaluates—solely via Casimir conservation—to the exact Hamiltonian force $+\frac{1}{2}V_{\mathrm{eff}}'(s(t))$ up to $O(\delta\epsilon^2/s_*)$. Meanwhile, sharpened $L^2$ and $L^3$ bounds on $\partial_s F_{s,\eta}$ and $\nabla F_{s,\eta}$ (paired with $\|u_r\|_6 \le C\|r\|_2$) render both the time-derivative term and the nonlinear advection term $o(\epsilon^2/s_*)$.
5. **Two-phase dynamical crossing (§7):** Starting from a smooth inversion-symmetric trigonometric polynomial $\omega(0) = f_\epsilon - \delta_0 \epsilon r_*$ with $d(\omega(0)) \le \epsilon$ (combining the smoothed static midpoint rearrangement $f_\epsilon$ with a tiny $O(\delta_0 \epsilon)$ kick along $U$), Phase 1 uses the sharpened logarithmic test near $b = 0$ to cross $b = \theta_0 s_* = \delta_0^2 s_*$ with momentum $p \approx \delta_0$, and Phase 2 evolves the reduced 1-DOF Hamiltonian system $(\theta, p)$ with energy $E = p^2 + \lambda_0(1 - 6\theta^2 + 6\theta^3) \ge \lambda_0 + \frac{1}{2}\delta_0^2$ across the potential well to $\theta = 1$ in time $O((D_\epsilon/\epsilon)\log(1/\delta_0))$, achieving $d(\omega(T)) \ge (1 + o(1))(1 - 2c_U^2\delta_0^2)^{1/3} 2^{1/3} D_\epsilon$. Sending $\delta_0 \downarrow 0$ completes the proof.

---

## 2. Conservation Laws, Symmetries, and First-Shell Kinematics

Let $P$ denote the $L^2$-orthogonal projection onto the four-dimensional first Laplacian eigenspace $\operatorname{span}\{\cos x, \sin x, \cos y, \sin y\}$ (eigenvalue $1$), and decompose any real mean-zero $w \in L^2(\mathbb{T}^2)$ as $w = p + r$ with $p = Pw$ and $r = (I - P)w$. Define the Fourier multiplier $A = I - G$, which vanishes on $\operatorname{Ran}(P)$ and satisfies
$$
  \frac{1}{2} \le A < 1 \quad \text{on } (I - P)L^2_0(\mathbb{T}^2), \qquad \|r\|_A^2 := \langle r, Ar\rangle = \|r\|_2^2 - \langle r, Gr\rangle.
$$
For any smooth solution $\omega(t)$ of 2D Euler, both enstrophy $\|\omega(t)\|_2^2$ and kinetic energy $\frac{1}{2}\langle \omega(t), G\omega(t)\rangle$ are conserved, and $\omega(t)$ has the same value distribution under $\mu$ as $\omega(0)$ (so $\int \Phi(\omega(t))\,d\mu = \int \Phi(\omega(0))\,d\mu$ for every bounded continuous $\Phi$). Subtracting twice the energy from the enstrophy gives exact conservation of $\|r(t)\|_A^2$:
$$
  \|r(t)\|_A^2 = \|r(0)\|_A^2 = \langle \omega(0) - H_{\alpha,\beta}, A(\omega(0) - H_{\alpha,\beta})\rangle \le \|\omega(0) - H_{\alpha,\beta}\|_2^2
$$
for any translate $H_{\alpha,\beta}(x, y) = H(x-\alpha, y-\beta)$, since $A H_{\alpha,\beta} = 0$ and $A \le I$. Hence if $d(\omega(0)) \le \epsilon$, then for all $t \in \mathbb{R}$,
$$
  \|r(t)\|_A \le \epsilon, \qquad \|r(t)\|_2 \le \sqrt{2}\,\epsilon, \qquad \|p(t)\|_2 = 1 + O(\epsilon).
$$
Here $\|H\|_2 = \|V\|_2 = 1$ and $\langle H, V\rangle = 0$.

For any $C^1$ time-dependent test function $Z(t, x, y)$, write $D_p = \nabla^\perp p \cdot \nabla$ and $u_r = \nabla^\perp G r$, so $u = \nabla^\perp p + u_r$. Because $u \cdot \nabla G\omega = \nabla^\perp G\omega \cdot \nabla G\omega \equiv 0$ and $\omega = G\omega + Ar$, integrating by parts yields the exact identity
$$
  \frac{d}{dt}\langle \omega(t), Z(t)\rangle = \langle \omega(t), \partial_t Z(t)\rangle + \langle Ar(t), u(t) \cdot \nabla Z(t)\rangle. \tag{2.1}
$$
In particular, $\|u(t)\|_2 \le \|p(t)\|_2 + \|u_r(t)\|_2 = O(1)$, so every first-shell coefficient of $p(t)$ satisfies $|\frac{d}{dt}\langle \omega, Z\rangle| \le C\epsilon$ for fixed $Z \in \operatorname{Ran}(P)$.

We also record an elementary $L^6$ bound on $u_r = \nabla^\perp G r$: in Fourier coefficients, $|\widehat{u_r}(k)| = |k|^{-1}|\widehat r(k)|$ for $|k|^2 \ge 2$. By Hausdorff–Young ($\ell^{6/5} \to L^6$) and Hölder's inequality with exponents $(5/2, 5/3)$,
$$
  \|u_r\|_6 \le \|\widehat{u_r}\|_{\ell^{6/5}} \le \left(\sum_{k \in \mathbb{Z}^2 \setminus \{0\}} |k|^{-3}\right)^{1/3} \|r\|_2 \le C_6 \|r\|_2 \le \sqrt{2}\,C_6\,\epsilon, \tag{2.2}
$$
since $\sum_{k \ne 0} |k|^{-3} < \infty$ in two dimensions.

Finally, 2D Euler preserves simultaneous inversion symmetry $\omega(-x, -y) = \omega(x, y)$ (a $180^\circ$ rotation). Any real inversion-symmetric vorticity decomposes orthogonally as $L^2_{\mathrm{inv}} = L^2_{\mathrm{EE}} \oplus L^2_{\mathrm{OO}}$, where $L^2_{\mathrm{EE}}$ consists of functions even in $x$ and even in $y$, and $L^2_{\mathrm{OO}}$ consists of functions odd in $x$ and odd in $y$. Because $\sin x$ and $\sin y$ are odd under inversion, an inversion-symmetric solution has
$$
  P\omega(t) = a(t) H + b(t) V = (a(t)+b(t))\cos x + (a(t)-b(t))\cos y
$$
for all $t \in \mathbb{R}$. Whenever $a + b > 0$ and $a - b > 0$, minimizing $\|w - H(\cdot-\alpha, \cdot-\beta)\|_2^2 = \|r\|_2^2 + \frac{1}{2}((a+b)^2 + 1 - 2(a+b)\cos\alpha) + \frac{1}{2}((a-b)^2 + 1 - 2(a-b)\cos\beta)$ over $(\alpha, \beta)$ gives $\alpha = \beta = 0$ and
$$
  d(w)^2 = (a - 1)^2 + b^2 + \|r\|_2^2 \ge b^2. \tag{2.3}
$$

---

## 3. Value Laws for $W_s = H + sV$ and Proof of the Upper Bound

For $0 < s < 1/8$, write $W_s = H + sV = (1+s)\cos x + (1-s)\cos y$, $L_s = \log(1/s)$, and let $F_s$, $\rho_s$, and $Q_s$ denote its cumulative distribution function, probability density, and quantile function under $\mu$ (with index $0$ for $H$).

### Lemma 3.1 (Density, CDF Gap, and Quantile Asymptotics)
Define
$$
  B(z) = \frac{1}{2}\Big[(z+2)\log|z+2| + (z-2)\log|z-2|\Big] - z\log|z| \qquad (0\log 0 := 0).
$$
Then:
1. For $|t| < 2$ with $q = |t|/2$,
   $$
     \pi^2 \rho_s(t) = \frac{1}{\sqrt{1 - \min(s^2, q^2)}}\, J\!\left(\frac{|q^2 - s^2|}{1 - \min(s^2, q^2)}\right), \qquad J(m) = \int_0^{\pi/2} (\sin^2 z + m\cos^2 z)^{-1/2}\,dz, \tag{3.1}
   $$
   where $J(m) = \frac{1}{2}\log(1/m) + C_0 + o(1)$ as $m \downarrow 0$ and $|J'(m)| \le C/m$ for $0 < m \le 1$.
2. Uniformly on compact subsets of $\mathbb{R}$,
   $$
     \frac{\pi^2}{s}\big[F_0(sz) - F_s(sz)\big] \longrightarrow B(z) \qquad (s \downarrow 0), \tag{3.2}
   $$
   and globally on $[-2, 2]$, $|F_0(t) - F_s(t)| \le C\min(s, s^2/|t|)$.
3. Setting $\Delta_s(t) = Q_s(F_0(t)) - t$, one has $|\Delta_s(t)| \le C\frac{\min(s, s^2/|t|)}{\log(4/(s+|t|))}$ for $|t| < 2$, $(L_s/s)\Delta_s(sz) \to B(z)$ for every $z \notin \{0, \pm 2\}$, and
   $$
     d_s^2 := \int_{-2}^2 \Delta_s(t)^2 \rho_0(t)\,dt = \big(1 + o(1)\big)\frac{s^3}{L_s}\cdot\frac{1}{\pi^2}\int_{\mathbb{R}} B(z)^2\,dz = \big(1 + o(1)\big)\frac{4}{3}\frac{s^3}{L_s}. \tag{3.3}
   $$

*Proof.* Under the measure-preserving torus endomorphism $x = u + v$, $y = u - v$, one has $W_s = 2(\cos u \cos v - s\sin u \sin v)$. Conditional on $u$, the distribution in $v$ is arcsine with amplitude $2\sqrt{\cos^2 u + s^2 \sin^2 u}$. Setting $r = |\cos u|$ yields
$$
  \pi^2 \rho_s(t) = \int_{\{0 < r < 1:\ s^2 + (1-s^2)r^2 > q^2\}} \frac{dr}{\sqrt{1 - r^2}\sqrt{s^2 - q^2 + (1-s^2)r^2}},
$$
which transforms to (3.1) via $r = \sin z$ for $q < s$ and $r^2 = m + (1-m)\sin^2 z$ for $q > s$. Comparing the integrand of $J(m)$ with $(z^2 + m)^{-1/2}$ on $[0, 1]$ gives $J(m) = \frac{1}{2}\log(1/m) + C_0 + o(1)$ and $|J'(m)| \le C/m$.

At $t = sz$, (3.1) implies $\pi^2(\rho_0(sz) - \rho_s(sz)) \to B'(z) = \frac{1}{2}\log|z^2 - 4| - \log|z|$ in $L^1_{\mathrm{loc}}(\mathbb{R})$, and both $\rho_0(sz)/L_s$ and $\rho_s(sz)/L_s$ converge to $1/\pi^2$ in $L^1_{\mathrm{loc}}(\mathbb{R})$. Integrating from $0$ (using $F_0(0) = F_s(0) = 1/2$ by odd symmetry) proves (3.2). For $4s \le t < 2$, the two arguments of $J$ in $\rho_0(t)$ and $\rho_s(t)$ are comparable to $t^2$ and differ by $O(s^2)$, while the prefactors differ by $O(s^2)$, so $|\rho_0(t) - \rho_s(t)| \le C s^2/t^2$; integrating from $t$ to $2$ gives $|F_0(t) - F_s(t)| \le C s^2/t$, which with (3.2) and symmetry gives the global CDF bound.

Since $|W_s - H| = s|V| \le 2s$, monotonicity of rearrangements gives $|\Delta_s(t)| \le 2s$. Between $t$ and $t + \Delta_s(t)$, (3.1) bounds $\rho_s$ below by $c\log(4/(s + |t|))$, so the mean value theorem yields the bound on $|\Delta_s(t)|$ and the pointwise limit $(L_s/s)\Delta_s(sz) \to B(z)$ for $z \ne 0, \pm 2$. Rescaling $t = sz$ on $|t| \le \sqrt{s}$ gives dominated convergence to $\frac{1}{\pi^2}\int_{\mathbb{R}} B^2\,dz$, while the tail $|t| > \sqrt{s}$ contributes $O(s^{7/2}) = o(s^3/L_s)$.

Finally, in distributions $B''(z) = \frac{1}{2}\operatorname{pv}\frac{1}{z+2} + \frac{1}{2}\operatorname{pv}\frac{1}{z-2} - \operatorname{pv}\frac{1}{z}$. With $\widehat f(k) = \int_{\mathbb{R}} e^{-ikz} f(z)\,dz$, the Dirichlet integral gives $\mathcal{F}[\operatorname{pv}(1/z)](k) = -i\pi\operatorname{sgn}(k)$, hence
$$
  -k^2 \widehat B(k) = (\cos(2k) - 1)(-i\pi\operatorname{sgn}(k)) = 2\pi i \operatorname{sgn}(k)\sin^2 k \implies \widehat B(k) = -\frac{2\pi i\operatorname{sgn}(k)}{k^2}\sin^2 k \quad (k \ne 0). \tag{3.4}
$$
Since $B \in L^2(\mathbb{R})$ (continuous with $O(|z|^{-1})$ tails), Plancherel gives
$$
  \frac{1}{\pi^2}\int_{\mathbb{R}} B(z)^2\,dz = \frac{1}{2\pi^3}\int_{\mathbb{R}} \frac{4\pi^2 \sin^4 k}{k^4}\,dk = \frac{4}{\pi}\int_0^\infty \left(\frac{\sin k}{k}\right)^4 dk = \frac{4}{3},
$$
evaluating the last integral via Plancherel on the tent function $\Lambda_2 = \mathbf{1}_{[-1,1]} * \mathbf{1}_{[-1,1]}$. $\square$

### Proposition 3.2 (Sharp Conservation-Law Upper Bound)
$$
  \limsup_{\epsilon \downarrow 0} \frac{M(\epsilon)}{D_\epsilon} \le 2^{1/3}.
$$

*Proof.* Let $f = \omega(0)$ and $g = \omega(T)$ for a smooth Euler solution with $d(f) \le \epsilon$. Translate $f$ so $\|f - H\|_2 \le \epsilon$. Translate $g$ and, if needed, interchange $x \leftrightarrow y$ (preserving $d(g)$) so $Pg = aH + bV$ with $a \ge b \ge 0$ and $\|r_g\|_A \le \epsilon$, $\|r_g\|_2 \le \sqrt{2}\epsilon$, $a^2 + b^2 = 1 + O(\epsilon)$. Along any sequence $\epsilon_j \downarrow 0$, passing to a subsequence gives $Pg_j \to a_\infty H + b_\infty V$ and $g_j \to a_\infty H + b_\infty V$ in $L^2$ (hence in distribution), while $f_j \to H$ in $L^2$. Equimeasurability of $f_j$ and $g_j$ forces $a_\infty H + b_\infty V$ to have the law of $H$; comparing essential suprema gives $2 a_\infty = 2$, so $a_\infty = 1$ and $b_\infty = 0$. Thus $b = o(1)$ and $|a - 1| = O(\epsilon + b^2)$.

It suffices to bound sequences with $b \ge c D_\epsilon$ for some fixed $c > 0$. Put $s = b/a$, so $Pg = a W_s$, $s \sim b$, $d(g) = \sqrt{(a-1)^2 + b^2 + \|r_g\|_2^2} \sim s$, and $|a - 1| L_s = o(1)$. Fix any nonzero $\xi \in C_c^\infty(\mathbb{R})$ and let $\Phi_s(t) = \int_0^t \xi(u/s)\,du$. Integrating by parts with (3.2) and noting that replacing $W_s$ by $a W_s$ changes $\Phi_s$ by $O(|a-1|s)$ on a set of area $O(s L_s)$,
$$
  \int [\Phi_s(a W_s) - \Phi_s(H)]\,d\mu = \int_{\mathbb{R}} \xi(t/s)[F_0(t) - F_s(t)]\,dt + O_\xi(|a-1| s^2 L_s) = \frac{s^2}{\pi^2}\int_{\mathbb{R}} B(z)\xi(z)\,dz + o(s^2).
$$
On the other hand, since $\int \Phi_s(f)\,d\mu = \int \Phi_s(g)\,d\mu$ and $\|\Phi_s''\|_\infty = \|\xi'\|_\infty/s$, Taylor's theorem gives
$$
  \int [\Phi_s(a W_s) - \Phi_s(H)]\,d\mu = \langle f - H, \xi(H/s)\rangle - \langle r_g, \xi(a W_s/s)\rangle + O_\xi(\epsilon^2/s).
$$
Because $s \gtrsim D_\epsilon$, $\epsilon^2/s = o(s^2)$. By Lemma 3.1, both $v_0 = \xi(H/s)$ and $v_1 = \xi(a W_s/s)$ satisfy $\|v_i\|_2 = (1 + o(1))\pi^{-1}\sqrt{s L_s}\,\|\xi\|_{L^2(\mathbb{R})}$. Moreover, $v_1/\|v_1\|_2 \rightharpoonup 0$ weakly in $L^2(\mathbb{T}^2)$ because its support has measure $O_\xi(s L_s) \to 0$. Since $A^{-1/2}(I - P) - I$ is compact on $L^2(\mathbb{T}^2)$ (as $G$ is compact and $P$ has finite rank), $\|A^{-1/2}(I-P)v_1\|_2 = (1 + o(1))\|v_1\|_2$. Pairing with $\|f - H\|_2 \le \epsilon$ and $\|r_g\|_A \le \epsilon$ yields
$$
  \frac{s^2}{\pi^2}\left|\int_{\mathbb{R}} B(z)\xi(z)\,dz\right| \le (2 + o(1))\epsilon \frac{\sqrt{s L_s}}{\pi}\|\xi\|_{L^2(\mathbb{R})} + o(s^2).
$$
Approximating $B$ in $L^2(\mathbb{R})$ by $\xi \in C_c^\infty(\mathbb{R})$ gives $\limsup s^{3/2}/(\epsilon\sqrt{L_s}) \le 2\pi / \|B\|_{L^2(\mathbb{R})} = \sqrt{3}$. Since $s \gtrsim D_\epsilon$ implies $L_s \le (\frac{2}{3} + o(1))\log(1/\epsilon)$, we obtain $s^3 \le (2 + o(1))\epsilon^2\log(1/\epsilon)$, i.e., $\limsup d(g)/D_\epsilon \le 2^{1/3}$. $\square$

---

## 4. The Effective Double-Well Potential

For $\theta \in (0, 1]$, define the profile mismatch functional
$$
  V_{\mathrm{prof}}(\theta) := \frac{1}{\pi^2}\int_{\mathbb{R}} \left[\frac{1}{2}B(y) - \theta B(y/\theta)\right]^2 dy, \qquad V_{\mathrm{prof}}(0) := \frac{1}{4\pi^2}\int_{\mathbb{R}} B(y)^2\,dy = \frac{1}{3},
$$
and the limiting streamline-average profile
$$
  g(z) := B(z) - z B'(z) = \log\left|\frac{z+2}{z-2}\right| \in L^2(\mathbb{R}).
$$

### Lemma 4.1 (Exact Double-Well Formula and Derivative Identity)
For every $\theta \in [0, 1]$,
$$
  V_{\mathrm{prof}}(\theta) = \frac{1}{3}\big(1 - 6\theta^2 + 6\theta^3\big), \tag{4.1}
$$
and for every $\theta \in (0, 1]$,
$$
  V_{\mathrm{prof}}'(\theta) = 2\theta(3\theta - 2) = -\frac{2}{\pi^2}\int_{\mathbb{R}} \left[\frac{1}{2}B(y) - \theta B(y/\theta)\right] g(y/\theta)\,dy. \tag{4.2}
$$

*Proof.* By (3.4), the Fourier transform of $\theta B(\cdot/\theta)$ is
$$
  \mathcal{F}[\theta B(\cdot/\theta)](k) = \theta^2 \widehat B(\theta k) = -\frac{2\pi i\operatorname{sgn}(k)}{k^2}\sin^2(\theta k).
$$
Hence Plancherel gives
$$
  V_{\mathrm{prof}}(\theta) = \frac{4}{\pi}\int_0^\infty \frac{\big(\frac{1}{2}\sin^2 k - \sin^2(\theta k)\big)^2}{k^4}\,dk.
$$
Let $\Lambda_a(x) = \max(a - |x|, 0)$ be the tent function of half-width $a > 0$, whose Fourier transform is $\widehat{\Lambda_a}(k) = 4\sin^2(ak/2)/k^2$. Applying Plancherel to $\frac{1}{2}\Lambda_2 - \Lambda_{2\theta}$ and rescaling $x = 2u$ yields
$$
  V_{\mathrm{prof}}(\theta) = \frac{1}{4}\int_{-\infty}^\infty \left(\frac{1}{2}\Lambda_2(x) - \Lambda_{2\theta}(x)\right)^2 dx = 2\int_{-\infty}^\infty \left(\frac{1}{2}\Lambda_1(u) - \Lambda_\theta(u)\right)^2 du.
$$
For $0 \le \theta \le 1$, direct integration gives $\|\Lambda_1\|_2^2 = \frac{2}{3}$, $\|\Lambda_\theta\|_2^2 = \frac{2}{3}\theta^3$, and $\langle \Lambda_1, \Lambda_\theta\rangle = 2\int_0^\theta (1 - u)(\theta - u)\,du = \theta^2 - \frac{1}{3}\theta^3$, whence
$$
  V_{\mathrm{prof}}(\theta) = 2\left(\frac{1}{6} - \theta^2 + \frac{1}{3}\theta^3 + \frac{2}{3}\theta^3\right) = \frac{1}{3}(1 - 6\theta^2 + 6\theta^3),
$$
proving (4.1).

For (4.2), since $g'(z) = \operatorname{pv}\frac{1}{z+2} - \operatorname{pv}\frac{1}{z-2}$ in $\mathcal{S}'(\mathbb{R})$, we have
$$
  ik \widehat g(k) = (e^{2ik} - e^{-2ik})(-i\pi\operatorname{sgn}(k)) = 2\pi\operatorname{sgn}(k)\sin(2k) \implies \widehat g(k) = -\frac{2\pi i\operatorname{sgn}(k)}{k}\sin(2k),
$$
and therefore $\mathcal{F}[g(\cdot/\theta)](k) = \theta\widehat g(\theta k) = -\frac{2\pi i\operatorname{sgn}(k)}{k}\sin(2\theta k) = \frac{\partial}{\partial\theta}\big[\mathcal{F}[\theta B(\cdot/\theta)](k)\big]$. Because $|\sin(2\theta k)/k| \le \min(2, |k|^{-1}) \in L^2(\mathbb{R})$ uniformly for $\theta \in (0, 1]$, differentiating the Plancherel integral for $V_{\mathrm{prof}}(\theta)$ under the integral sign is justified by dominated convergence and produces
$$
  V_{\mathrm{prof}}'(\theta) = -\frac{1}{\pi^3}\int_{\mathbb{R}} \left(\frac{1}{2}\widehat B(k) - \theta^2 \widehat B(\theta k)\right) \overline{\theta\widehat g(\theta k)}\,dk = -\frac{2}{\pi^2}\int_{\mathbb{R}} \left[\frac{1}{2}B(y) - \theta B(y/\theta)\right] g(y/\theta)\,dy. \quad \square
$$

---

## 5. Hilbert-Space Projection and Elimination of Orthogonal Modes

In the half-angle coordinates $u = (x+y)/2$, $v = (x-y)/2$, write $R = \cos u$, $S = \cos v$, $p_u = \sin u$, $q_v = \sin v$, so $H = 2RS$, $V = -2p_u q_v$, and $D_H V = 2\sin x \sin y$. Define the logarithmic singular test
$$
  F_*(x, y) := \log|\cos u| - \log|\cos v| = \sum_{n=1}^\infty \frac{(-1)^{n+1}}{n}\big[\cos(n(x+y)) - \cos(n(x-y))\big] = \sum_{n=1}^\infty \frac{2(-1)^n}{n}\sin(nx)\sin(ny).
$$
Clearly $F_* \in (I - P)L^2_{\mathrm{OO}}(\mathbb{T}^2)$ with $\|F_*\|_2^2 = \pi^2/6$, and $D_H F_* = V$ distributionally (regularizing the logarithms gives bounded derivatives converging a.e. to $V$), so $\langle F_*, D_H V\rangle = -\langle D_H F_*, V\rangle = -\|V\|_2^2 = -1$. Define $U := A^{-1} F_* \in (I - P)L^2_{\mathrm{OO}}(\mathbb{T}^2)$. Since $\sin(nx)\sin(ny)$ has Laplacian eigenvalue $2n^2$ and squared $L^2$ norm $1/4$,
$$
  \|U\|_A^2 = \langle F_*, A^{-1} F_*\rangle = \sum_{n=1}^\infty \frac{1}{n^2(1 - \frac{1}{2n^2})} = \sum_{n=1}^\infty \frac{2}{2n^2 - 1} = 1 - \frac{\pi}{\sqrt{2}}\cot\!\left(\frac{\pi}{\sqrt{2}}\right) \approx 2.691012,
$$
and $c_U := \|U\|_2 / \|U\|_A \in (1, \sqrt{2})$ (numerically $c_U \approx 1.327557$).

### Lemma 5.1 (Hilbert-Space Density Modulo $A^{1/2}U$)
Let $M := \{ A^{1/2} D_H \phi : \phi \in (I - P)C^\infty_{\mathrm{EE}}(\mathbb{T}^2) \} \subset (I - P)L^2_{\mathrm{OO}}(\mathbb{T}^2)$. Then
$$
  M^\perp \cap (I - P)L^2_{\mathrm{OO}}(\mathbb{T}^2) = \operatorname{span}\{A^{1/2} U\}.
$$
Consequently, for every $\delta > 0$, there exists a fixed smooth function $\phi_\delta \in (I - P)C^\infty_{\mathrm{EE}}(\mathbb{T}^2)$ such that
$$
  \left\| A^{1/2} D_H V + \frac{1}{\|U\|_A^2} A^{-1/2} F_* - A^{1/2} D_H \phi_\delta \right\|_2 < \delta. \tag{5.1}
$$

*Proof.* First note that $D_H$ maps $L^2_{\mathrm{EE}}$ to $L^2_{\mathrm{OO}}$ (and vice versa), so $M \subset (I - P)L^2_{\mathrm{OO}}$. Let $h \in (I - P)L^2_{\mathrm{OO}}$ satisfy $h \perp M$, and set $w := A^{1/2} h \in (I - P)L^2_{\mathrm{OO}}$. Then $\langle w, D_H \phi\rangle = 0$ for every $\phi \in (I - P)C^\infty_{\mathrm{EE}}$. Any $\psi \in C^\infty_{\mathrm{EE}}(\mathbb{T}^2)$ decomposes orthogonally as $\psi = c_0 + c_1 H + c_2 V + \psi_\perp$ with $\psi_\perp \in (I-P)C^\infty_{\mathrm{EE}}$ and $c_2 = \langle V, \psi\rangle$. Since $D_H(c_0 + c_1 H) = 0$, we obtain
$$
  \langle w, D_H \psi\rangle = c_2 \langle w, D_H V\rangle \qquad \forall \psi \in C^\infty_{\mathrm{EE}}(\mathbb{T}^2).
$$
Set $\lambda := -\langle w, D_H V\rangle$ and $\tilde w := w - \lambda F_* \in (I - P)L^2_{\mathrm{OO}}$. Because $D_H F_* = V$ distributionally, $\langle F_*, D_H \psi\rangle = -\langle V, \psi\rangle = -c_2$, so $\langle \tilde w, D_H \psi\rangle = 0$ for all $\psi \in C^\infty_{\mathrm{EE}}$. If $\psi \in C^\infty(\mathbb{T}^2)$ belongs to any of the other three parity sectors $(O,O)$, $(E,O)$, $(O,E)$, then $D_H \psi$ belongs to $(E,E)$, $(O,E)$, $(E,O)$ respectively, which are all orthogonal to $\tilde w \in L^2_{\mathrm{OO}}$. Hence $\langle \tilde w, D_H \psi\rangle = 0$ for all $\psi \in C^\infty(\mathbb{T}^2)$, i.e., $D_H \tilde w = 0$ distributionally on $\mathbb{T}^2$.

On the open full-measure set $\Omega = \mathbb{T}^2 \setminus \{H \in \{0, \pm 2\}\}$, $\nabla H \ne 0$, and every level set $\{H = c\}$ ($0 < |c| < 2$) is a single connected smooth closed curve invariant under $(x, y) \mapsto (-x, y)$. In smooth flowbox coordinates $(c, \tau)$ on each punctured cell $\{0 < H < 2\}$ and $\{-2 < H < 0\}$, $D_H \tilde w = 0$ distributionally implies $\partial_\tau \tilde w = 0$ distributionally, so $\tilde w$ is a function of $H$ alone a.e. In particular $\tilde w(-x, y) = \tilde w(x, y)$ a.e., whereas $\tilde w \in L^2_{\mathrm{OO}}$ satisfies $\tilde w(-x, y) = -\tilde w(x, y)$ a.e. Thus $\tilde w = 0$ a.e., so $w = \lambda F_*$ and $h = \lambda A^{-1/2} F_* = \lambda A^{1/2} U$. Conversely, for any $\phi \in (I - P)C^\infty_{\mathrm{EE}}$, $\langle A^{1/2} U, A^{1/2} D_H \phi\rangle = \langle F_*, D_H \phi\rangle = -\langle V, \phi\rangle = 0$, so $A^{1/2} U \in M^\perp$.

Finally, let $v_\perp := A^{1/2} D_H V + \|U\|_A^{-2} A^{-1/2} F_* \in (I - P)L^2_{\mathrm{OO}}$. Since $\langle A^{1/2} D_H V, A^{1/2} U\rangle = \langle D_H V, F_*\rangle = -1$, we have $\langle v_\perp, A^{1/2} U\rangle = -1 + 1 = 0$, so $v_\perp \in (M^\perp)^\perp = \overline{M}$ inside $(I - P)L^2_{\mathrm{OO}}$, proving (5.1). $\square$

### Corollary 5.2 (Modified Coordinate Equation)
Let $\omega(t)$ be any smooth inversion-symmetric Euler solution with $\|r(t)\|_A \le \epsilon$ and $|a(t) - 1| + |b(t)| \le 2 s_*$ on a time interval $I$. For any fixed $\delta > 0$, let $\phi_\delta \in (I-P)C^\infty_{\mathrm{EE}}$ satisfy (5.1) and define $\tilde s(t) := b(t) - \langle r(t), \phi_\delta\rangle$. Then on $I$,
$$
  |\tilde s(t) - b(t)| \le \sqrt{2}\,\|\phi_\delta\|_2\,\epsilon, \qquad \frac{d\tilde s}{dt} = -\frac{1}{\|U\|_A^2}\langle r(t), F_*\rangle + O(\delta\epsilon) + O_\delta\big((s_* + \epsilon)\epsilon\big). \tag{5.2}
$$

*Proof.* By (2.1) applied to $V$ and $\phi_\delta$ (recalling $P\phi_\delta = 0$ and $D_V V = 0$),
$$
  \frac{d\tilde s}{dt} = a(t)\langle Ar, D_H V - D_H\phi_\delta\rangle - b(t)\langle Ar, D_V\phi_\delta\rangle + \langle Ar, u_r \cdot \nabla(V - \phi_\delta)\rangle.
$$
By (5.1), $\langle Ar, D_H V - D_H\phi_\delta\rangle = \langle A^{1/2}r, -\|U\|_A^{-2} A^{-1/2} F_* + e_\delta\rangle = -\|U\|_A^{-2}\langle r, F_*\rangle + O(\delta\epsilon)$ with $\|e_\delta\|_2 < \delta$. Since $|a(t) - 1| \le 2s_*$, $|b(t)| \le 2s_*$, $\|Ar\|_2 \le \epsilon$, and $\|u_r\|_2 \le \sqrt{2}\epsilon$, the remaining terms are $O_\delta((s_* + \epsilon)\epsilon)$. $\square$

---

## 6. Exact Streamline-Averaged Moving Test $F_{s,\eta}$

For $0 < s < 1/8$ and every regular value $c \in (-2, 2) \setminus \{\pm 2s\}$ of $W_s = (1+s)\cos x + (1-s)\cos y$, let $\overline{V}^{W_s}(c)$ denote the streamline average of $V = \cos x - \cos y$ on $\{W_s = c\}$ with respect to the invariant measure $d\tau = d\ell / |\nabla W_s|$:
$$
  \overline{V}^{W_s}(c) := \frac{\int_{\{W_s = c\}} V\,\frac{d\ell}{|\nabla W_s|}}{\int_{\{W_s = c\}} \frac{d\ell}{|\nabla W_s|}}.
$$
Note that for $-2s < c < 2s$, $\{W_s = c\}$ consists of two disjoint vertical loops (in $x \in (0, \pi)$ and $x \in (-\pi, 0)$) that are reflections of each other under $x \mapsto -x$, so $V$ has the exact same average $\overline{V}^{W_s}(c)$ on each component.

### Lemma 6.1 (Hellmann–Feynman Identity and $L^2$ Asymptotics of $\overline{V}^{W_s}$)
1. For all $c \in (-2, 2) \setminus \{\pm 2s\}$,
   $$
     \overline{V}^{W_s}(c) = -\frac{\partial_s F_s(c)}{\rho_s(c)}, \qquad \overline{V}^{W_s}(-c) = -\overline{V}^{W_s}(c), \qquad |\overline{V}^{W_s}(c)| \le 2. \tag{6.1}
   $$
2. For every fixed $\delta > 0$, choose $\xi_\delta \in C_c^\infty(\mathbb{R} \setminus \{-2, 2\})$ with $\|g - \xi_\delta\|_{L^2(\mathbb{R})} < \delta$. Then for any cutoff $\chi_\eta$ satisfying $0 \le \chi_\eta \le 1$ and $\chi_\eta(w) = 1$ on $\{|w \pm 2s| \ge 2\eta\}$ with $\eta \le s / L_s^2$,
   $$
     \limsup_{s \downarrow 0} \frac{L_s}{s}\left\| \chi_\eta(W_s)\overline{V}^{W_s}(W_s) - \frac{1}{L_s}\xi_\delta(W_s/s) \right\|_{L^2(\mathbb{T}^2)}^2 \le \frac{\delta^2}{\pi^2}. \tag{6.2}
   $$

*Proof.* Define $I(s, c) := \int_{\mathbb{T}^2} (c - W_s)_+\,d\mu = \int_{-2}^c F_s(t)\,dt$. Differentiating in $s$ gives $\partial_s I(s, c) = -\int_{\{W_s < c\}} V\,d\mu$, and differentiating in $c$ via the coarea formula yields $\int_{\{W_s = c\}} V\,\frac{d\ell}{|\nabla W_s|} = \partial_c \int_{\{W_s < c\}} V\,d\mu = -\partial_s F_s(c)$. Dividing by $\rho_s(c) = \int_{\{W_s = c\}} \frac{d\ell}{|\nabla W_s|}$ proves (6.1); oddness follows from $W_s(\pi-x, \pi-y) = -W_s(x, y)$ and $V(\pi-x, \pi-y) = -V(x, y)$, and $|\overline{V}^{W_s}| \le \|V\|_\infty = 2$.

To prove (6.2), write $N_s(c) := -\pi^2 \partial_s F_s(c) = \pi^2 \rho_s(c) \overline{V}^{W_s}(c)$. By symmetry it suffices to work on $c \in (0, 2)$. In the quadrant $(0, \pi)^2$, along $W_s(x, y) = c$ we have $(1+s)\cos x = c - (1-s)\cos y$, so $V = (c - 2\cos y)/(1+s)$ and $d\ell/|\nabla W_s| = dy / ((1+s)\sin x) = dy / R(y; c, s)$, where
$$
  R(y; c, s) := \sqrt{\big((2s + c) + 2(1-s)\sin^2(y/2)\big)\big((2s - c) + 2(1-s)\cos^2(y/2)\big)}. \tag{6.3}
$$
Summing the four congruent quadrants (each carrying area weight $1/(4\pi^2)$) gives
$$
  \pi^2 \rho_s(c) = \int_0^{y_{\mathrm{top}}} \frac{dy}{R(y; c, s)}, \qquad N_s(c) = \int_0^{y_{\mathrm{top}}} \frac{(c - 2\cos y)/(1+s)}{R(y; c, s)}\,dy, \tag{6.4}
$$
where $y_{\mathrm{top}} = \pi$ for $0 < c < 2s$ and $y_{\mathrm{top}} = \arccos((c - 1 - s)/(1-s)) \in (0, \pi)$ for $2s < c < 2$.

We establish three controls on $N_s(c)$:
- *Compact limit away from $c = 2s$:* For $c = sz$ with $z \in [0, R]$ and $|z - 2| \ge r > 0$, splitting (6.4) at $y = \pi/2$ and comparing near $y = 0$ (where $c - 2\cos y = -2 + O(y^2 + s)$) and near $y = y_{\mathrm{top}}$ (where $c - 2\cos y = +2 + O((\pi - y)^2 + s)$) shows that the $O(1)$ interior contributions cancel identically by $y \leftrightarrow \pi - y$ symmetry at $s = 0$, leaving
  $$
    N_s(sz) = \log\left|\frac{z + 2}{z - 2}\right| + o_{r,R}(1) = g(z) + o_{r,R}(1), \qquad \pi^2 \rho_s(sz) = L_s + O_{r,R}(1),
  $$
  uniformly on $\{z \in [0, R] : |z - 2| \ge r\}$. Thus $L_s \overline{V}^{W_s}(sz) \to g(z)$ uniformly on this compact set.
- *Separatrix neighborhood $|c - 2s| \le r s$ ($r \in (0, 1/2)$):* Writing $\Delta = |c - 2s| \le r s$, (6.4) gives $|N_s(2s \pm \Delta)| \le C(1 + \log(s/\Delta))$, while (3.1) gives $\pi^2 \rho_s(2s \pm \Delta) \ge c L_s$. Therefore
  $$
    \int_{|c - 2s| \le r s} \big|\overline{V}^{W_s}(c)\big|^2 \rho_s(c)\,dc = \frac{1}{\pi^2}\int_{|c - 2s| \le r s} \frac{N_s(c)^2}{\pi^2\rho_s(c)}\,dc \le \frac{C}{L_s}\int_0^{r s} \big(1 + \log(s/\Delta)\big)^2 d\Delta = \frac{C s}{L_s}\int_0^r (1 + \log(1/u))^2 du.
  $$
- *Large-$c$ tail $R s \le c < 2$ ($R \ge 4$):* For $4s \le t < 2$, differentiating (3.1) (where $q = t/2 > s$ and $m = (t^2/4 - s^2)/(1 - s^2) \asymp t^2$) using $|J(m)| \le C\log(4/t)$ and $|J'(m)| \le C/m$ yields $|\pi^2 \partial_s \rho_s(t)| \le C s / t^2$. Integrating from $c$ to $2$ gives $|N_s(c)| = |\int_c^2 \pi^2 \partial_s \rho_s(t)\,dt| \le C s / c$. Splitting at $\sqrt{s}$ and using $\pi^2\rho_s(c) \ge c_1 L_s$ on $[R s, \sqrt{s}]$ and $\pi^2\rho_s(c) \ge c_1$ on $[\sqrt{s}, 2]$ yields
  $$
    \int_{R s}^2 \big|\overline{V}^{W_s}(c)\big|^2 \rho_s(c)\,dc \le \frac{C s^2}{L_s}\int_{R s}^{\sqrt{s}} \frac{dc}{c^2} + C s^2 \int_{\sqrt{s}}^2 \frac{dc}{c^2} \le \frac{C}{R}\frac{s}{L_s} + C s^{3/2}.
  $$

Finally, since $0 \le 1 - \chi_\eta(c) \le \mathbf{1}_{\{|c \pm 2s| \le 2\eta\}}$ and $\eta \le s / L_s^2$, the separatrix bound with $r = 2\eta/s \to 0$ shows $\|(1 - \chi_\eta(W_s))\overline{V}^{W_s}(W_s)\|_2^2 = o(s/L_s)$. Combining the uniform convergence on $\{|z| \le R,\ |z \pm 2| \ge r\}$ with the two tail bounds and letting $r \downarrow 0$, $R \uparrow \infty$ gives
$$
  \lim_{s \downarrow 0} \frac{L_s}{s}\left\| \chi_\eta(W_s)\overline{V}^{W_s}(W_s) - \frac{1}{L_s}\xi_\delta(W_s/s) \right\|_2^2 = \frac{1}{\pi^2}\int_{\mathbb{R}} |g(z) - \xi_\delta(z)|^2 dz < \frac{\delta^2}{\pi^2}. \quad \square
$$

### Proposition 6.2 (Construction and Bounds for $F_{s,\eta}$)
Let $\chi_0 \in C^\infty(\mathbb{R})$ be even with $0 \le \chi_0 \le 1$, $\chi_0(u) = 0$ for $|u| \le 1$, and $\chi_0(u) = 1$ for $|u| \ge 2$. For $0 < \theta_0 \le 1$, $0 < s_* \ll 1$, $L_* = \log(1/s_*)$, set the time-independent regularization scale $\eta := \theta_0 s_* / L_*^4$, and for $s \in [\frac{1}{4}\theta_0 s_*, 2 s_*]$ define
$$
  \chi_\eta(w; s) := \chi_0\!\left(\frac{w - 2s}{\eta}\right)\chi_0\!\left(\frac{w + 2s}{\eta}\right), \qquad F_{s,\eta}(x, y) := \chi_\eta(W_s(x, y); s)\, F_s^{\mathrm{exact}}(x, y),
$$
where $F_s^{\mathrm{exact}}$ is the unique odd-odd solution of $D_{W_s} F_s^{\mathrm{exact}} = V - \overline{V}^{W_s}(W_s)$ on $\mathbb{T}^2 \setminus \{W_s = \pm 2s\}$ constructed below. Then $F_{s,\eta} \in C^\infty(\mathbb{T}^2 \times [\frac{1}{4}\theta_0 s_*, 2s_*])$ is odd-odd (hence $P F_{s,\eta} = 0$), and satisfies uniformly for $s \in [\frac{1}{4}\theta_0 s_*, 2 s_*]$:
1. Exact transport identity with zero cutoff derivative:
   $$
     D_{W_s} F_{s,\eta} = \chi_\eta(W_s; s)\big(V - \overline{V}^{W_s}(W_s)\big). \tag{6.5}
   $$
2. Transport defect:
   $$
     \big\| (1 - \chi_\eta(W_s; s))\big(V - \overline{V}^{W_s}(W_s)\big) \big\|_2 \le C\sqrt{\eta L_*} = C \frac{\sqrt{\theta_0}}{L_*}\sqrt{\frac{s_*}{L_*}}. \tag{6.6}
   $$
3. $L^2$ convergence:
   $$
     \sup_{s \in [\frac{1}{4}\theta_0 s_*, 2 s_*]} \|F_{s,\eta} - F_*\|_2 \longrightarrow 0 \qquad (s_* \downarrow 0). \tag{6.7}
   $$
4. Parameter and spatial derivative bounds:
   $$
     \|\partial_s F_{s,\eta}\|_2 \le C \frac{L_*^{3/2}}{\sqrt{\eta}} = C \frac{L_*^{7/2}}{\sqrt{\theta_0 s_*}}, \qquad \|\nabla F_{s,\eta}\|_3 \le C \frac{L_*^{4/3}}{\eta^{2/3}} = C \frac{L_*^4}{(\theta_0 s_*)^{2/3}}. \tag{6.8}
   $$

*Proof.* We construct $F_s^{\mathrm{exact}}$ explicitly on each of the three open connected components of $\mathbb{T}^2 \setminus \{W_s = \pm 2s\}$ and establish the pointwise estimate
$$
  |F_s^{\mathrm{exact}}| \le C\log(e/\Delta), \qquad |\nabla F_s^{\mathrm{exact}}| + |\partial_s F_s^{\mathrm{exact}}| \le \frac{C}{\Delta}, \qquad \Delta := \min(|W_s - 2s|, |W_s + 2s|). \tag{6.9}
$$

**Region 1: Positive cell $\{2s < W_s \le 2\}$.** Introduce the explicit $C^\infty$ diffeomorphism on $(-\pi, \pi)^2$:
$$
  \tilde x = \sqrt{2(1+s)}\,\sin(x/2) = r\cos\theta, \qquad \tilde y = \sqrt{2(1-s)}\,\sin(y/2) = r\sin\theta.
$$
Note that $\{W_s > 2s\} \subset (-\pi, \pi)^2$, and in these coordinates $W_s = 2 - (\tilde x^2 + \tilde y^2) = 2 - r^2$ and $V = \frac{\tilde y^2}{1-s} - \frac{\tilde x^2}{1+s}$. The Jacobian is $\frac{\partial(\tilde x, \tilde y)}{\partial(x, y)} = \frac{1}{2}\Phi(r^2, \theta; s)$, where
$$
  \Phi(r^2, \theta; s) := \sqrt{1 - s^2}\sqrt{1 - \frac{r^2\cos^2\theta}{2(1+s)}}\sqrt{1 - \frac{r^2\sin^2\theta}{2(1-s)}} = \frac{1}{2}\sqrt{D_-(c, \theta; s)\, D_+(c, \theta; s)},
$$
with $c = 2 - r^2$, $D_-(c, \theta; s) = 2(1+s)\sin^2\theta + (c + 2s)\cos^2\theta$, and $D_+(c, \theta; s) = 2(1-s)\cos^2\theta + (c - 2s)\sin^2\theta$. By the chain rule, $D_{W_s} f = \frac{\partial(f, 2 - \tilde x^2 - \tilde y^2)}{\partial(\tilde x, \tilde y)}\frac{\partial(\tilde x, \tilde y)}{\partial(x, y)} = \Phi(r^2, \theta; s)\partial_\theta f$. We therefore define
$$
  F_s^{\mathrm{exact}}(x, y) := \int_0^\theta \frac{V(r, \alpha) - \overline{V}^{W_s}(2 - r^2)}{\Phi(r^2, \alpha; s)}\,d\alpha, \qquad \overline{V}^{W_s}(2 - r^2) = \frac{\int_0^{\pi/2} V(r,\alpha)\Phi^{-1}\,d\alpha}{\int_0^{\pi/2} \Phi^{-1}\,d\alpha}.
$$
Since the integrand is $\pi$-periodic, even in $\alpha$, and has zero integral over $[0, \pi/2]$ (hence over $[0, 2\pi]$), $F_s^{\mathrm{exact}}$ is odd in $\tilde x$ and odd in $\tilde y$ (hence odd in $x$ and odd in $y$) and smooth away from $r = 0$. Near $r = 0$ (on $\{r^2 \le 1\}$), $h(\tilde x, \tilde y; s) := (V - \overline{V}^{W_s})/\Phi$ is $C^\infty$ in $(\tilde x, \tilde y, s)$ and even in $\tilde x, \tilde y$ with zero angular average on every circle. Expanding $h$ to arbitrary Taylor order $2N$ in $(\tilde x, \tilde y)$ gives homogeneous even-even polynomials of degree $2m$ with zero angular average—linear combinations of $r^{2m}\cos(2k\theta)$ ($1 \le k \le m$), whose angular primitives $\frac{1}{2k}r^{2(m-k)}\operatorname{Im}((\tilde x + i\tilde y)^{2k})$ are polynomials in $(\tilde x, \tilde y)$—plus a remainder vanishing to order $2N + 1$. Thus $F_s^{\mathrm{exact}} \in C^\infty(\{2s < W_s \le 2\})$ with uniform $C^1$ bound $O(1)$ on $\{r^2 \le 1\}$.

On $\{1/2 \le r^2 < 2 - 2s\}$, we have $r \ge 1/\sqrt{2}$, so $|\nabla_{x,y} r| + |\nabla_{x,y}\theta| + |\partial_s r| + |\partial_s \theta| \le C$. Moreover, $D_- \ge c_0(\sin^2\alpha + \Delta_-)$ and $D_+ \ge c_0(\cos^2\alpha + \Delta_+)$ with $\Delta_\pm = c \mp 2s$, so $\Phi \ge c_0\sqrt{\Delta}$ and $T(c, s) := \int_0^{\pi/2} \Phi^{-1}\,d\alpha \le C\log(e/\Delta)$, giving $|F_s^{\mathrm{exact}}| \le 4 T \le C\log(e/\Delta)$ and $|\partial_\theta F_s^{\mathrm{exact}}| \le C/\sqrt{\Delta}$. Differentiating under the integral sign in $c$ and $s$ (splitting $[0, \pi/2]$ at $\pi/4$, where $D_+ \ge c_0$ on $[0, \pi/4]$ and $D_- \ge c_0$ on $[\pi/4, \pi/2]$) gives
$$
  |\partial_c T| + |\partial_s T| + |\partial_c N_+| + |\partial_s N_+| \le C\int_0^{\pi/4} \left(\frac{d\alpha}{(\alpha^2 + \Delta_-)^{3/2}} + \frac{d\beta}{(\beta^2 + \Delta_+)^{3/2}}\right) \le \frac{C}{\Delta},
$$
where $N_+ = \int_0^{\pi/2} V\Phi^{-1}\,d\alpha$. Since $|N_+| \le 2T$, $|\partial_c \overline{V}^{W_s}| + |\partial_s \overline{V}^{W_s}| \le C/(\Delta T)$, and hence $|\partial_c F_s^{\mathrm{exact}}| + |\partial_s F_s^{\mathrm{exact}}| \le C/\Delta + C(\Delta T)^{-1} T = C/\Delta$, proving (6.9) on Region 1.

**Region 2: Negative cell $\{-2 \le W_s < -2s\}$.** Under the smooth map $T(x, y) = (\pi - x, \pi - y)$, $W_s \circ T = -W_s$, $V \circ T = -V$, $\overline{V}^{W_s}(-c) = -\overline{V}^{W_s}(c)$, and $D_{W_s}(f \circ T) = -(D_{W_s} f)\circ T$. Defining $F_s^{\mathrm{exact}}(x, y) := F_s^{\mathrm{exact}}(\pi - x, \pi - y)$ from Region 1 therefore solves $D_{W_s} F_s^{\mathrm{exact}} = V - \overline{V}^{W_s}(W_s)$, preserves odd-odd parity, is $C^\infty$ on $\{-2 \le W_s < -2s\}$, and satisfies (6.9).

**Region 3: Channel $\{-2s < W_s < 2s\}$.** On the right half $x \in (0, \pi)$, $W_s(0, y) \ge 2s$ and $W_s(\pi, y) \le -2s$, so $(c, y)$ with $c = W_s(x, y)$ forms a smooth coordinate chart with $\partial_x c = -R(y; c, s) < 0$ (where $R$ is given in (6.3)). Along $W_s = c$, $D_{W_s} = R(y; c, s)\partial_y|_{c}$, so we define
$$
  F_s^{\mathrm{exact}}(x, y) := \int_0^y \frac{\frac{c - 2\cos t}{1+s} - \overline{V}^{W_s}(c)}{R(t; c, s)}\,dt \qquad (x \in (0, \pi),\ y \in \mathbb{R}),
$$
and extend to the left half $x \in (-\pi, 0)$ by $F_s^{\mathrm{exact}}(-x, y) = -F_s^{\mathrm{exact}}(x, y)$. Because the integrand is $C^\infty$, $2\pi$-periodic, even in $t$, and integrates to $0$ over $[0, \pi]$ (by (6.4)), $F_s^{\mathrm{exact}}$ is $2\pi$-periodic, odd in $y$, and $C^\infty$ on the entire open channel. Splitting $[0, \pi]$ at $\pi/2$ and repeating the exact same differentiation estimate on $R(t; c, s)^{-1}$ yields $|F_s^{\mathrm{exact}}| \le C\log(e/\Delta)$ and $|\partial_c F_s^{\mathrm{exact}}| + |\partial_s F_s^{\mathrm{exact}}|_{c,y}| \le C/\Delta$, while $R(y; c, s) \ge c_0\sqrt{\Delta}$ gives $|\partial_y F_s^{\mathrm{exact}}|_c| \le C/\sqrt{\Delta}$. By the chain rule ($\partial_x c = -R$, $\partial_y c = -(1-s)\sin y$, $\partial_s c = V$), (6.9) holds on Region 3 as well.

Now multiply by $\chi_\eta(W_s; s)$. Since $\chi_\eta(W_s; s)$ vanishes on $\{|W_s \pm 2s| < \eta\}$, $F_{s,\eta} \in C^\infty(\mathbb{T}^2 \times [\frac{1}{4}\theta_0 s_*, 2s_*])$ and is odd-odd, so $P F_{s,\eta} = 0$. Because $\chi_\eta(W_s; s)$ is a function of $W_s$ alone at fixed $s$, $D_{W_s}\chi_\eta(W_s; s) \equiv 0$, proving (6.5). On $\{|W_s \pm 2s| \le 2\eta\}$, $|V - \overline{V}^{W_s}| \le 4$ and $\mu(\{|W_s \pm 2s| \le 2\eta\}) \le C\eta\log(1/\eta) \le C\eta L_*$, proving (6.6).

For (6.7), on any fixed compact set $\{|H| \ge \rho\}$ ($\rho > 0$), for small $s_*$ we have $\chi_\eta(W_s; s) \equiv 1$ and the polar integral converges uniformly to the $s = 0$ odd-odd solution of $D_H F = V$, which equals $F_*$ (as $F_*(x, 0) = 0$). On $\{|W_s| \le 4s\}$, (6.9) gives $|F_{s,\eta}| \le C L_*$ on area $O(s_* L_*)$, contributing $O(s_* L_*^3) \to 0$ to $\|F_{s,\eta}\|_2^2$; on $\{4s \le |W_s| \le 2\rho\}$, $|F_{s,\eta}| \le C\log(e/|W_s|)$ gives $\int_{4s}^{2\rho} \log^2(e/c)\rho_s(c)\,dc \le C\int_0^{2\rho} \log^3(e/c)\,dc \to 0$ as $\rho \downarrow 0$. This proves (6.7).

Finally, for (6.8), $|\partial_s \chi_\eta(W_s; s)| + |\nabla \chi_\eta(W_s; s)| \le C\eta^{-1}\mathbf{1}_{\{\eta \le \Delta \le 2\eta\}}$, where $|F_s^{\mathrm{exact}}| \le C L_*$ and $\mu(\{\eta \le \Delta \le 2\eta\}) \le C\eta L_*$; this contributes $O(L_*^{3/2}\eta^{-1/2})$ in $L^2$ and $O(L_*^{4/3}\eta^{-2/3})$ in $L^3$. For the remaining term, pushing forward (6.9) by $W_s$ with $\rho_s(c) \le C\log(e/\Delta)$ gives
$$
  \|\chi_\eta \partial_s F_s^{\mathrm{exact}}\|_2^2 \le C\int_\eta^2 \frac{\log(e/\Delta)}{\Delta^2}\,d\Delta \le C\frac{L_*}{\eta}, \qquad \|\chi_\eta \nabla F_s^{\mathrm{exact}}\|_3^3 \le C\int_\eta^2 \frac{\log(e/\Delta)}{\Delta^3}\,d\Delta \le C\frac{L_*}{\eta^2},
$$
completing the proof of (6.8). $\square$

---

## 7. Initial Data, Two-Phase Dynamics, and Proof of Theorem 1

Fix a small constant $\delta_0 \in (0, 1/20)$ (to be sent to $0$ at the end). Set
$$
  \lambda_0 := 1 - 2 c_U^2 \delta_0^2 \in (1/2, 1), \qquad \theta_0 := \delta_0^2, \qquad \delta := \delta_0^4.
$$
For all sufficiently small $\epsilon > 0$, choose $s_* = s_*(\epsilon, \delta_0) > 0$ so that $\frac{1}{2} d_{s_*} = \sqrt{\lambda_0}\,\epsilon$. By (3.3) and $L_* := \log(1/s_*) = (\frac{2}{3} + o(1))\log(1/\epsilon)$,
$$
  \frac{s_*^3}{3 L_*} = (1 + o(1))\lambda_0 \epsilon^2, \qquad \frac{s_*}{D_\epsilon} \longrightarrow \lambda_0^{1/3}\, 2^{1/3} \qquad (\epsilon \downarrow 0). \tag{7.1}
$$

### Step 1: Smooth Inversion-Symmetric Initial Data
Define the static midpoint rearrangement $f_{\mathrm{raw}} := \frac{1}{2}H + \frac{1}{2}Q_{s_*}(F_0(H)) = H + \frac{1}{2}\Delta_{s_*}(H) \in L^2_{\mathrm{EE}}(\mathbb{T}^2)$, which has zero mean and $\|f_{\mathrm{raw}} - H\|_2 = \frac{1}{2} d_{s_*} = \sqrt{\lambda_0}\,\epsilon$. By $90^\circ$-rotation symmetry of $H$, $P(f_{\mathrm{raw}} - H) = \alpha_\epsilon H$, where Lemma 3.1 gives
$$
  |\alpha_\epsilon| = \left|\frac{1}{2}\int_{-2}^2 t\,\Delta_{s_*}(t)\rho_0(t)\,dt\right| \le C\int_0^{s_*} t s_*\,dt + C\int_{s_*}^2 s_*^2\,dt \le C s_*^2. \tag{7.2}
$$
Choose a finite Fourier truncation $f_\epsilon - H \in (I - P)C^\infty_{\mathrm{EE}}(\mathbb{T}^2)$ of $(I - P)(f_{\mathrm{raw}} - H)$ such that
$$
  \|(f_\epsilon - H) - (I - P)(f_{\mathrm{raw}} - H)\|_2 \le \epsilon^2.
$$
Choose a finite Fourier truncation $r_* \in (I - P)C^\infty_{\mathrm{OO}}(\mathbb{T}^2)$ of $U = A^{-1} F_*$ normalized to $\|r_*\|_A = 1$, satisfying
$$
  \big\|r_* - U/\|U\|_A\big\|_A < \delta_0^4, \qquad \|r_*\|_2^2 \le \frac{3}{2} c_U^2.
$$
Define the trigonometric-polynomial initial vorticity
$$
  \omega(0) := f_\epsilon - \delta_0 \epsilon\, r_* \in C^\infty_{\mathrm{inv}}(\mathbb{T}^2). \tag{7.3}
$$
Then $\omega(0)$ is real, smooth, mean-zero, and inversion-symmetric with $P\omega(0) = H$. By orthogonality of $L^2_{\mathrm{EE}}$ and $L^2_{\mathrm{OO}}$, for all sufficiently small $\epsilon$,
$$
  d(\omega(0))^2 \le \|\omega(0) - H\|_2^2 = \|f_\epsilon - H\|_2^2 + \delta_0^2 \epsilon^2 \|r_*\|_2^2 \le \big(\lambda_0 + o(1) + \tfrac{3}{2} c_U^2 \delta_0^2\big)\epsilon^2 = \big(1 - \tfrac{1}{2} c_U^2 \delta_0^2 + o(1)\big)\epsilon^2 \le \epsilon^2.
$$
Thus $d(\omega(0)) \le \epsilon$, and the unique global smooth solution $\omega(t)$ satisfies $\|r(t)\|_A \le \epsilon$, $\|r(t)\|_2 \le \sqrt{2}\epsilon$, $P\omega(t) = a(t)H + b(t)V$, and $a(t) = 1 + O(\epsilon + b(t)^2)$ for all $t \ge 0$.

### Step 2: Phase 1 — Crossing from $b = 0$ to $b = \theta_0 s_*$
Fix $d_1 := 2\theta_0 s_*$, $l_1 := \log(1/d_1)$, and $\eta_1 := d_1^{5/4}$. Let $F^{\mathrm{ref}}(a, b)$ be the smooth logarithmic test on $\{|a - 1| + |b| \le 2 d_1\}$ constructed in the half-angle coordinates $(u, v)$:
$$
  X = \tfrac{1}{2}\log(R^2 + \eta_1^2), \qquad Y = \tfrac{1}{2}\log(S^2 + \eta_1^2), \qquad Z = \tfrac{1}{2}\log(J^2 + d_1^2), \qquad J = aRS - b p_u q_v = \tfrac{1}{2}(aH + bV),
$$
$$
  F^{\mathrm{ref}}(a, b) := X - Y + \chi(z)(X + Y - Z), \qquad z := \frac{4(X - Y)}{l_1},
$$
where $\chi \in C^\infty(\mathbb{R})$ satisfies $|\chi| \le 1$, $\chi = -1$ on $(-\infty, -1]$, and $\chi = 1$ on $[1, \infty)$. Since translating $(x, y)$ by $(\pi, \pi)$ preserves $R^2, S^2, J^2$ and leaves $F^{\mathrm{ref}}$ invariant, $P F^{\mathrm{ref}} = 0$. Moreover:
1. On $\operatorname{supp}(1 + \chi)$, $\sqrt{S^2 + \eta_1^2}/\sqrt{R^2 + \eta_1^2} \le d_1^{-1/4}$, so $D_p X$ differs from $-a p_u q_v$ by $O(\eta_1^2/(R^2+\eta_1^2) + d_1^{3/4})$; symmetrically on $\operatorname{supp}(1 - \chi)$, $D_p Y$ differs from $a p_u q_v$ by the analogous error. On $\operatorname{supp}(\chi')$, both ratios hold, giving $|D_p z| \le C/l_1$. Since $D_p Z = 0$ and $\|X + Y - Z\|_2 \le C\sqrt{d_1 l_1}$ (using $|J - RS| \le 4d_1$ and the density $O(\log(e/|RS|))$ of $|RS|$), one obtains
   $$
     \|F^{\mathrm{ref}}(a, b) - F_*\|_2 \longrightarrow 0, \qquad \|D_p F^{\mathrm{ref}}(a, b) - a V\|_2 \le C\sqrt{\frac{d_1}{l_1}}. \tag{7.4}
   $$
2. We sharpen the parameter and spatial derivative bounds of $F^{\mathrm{ref}}$ in $L^2$ and $L^3$: since $\partial_a F^{\mathrm{ref}} = -\chi(z) J RS/(J^2 + d_1^2)$ and $\partial_b F^{\mathrm{ref}} = \chi(z) J p_u q_v/(J^2 + d_1^2)$, integrating against the density $\rho_{b/a}(2J) \le C\log(e/|J|)$ gives
   $$
     \|\partial_a F^{\mathrm{ref}}\|_2 + \|\partial_b F^{\mathrm{ref}}\|_2 \le C\left(\int_0^1 \frac{t^2}{(t^2 + d_1^2)^2}\log\frac{e}{t}\,dt\right)^{1/2} \le C\sqrt{\frac{l_1}{d_1}}. \tag{7.5}
   $$
   Similarly, $\|X + Y - Z\|_\infty \le C l_1$ cancels the $1/l_1$ from $\nabla z$, so $|\nabla F^{\mathrm{ref}}| \le C(|\nabla X| + |\nabla Y| + |\nabla Z|)$. Integrating in $L^3$ gives $\|\nabla X\|_3 + \|\nabla Y\|_3 \le C\eta_1^{-2/3} = C d_1^{-5/6}$ and $\|\nabla Z\|_3 \le C d_1^{-2/3} l_1^{1/3}$, hence
   $$
     \|\nabla F^{\mathrm{ref}}\|_3 \le C d_1^{-5/6}. \tag{7.6}
   $$

Set $T_1 := \frac{4\theta_0 s_* \|U\|_A}{\delta_0 \epsilon} = 4\delta_0 \|U\|_A \frac{s_*}{\epsilon}$, and let $t_1 := \inf\{t \ge 0 : b(t) = \theta_0 s_* \text{ or } b(t) = -\theta_0 s_*\}$. On $[0, \min(t_1, T_1)]$, $|a(t) - 1| + |b(t)| \le \theta_0 s_* + O(s_*^2 + \epsilon) \le 2 d_1$ for small $\epsilon$. Applying (2.1) to $F^{\mathrm{ref}}(a(t), b(t))$ and using (2.2), (7.4)–(7.6), $|a'| + |b'| \le C\epsilon$, and $\sqrt{s_*/L_*} \asymp \epsilon/s_*$,
$$
  \left|\frac{d}{dt}\langle r(t), F^{\mathrm{ref}}(t)\rangle\right| \le \|r\|_2 \|\partial_t F^{\mathrm{ref}}\|_2 + \|Ar\|_2\|D_p F^{\mathrm{ref}} - aV\|_2 + \|Ar\|_2\|u_r\|_6\|\nabla F^{\mathrm{ref}}\|_3
$$
$$
  \le C\epsilon^2\sqrt{\frac{l_1}{d_1}} + C\epsilon\sqrt{\frac{d_1}{l_1}} + C\epsilon^2 d_1^{-5/6} \le C\sqrt{\theta_0}\,\frac{\epsilon^2}{s_*} + o_{\delta_0}\!\left(\frac{\epsilon^2}{s_*}\right).
$$
Integrating over $[0, t] \subset [0, \min(t_1, T_1)]$ bounds the drift of $\langle r, F^{\mathrm{ref}}\rangle$ by $C T_1 \sqrt{\theta_0}\,\epsilon^2/s_* + o(\epsilon) = C\frac{\theta_0^{3/2}}{\delta_0}\epsilon + o(\epsilon) = C\delta_0^2\epsilon + o(\epsilon)$. At $t = 0$, because $f_\epsilon - H \in L^2_{\mathrm{EE}}$ is orthogonal to $F_* \in L^2_{\mathrm{OO}}$,
$$
  -\frac{\langle r(0), F^{\mathrm{ref}}(0)\rangle}{\|U\|_A} = -\frac{\langle r(0), F_*\rangle}{\|U\|_A} + o(\epsilon) = \delta_0 \epsilon\,\frac{\langle r_*, AU\rangle}{\|U\|_A} + o(\epsilon) = \delta_0 \epsilon\big(1 + O(\delta_0^4)\big) + o(\epsilon).
$$
Hence on $[0, \min(t_1, T_1)]$, by (7.4) and $\|r\|_2 \le \sqrt{2}\epsilon$,
$$
  -\frac{\langle r(t), F_*\rangle}{\|U\|_A} = \delta_0 \epsilon\big(1 + O(\delta_0)\big) + o(\epsilon). \tag{7.7}
$$
Applying Corollary 5.2 with $\delta = \delta_0^4$, $\tilde s(t) = b(t) - \langle r(t), \phi_\delta\rangle$ satisfies $\tilde s(0) = O_\delta(\epsilon) = o(s_*)$ and
$$
  \frac{d\tilde s}{dt} = \frac{\delta_0 \epsilon}{\|U\|_A}\big(1 + O(\delta_0)\big) + o(\epsilon) \ge \frac{\delta_0 \epsilon}{2\|U\|_A} > 0
$$
for all sufficiently small $\delta_0$ and $\epsilon$. Therefore $\tilde s(t)$ increases strictly from $o(s_*)$, cannot reach $-\theta_0 s_*$, and crosses $\theta_0 s_* + O_\delta(\epsilon)$ before $T_1$. Thus $t_1 < T_1$, $b(t_1) = \theta_0 s_*$, $s(t_1) := b(t_1)/a(t_1) = \theta_0 s_*(1 + O(s_*^2))$, $\tilde s(t_1) = \theta_0 s_* + O_\delta(\epsilon)$, and by (6.7) and (7.7),
$$
  q(t_1) := -\frac{\langle r(t_1), F_{s(t_1),\eta}\rangle}{\|U\|_A} = \delta_0\epsilon\big(1 + O(\delta_0)\big) + o(\epsilon). \tag{7.8}
$$

### Step 3: Phase 2 — Hamiltonian Evolution Across the Potential Well
For $t \ge t_1$, as long as $s(t) = b(t)/a(t) \in [\frac{1}{4}\theta_0 s_*, 2s_*]$, define
$$
  q(t) := -\frac{\langle r(t), F_{s(t),\eta}\rangle}{\|U\|_A}, \qquad V_{\mathrm{eff}}(s) := \frac{s_*^3}{L_*}\,V_{\mathrm{prof}}\!\left(\frac{s}{s_*}\right),
$$
where $F_{s,\eta}$ is given by Proposition 6.2 with fixed $\eta = \theta_0 s_* / L_*^4$. We evaluate $q'(t)$ using (2.1) with $Z(t) = F_{s(t),\eta}$:
$$
  \frac{d}{dt}\langle r(t), F_{s(t),\eta}\rangle = s'(t)\langle r(t), \partial_s F_{s,\eta}\rangle + a(t)\langle Ar(t), D_{W_s} F_{s,\eta}\rangle + \langle Ar(t), u_r \cdot \nabla F_{s,\eta}\rangle. \tag{7.9}
$$
Observe that $|s'(t)| = |b'/a - ba'/a^2| \le C\epsilon$. By Proposition 6.2 (6.8) and (2.2):
- $|\,s'(t)\langle r, \partial_s F_{s,\eta}\rangle| \le C\epsilon^2 L_*^{7/2}(\theta_0 s_*)^{-1/2} = o_{\delta_0}(\epsilon^2/s_*)$;
- $|\langle Ar, u_r \cdot \nabla F_{s,\eta}\rangle| \le \|Ar\|_2\|u_r\|_6\|\nabla F_{s,\eta}\|_3 \le C\epsilon^2 L_*^4 (\theta_0 s_*)^{-2/3} = o_{\delta_0}(\epsilon^2/s_*)$.

For the middle term of (7.9), (6.5) and $\langle Ar, V\rangle = 0$ give
$$
  \langle Ar, D_{W_s} F_{s,\eta}\rangle = -\langle Ar, \chi_\eta(W_s; s)\overline{V}^{W_s}(W_s)\rangle + \langle Ar, (1 - \chi_\eta(W_s; s))(V - \overline{V}^{W_s}(W_s))\rangle.
$$
By (6.6), the second term is bounded by $C\epsilon L_*^{-1}\sqrt{s_*/L_*} = o(\epsilon^2/s_*)$. In the first term, write $Ar = r - Gr$ and choose $\xi_\delta \in C_c^\infty(\mathbb{R} \setminus \{-2, 2\})$ with $\|g - \xi_\delta\|_{L^2(\mathbb{R})} < \delta$ (where $\delta = \delta_0^4$). By Lemma 6.1 (6.2), uniformly for $s \in [\frac{1}{4}\theta_0 s_*, 2s_*]$,
$$
  \left\| \chi_\eta(W_s; s)\overline{V}^{W_s}(W_s) - \frac{1}{L_s}\xi_\delta(W_s/s) \right\|_2 \le \delta\sqrt{\frac{s}{L_s}} + o_{\delta,\delta_0}\!\left(\sqrt{\frac{s}{L_s}}\right).
$$
Furthermore, the normalized functions $\xi_\delta(W_s/s)/\|\xi_\delta(W_s/s)\|_2$ converge weakly to $0$ in $L^2(\mathbb{T}^2)$ uniformly for $s \in [\frac{1}{4}\theta_0 s_*, 2s_*]$ (as their supports have measure $O_\delta(s_* L_*) \to 0$). Compactness of $G$ implies $\|G(\xi_\delta(W_s/s))\|_2 = o_\delta(\sqrt{s L_s})$, hence
$$
  \langle Gr, \chi_\eta(W_s; s)\overline{V}^{W_s}(W_s)\rangle = O\!\left(\delta\epsilon\sqrt{\frac{s_*}{L_*}}\right) + o_{\delta,\delta_0}\!\left(\frac{\epsilon^2}{s_*}\right).
$$
It remains to evaluate $\frac{1}{L_s}\langle r(t), \xi_\delta(W_s/s)\rangle$. Let $\Phi_{s,\delta}(w) := \int_0^w \xi_\delta(u/s)\,du$. Replacing $\xi_\delta(W_s/s)$ by $\xi_\delta(aW_s/s)$ costs $O_\delta(|a-1|s^{-1}\cdot s \cdot \sqrt{s L_s})\cdot \epsilon/L_s = O_\delta(s_*^2\epsilon\sqrt{s_*/L_*}) = o(\epsilon^2/s_*)$. By Taylor's theorem and Casimir conservation $\int \Phi_{s,\delta}(\omega(t))\,d\mu = \int \Phi_{s,\delta}(\omega(0))\,d\mu$,
$$
  \frac{1}{L_s}\langle r(t), \xi_\delta(aW_s/s)\rangle = \frac{1}{L_s}\int \big[\Phi_{s,\delta}(\omega(0)) - \Phi_{s,\delta}(H)\big]\,d\mu - \frac{1}{L_s}\int \big[\Phi_{s,\delta}(aW_s) - \Phi_{s,\delta}(H)\big]\,d\mu + O_\delta\!\left(\frac{\epsilon^2}{s L_s}\right). \tag{7.10}
$$
The Taylor remainder is $O_{\delta,\delta_0}(L_*^{-1}\epsilon^2/s_*) = o(\epsilon^2/s_*)$. Let $\theta := s/s_* \in [\frac{1}{4}\theta_0, 2]$ (so $L_s = L_* + O_{\delta_0}(1)$). We compute the two integrals in (7.10):
- *First integral:* Write $\omega(0) - f_{\mathrm{raw}} = -\alpha_\epsilon H + h_\epsilon - \delta_0 \epsilon r_*$ with $|\alpha_\epsilon| \le C s_*^2$ by (7.2), $\|h_\epsilon\|_2 \le \epsilon^2$, and $\|r_*\|_\infty = C_{\delta_0}$. Taylor expanding $\Phi_{s,\delta}(\omega(0)) - \Phi_{s,\delta}(f_{\mathrm{raw}})$ shows that $-\alpha_\epsilon H$ contributes $O_\delta(s_*^2 \cdot s_* L_*)$ (on the support of $\xi_\delta(f_{\mathrm{raw}}/s)$), $h_\epsilon$ contributes $O_\delta(\epsilon^2)$, $-\delta_0\epsilon r_*$ has zero linear pairing with the even-even function $\xi_\delta(f_{\mathrm{raw}}/s)$, and the quadratic remainder is $O_{\delta,\delta_0}(\epsilon^2/s_*)$. Dividing by $L_s$ gives $o(\epsilon^2/s_*)$. For $f_{\mathrm{raw}} = H + \frac{1}{2}\Delta_{s_*}(H)$, Taylor expansion with $\|\Delta_{s_*}(H)\|_2 = O(\epsilon)$ and Lemma 3.1 (setting $t = sz$) yield
  $$
    \frac{1}{L_s}\int \big[\Phi_{s,\delta}(f_{\mathrm{raw}}) - \Phi_{s,\delta}(H)\big]\,d\mu = \frac{1}{2L_s}\int_{\mathbb{R}} \xi_\delta(t/s)\Delta_{s_*}(t)\rho_0(t)\,dt + O_\delta\!\left(\frac{\epsilon^2}{s L_s}\right)
  $$
  $$
    = \frac{\theta s_*^2}{2\pi^2 L_*}\int_{\mathbb{R}} \xi_\delta(z) B(\theta z)\,dz + o_{\delta,\delta_0}\!\left(\frac{\epsilon^2}{s_*}\right).
  $$
- *Second integral:* Exactly as in Proposition 3.2, by (3.2) and $|a - 1| = O(s_*^2 + \epsilon)$,
  $$
    \frac{1}{L_s}\int \big[\Phi_{s,\delta}(a W_s) - \Phi_{s,\delta}(H)\big]\,d\mu = \frac{\theta^2 s_*^2}{\pi^2 L_*}\int_{\mathbb{R}} \xi_\delta(z) B(z)\,dz + o_{\delta,\delta_0}\!\left(\frac{\epsilon^2}{s_*}\right).
  $$

Subtracting, substituting $y = \theta z$, approximating $\xi_\delta$ by $g$ (at cost $O(\delta s_*^2/L_*) = O(\delta\epsilon^2/s_*)$), and applying Lemma 4.1 (4.2) gives
$$
  \frac{1}{L_s}\langle r(t), \xi_\delta(aW_s/s)\rangle = \frac{s_*^2}{\pi^2 L_*}\int_{\mathbb{R}} g(y/\theta)\left[\frac{1}{2}B(y) - \theta B(y/\theta)\right] dy + O\!\left(\delta\frac{\epsilon^2}{s_*}\right) + o_{\delta,\delta_0}\!\left(\frac{\epsilon^2}{s_*}\right)
$$
$$
  = -\frac{1}{2} V_{\mathrm{eff}}'(s(t)) + O\!\left(\delta\frac{\epsilon^2}{s_*}\right) + o_{\delta,\delta_0}\!\left(\frac{\epsilon^2}{s_*}\right).
$$
Substituting back into (7.9) (noting $a(t) = 1 + O(s_*^2)$ and $\sqrt{s_*/L_*} \asymp \epsilon/s_*$) yields the momentum equation
$$
  q'(t) = -\frac{1}{2\|U\|_A} V_{\mathrm{eff}}'(s(t)) + O\!\left(\delta\frac{\epsilon^2}{s_*}\right) + o_{\delta,\delta_0}\!\left(\frac{\epsilon^2}{s_*}\right). \tag{7.11}
$$

### Step 4: Closing the Perturbed Hamiltonian Crossing
Introduce the dimensionless time and phase-space variables for $t \ge t_1$:
$$
  \tau := \frac{\epsilon}{\|U\|_A s_*}(t - t_1), \qquad \Theta(\tau) := \frac{\tilde s(t)}{s_*}, \qquad P(\tau) := \frac{q(t)}{\epsilon},
$$
and the dimensionless double-well potential $\tilde V(\Theta) := \lambda_0(1 - 6\Theta^2 + 6\Theta^3)$. By (7.1), $V_{\mathrm{eff}}'(s) = (3\lambda_0 + o(1))\frac{\epsilon^2}{s_*} V_{\mathrm{prof}}'(s/s_*) = (1 + o(1))\frac{\epsilon^2}{s_*}\tilde V'(s/s_*)$. Moreover, whenever $\Theta(\tau) \in [\frac{1}{2}\theta_0, 1]$, we have $|\tilde s(t) - s(t)| = O_\delta(\epsilon) + O(s_*^3) = o_\delta(s_*)$, so $s(t) \in [\frac{1}{4}\theta_0 s_*, 2s_*]$ for all small $\epsilon$, and $|\tilde V'(s(t)/s_*) - \tilde V'(\Theta(\tau))| = o_\delta(1)$ since $\tilde V'$ is Lipschitz on $[0, 2]$. Also, by (6.7) and $\|r(t)\|_2 \le \sqrt{2}\epsilon$, $-\langle r(t), F_*\rangle / \|U\|_A = q(t) + o(\epsilon)$. Therefore, combining Corollary 5.2 (5.2) and (7.11), there is a universal constant $C_* \ge 1$ such that for all sufficiently small $\epsilon > 0$, as long as $\Theta(\tau) \in [\frac{1}{2}\theta_0, 1]$,
$$
  \frac{d\Theta}{d\tau} = P(\tau) + e_1(\tau), \qquad \frac{dP}{d\tau} = -\frac{1}{2}\tilde V'(\Theta(\tau)) + e_2(\tau), \qquad |e_1(\tau)| + |e_2(\tau)| \le C_* \delta. \tag{7.12}
$$

Define the reduced Hamiltonian energy $E(\tau) := P(\tau)^2 + \tilde V(\Theta(\tau))$. Note that $|P(\tau)| = |\langle r(t), F_*\rangle|/(\epsilon\|U\|_A) + o(1) = |\langle Ar(t), U\rangle|/(\epsilon\|U\|_A) + o(1) \le 1 + o(1) \le 2$, and $|\tilde V'(\Theta)| = \lambda_0|18\Theta^2 - 12\Theta| \le 6$ on $[0, 1]$. Hence along (7.12),
$$
  \left|\frac{dE}{d\tau}\right| = \big|2 P(\tau) e_2(\tau) + \tilde V'(\Theta(\tau)) e_1(\tau)\big| \le 10 C_* \delta = 10 C_* \delta_0^4. \tag{7.13}
$$
At $\tau = 0$ ($t = t_1$), (7.8) and $\Theta(0) = \theta_0 + o(1) = \delta_0^2 + o(1)$ give
$$
  E(0) = \delta_0^2\big(1 + O(\delta_0)\big) + \lambda_0\big(1 - 6\delta_0^4 + 6\delta_0^6\big) + o(1) \ge \lambda_0 + \frac{3}{4}\delta_0^2
$$
for all sufficiently small $\delta_0$ and $\epsilon$. Define the crossing time bound
$$
  \tau_{\max} := \int_0^1 \frac{2\,d\Theta}{\sqrt{\frac{1}{2}\delta_0^2 + 6\lambda_0 \Theta^2(1 - \Theta)}} \le C_1 \log(1/\delta_0)
$$
(splitting at $\Theta = 1/2$: on $[0, 1/2]$ the integral is $O(\log(1/\delta_0))$ and on $[1/2, 1]$ it is $O(1)$). Choose $\delta_0$ small enough that $10 C_* \delta_0^4 \tau_{\max} \le \frac{1}{4}\delta_0^2$ and $C_* \delta_0^4 \le \frac{1}{4}\delta_0$. Let $\tau_{\mathrm{exit}} := \inf\{\tau \ge 0 : \Theta(\tau) \notin (\frac{1}{2}\theta_0, 1)\}$. On $[0, \min(\tau_{\mathrm{exit}}, \tau_{\max})]$, (7.13) gives
$$
  E(\tau) \ge E(0) - 10 C_* \delta_0^4 \tau_{\max} \ge \lambda_0 + \frac{1}{2}\delta_0^2,
$$
and therefore
$$
  P(\tau)^2 = E(\tau) - \tilde V(\Theta(\tau)) \ge \frac{1}{2}\delta_0^2 + 6\lambda_0 \Theta(\tau)^2\big(1 - \Theta(\tau)\big) \ge \frac{1}{2}\delta_0^2 > 0.
$$
Since $P(0) > 0$ and $P$ is continuous, $P(\tau) \ge \sqrt{\frac{1}{2}\delta_0^2 + 6\lambda_0\Theta(\tau)^2(1 - \Theta(\tau))}$ throughout $[0, \min(\tau_{\mathrm{exit}}, \tau_{\max})]$. Consequently, by (7.12),
$$
  \frac{d\Theta}{d\tau} \ge \frac{1}{2}\sqrt{\frac{1}{2}\delta_0^2 + 6\lambda_0\Theta(\tau)^2(1 - \Theta(\tau))} > 0.
$$
Hence $\Theta(\tau)$ is strictly increasing (so it can never reach $\frac{1}{2}\theta_0$), and separating variables gives
$$
  \tau_{\mathrm{exit}} \le \int_{\Theta(0)}^1 \frac{2\,d\Theta}{\sqrt{\frac{1}{2}\delta_0^2 + 6\lambda_0 \Theta^2(1 - \Theta)}} < \tau_{\max}.
$$
Thus $\Theta(\tau_{\mathrm{exit}}) = 1$ at the finite time $T := t_1 + \frac{\|U\|_A s_*}{\epsilon}\tau_{\mathrm{exit}} = O\!\left(\frac{D_\epsilon}{\epsilon}\log(1/\delta_0)\right)$.

At $t = T$, $\tilde s(T) = s_*$, so $b(T) = s_* + O_\delta(\epsilon) = (1 + o(1)) s_*$. By (2.3) and (7.1),
$$
  d(\omega(T)) \ge b(T) = (1 + o(1)) s_* = (1 + o(1))\big(1 - 2 c_U^2 \delta_0^2\big)^{1/3} 2^{1/3} D_\epsilon.
$$
Since $d(\omega(0)) \le \epsilon$, we deduce that for every sufficiently small $\delta_0 > 0$,
$$
  \liminf_{\epsilon \downarrow 0} \frac{M(\epsilon)}{D_\epsilon} \ge \big(1 - 2 c_U^2 \delta_0^2\big)^{1/3} 2^{1/3}.
$$
Letting $\delta_0 \downarrow 0$ yields $\liminf_{\epsilon \downarrow 0} M(\epsilon)/D_\epsilon \ge 2^{1/3}$. Combined with Proposition 3.2 ($\limsup_{\epsilon \downarrow 0} M(\epsilon)/D_\epsilon \le 2^{1/3}$), this proves
$$
  \lim_{\epsilon \downarrow 0} \frac{M(\epsilon)}{D_\epsilon} = 2^{1/3}. \qquad \blacksquare
$$
