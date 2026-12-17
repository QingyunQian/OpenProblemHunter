# Sharp Endpoint Asymptotics, Uniform Second-Nearest-Neighbor Stability, and Spinless BCS Pairing for Supercritical Fermionic Hardy Inequalities in 3D (PC-90203)

## 1. Problem Setup, Benchmarks, and Summary of Main Results

Fix $0 < a < 2$ and set $b = 3 + a = 2s$, so $s \in (3/2, 5/2)$. For $N \ge 2$, let $H^s_{\mathrm{as}}((\mathbb{R}^3)^N)$ denote the space of complex-valued scalar wave functions $\Psi \in H^s((\mathbb{R}^3)^N)$ that are completely antisymmetric under every permutation of the $N$ particle coordinates $X = (x_1, \dots, x_N) \in (\mathbb{R}^3)^N$ (spinless fermions). With the unitary Fourier transform $\widehat\Psi(P) = (2\pi)^{-3N/2} \int_{\mathbb{R}^{3N}} e^{-iP\cdot X}\Psi(X)\,dX$, define the kinetic and supercritical inverse-power interaction forms
$$K_N(\Psi) = \sum_{i=1}^N \int_{\mathbb{R}^{3N}} |p_i|^b |\widehat\Psi(P)|^2\,dP, \qquad V_N(\Psi) = \sum_{1 \le i < j \le N} \int_{\mathbb{R}^{3N}} \frac{|\Psi(X)|^2}{|x_i - x_j|^b}\,dX,$$
and the $N$-body and thermodynamic sharp coupling constants
$$\kappa_N(a) := \inf_{\substack{\Psi \in H^s_{\mathrm{as}}((\mathbb{R}^3)^N) \\ \Psi \neq 0}} \frac{K_N(\Psi)}{V_N(\Psi)}, \qquad A(a) := \lim_{N \to \infty} \kappa_N(a).$$
Visconti (`arXiv:2612.15229v1`, Theorem 1) proved that $\kappa_N(a)$ is nonincreasing in $N$ and satisfies $A(a) > 0$ for every $a \in (0, 2)$. Two explicit universal upper bounds serve as the primary benchmarks:

1. **Exact two-body odd Hardy constant ($N = 2$):**
   $$P(a) := \kappa_2(a) = 2^{4+a} \left(\frac{\Gamma(2 + a/4)}{\Gamma(1/2 - a/4)}\right)^2.$$
   In particular, $P(1) = 25/8 = 3.125$, $\lim_{a \to 0^+} P(a) = 16/\pi$, and $\lim_{a \to 2^-} \frac{P(a)}{(2-a)^2} = \frac{9\pi}{4}$.
2. **Filled Fermi ball (free spinless Fermi gas):**
   $$F(a) := \frac{a(3+a)(4+a)\sqrt\pi}{4} \frac{\Gamma((3+a)/2)}{\Gamma(1 - a/2)}.$$
   In particular, $F(1) = 5$, $\lim_{a \to 0^+} \frac{F(a)}{a} = \frac{3\pi}{2}$, and $\lim_{a \to 2^-} \frac{F(a)}{2-a} = \frac{45\pi}{8}$.

The benchmarks $F$ and $P$ cross at a unique point $a_c \in (0.74854895974, 0.74854895975)$ (proved analytically below via Legendre duplication), with $F(a) < P(a)$ on $(0, a_c)$ and $P(a) < F(a)$ on $(a_c, 2)$. Previously, the problem proposer proved $A(a) < F(a)$ on $(0, 2)$ and $A(a) < P(a)$ on $(0, 0.74854896]$ (extending past $a_c$ by $2.6 \times 10^{-10}$ with gap $\approx 7 \times 10^{-9}$).

### Scope and Main Theorems (Partial Resolution of PC-90203)

This document establishes **five unconditional theorems** that determine the **exact limiting behavior of $A(a)$ at both endpoints $a \to 0^+$ and $a \to 2^-$**, prove a **uniform supercritical endpoint second-nearest-neighbor Hardy inequality** valid up to and including $s = 5/2$, establish the **whole-space spinless BCS variational principle** and universal $p$-wave Cooper instability, and rigorously certify **$A(a) < P(a)$ across $(0, 0.748615]$** using closed-form elementary shell kernels and 50-digit interval arithmetic. Determining the exact value of $A(a)$ in the interior of $(0, 2)$ — in particular, whether $A(1) < 25/8$ or $A(1) = 25/8$, and whether $A(a) = P(a)$ on a nontrivial interval $[a_*, 2)$ — remains open.

- **Theorem 1 (Exact $a \to 0^+$ limit — Fermi-ball asymptotic optimality).**
  $$\lim_{a \to 0^+} \frac{A(a)}{a} = \frac{3\pi}{2}, \qquad \text{equivalently}\quad \lim_{a \to 0^+} \frac{A(a)}{F(a)} = 1.$$
- **Theorem 2A (Uniform Endpoint Second-Nearest-Neighbor Hardy Inequality).**
  For $X = (x_1, \dots, x_N) \in (\mathbb{R}^3)^N$ ($N \ge 3$), let $\tau_{i,2}(X)$ denote the distance from $x_i$ to its **second-nearest** distinct particle $x_j$ ($j \neq i$). There exists a universal constant $C_2 > 0$ such that for every $N \ge 3$, every $s \in [9/4, 5/2]$ (uniformly up to and including the supercritical endpoint $s = 5/2$ where the first-nearest-neighbor constant diverges like $(5 - 2s)^{-2}$), and every $\Psi \in H^s_{\mathrm{as}}((\mathbb{R}^3)^N)$,
  $$\sum_{i=1}^N \int_{\mathbb{R}^{3N}} \frac{|\Psi(X)|^2}{\tau_{i,2}(X)^{2s}}\,dX \le C_2 K_N(\Psi).$$
- **Theorem 2B (Exact $a \to 2^-$ limit — Two-body odd-pair asymptotic optimality).**
  $$\lim_{a \to 2^-} \frac{A(a)}{P(a)} = 1, \qquad \text{equivalently}\quad \lim_{a \to 2^-} \frac{A(a)}{(2-a)^2} = \frac{9\pi}{4}.$$
- **Theorem 3A (Whole-Space Spinless BCS Variational Principle).**
  Let $C_a := \frac{2\pi^2}{(1+a)\Gamma(1+a)\sin(\pi a / 2)} > 0$. For every pair of measurable functions $(n, \alpha)$ on $\mathbb{R}^3$ satisfying $0 \le n(p) \le 1$, $n(-p) = n(p)$, $\alpha(-p) = -\alpha(p)$, $|\alpha(p)|^2 \le n(p)(1 - n(p))$ a.e., and $0 < \int_{\mathbb{R}^3} |p|^{3+a} n(p)\,dp < \infty$,
  $$A(a) \le Q_{\mathrm{BCS}}(n, \alpha) := \frac{\displaystyle \int_{\mathbb{R}^3} |p|^{3+a} n(p)\,\frac{dp}{(2\pi)^3}}{\displaystyle \frac{C_a}{2}\iint_{\mathbb{R}^6} |p - q|^a \bigl[n(p)n(q) - \overline{\alpha(p)}\alpha(q)\bigr]\,\frac{dp\,dq}{(2\pi)^6}}.$$
- **Theorem 3B (Universal $p$-Wave Cooper Instability).**
  For every $a \in (0, 2)$, $\inf_{(n,\alpha)} Q_{\mathrm{BCS}}(n, \alpha) < F(a)$, yielding a short self-contained proof that $A(a) < F(a)$ on all of $(0, 2)$.
- **Theorem 3C (Closed-Form Multi-Shell Rational BCS Certificate).**
  For all $a \in (0, 0.748615]$,
  $$A(a) < \min\bigl(P(a), F(a)\bigr).$$
  The certification on $[0.74854895, 0.748615]$ uses an explicit 32-shell rational chiral $\sin^2\theta$ BCS trial state evaluated through exact closed-form elementary shell kernels $B_0, B_1$ and the exact $\ell = 2$ Bochner Hardy constant $H_7(3+a)$ in 50-digit interval arithmetic (`mpmath.iv`), extending the certified $A(a) < P(a)$ interval more than $250{,}000\times$ further past $a_c$ than $0.74854896$ (with margin $P(0.74854896) - Q_{\mathrm{cert}}(0.74854896) \ge 5.1868 \times 10^{-4}$). An independent zero-anisotropy ($V_2 \equiv 0$) pure-radial chiral $e^{i\phi}$ certificate independently establishes $A(a) < P(a)$ on $(0, 0.74859]$.

---

## 2. Exact $a \to 0^+$ Limit (Proof of Theorem 1)

Since $A(a) \le F(a)$ for all $a \in (0, 2)$ (by the filled Fermi ball, or Theorem 3A with $n = \mathbf{1}_{|p|\le 1}$, $\alpha = 0$) and $\lim_{a \to 0^+} F(a)/a = \frac{3\pi}{2}$, we immediately have $\limsup_{a \to 0^+} A(a)/a \le \frac{3\pi}{2}$. It remains to prove
$$\limsup_{a \to 0^+} \frac{a}{A(a)} \le \frac{2}{3\pi}.$$
Throughout this section, restrict to $a \in (0, 1/2)$, so $b = 3 + a \in (3, 7/2)$ and $s = b/2 \in (3/2, 7/4)$. All implicit constants in $\lesssim$ are **uniform in $a \in (0, 1/2)$** (never blowing up as $a \to 0^+$) unless an explicit factor of $a^{-1}$ is displayed.

### 2.1. Supercritical Fefferman–de la Llave Decomposition and Electrostatic Inequality

**Lemma 1.1 (Supercritical Fefferman–de la Llave decomposition in $\mathbb{R}^3$).**
For every $b > 0$ and all $y, z \in \mathbb{R}^3$ ($y \neq z$),
$$\frac{1}{|y - z|^b} = c_b \int_0^\infty \frac{dr}{r^{4+b}} \int_{\mathbb{R}^3} da'\,\mathbf{1}_{B_r(a')}(y)\mathbf{1}_{B_r(a')}(z), \qquad c_b^{-1} = \frac{4 \cdot 2^b \pi}{b(b+1)(b+3)}.$$

*Proof.* By translation and rotation invariance and scaling $t = |y-z|/r \in (0, 2)$, the integral $\int_{\mathbb{R}^3} \mathbf{1}_{B_r(a')}(y)\mathbf{1}_{B_r(a')}(z)\,da'$ equals the intersection volume of two balls of radius $r$ at separation $d = |y-z|$, namely $r^3 \omega(d/r)$ where $\omega(t) = \frac{4\pi}{3}(1 - \frac{3}{4}t + \frac{1}{16}t^3)\mathbf{1}_{0 \le t \le 2}$. Substituting $r = d/t$, $dr/r^{4+b} = d^{-3-b} t^{2+b}\,dt$ gives
$$\int_0^\infty \frac{dr}{r^{4+b}} r^3 \omega(d/r) = d^{-b} \int_0^2 t^{b-1} \omega(t)\,dt = d^{-b} \cdot \frac{4\pi}{3}\left[\frac{2^b}{b} - \frac{3}{4}\frac{2^{b+1}}{b+1} + \frac{1}{16}\frac{2^{b+3}}{b+3}\right] = \frac{4 \cdot 2^b \pi}{b(b+1)(b+3)} d^{-b}. \quad \square$$

At $b = 3$, $c_3^{-1} = 4\pi/9 = |B_3|/3$, matching Visconti Eq. (35). On $b \in [3, 7/2]$, $c_b$ is smooth and uniformly bounded above and below.

Fix nuclear positions $R_L = (R_1, \dots, R_L) \in \mathbb{R}^{3L}$ ($L \ge 1$), set $\delta(y) := \min_{1 \le k \le L} |y - R_k|$ (1-Lipschitz), define the off-diagonal region
$$\Omega := \{(y, z) \in \mathbb{R}^3 \times \mathbb{R}^3 : |y - z| \ge \delta(y)/2 \text{ and } |y - z| \ge \delta(z)/2\},$$
and define the truncated supercritical direct energy of a nonnegative density $\rho \in L^1(\mathbb{R}^3)$ by
$$\widetilde D_b(\rho) := \frac{1}{2} \iint_{\Omega} \frac{\rho(y)\rho(z)}{|y - z|^b}\,dy\,dz.$$

**Lemma 1.2 (Supercritical electrostatic inequality, extending Visconti Prop. 2).**
For every $a \in (0, 1/2)$, $Z > 0$, $R_L \in \mathbb{R}^{3L}$, and nonnegative density $\rho$,
$$\sum_{k=1}^L \int_{\mathbb{R}^3} \frac{Z\rho(y)}{|y - R_k|^b}\,dy - \sum_{1 \le k < \ell \le L} \frac{Z^2}{|R_k - R_\ell|^b} \le \widetilde D_b(\rho) + C_1 \int_{\mathbb{R}^3} \rho(y)^{2+a/3}\,dy + C_1 (Z + 1)\int_{\mathbb{R}^3} \frac{\rho(y)}{\delta(y)^b}\,dy,$$
where $C_1 > 0$ is independent of $a \in (0, 1/2)$, $Z$, $L$, $R_L$, and $\rho$.

*Proof.* Following Visconti Section 4.1 verbatim with $d\varpi_b(r, a') = c_b r^{-4-b}\,dr\,da'$, let $m_r(a') = \int_{B_r(a')} \rho$ and $L_r(a') = \sum_{k=1}^L \mathbf{1}_{B_r(a')}(R_k)$. The elementary inequality $Z m L - \frac{1}{2} Z^2 L(L-1) \le (\frac{1}{2}m^2 + Z m)\mathbf{1}_{L \ge 1}$ yields
$$\sum_{k=1}^L \int \frac{Z\rho(y)}{|y - R_k|^b}\,dy - \sum_{k<\ell} \frac{Z^2}{|R_k - R_\ell|^b} \le \frac{1}{2}\int d\varpi_b\,m_r(a')^2 \mathbf{1}_{L_r(a') \ge 1} + Z\int d\varpi_b\,m_r(a')\mathbf{1}_{L_r(a') \ge 1}.$$
For the linear term, $y \in B_r(a')$ and $L_r(a') \ge 1$ imply $r \ge \delta(y)/2$, so integrating $a' \in B_r(y)$ and $r \ge \delta(y)/2$ gives
$$Z \int d\varpi_b\,m_r(a')\mathbf{1}_{L_r(a') \ge 1} \le Z c_b |B_1| \int_{\mathbb{R}^3} \rho(y) \int_{\delta(y)/2}^\infty \frac{dr}{r^{1+b}}\,dy = \frac{c_b |B_1| 2^b}{b} Z \int_{\mathbb{R}^3} \frac{\rho(y)}{\delta(y)^b}\,dy.$$
For the quadratic term, splitting $\mathbb{R}^3 \times \mathbb{R}^3 = \Omega \cup \Omega^c$ gives $\widetilde D_b(\rho)$ on $\Omega$. On $\Omega^c$, by symmetry we may assume $|y - z| < \delta(y)/2$; since $y, z \in B_r(a')$ and $L_r(a') \ge 1$ require $r \ge \delta(y)/2$, integrating $a' \in B_r(y)$ and $r \ge \delta(y)/2$ gives
$$\frac{1}{2} \iint_{\Omega^c} \rho(y)\rho(z) \int_{\delta(y)/2}^\infty \frac{c_b\,dr}{r^{4+b}} |B_r(y) \cap B_r(z)|\,dy\,dz \lesssim \int_{\mathbb{R}^3} \frac{\rho(y)}{\delta(y)^b} \left(\int_{|z-y| < \delta(y)/2} \rho(z)\,dz\right) dy.$$
Using $\rho(y)\rho(z) \le \frac{1}{2}(\rho(y)^2 + \rho(z)^2)$ and noting that $|y - z| < \delta(y)/2$ implies $\frac{1}{2}\delta(y) \le \delta(z) \le \frac{3}{2}\delta(y)$, both halves reduce to $\lesssim \int_{\mathbb{R}^3} \rho(y)^2 \delta(y)^{-a}\,dy$. Finally, by exact Hölder/Young interpolation with exponents $\theta_1 = \frac{3}{3+a}$ and $1 - \theta_1 = \frac{a}{3+a}$,
$$\rho^2 \delta^{-a} = \bigl(\rho^{2+a/3}\bigr)^{\frac{3}{3+a}} \bigl(\rho \delta^{-(3+a)}\bigr)^{\frac{a}{3+a}} \le \frac{3}{3+a}\rho^{2+a/3} + \frac{a}{3+a}\rho \delta^{-b} \le \rho^{2+a/3} + \rho \delta^{-b},$$
with uniform constant $1$ independent of $a > 0$. $\square$

### 2.2. Uniform Supercritical Smearing and Sharp Split of $\widetilde D_b(\bar\rho)$

Let $\{\chi_u\}_{u \in \mathbb{R}^3}$ be the smooth localizing family associated to the 1-Lipschitz function $\lambda = \delta$ with sufficiently small fixed $\eta \in (0, 1/8)$ as in Visconti Proposition 3, satisfying $\int_{\mathbb{R}^3} \chi_u(y)^2\,du = 1$ for all $y \in \mathbb{R}^3$, $\operatorname{supp}\chi_u \subset B(u, \eta\delta(u))$, and $\chi_u(y) \lesssim \delta(u)^{-3/2}$, and define the smeared density
$$\bar\rho(u) := \int_{\mathbb{R}^3} \chi_u(y)^2 \rho(y)\,dy.$$

**Lemma 1.3 (Supercritical smearing estimate, extending Visconti Lemma 4).**
For all $a \in (0, 1/2)$,
$$\bigl|\widetilde D_b(\rho) - \widetilde D_b(\bar\rho)\bigr| \le C_2 \int_{\mathbb{R}^3} \rho(y)^{2+a/3}\,dy + C_2 \int_{\mathbb{R}^3} \frac{\rho(y)}{\delta(y)^b}\,dy,$$
where $C_2 > 0$ is independent of $a \in (0, 1/2)$, $L$, $R_L$, and $\rho$.

*Proof.* Exactly as in Visconti Section 4.3, because $\operatorname{supp}\chi_u \subset B(u, \eta\delta(u))$ and $(y, z) \in \Omega$ has $|y - z| \ge \frac{1}{2}\max(\delta(y), \delta(z))$, moving $y \mapsto u$ and $z \mapsto v$ inside the $\eta\delta$-balls changes $|y - z|^{-b}$ by at most $O(\frac{\delta(y) + \delta(z)}{|y - z|^{b+1}})$ on $\Omega$, while boundary mismatches near $\partial\Omega$ have $|y - z| \simeq \max(\delta(y), \delta(z))$. Symmetrizing in $(y, z)$ and integrating over $z$ in dyadic shells around $y$ starting at $|y - z| \simeq \delta(y)$ yields (with $M\rho$ the centered Hardy–Littlewood maximal function of $\rho$)
$$\bigl|\widetilde D_b(\rho) - \widetilde D_b(\bar\rho)\bigr| \lesssim \int_{\mathbb{R}^3} \rho(y) \delta(y) \int_{|y - z| \ge c\delta(y)} \frac{\rho(z)}{|y - z|^{b+1}}\,dz\,dy \lesssim \int_{\mathbb{R}^3} \rho(y)\,\delta(y)^{-a}\,(M\rho)(y)\,dy,$$
where the dyadic shell sum $\sum_{k \ge 0} 2^{-k(b+1-3)} = \sum_{k \ge 0} 2^{-k(1+a)} \le 2$ is **uniform in $a \ge 0$**. Now apply Hölder's inequality with $p = 2 + \frac{a}{3} = \frac{6+a}{3}$ and dual exponent $q = \frac{p}{p-1} = \frac{6+a}{3+a}$, followed by the Hardy–Littlewood maximal theorem $\|M\rho\|_{L^p} \le C_{\mathrm{HL}} \|\rho\|_{L^p}$ (uniform on $p \in [2, 13/6]$):
$$\int_{\mathbb{R}^3} \rho\,\delta^{-a}\,(M\rho) \le \|M\rho\|_{L^p} \left(\int_{\mathbb{R}^3} \rho^q \delta^{-aq}\right)^{1/q} \le C_{\mathrm{HL}} \left(\int \rho^p\right)^{1/p} \left(\int \rho^q \delta^{-aq}\right)^{1/q}.$$
Using the exact algebraic identity (with $\theta_2 = \frac{9}{(3+a)^2} \in (0, 1)$, $1 - \theta_2 = \frac{a(6+a)}{(3+a)^2}$):
$$\rho^q \delta^{-aq} = \bigl(\rho^p\bigr)^{\theta_2} \bigl(\rho \delta^{-b}\bigr)^{1 - \theta_2},$$
Hölder's inequality gives
$$\left(\int \rho^q \delta^{-aq}\right)^{1/q} \le \left(\int \rho^p\right)^{\theta_2 / q} \left(\int \rho \delta^{-b}\right)^{(1-\theta_2)/q}.$$
Combining exponents gives $\frac{1}{p} + \frac{\theta_2}{q} = \frac{3}{6+a} + \frac{9}{(3+a)(6+a)} = \frac{3}{3+a}$ and $\frac{1-\theta_2}{q} = \frac{a}{3+a}$, which sum to $1$. Young's inequality immediately yields
$$\int_{\mathbb{R}^3} \rho\,\delta^{-a}\,(M\rho) \le C_{\mathrm{HL}} \left(\frac{3}{3+a}\int \rho^{2+a/3} + \frac{a}{3+a}\int \rho\delta^{-b}\right) \le C_{\mathrm{HL}}\left(\int \rho^{2+a/3} + \int \rho\delta^{-b}\right). \quad \square$$

**Lemma 1.4 (Sharp $\kappa = 1$ symmetric split of $\widetilde D_b(\bar\rho)$).**
For every $a \in (0, 1/2)$ and every nonnegative measurable $\bar\rho$,
$$\widetilde D_b(\bar\rho) \le \frac{2\pi}{a} \int_{\mathbb{R}^3} \bar\rho(y)^{2 + a/3}\,dy + \frac{4\pi \cdot 2^b}{b} \int_{\mathbb{R}^3} \frac{\bar\rho(y)}{\delta(y)^b}\,dy.$$

*Proof.* Partition $\Omega = \Omega_1 \cup (\Omega \setminus \Omega_1)$, where
$$\Omega_1 := \bigl\{(y, z) \in \Omega : |y - z| \ge \max\bigl(\bar\rho(y)^{-1/3}, \bar\rho(z)^{-1/3}\bigr)\bigr\}.$$
On $\Omega_1$, using $\bar\rho(y)\bar\rho(z) \le \frac{1}{2}(\bar\rho(y)^2 + \bar\rho(z)^2)$ and symmetry in $(y, z)$:
$$\frac{1}{2}\iint_{\Omega_1} \frac{\bar\rho(y)\bar\rho(z)}{|y - z|^{3+a}}\,dy\,dz \le \frac{1}{2} \int_{\mathbb{R}^3} \bar\rho(y)^2 \left(\int_{|z - y| \ge \bar\rho(y)^{-1/3}} \frac{dz}{|y - z|^{3+a}}\right) dy = \frac{1}{2} \cdot \frac{4\pi}{a} \int_{\mathbb{R}^3} \bar\rho(y)^{2 + a/3}\,dy.$$
On $\Omega \setminus \Omega_1$, either $|y - z| < \bar\rho(y)^{-1/3}$ (so $\bar\rho(y) < |y - z|^{-3}$) or $|y - z| < \bar\rho(z)^{-1/3}$ (so $\bar\rho(z) < |y - z|^{-3}$). By union bound and symmetry in $(y, z)$, using $|y - z| \ge \delta(z)/2$ on $\Omega$:
$$\frac{1}{2}\iint_{\Omega \setminus \Omega_1} \frac{\bar\rho(y)\bar\rho(z)}{|y - z|^{3+a}}\,dy\,dz \le \int_{\mathbb{R}^3} \bar\rho(z) \left(\int_{|y - z| \ge \delta(z)/2} \frac{dy}{|y - z|^{6+a}}\right) dz = \frac{4\pi}{3+a} \int_{\mathbb{R}^3} \frac{\bar\rho(z)}{(\delta(z)/2)^{3+a}}\,dz = \frac{4\pi \cdot 2^b}{b} \int_{\mathbb{R}^3} \frac{\bar\rho(z)}{\delta(z)^b}\,dz. \quad \square$$

### 2.3. Supercritical Corollary 10 and Completion of Theorem 1

For $s \in [3/2, 7/4]$ ($a \in (0, 1/2)$), three ingredients from Visconti (`arXiv:2612.15229v1`) hold with **constants uniform in $a \in (0, 1/2)$** (since $s = 3/2$ lies strictly below the $s = 5/2$ singularity of the 1-body odd Hardy inequality):
1. **Thomas–Fermi approximation (Visconti Prop. 5):** For every $\varepsilon \in (0, 1)$ and $M$-fermion density matrix $\gamma$ with density $\rho$,
   $$c_{3, s}^{\mathrm{TF}} \int_{\mathbb{R}^3} \bar\rho(y)^{2+a/3}\,dy \le (1 + \varepsilon) \operatorname{Tr}((-\Delta)^s \gamma) + C_{\varepsilon} \int_{\mathbb{R}^3} \frac{\rho(y)}{\delta(y)^b}\,dy,$$
   where $c_{3, s}^{\mathrm{TF}} = \frac{(4\pi)^s}{1 + 2s/3} \Gamma(5/2)^{2s/3}$ satisfies $\lim_{a \to 0^+} c_{3, (3+a)/2}^{\mathrm{TF}} = c_{3, 3/2}^{\mathrm{TF}} = 3\pi^2$, and $C_\varepsilon$ is uniform on $s \in [3/2, 7/4]$.
2. **Lieb–Thirring inequality (Visconti Lemma 7):** $\int_{\mathbb{R}^3} \rho^{2+a/3} \le C_{\mathrm{LT}} \operatorname{Tr}((-\Delta)^s \gamma)$ with $C_{\mathrm{LT}}$ uniform on $s \in [3/2, 7/4]$.
3. **Nearest-neighbor bound (Visconti Prop. 9) and generalized Corollary 10:** Let $\tau_i = \min_{j \neq i} |x_i - x_j|$ and let $\tau_{i, j}$ be the distance from $x_i$ to its $j$-th nearest neighbor. Visconti Prop. 9 gives $\sum_{i=1}^N \langle \Psi, \tau_i^{-b} \Psi\rangle \le C_{\mathrm{nn}} K_N(\Psi)$ with $C_{\mathrm{nn}}$ uniform on $s \in [3/2, 7/4]$ (the odd 3D Hardy constant $C_{3, s} = \frac{1}{2} P(a) \in [1.5, 16/\pi]$ is uniformly bounded below on $a \in [0, 1/2]$).

**Lemma 1.5 (Supercritical Corollary 10).**
For all $a \in (0, 1/2)$, $L, M \ge 1$ with $N = L + M$, and $\Psi \in H^s_{\mathrm{as}}((\mathbb{R}^3)^N)$,
$$\int_{\mathbb{R}^{3L}} dR_L \int_{\mathbb{R}^{3M}} dY_M \sum_{i=1}^M \frac{|\Psi(Y_M, R_L)|^2}{\delta(y_i)^b} \le C_3 \frac{L}{N}\left(1 + \ln\frac{N}{L}\right) K_N(\Psi),$$
with $C_3 > 0$ uniform in $a \in (0, 1/2)$, $L$, and $M$.

*Proof.* Averaging over all $\binom{N}{L}$ splits gives $\binom{N}{L}^{-1}\sum_{|I|=L}\sum_{i\notin I}\delta_I(x_i)^{-b} = \sum_{j=1}^{N-L} a_j \sum_{i=1}^N \tau_{i, j}^{-b}$ with $a_j = \binom{N}{L}^{-1}\binom{N-j-1}{L-1} \le \frac{L}{N} e^{-L(j-1)/(2N)}$ (Visconti Section 5.2). Let $J_i$ be the set of indices of the $j$ nearest neighbors of $x_i$. Since the open balls $B(x_k, \tau_k/2)$ ($k \in J_i$) are pairwise disjoint and contained in $B(x_i, \frac{3}{2}\tau_{i, j})$, volume comparison gives $\sum_{k \in J_i} \tau_k^3 \le 27 \tau_{i, j}^3$. Applying Hölder's inequality with exponents $\frac{3+b}{b}$ and $\frac{3+b}{3}$:
$$j = \sum_{k \in J_i} \bigl(\tau_k^3\bigr)^{\frac{b}{3+b}} \bigl(\tau_k^{-b}\bigr)^{\frac{3}{3+b}} \le \bigl(27 \tau_{i, j}^3\bigr)^{\frac{b}{3+b}} \left(\sum_{k \in J_i} \tau_k^{-b}\right)^{\frac{3}{3+b}} \implies \tau_{i, j}^{-b} \le \frac{27^{1 + a/3}}{j^{2 + a/3}} \sum_{k \in J_i} \tau_k^{-b}.$$
By Visconti's cone covering of $\mathbb{R}^3$ (each $k$ lies in at most $C_{\mathrm{cone}} j$ sets $J_i$), summing over $i = 1, \dots, N$ yields
$$\sum_{i=1}^N \tau_{i, j}^{-b} \le \frac{C_{\mathrm{cone}} 27^{1+a/3}}{j^{1+a/3}} \sum_{k=1}^N \tau_k^{-b} \le \frac{C_{\mathrm{cone}} 27^2}{j} \sum_{k=1}^N \tau_k^{-b}.$$
Multiplying by $a_j \le \frac{L}{N} e^{-L(j-1)/(2N)}$, summing over $j \ge 1$ using $\sum_{j \ge 1} j^{-1} e^{-L(j-1)/(2N)} \lesssim 1 + \ln(N/L)$, and applying Visconti Prop. 9 proves Lemma 1.5. $\square$

*Proof of Theorem 1.* Fix $a \in (0, 1/4)$ and $\varepsilon \in (0, 1)$. For $N$ sufficiently large, set $L = \lfloor a^{1/2} N \rfloor$, $M = N - L$, and $Z = M / L$. By permutation symmetry (Visconti Eq. (33)):
$$V_N(\Psi) = \frac{N(N-1)}{2 Z L M - Z^2 L(L-1)} \int_{\mathbb{R}^{3L}} dR_L \int_{\mathbb{R}^{3M}} dY_M \left(\sum_{i=1}^M \sum_{k=1}^L \frac{Z}{|y_i - R_k|^b} - \sum_{1 \le k < \ell \le L} \frac{Z^2}{|R_k - R_\ell|^b}\right) |\Psi(Y_M, R_L)|^2.$$
Notice $2 Z L M - Z^2 L(L-1) = M^2(1 + L^{-1}) > M^2$. For almost every $R_L$, applying Lemmas 1.2, 1.3, and 1.4, then Visconti Prop. 5 (and $\int \bar\rho \delta^{-b} \lesssim \int \rho \delta^{-b}$) and Lieb–Thirring to the $M$-electron slice $\Psi(\cdot, R_L)$ gives
$$\int_{\mathbb{R}^{3M}} dY_M \left(\sum_{i, k} \frac{Z}{|y_i - R_k|^b} - \sum_{k<\ell} \frac{Z^2}{|R_k - R_\ell|^b}\right) |\Psi|^2 \le \left(\frac{2\pi(1+\varepsilon)}{a\, c_{3, s}^{\mathrm{TF}}} + C_4\right) \operatorname{Tr}((-\Delta)^s \gamma_{R_L}) + C_{5, \varepsilon}\left(Z + a^{-1}\right) \int_{\mathbb{R}^3} \frac{\rho_{R_L}(y)}{\delta(y)^b}\,dy,$$
where $C_4$ and $C_{5, \varepsilon}$ are independent of $a \in (0, 1/4)$, $N$, $L$, $M$, and $Z$. Integrating over $R_L$, noting $\int dR_L \operatorname{Tr}((-\Delta)^s \gamma_{R_L}) = \frac{M}{N} K_N(\Psi)$, and applying Lemma 1.5 gives
$$\frac{V_N(\Psi)}{K_N(\Psi)} \le \frac{N-1}{M}\left(\frac{2\pi(1+\varepsilon)}{a\,c_{3, s}^{\mathrm{TF}}} + C_4\right) + \frac{N(N-1)}{M^2} C_{5, \varepsilon} C_3 (Z + a^{-1}) \frac{L}{N}\left(1 + \ln\frac{N}{L}\right).$$
Multiply both sides by $a$ and let $N \to \infty$ at fixed $a \in (0, 1/4)$ (so $L/N \to a^{1/2}$, $M/N \to 1 - a^{1/2}$, $Z \to a^{-1/2}(1 - a^{1/2})$):
$$\frac{a}{A(a)} \le \frac{1}{1 - a^{1/2}}\left(\frac{2\pi(1+\varepsilon)}{c_{3, s}^{\mathrm{TF}}} + C_4 a\right) + \frac{C_{5, \varepsilon} C_3}{(1 - a^{1/2})^2}\bigl((1 - a^{1/2}) a + a^{1/2}\bigr)\left(1 + \frac{1}{2}\ln\frac{1}{a}\right).$$
Letting $a \to 0^+$ (using $c_{3, (3+a)/2}^{\mathrm{TF}} \to 3\pi^2$) yields $\limsup_{a \to 0^+} \frac{a}{A(a)} \le \frac{2\pi(1+\varepsilon)}{3\pi^2} = \frac{2(1+\varepsilon)}{3\pi}$. Letting $\varepsilon \to 0^+$ completes the proof of Theorem 1. $\square$

---

## 3. Uniform Endpoint Second-Nearest-Neighbor Inequality (Proof of Theorem 2A)

For a smooth open domain $\Omega \subset \mathbb{R}^3$ and $s = 2 + \sigma$ with $\sigma \in (0, 1)$, recall the regional fractional Sobolev seminorm (Visconti Eq. (11)):
$$\|u\|_{\dot H^s(\Omega)}^2 := \langle u, (-\Delta)^s|_\Omega u\rangle := C_{3, \sigma} \sum_{|\alpha| = 2} \frac{2}{\alpha!} \iint_{\Omega \times \Omega} \frac{|\partial^\alpha u(x) - \partial^\alpha u(y)|^2}{|x - y|^{3 + 2\sigma}}\,dx\,dy, \qquad C_{3, \sigma} = \frac{2^{2\sigma - 1} \Gamma(3/2 + \sigma)}{\pi^{3/2} |\Gamma(-\sigma)|}.$$
When $\Omega = \mathbb{R}^3$, $\|u\|_{\dot H^s(\mathbb{R}^3)}^2 = \int_{\mathbb{R}^3} |p|^{2s} |\widehat u(p)|^2\,dp$. Notice two crucial properties on the compact endpoint interval $s \in [9/4, 5/2]$ (i.e., $\sigma \in [1/4, 1/2]$):
- **Superadditivity over disjoint domains:** For any pairwise disjoint open domains $\{B_k\}$ in $\mathbb{R}^3$, $\sum_k \|u\|_{\dot H^s(B_k)}^2 \le \|u\|_{\dot H^s(\mathbb{R}^3)}^2$, since $\bigsqcup_k (B_k \times B_k) \subset \mathbb{R}^3 \times \mathbb{R}^3$.
- **Uniform monotonicity of seminorms on the unit ball $B_1$:** Because $C_{3, \sigma}$ is smooth and strictly positive on $[1/4, 1/2]$ ($C_{3, 1/2} = \frac{1}{2\pi^2} > 0$) and $|x - y| \le 2$ for $x, y \in B_1$, there exists a universal constant $C_* > 0$ such that for all $s \in [9/4, 5/2]$ and all $u \in H^s(B_1)$,
  $$\|u\|_{\dot H^{9/4}(B_1)}^2 \le \frac{C_{3, 1/4}}{C_{3, \sigma}} 2^{2(\sigma - 1/4)} \|u\|_{\dot H^s(B_1)}^2 \le C_* \|u\|_{\dot H^s(B_1)}^2. \tag{3.1}$$

### 3.1. Self-Contained Uniform Cutoff Estimate on $B_1$ ($s \in [9/4, 5/2]$)

**Lemma 2.1 (Sharp uniform cutoff lemma on $B_1$).**
Let $\chi \in C_c^\infty(B_1)$ satisfy $0 \le \chi \le 1$. For every $\varepsilon > 0$, there exists $C_{\chi, \varepsilon} > 0$ (depending only on $\chi$ and $\varepsilon$, **independent of $s \in [9/4, 5/2]$**) such that for every $s \in [9/4, 5/2]$ and $u \in H^s(B_1)$,
$$\|\chi u\|_{\dot H^s(\mathbb{R}^3)}^2 \le (1 + \varepsilon) \|u\|_{\dot H^s(B_1)}^2 + C_{\chi, \varepsilon} \|u\|_{H^2(B_1)}^2. \tag{3.2}$$
Furthermore, there exists $C_{\chi}' > 0$ (independent of $s \in [9/4, 5/2]$) such that
$$\|\chi u\|_{\dot H^s(\mathbb{R}^3)}^2 \le 2 \|u\|_{\dot H^s(B_1)}^2 + C_\chi' \|u\|_{L^2(B_1)}^2. \tag{3.3}$$

*Proof.* Let $d_0 := \operatorname{dist}(\operatorname{supp}\chi, \partial B_1) > 0$. Write $\|\chi u\|_{\dot H^s(\mathbb{R}^3)}^2$ via the double integral on $\mathbb{R}^3 \times \mathbb{R}^3$ and split into $B_1 \times B_1$, $\operatorname{supp}\chi \times B_1^c$, and $B_1^c \times \operatorname{supp}\chi$ (the integrand vanishes on $B_1^c \times B_1^c$).
On $\operatorname{supp}\chi \times B_1^c$, $|x - y| \ge d_0$, so $\int_{B_1^c} |x - y|^{-3-2\sigma}\,dy \le \frac{4\pi}{2\sigma d_0^{2\sigma}} \le \frac{8\pi}{d_0}$ uniformly for $\sigma \in [1/4, 1/2]$. Hence the off-ball contribution is bounded by $C_\chi \|u\|_{H^2(B_1)}^2$.
On $B_1 \times B_1$, expand $\partial^\alpha(\chi u) = \chi \partial^\alpha u + R_\alpha(u)$ for $|\alpha| = 2$, where $R_\alpha(u) = \sum_{\beta < \alpha} \binom{\alpha}{\beta} (\partial^{\alpha-\beta}\chi)(\partial^\beta u)$ involves only derivatives of $u$ of order $|\beta| \le 1$. Applying $(A + B)^2 \le (1 + \tilde\varepsilon) A^2 + (1 + \tilde\varepsilon^{-1}) B^2$ twice:
$$|\partial^\alpha(\chi u)(x) - \partial^\alpha(\chi u)(y)|^2 \le (1 + \tilde\varepsilon)^2 |\chi(x)|^2 |\partial^\alpha u(x) - \partial^\alpha u(y)|^2 + C_{\tilde\varepsilon}\Bigl(|\chi(x) - \chi(y)|^2 |\partial^\alpha u(y)|^2 + |R_\alpha(u)(x) - R_\alpha(u)(y)|^2\Bigr).$$
Since $0 \le \chi \le 1$, the first term integrates to at most $(1 + \tilde\varepsilon)^2 \|u\|_{\dot H^s(B_1)}^2$. For the second term, $|\chi(x) - \chi(y)| \le \|\nabla \chi\|_\infty |x - y|$ and $\int_{B_1} |x - y|^{2 - (3+2\sigma)}\,dx \le \frac{4\pi \cdot 2^{2-2\sigma}}{2-2\sigma} \le 8\pi$ uniformly on $\sigma \in [1/4, 1/2]$, giving $\lesssim_\chi \|u\|_{H^2(B_1)}^2$. For the third term, each summand $\psi \partial^\beta u$ ($|\beta| \le 1$) lies in $H^1(B_1)$ with $\|\psi \partial^\beta u\|_{H^1(B_1)} \lesssim_\chi \|u\|_{H^2(B_1)}$; using a fixed continuous extension operator $T_1 : H^1(B_1) \to H^1(\mathbb{R}^3)$ and $|\xi|^{2\sigma} \le 1 + |\xi|^2$ yields $\|R_\alpha(u)\|_{\dot H^\sigma(B_1)}^2 \le \|T_1 R_\alpha(u)\|_{\dot H^\sigma(\mathbb{R}^3)}^2 \lesssim_\chi \|u\|_{H^2(B_1)}^2$ uniformly on $\sigma \in [1/4, 1/2]$. Choosing $(1 + \tilde\varepsilon)^2 = 1 + \varepsilon$ gives (3.2).
To obtain (3.3), apply the standard Ehrling compactness inequality for the fixed embedding $H^{9/4}(B_1) \hookrightarrow H^2(B_1) \hookrightarrow L^2(B_1)$: for any $\tilde\delta > 0$, $\|u\|_{H^2(B_1)}^2 \le \tilde\delta \|u\|_{\dot H^{9/4}(B_1)}^2 + K_{\tilde\delta} \|u\|_{L^2(B_1)}^2 \le \tilde\delta C_* \|u\|_{\dot H^s(B_1)}^2 + K_{\tilde\delta} \|u\|_{L^2(B_1)}^2$ by (3.1). Inserting this into (3.2) with $\varepsilon = 1/2$ and $\tilde\delta = (2 C_* C_{\chi, 1/2})^{-1}$ gives (3.3). $\square$

### 3.2. Three-Body 6D Hardy Inequality

**Lemma 2.2 (Three-body 6D Hardy inequality).**
For every $s \in [3/2, 5/2]$ and every $w \in H^s_{\mathrm{as}}(\mathbb{R}^9)$ (antisymmetric in $(y, z_1, z_2) \in (\mathbb{R}^3)^3$),
$$\iiint_{\mathbb{R}^9} \frac{|w(y, z_1, z_2)|^2}{\max(|y - z_1|, |y - z_2|)^{2s}}\,dy\,dz_1\,dz_2 \le \frac{6^s}{H_6(2s)} \iiint_{\mathbb{R}^9} |(-\Delta_y)^{s/2} w(y, z_1, z_2)|^2\,dy\,dz_1\,dz_2,$$
where $H_6(2s) := 2^{2s}\left(\frac{\Gamma((6+2s)/4)}{\Gamma((6-2s)/4)}\right)^2$ is the sharp 6D Hardy constant, satisfying $\min_{s \in [3/2, 5/2]} H_6(2s) = H_6(5) = \frac{441}{8}\left(\frac{\Gamma(3/4)}{\Gamma(1/4)}\right)^2 > 6.297 > 0$.

*Proof.* Introduce Jacobi coordinates $R_{\mathrm{cm}} = \frac{y + z_1 + z_2}{3}$, $u = z_1 - y$, $v = z_2 - y$. The Jacobian determinant is $1$. In momentum space, the conjugate variables $(P_{\mathrm{cm}}, q_u, q_v)$ satisfy $q_u = \frac{2 p_{z_1} - p_y - p_{z_2}}{3}$ and $q_v = \frac{2 p_{z_2} - p_y - p_{z_1}}{3}$, and obey the exact identity
$$|p_y|^2 + |p_{z_1}|^2 + |p_{z_2}|^2 - (|q_u|^2 + |q_v|^2) = \frac{1}{3}|p_y + p_{z_1} + p_{z_2}|^2 + \frac{1}{9}|2 p_y - p_{z_1} - p_{z_2}|^2 \ge 0.$$
Hence, by convexity of $t \mapsto t^s$ ($s \ge 1$), $(|q_u|^2 + |q_v|^2)^s \le 3^{s-1}(|p_y|^{2s} + |p_{z_1}|^{2s} + |p_{z_2}|^{2s})$. In position space, $\max(|y - z_1|, |y - z_2|)^{-2s} \le 2^s (|u|^2 + |v|^2)^{-s}$. Because $2s \le 5 < 6$, the standard sharp 6D fractional Hardy inequality holds for every $H^s(\mathbb{R}^6)$ function (with constant $H_6(2s) > 0$ even at the endpoint $s = 5/2$!). Applying it in $(u, v) \in \mathbb{R}^6$ at fixed $R_{\mathrm{cm}}$, integrating over $R_{\mathrm{cm}}$, applying Plancherel, and using $S_3$-symmetry of $|\widehat w(p_y, p_{z_1}, p_{z_2})|^2$ to replace $|p_y|^{2s} + |p_{z_1}|^{2s} + |p_{z_2}|^{2s}$ by $3 |p_y|^{2s}$ yields the prefactor $\frac{2^s \cdot 3^{s-1} \cdot 3}{H_6(2s)} = \frac{6^s}{H_6(2s)}$. $\square$

### 3.3. Proof of Theorem 2A

*Case $3 \le N \le 11$.* For each $i \in \{1, \dots, N\}$, $\tau_{i, 2}(X)^{-2s} \le \sum_{\{j, k\} \subset \{1,\dots,N\}\setminus\{i\}} \max(|x_i - x_j|, |x_i - x_k|)^{-2s}$. Applying Lemma 2.2 to each triple $(x_i, x_j, x_k)$ (holding the other $N - 3$ coordinates fixed) and summing over $i$ gives
$$\sum_{i=1}^N \langle \Psi, \tau_{i, 2}^{-2s} \Psi\rangle \le \binom{N - 1}{2} \frac{6^s}{H_6(2s)} K_N(\Psi) \le 45 \frac{6^{5/2}}{H_6(5)} K_N(\Psi).$$

*Case $N \ge 12$.* Fix $s \in [9/4, 5/2]$, set $L = \lfloor N/2 \rfloor \ge 6$ and $M = N - L \ge 6$, and split the coordinates into $L$ "nuclei" $R = (R_1, \dots, R_L)$ and $M$ "electrons" $Y = (y_1, \dots, y_M)$. For generic (distinct) $R$, denote by $\delta^{(2)}(y; R)$ the distance from $y$ to its second-nearest nucleus among $\{R_1, \dots, R_L\}$, and by $D_k^{(2)}(R)$ the distance from $R_k$ to its second-nearest distinct nucleus among $\{R_1, \dots, R_L\} \setminus \{R_k\}$.

Fix $\eta = 1/20$ and $\varepsilon = \eta / 30 = 1/600$. For each unordered nuclear pair $\{k, \ell\} \subset \{1, \dots, L\}$, set
$$\lambda_{k\ell}(x) := \min_{m \in \{1, \dots, L\} \setminus \{k, \ell\}} |x - R_m|,$$
which is 1-Lipschitz and **independent of $(y_i, R_k, R_\ell)$**. Define the collection of *clustered nuclear pairs*
$$\mathcal{P}(R) := \Bigl\{\{k, \ell\} : |R_k - R_\ell| < \eta \min\bigl(\lambda_{k\ell}(R_k), \lambda_{k\ell}(R_\ell)\bigr)\Bigr\}.$$
We verify three geometric facts:
1. **Vertex-disjointness of $\mathcal{P}(R)$:** If $\{k, \ell\}, \{k, \ell'\} \in \mathcal{P}(R)$ with $\ell \neq \ell'$, then $|R_k - R_\ell| < \eta \lambda_{k\ell}(R_k) \le \eta |R_k - R_{\ell'}| < \eta^2 \lambda_{k\ell'}(R_k) \le \eta^2 |R_k - R_\ell|$, contradiction.
2. **Disjointness of localization balls:** For $\{k, \ell\} \in \mathcal{P}(R)$, define the ball $B_{k\ell} := B\bigl(\frac{R_k + R_\ell}{2}, 2\eta \lambda_{k\ell}(R_k)\bigr)$ and the core $C_{k\ell} := \{y \in \mathbb{R}^3 : \max(|y - R_k|, |y - R_\ell|) \le \varepsilon \lambda_{k\ell}(R_k)\}$. If $z \in B_{k\ell} \cap B_{k'\ell'}$ for distinct pairs in $\mathcal{P}(R)$, then $|R_k - R_{k'}| \le 2.5\eta \lambda_{k\ell}(R_k) + 2.5\eta \lambda_{k'\ell'}(R_{k'})$; since $k' \notin \{k, \ell\}$ and $k \notin \{k', \ell'\}$, $\lambda_{k\ell}(R_k) + \lambda_{k'\ell'}(R_{k'}) \le 2|R_k - R_{k'}| \le 5\eta(\lambda_{k\ell}(R_k) + \lambda_{k'\ell'}(R_{k'}))$, impossible for $\eta = 1/20$. Moreover, for any $y \in C_{k\ell}$ and any $m \notin \{k, \ell\}$, $|y - R_m| \ge (1 - \varepsilon)\lambda_{k\ell}(R_k) > \varepsilon \lambda_{k\ell}(R_k) \ge \max(|y - R_k|, |y - R_\ell|)$, so $\delta^{(2)}(y; R) = \max(|y - R_k|, |y - R_\ell|)$ on $C_{k\ell}$.
3. **$S_3$-symmetric 3-body local exchange-hole bound:** Fix $\varphi \in C_c^\infty(\mathbb{R}^3)$ with $0 \le \varphi \le 1$, $\varphi(t) = 1$ on $|t| \le \eta/6$, and $\varphi(t) = 0$ on $|t| \ge \eta/3$, and define
   $$\chi_{k\ell}(y, z_1, z_2) := \int_{\mathbb{R}^3} \frac{du}{\lambda_{k\ell}(u)^3}\,\varphi\!\left(\frac{y - u}{\lambda_{k\ell}(u)}\right)\varphi\!\left(\frac{z_1 - u}{\lambda_{k\ell}(u)}\right)\varphi\!\left(\frac{z_2 - u}{\lambda_{k\ell}(u)}\right).$$
   By 1-Lipschitzness of $\lambda_{k\ell}$, $\chi_{k\ell}(y, R_k, R_\ell) = 0$ unless $|R_k - R_\ell| < \frac{2\eta/3}{1-\eta/3}\min(\lambda_{k\ell}(R_k), \lambda_{k\ell}(R_\ell)) < \eta \min(\lambda_{k\ell}(R_k), \lambda_{k\ell}(R_\ell))$ (so $\{k, \ell\} \in \mathcal{P}(R)$) and $|y - \frac{R_k+R_\ell}{2}| < 1.2\eta \lambda_{k\ell}(R_k)$ (so $\operatorname{supp}_y \chi_{k\ell}(\cdot, R_k, R_\ell) \subset \frac{3}{4} B_{k\ell}$), with scaled derivative bounds $|\partial_y^\alpha \chi_{k\ell}(y, R_k, R_\ell)| \lesssim_\alpha \lambda_{k\ell}(R_k)^{-|\alpha|}$. Conversely, if $y \in C_{k\ell}$, then $|R_k - R_\ell| \le 2\varepsilon \lambda_{k\ell}(R_k)$, so every $u \in B(R_k, \frac{\eta}{30}\lambda_{k\ell}(R_k))$ satisfies $|R_k - u|, |y - u|, |R_\ell - u| \le \frac{\eta}{10}\lambda_{k\ell}(R_k) < \frac{\eta}{6}\lambda_{k\ell}(u)$, giving $\chi_{k\ell}(y, R_k, R_\ell) \ge c_0 > 0$ uniformly on $C_{k\ell}$.

   Now fix $i \in \{1, \dots, M\}$, $\{k, \ell\}$, and all variables except $(y_i, R_k, R_\ell)$. Because $\Psi$ is antisymmetric and $\chi_{k\ell}$ is $S_3$-symmetric and independent of $(y_i, R_k, R_\ell)$ through $\lambda_{k\ell}$, the product $\chi_{k\ell}\Psi$ is antisymmetric in $(y_i, R_k, R_\ell)$. Applying Lemma 2.2 followed by the rescaled Lemma 2.1 (Eq. (3.3)) on the ball $B_{k\ell}$ (in $y_i$ alone, at fixed $(R_k, R_\ell)$) and summing over all $\{k, \ell\}$ (which only activate $\{k, \ell\} \in \mathcal{P}(R)$) gives, by superadditivity over the pairwise disjoint balls $\{B_{k\ell}\}_{\{k,\ell\} \in \mathcal{P}(R)}$,
   $$\int_{\mathbb{R}^{3N}} \sum_{i=1}^M \frac{\mathbf{1}_{\bigcup C_{k\ell}}(y_i)}{\delta^{(2)}(y_i; R)^{2s}} |\Psi|^2 \le C_0 \int_{\mathbb{R}^{3N}} \sum_{i=1}^M |(-\Delta_{y_i})^{s/2} \Psi|^2 + C_0 \int_{\mathbb{R}^{3N}} \sum_{i=1}^M \sum_{\{k,\ell\}\in\mathcal{P}(R)} \frac{\mathbf{1}_{B_{k\ell}}(y_i)}{\lambda_{k\ell}(R_k)^{2s}} |\Psi|^2, \tag{3.4}$$
   with $C_0 > 0$ uniform in $s \in [9/4, 5/2]$ and $N$.

4. **Lieb–Thirring bound on the residual 1-body potential:** For fixed $R$, define
   $$W_R(y) := \frac{\mathbf{1}_{\mathbb{R}^3 \setminus \bigcup C_{k\ell}}(y)}{\delta^{(2)}(y; R)^{2s}} + C_0 \sum_{\{k, \ell\} \in \mathcal{P}(R)} \frac{\mathbf{1}_{B_{k\ell}}(y)}{\lambda_{k\ell}(R_k)^{2s}}.$$
   Let $\Gamma_k^{(2)} := \{y \in \mathbb{R}^3 : |y - R_k| = \delta^{(2)}(y; R)\}$ (a.e. disjoint partition of $\mathbb{R}^3$). We claim that every $y \in \Gamma_k^{(2)} \setminus \bigcup C_{ab}$ satisfies $|y - R_k| \ge c_1 D_k^{(2)}(R)$ with $c_1 := \varepsilon/3$. Indeed, if $|y - R_k| < c_1 D_k^{(2)}(R)$ and $R_\ell$ ($\ell \neq k$) is a nearest nucleus to $y$, then $|y - R_\ell| \le |y - R_k| < c_1 D_k^{(2)}(R)$, so $|R_k - R_\ell| < 2 c_1 D_k^{(2)}(R) < D_k^{(2)}(R)$. Hence $R_\ell$ is the unique nearest nucleus to $R_k$, giving $\lambda_{k\ell}(R_k) = D_k^{(2)}(R)$ and $\lambda_{k\ell}(R_\ell) \ge (1 - 2 c_1) D_k^{(2)}(R)$. Thus $|R_k - R_\ell| < \frac{2c_1}{1 - 2c_1}\min(\lambda_{k\ell}(R_k), \lambda_{k\ell}(R_\ell)) < \eta \min(\lambda_{k\ell}(R_k), \lambda_{k\ell}(R_\ell))$, so $\{k, \ell\} \in \mathcal{P}(R)$ and $\max(|y - R_k|, |y - R_\ell|) < c_1 \lambda_{k\ell}(R_k) < \varepsilon \lambda_{k\ell}(R_k)$, meaning $y \in C_{k\ell}$, contradiction.

   Therefore, integrating $W_R^{1 + 3/(2s)}$ over $\mathbb{R}^3$ (noting $\lambda_{k\ell}(R_k) = D_k^{(2)}(R)$ for every $\{k, \ell\} \in \mathcal{P}(R)$) yields
   $$\int_{\mathbb{R}^3} W_R(y)^{1 + 3/(2s)}\,dy \lesssim \sum_{k=1}^L \int_{|z| \ge c_1 D_k^{(2)}(R)} |z|^{-2s - 3}\,dz + \sum_{\{k,\ell\}\in\mathcal{P}(R)} |B_{k\ell}| \lambda_{k\ell}(R_k)^{-2s - 3} \le C_3 \sum_{k=1}^L (D_k^{(2)}(R))^{-2s},$$
   uniformly in $s \in [9/4, 5/2]$. For any $\mu \in (0, \frac{1}{2C_0}]$, splitting $\sum_{i=1}^M (-\Delta_{y_i})^s = \mu C_0 \sum (-\Delta_{y_i})^s + (1 - \mu C_0) \sum (-\Delta_{y_i})^s$, applying (3.4) to the first part and the Lieb–Thirring inequality (Visconti Lemma 7, uniform constant $C_{\mathrm{LT}}$ on $s \in [9/4, 5/2]$) to $\frac{1}{2}\sum_{i=1}^M (-\Delta_{y_i})^s - \mu \sum_{i=1}^M W_R(y_i)$ on the $M$-fermion slice at fixed $R$, and integrating over $R$ yields
   $$\int_{\mathbb{R}^{3N}} \left(\sum_{i=1}^M |(-\Delta_{y_i})^{s/2}\Psi|^2 - \mu \sum_{i=1}^M \frac{|\Psi|^2}{\delta^{(2)}(y_i; R)^{2s}} + \nu \sum_{k=1}^L \frac{|\Psi|^2}{(D_k^{(2)}(R))^{2s}}\right) \ge 0, \tag{3.5}$$
   where $\nu := C_4 \mu^{1 + 3/(2s)}$ with $C_4$ uniform in $s \in [9/4, 5/2]$.

5. **Subset averaging:** Average (3.5) over all $\binom{N}{L}$ subsets $I \subset \{1, \dots, N\}$ of size $L = \lfloor N/2 \rfloor$. For every $k \in I$, $D_k^{(2)}(R_I) \ge \tau_{k, 2}(X)$, so the third term averages to at most $\frac{\nu L}{N} \sum_{k=1}^N \langle \Psi, \tau_{k, 2}^{-2s}\Psi\rangle$. For each $i \in \{1, \dots, N\}$, $\delta^{(2)}(x_i; R_I) = \tau_{i, 2}(X)$ whenever $i \notin I$ and both the first- and second-nearest neighbors of $x_i$ belong to $I$. The fraction of such subsets is $\frac{\binom{N-3}{L-2}}{\binom{N}{L}} = \frac{L(L-1)(N-L)}{N(N-1)(N-2)} \ge \frac{5}{48} > \frac{1}{10}$ for all $N \ge 12$. Hence
   $$\frac{M}{N} K_N(\Psi) \ge \left(\frac{\mu}{10} - \frac{\nu}{2}\right) \sum_{i=1}^N \langle \Psi, \tau_{i, 2}^{-2s} \Psi\rangle.$$
   Since $3/(2s) \ge 3/5 > 0$, choosing $\mu \in (0, \frac{1}{2C_0}]$ small enough that $\nu = C_4 \mu^{1+3/(2s)} \le \frac{\mu}{10}$ gives $\sum_{i=1}^N \langle \Psi, \tau_{i, 2}^{-2s}\Psi\rangle \le \frac{20}{\mu} K_N(\Psi)$ uniformly for all $N \ge 12$ and $s \in [9/4, 5/2]$. $\square$

---

## 4. Exact $a \to 2^-$ Limit (Proof of Theorem 2B)

Since $A(a) \le \kappa_2(a) = P(a)$ for all $a \in (0, 2)$, it suffices to prove that for every $\gamma > 0$ there exists $a_*(\gamma) \in (3/2, 2)$ such that $V_N(\Psi) \le \frac{1+\gamma}{P(a)} K_N(\Psi)$ for all $a \in (a_*(\gamma), 2)$, all $N \ge 2$, and all $\Psi \in H^s_{\mathrm{as}}((\mathbb{R}^3)^N)$.

### 4.1. Sharp Regional Two-Body Odd Hardy Lemma on $B_1 \times B_1$

**Lemma 2.3 (Sharp regional two-body odd Hardy lemma near $a \to 2^-$).**
For every $\theta \in (0, 1/4)$ and every $\delta > 0$, there exists $a_0(\theta, \delta) \in (3/2, 2)$ such that for all $a \in (a_0(\theta, \delta), 2)$ (writing $s = \frac{3+a}{2} \in (9/4, 5/2)$) and all $w \in H^s_{\mathrm{as}}(B_1 \times B_1)$,
$$\iint_{B_{1-\theta} \times B_{1-\theta}} \frac{|w(x_1, x_2)|^2}{|x_1 - x_2|^{3+a}}\,dx_1\,dx_2 \le \frac{1 + \delta}{P(a)}\left(\int_{B_1} \|w(\cdot, x_2)\|_{\dot H^s(B_1)}^2\,dx_2 + \int_{B_1} \|w(x_1, \cdot)\|_{\dot H^s(B_1)}^2\,dx_1\right) + \frac{\delta}{P(a)} \|w\|_{L^2(B_1 \times B_1)}^2. \tag{4.1}$$

*Proof.* Suppose for contradiction that there exist $a_n \to 2^-$ ($s_n = \frac{3+a_n}{2} \to \frac{5}{2}^-$) and $w_n \in H^{s_n}_{\mathrm{as}}(B_1 \times B_1)$ violating (4.1). Rescale $\tilde w_n := w_n / \sqrt{P(a_n)}$ so that
$$P(a_n) \iint_{B_{1-\theta}\times B_{1-\theta}} \frac{|\tilde w_n(x_1, x_2)|^2}{|x_1 - x_2|^{3+a_n}}\,dx_1\,dx_2 = 1, \tag{4.2}$$
while (abbreviating $E_s(u) := \int_{B_1} \|u(\cdot, x_2)\|_{\dot H^s(B_1)}^2\,dx_2 + \int_{B_1} \|u(x_1, \cdot)\|_{\dot H^s(B_1)}^2\,dx_1$)
$$E_{s_n}(\tilde w_n) \le \frac{1}{1+\delta} \qquad \text{and} \qquad \|\tilde w_n\|_{L^2(B_1 \times B_1)}^2 \le \frac{1}{\delta}. \tag{4.3}$$
By (3.1), $E_{9/4}(\tilde w_n) \le C_* E_{s_n}(\tilde w_n) \le C_*$. Applying a fixed continuous linear extension operator $T : H^{9/4}(B_1) \to H^{9/4}(\mathbb{R}^3)$ in both variables (tensor product $T \otimes T$) and $(|\xi_1|^2 + |\xi_2|^2)^{9/4} \le 2^{5/4}(|\xi_1|^{9/2} + |\xi_2|^{9/2})$ shows that $\{\tilde w_n\}$ is uniformly bounded in $H^{9/4}(B_1 \times B_1)$. By the Rellich–Kondrachov theorem, passing to a subsequence, $\tilde w_n \to \tilde w_\infty$ strongly in $H^2(B_1 \times B_1)$ and a.e. together with all partial derivatives up to order $2$. Writing $E_{s_n}(\tilde w_n)$ as the sum of $L^2(B_1^3)$ norms of the difference quotients
$$F_n^{(1, \alpha)}(x, y, x_2) := \sqrt{C_{3, \sigma_n} \frac{2}{\alpha!}} \frac{\partial_{x_1}^\alpha \tilde w_n(x, x_2) - \partial_{x_1}^\alpha \tilde w_n(y, x_2)}{|x - y|^{(3+2\sigma_n)/2}}$$
(and symmetrically $F_n^{(2, \alpha)}$), Fatou's lemma gives $\tilde w_\infty \in H^{5/2}_{\mathrm{as}}(B_1 \times B_1)$ with $E_{5/2}(\tilde w_\infty) \le \frac{1}{1+\delta}$, and moreover $F_n^{(j, \alpha)} \rightharpoonup F_\infty^{(j, \alpha)}$ weakly in $L^2(B_1^3)$ (bounded in $L^2$ plus a.e. convergence).

By extension, mollification, and antisymmetrization, choose a sequence $\psi_m \in C^\infty_{\mathrm{as}}(\overline{B_1} \times \overline{B_1})$ such that $\|\psi_m - \tilde w_\infty\|_{H^{5/2}(B_1 \times B_1)} \to 0$ as $m \to \infty$, and put $z_{n, m} := \tilde w_n - \psi_m$.
- Because $\psi_m$ is smooth and antisymmetric, $\psi_m(x_1, x_2) = 0$ on $x_1 = x_2$, so $|\psi_m(x_1, x_2)| \le \|\nabla \psi_m\|_\infty |x_1 - x_2|$. Hence for every fixed $m$:
  $$P(a_n) \iint_{B_1 \times B_1} \frac{|\psi_m(x_1, x_2)|^2}{|x_1 - x_2|^{3+a_n}}\,dx_1\,dx_2 \le \|\nabla \psi_m\|_\infty^2 P(a_n) \iint_{B_1 \times B_1} \frac{dx_1\,dx_2}{|x_1 - x_2|^{1+a_n}} \le C \|\nabla \psi_m\|_\infty^2 \frac{P(a_n)}{2 - a_n} = O_m(2 - a_n) \xrightarrow{n \to \infty} 0,$$
  because $P(a_n) \sim \frac{9\pi}{4}(2 - a_n)^2$. By Minkowski's inequality and (4.2), for every fixed $m$,
  $$\lim_{n \to \infty} P(a_n) \iint_{B_{1-\theta}\times B_{1-\theta}} \frac{|z_{n, m}(x_1, x_2)|^2}{|x_1 - x_2|^{3+a_n}}\,dx_1\,dx_2 = 1. \tag{4.4}$$
- Fix $\chi \in C_c^\infty(B_1)$ with $0 \le \chi \le 1$ and $\chi \equiv 1$ on $B_{1-\theta}$, and set $u_{n, m}(x_1, x_2) := \chi(x_1)\chi(x_2) z_{n, m}(x_1, x_2) \in H^{s_n}_{\mathrm{as}}(\mathbb{R}^6)$. Applying the sharp global two-body odd Hardy inequality on $\mathbb{R}^6$ (constant $P(a_n)$) and Lemma 2.1 (Eq. (3.2)) with $\varepsilon = \delta / 2$ in each variable (using $|\chi|^2 \le 1$ in the spectator variable) yields
  $$P(a_n) \iint_{B_{1-\theta}\times B_{1-\theta}} \frac{|z_{n, m}|^2}{|x_1 - x_2|^{3+a_n}} \le P(a_n) \iint_{\mathbb{R}^6} \frac{|u_{n, m}|^2}{|x_1 - x_2|^{3+a_n}} \le \bigl(1 + \tfrac{\delta}{2}\bigr) E_{s_n}(z_{n, m}) + C_{\chi, \delta} \|z_{n, m}\|_{H^2(B_1 \times B_1)}^2.$$
- Expanding $E_{s_n}(z_{n, m}) = E_{s_n}(\tilde w_n) - 2\operatorname{Re}\langle \tilde w_n, \psi_m\rangle_{E_{s_n}} + E_{s_n}(\psi_m)$ at fixed $m$: since $\psi_m \in C^\infty(\overline{B_1}\times\overline{B_1})$, the difference quotients of $\psi_m$ converge strongly in $L^2(B_1^3)$ as $n \to \infty$ (by dominated convergence, as $|x - y|^{2 - 3 - 2\sigma_n} \le 2|x - y|^{-2} \in L^1(B_1 \times B_1)$), while $F_n^{(j, \alpha)} \rightharpoonup F_\infty^{(j, \alpha)}$ weakly in $L^2(B_1^3)$. Taking $\limsup_{n \to \infty}$ at fixed $m$ using (4.3) and (4.4) gives
  $$1 \le \bigl(1 + \tfrac{\delta}{2}\bigr)\Bigl(\frac{1}{1+\delta} - 2\operatorname{Re}\langle \tilde w_\infty, \psi_m\rangle_{E_{5/2}} + E_{5/2}(\psi_m)\Bigr) + C_{\chi, \delta} \|\tilde w_\infty - \psi_m\|_{H^2(B_1 \times B_1)}^2.$$
- Finally, letting $m \to \infty$, $\|\tilde w_\infty - \psi_m\|_{H^2} \to 0$ and $-2\operatorname{Re}\langle \tilde w_\infty, \psi_m\rangle_{E_{5/2}} + E_{5/2}(\psi_m) \to -E_{5/2}(\tilde w_\infty) \le 0$, yielding $1 \le \frac{1 + \delta/2}{1 + \delta} < 1$, a contradiction. $\square$

### 4.2. Ball-Averaging Superadditivity and Completion of Theorem 2B

Fix $\gamma > 0$. For $N = 2$, $V_2(\Psi) \le P(a)^{-1} K_2(\Psi)$ holds identically. Let $N \ge 3$ and $a \in (3/2, 2)$ ($s \in (9/4, 5/2)$). Fix small parameters $\eta \in (0, 1/16)$ and $\theta \in (0, 1/8)$ to be chosen below, and set $\varepsilon := \frac{1}{4}\theta\eta$.

For $X = (x_1, \dots, x_N) \in \mathbb{R}^{3N}$ and $1 \le i < j \le N$, define $\lambda_{ij}(u) := \min_{m \notin \{i, j\}} |u - x_m|$. Call a pair $\{i, j\}$ **$\varepsilon$-tight** (at configuration $X$) if $|x_i - x_j| < \varepsilon \min(\lambda_{ij}(x_i), \lambda_{ij}(x_j))$, and split $V_N(\Psi) = V_{\mathrm{tight}}(\Psi) + V_{\mathrm{non\text{-}tight}}(\Psi)$.

1. **Non-tight pairs (controlled by Theorem 2A):**
   If $\{i, j\}$ is not $\varepsilon$-tight, then without loss of generality $|x_i - x_j| \ge \varepsilon \lambda_{ij}(x_i)$. Either $x_j$ is not the nearest neighbor of $x_i$ (so $|x_i - x_j| = \tau_{i, r}(X)$ for some $r \ge 2$), or $x_j$ is the nearest neighbor of $x_i$ (in which case $\lambda_{ij}(x_i) = \tau_{i, 2}(X)$, so $|x_i - x_j|^{-2s} \le \varepsilon^{-2s}\tau_{i, 2}(X)^{-2s}$). Hence
   $$\sum_{\{i, j\} \text{ non-}\varepsilon\text{-tight}} \frac{1}{|x_i - x_j|^{2s}} \le \varepsilon^{-2s} \sum_{i=1}^N \tau_{i, 2}^{-2s} + \sum_{i=1}^N \sum_{r=2}^{N-1} \tau_{i, r}^{-2s}.$$
   To bound $\sum_{i=1}^N \tau_{i, r}^{-2s}$ for $r \ge 2$: the open balls $B(x_k, \tau_{k, 2}/4)$ have pointwise multiplicity at most $2$ (if $y$ lies in three such balls for $k, \ell, m$ with $\tau_{k,2} \ge \max(\tau_{\ell,2}, \tau_{m,2})$, then $|x_k - x_\ell|, |x_k - x_m| < \frac{1}{2}\tau_{k, 2}$, contradiction). For any $k$ in the set $J_i$ of $r$ nearest neighbors of $x_i$ ($r \ge 2$), $\overline{B(x_i, \tau_{i, r})}$ contains at least $r + 1 \ge 3$ particles, so $\tau_{k, 2} \le 2\tau_{i, r}$ and $B(x_k, \tau_{k, 2}/4) \subset B(x_i, \frac{3}{2}\tau_{i, r})$. Volume packing gives $\sum_{k \in J_i} \tau_{k, 2}^3 \le 2 \cdot 6^3 \tau_{i, r}^3 = 432\,\tau_{i, r}^3$. Applying Hölder's inequality with exponents $\frac{3+2s}{2s}$ and $\frac{3+2s}{3}$, followed by Visconti's cone multiplicity bound (each $k$ lies in at most $C_{\mathrm{cone}} r$ sets $J_i$), yields
   $$\sum_{i=1}^N \tau_{i, r}^{-2s} \le \frac{C_{\mathrm{cone}} 432^{2s/3}}{r^{2s/3}} \sum_{k=1}^N \tau_{k, 2}^{-2s} \le \frac{C_{\mathrm{cone}} 432^{5/3}}{r^{3/2}} \sum_{k=1}^N \tau_{k, 2}^{-2s} \qquad (s \in [9/4, 5/2]).$$
   Summing over $r \ge 2$ ($\sum_{r \ge 2} r^{-3/2} < \infty$) and invoking Theorem 2A gives
   $$V_{\mathrm{non\text{-}tight}}(\Psi) \le \bigl(\varepsilon^{-5} + C_{\mathrm{nt}}\bigr) C_2 K_N(\Psi), \tag{4.5}$$
   where $C_{\mathrm{nt}}$ and $C_2$ are universal constants independent of $N$ and $a \in (3/2, 2)$.

2. **Tight pairs (ball-averaging of Lemma 2.3):**
   For each pair $\{i, j\}$ ($1 \le i < j \le N$) and $u \in \mathbb{R}^3$ with $\lambda_{ij}(u) > 0$, set $r_{ij}(u) := \eta \lambda_{ij}(u)$, $B_{ij}(u) := B(u, r_{ij}(u))$, and $B_{ij}^\theta(u) := B(u, (1 - \theta) r_{ij}(u))$. Rescaling Lemma 2.3 from $B_1$ to $B_{ij}(u)$ (holding $X_{\setminus\{i, j\}}$ fixed), dividing by $|B_{ij}(u)|$, integrating over $u \in \mathbb{R}^3$ and $X_{\setminus\{i, j\}}$, and summing over all $1 \le i < j \le N$ gives:
   - **LHS lower bound on tight pairs:** Whenever $\{i, j\}$ is $\varepsilon$-tight and $u \in B(x_i, (1 - 2\theta)\eta(1 - \eta)\lambda_{ij}(x_i))$, 1-Lipschitzness gives $(1 - \eta)\lambda_{ij}(x_i) \le \lambda_{ij}(u) \le (1 + \eta)\lambda_{ij}(x_i)$, so $|x_i - u| < (1 - 2\theta) r_{ij}(u)$ and $|x_j - u| \le |x_j - x_i| + |x_i - u| < (\frac{\varepsilon}{1-\eta} + (1 - 2\theta)\eta)\lambda_{ij}(u) < (1 - \theta) r_{ij}(u)$ (since $\varepsilon = \frac{1}{4}\theta\eta$ and $\eta < 1/16$). Thus $x_i, x_j \in B_{ij}^\theta(u)$ on a $u$-ball of volume $\frac{4\pi}{3}[(1-2\theta)\eta(1-\eta)\lambda_{ij}(x_i)]^3$ while $|B_{ij}(u)| \le \frac{4\pi}{3}[\eta(1+\eta)\lambda_{ij}(x_i)]^3$, yielding weight at least $c_{\mathrm{tight}}(\theta, \eta) := (1 - 2\theta)^3 \left(\frac{1-\eta}{1+\eta}\right)^3$ on $V_{\mathrm{tight}}(\Psi)$.
   - **RHS kinetic upper bound (exact superadditivity):** Rewriting the sum over $\{i, j\}$ as a sum over ordered pairs $(i, j)$ ($j \neq i$) gives
     $$\frac{1+\delta}{P(a)} \sum_{i=1}^N \int_{\mathbb{R}^{3(N-1)}} dX_{\setminus\{i\}} \sum_{j \neq i} \int_{\mathbb{R}^3} \frac{du}{|B_{ij}(u)|}\,\mathbf{1}_{B_{ij}(u)}(x_j)\,\|\Psi(\cdot, X_{\setminus\{i\}})\|_{\dot H^s(B_{ij}(u))}^2.$$
     Fix $i$, $X_{\setminus\{i\}}$, and $y \in \mathbb{R}^3$. If $x_j, y \in B_{ij}(u)$ for some $u \in \mathbb{R}^3$, then $(1-\eta)\lambda_{ij}(u) \le D_j^{(-i)} := \min_{m \notin \{i, j\}} |x_j - x_m| \le (1+\eta)\lambda_{ij}(u)$, so $|y - x_j| < \frac{2\eta}{1-\eta} D_j^{(-i)}$. Two distinct $j, j' \neq i$ cannot both satisfy this, for otherwise $D_j^{(-i)} + D_{j'}^{(-i)} \le 2|x_j - x_{j'}| \le 2(|x_j - y| + |y - x_{j'}|) < \frac{4\eta}{1-\eta}(D_j^{(-i)} + D_{j'}^{(-i)})$, impossible for $\eta < 1/5$. Hence at most one $j \neq i$ contributes at each $y \in \mathbb{R}^3$. For that unique $j$, $y \in B_{ij}(u)$ implies $\frac{\lambda_{ij}(y)}{1+\eta} \le \lambda_{ij}(u) \le \frac{\lambda_{ij}(y)}{1-\eta}$ and $|u - y| < \frac{\eta}{1-\eta}\lambda_{ij}(y)$, so $\int_{\mathbb{R}^3} \frac{du}{|B_{ij}(u)|}\mathbf{1}_{B_{ij}(u)}(y) \le \left(\frac{1+\eta}{1-\eta}\right)^3$. Therefore the entire kinetic RHS is bounded by
     $$\frac{1 + \delta}{P(a)} \left(\frac{1 + \eta}{1 - \eta}\right)^3 K_N(\Psi).$$
   - **RHS $L^2$ remainder bound:** Whenever $x_i, x_j \in B_{ij}(u)$ for some $u \in \mathbb{R}^3$, $|x_i - x_j| < 2\eta \lambda_{ij}(u) \le \frac{2\eta}{1-\eta}\lambda_{ij}(x_i) < \lambda_{ij}(x_i) = \min_{m \notin \{i, j\}} |x_i - x_m|$. Thus $j$ is the unique nearest neighbor of $i$ (so at most one pair $\{i, j\}$ per vertex $i$ is active), $\lambda_{ij}(x_i) = \tau_{i, 2}(X)$, and $r_{ij}(u) = \eta \lambda_{ij}(u) \ge \frac{\eta}{1+\eta}\tau_{i, 2}(X)$. Integrating $\frac{du}{|B_{ij}(u)|}\mathbf{1}_{B_{ij}(u)}(x_i) \le \left(\frac{1+\eta}{1-\eta}\right)^3$ and applying Theorem 2A bounds the $L^2$ remainder by
     $$\frac{\delta}{P(a)} \left(\frac{1 + \eta}{1 - \eta}\right)^3 \left(\frac{1 + \eta}{\eta}\right)^5 \frac{C_2}{2} K_N(\Psi).$$

3. **Conclusion:** Combining the tight and non-tight bounds yields, for all $N \ge 3$ and all $a \in (a_0(\theta, \delta), 2)$,
   $$\frac{V_N(\Psi)}{K_N(\Psi)} \le \frac{1}{P(a)} (1 - 2\theta)^{-3}\left(\frac{1+\eta}{1-\eta}\right)^6 \left(1 + \delta + \frac{C_2 \delta}{2}\left(\frac{1+\eta}{\eta}\right)^5\right) + \bigl(\varepsilon^{-5} + C_{\mathrm{nt}}\bigr) C_2.$$
   First choose $\theta \in (0, 1/8)$ and $\eta \in (0, 1/16)$ so $(1 - 2\theta)^{-3}\left(\frac{1+\eta}{1-\eta}\right)^6 < 1 + \frac{\gamma}{4}$ (fixing $\varepsilon = \frac{1}{4}\theta\eta$). Next choose $\delta > 0$ so $1 + \delta + \frac{C_2 \delta}{2}\left(\frac{1+\eta}{\eta}\right)^5 < 1 + \frac{\gamma}{4}$. Finally, since $P(a) \to 0$ as $a \to 2^-$, choose $a_*(\gamma) \in (a_0(\theta, \delta), 2)$ so $P(a)(\varepsilon^{-5} + C_{\mathrm{nt}}) C_2 < \frac{\gamma}{4}$ for all $a \in (a_*(\gamma), 2)$. Then $V_N(\Psi) \le \frac{1 + \gamma}{P(a)} K_N(\Psi)$ for all $N \ge 2$ and $a \in (a_*(\gamma), 2)$, proving $\lim_{a \to 2^-} A(a)/P(a) = 1$. $\square$

---

## 5. Whole-Space Spinless BCS Variational Principle and Cooper Instability (Theorems 3A & 3B)

### 5.1. Proof of Theorem 3A

First observe that by the standard monotone/dominated approximation of measurable $(n, \alpha)$ by bounded compactly supported continuous functions $(n, \alpha)$ satisfying $0 \le n \le 1$, $n(-p) = n(p)$, $\alpha(-p) = -\alpha(p)$, and $|\alpha(p)|^2 \le n(p)(1 - n(p))$, it suffices to prove $A(a) \le Q_{\mathrm{BCS}}(n, \alpha)$ for compactly supported continuous $(n, \alpha)$ vanishing in a neighborhood of $p = 0$ (where $\alpha(0) = 0$ by oddness).

Let $L > 0$ be large and $\ell = L^{1/2}$. Fix a nonnegative $w \in C_c^\infty((-1/2, 1/2)^3)$ with $\int w = 1$ and $\sqrt{w} \in C_c^\infty((-1/2, 1/2)^3)$, put $w_\ell(x) = \ell^{-3} w(x/\ell)$, and define the smooth box envelope $g_L(x) := \sqrt{(\mathbf{1}_{\Lambda_L} * w_\ell)(x)}$ on $\Lambda_L = (-L/2, L/2)^3$. For every $p \in \mathcal{P}_L := \frac{2\pi}{L}\mathbb{Z}^3 \setminus \{0\}$, the smooth compactly supported orbitals
$$\varphi_p(x) := L^{-3/2} g_L(x) e^{i p \cdot x}$$
are **exactly orthonormal in $L^2(\mathbb{R}^3)$** (Visconti Section 6.1: $\langle \varphi_p, \varphi_q \rangle = L^{-3} \int (\mathbf{1}_{\Lambda_L} * w_\ell)(x) e^{i(q-p)\cdot x}\,dx = \delta_{p, q}$). Partition $\mathcal{P}_L = \mathcal{P}_L^+ \sqcup (-\mathcal{P}_L^+)$ into antipodal pairs $\{p, -p\}$.

For each $p \in \mathcal{P}_L^+$ with $n(p) > 0$, we realize $(n(p), \alpha(p))$ **exactly** in the 4-dimensional fermionic Fock space $\mathcal{F}_p = \operatorname{span}\{|0\rangle, c_p^\dagger |0\rangle, c_{-p}^\dagger |0\rangle, c_p^\dagger c_{-p}^\dagger |0\rangle\}$ of the pair $\{p, -p\}$ via a thermal Bogoliubov quasifree density matrix $\rho_p$. Write $\alpha(p) = |\alpha(p)| e^{i\phi_p}$, define $r_p := \sqrt{(n(p) - 1/2)^2 + |\alpha(p)|^2} \in [0, 1/2]$ (since $|\alpha|^2 \le n(1-n) \iff (n - 1/2)^2 + |\alpha|^2 \le 1/4$), and set $f_p := \frac{1}{2} - r_p \in [0, 1/2]$. Choose $u_p \ge 0$, $v_p = |v_p| e^{i\phi_p}$ with $u_p^2 + |v_p|^2 = 1$ such that $(1 - 2 f_p)|v_p|^2 + f_p = n(p)$ and $(1 - 2 f_p) u_p v_p = \alpha(p)$ (explicitly, if $r_p > 0$, $|v_p|^2 = \frac{1}{2} + \frac{n(p) - 1/2}{2 r_p}$, $u_p^2 = 1 - |v_p|^2$, and $u_p |v_p| = \frac{|\alpha(p)|}{2 r_p}$; if $r_p = 0$, $f_p = 1/2$ and any $u_p, v_p$ gives $n = 1/2, \alpha = 0$). In the Bogoliubov eigenbasis
$$|\psi_0\rangle = u_p|0\rangle + v_p c_p^\dagger c_{-p}^\dagger |0\rangle, \quad |\psi_+\rangle = c_p^\dagger |0\rangle, \quad |\psi_-\rangle = c_{-p}^\dagger |0\rangle, \quad |\psi_2\rangle = -\overline{v_p}|0\rangle + u_p c_p^\dagger c_{-p}^\dagger |0\rangle,$$
define the product quasifree density matrix on the finite-mode fermionic Fock space $\mathcal{F}_L = \bigotimes_{p \in \mathcal{P}_L^+ \cap \operatorname{supp}(n)} \mathcal{F}_p$:
$$\rho_L := \bigotimes_p \rho_p, \qquad \rho_p := (1 - f_p)^2 |\psi_0\rangle\langle\psi_0| + f_p(1 - f_p)\bigl(|\psi_+\rangle\langle\psi_+| + |\psi_-\rangle\langle\psi_-|\bigr) + f_p^2 |\psi_2\rangle\langle\psi_2|.$$
A direct calculation in $\mathcal{F}_p$ verifies exact Wick's theorem: $\operatorname{Tr}(\rho_p c_{\pm p}^\dagger c_{\pm p}) = n(p)$, $\operatorname{Tr}(\rho_p c_{-p} c_p) = \alpha(p)$, $\operatorname{Tr}(\rho_p c_p c_{-p}) = -\alpha(p) = \alpha(-p)$, and $\operatorname{Tr}(\rho_p n_p n_{-p}) = (1 - f_p)^2 |v_p|^2 + f_p^2 u_p^2 = n(p)^2 + |\alpha(p)|^2$. Thus the 1-body reduced density matrix and pairing density of $\rho_L$ are
$$\gamma_L(x, y) = g_L(x) g_L(y) \frac{1}{L^3} \sum_{p \in \mathcal{P}_L} n(p) e^{i p \cdot (x - y)}, \qquad \alpha_L(x, y) = g_L(x) g_L(y) \frac{1}{L^3} \sum_{p \in \mathcal{P}_L} \alpha(p) e^{i p \cdot (x - y)},$$
and the 2-body diagonal density is **exact** by Wick's theorem:
$$\rho_L^{(2)}(x, y) = \gamma_L(x, x)\gamma_L(y, y) - |\gamma_L(x, y)|^2 + |\alpha_L(x, y)|^2 = g_L(x)^2 g_L(y)^2 \Bigl[|\widehat{n}_L(0)|^2 - |\widehat{n}_L(x - y)|^2 + |\widehat{\alpha}_L(x - y)|^2\Bigr],$$
where $\widehat{n}_L(z) := L^{-3}\sum_{p \in \mathcal{P}_L} n(p) e^{ip\cdot z}$ and $\widehat{\alpha}_L(z) := L^{-3}\sum_{p \in \mathcal{P}_L} \alpha(p) e^{ip\cdot z}$.

Now decompose $\rho_L$ into its $N$-particle Fock sectors $\rho_L = \bigoplus_{N=0}^{N_{\max}} p_N \rho_{L, N}$ (where $p_N = \operatorname{Tr}(\rho_L \mathbf{1}_{\mathcal{N} = N})$ and $\sum_N p_N = 1$). Because $K_0 = V_0 = 0$, $V_1 = 0 \le K_1$, and $K_N(\rho_{L, N}) \ge \kappa_N(a) V_N(\rho_{L, N}) \ge A(a) V_N(\rho_{L, N})$ for every $N \ge 2$ (using the spectral decomposition of $\rho_{L, N}$ into pure antisymmetric $N$-particle states in $H^s_{\mathrm{as}}((\mathbb{R}^3)^N)$), summing over $N$ gives the exact Fock-space inequality
$$A(a) \le \frac{\operatorname{Tr}(\rho_L \mathbb{K})}{\operatorname{Tr}(\rho_L \mathbb{V})}.$$
Finally, let $L \to \infty$ (with $\ell = L^{1/2}$):
- **Kinetic energy:** $L^{-3}\operatorname{Tr}(\rho_L \mathbb{K}) = L^{-3}\sum_{p \in \mathcal{P}_L} n(p) \int_{\mathbb{R}^3} |\xi|^b |\widehat\varphi_p(\xi)|^2\,d\xi \to \int_{\mathbb{R}^3} |p|^b n(p)\,\frac{dp}{(2\pi)^3}$ because $g_L$ varies on scale $\ell = L^{1/2} \to \infty$ (standard Plancherel estimate, Visconti Section 6.2).
- **Interaction energy:** Since $\int_{\mathbb{R}^3} g_L(x)^2 g_L(x - z)^2\,dx \ge (L - 2\ell - 2|z|)_+^3$, for every fixed $z \in \mathbb{R}^3$, $L^{-3}\int g_L(x)^2 g_L(x - z)^2\,dx \to 1$, while $\widehat{n}_L(z) \to \check n(z) := \int e^{ip\cdot z} n(p)\,\frac{dp}{(2\pi)^3}$ and $\widehat{\alpha}_L(z) \to \check\alpha(z) := \int e^{ip\cdot z}\alpha(p)\,\frac{dp}{(2\pi)^3}$ pointwise. Since the integrand $|\widehat{n}_L(0)|^2 - |\widehat{n}_L(z)|^2 + |\widehat{\alpha}_L(z)|^2 \ge 0$ pointwise (being $g_L^{-2}g_L^{-2}\rho_L^{(2)} \ge 0$), Fatou's lemma yields
  $$\liminf_{L \to \infty} L^{-3}\operatorname{Tr}(\rho_L \mathbb{V}) \ge \frac{1}{2}\int_{\mathbb{R}^3} \frac{|\check n(0)|^2 - |\check n(z)|^2 + |\check\alpha(z)|^2}{|z|^{3+a}}\,dz.$$
- **Fourier transform of $|z|^{-3-a}$:** By the standard Riesz-kernel identity for $0 < a < 2$,
  $$\int_{\mathbb{R}^3} \frac{1 - \cos(k\cdot z)}{|z|^{3+a}}\,dz = C_a |k|^a, \qquad C_a = \frac{2\pi^2}{(1+a)\Gamma(1+a)\sin(\pi a / 2)}.$$
  Writing $|\check n(0)|^2 - |\check n(z)|^2 = \iint (1 - \cos((p-q)\cdot z)) n(p) n(q)\,\frac{dp\,dq}{(2\pi)^6}$ (as $n$ is real and even) and $|\check\alpha(z)|^2 = -\iint (1 - \cos((p-q)\cdot z)) \overline{\alpha(p)}\alpha(q)\,\frac{dp\,dq}{(2\pi)^6}$ (since $\alpha$ is odd, $\int \alpha = 0$ and the constant term vanishes) converts the right-hand side identically into $\frac{C_a}{2}\iint |p - q|^a [n(p)n(q) - \overline{\alpha(p)}\alpha(q)]\,\frac{dp\,dq}{(2\pi)^6}$. This proves Theorem 3A. $\square$

### 5.2. Proof of Theorem 3B (Universal $p$-Wave Cooper Instability)

Fix any $a \in (0, 2)$. Let $n_0(p) = \mathbf{1}_{|p| \le 1}$ be the unit Fermi ball, so $K(n_0)/V_{nn}(n_0) = F(a)$. Define the effective single-particle dispersion $\xi(p) := |p|^{3+a} - 2 F(a) v_0(|p|)$, where $v_0(p) := \frac{C_a}{2(2\pi)^3} \int_{|q| \le 1} |p - q|^a\,dq$. Because $K(n_0(\cdot/R)) = R^{6+a} K(n_0)$ and $V_{nn}(n_0(\cdot/R)) = R^{6+a} V_{nn}(n_0)$, differentiating $K(n_0(\cdot/R)) - F(a) V_{nn}(n_0(\cdot/R)) \equiv 0$ at $R = 1$ gives $\xi(1) = 0$. Moreover, $v_0$ is $C^1$ on $[1/2, 3/2]$ (as $a > 0$), so $|\xi(p)| \le C_1(a) ||p| - 1|$ on $[1/2, 3/2]$.

For any radial pairing amplitude $\alpha_r(|p|) \ge 0$, take $\alpha(p) = e^{i\phi} \alpha_r(|p|)$ (odd in $p$ since $\phi \mapsto \phi + \pi$ under $p \mapsto -p$). Expanding $\check\alpha(z) = \sum_{\ell \text{ odd}} \check\alpha_{\ell, 1}(|z|) Y_{\ell, 1}(\hat z)$ in spherical harmonics, orthogonality on $S^2$ at every radius $|z| > 0$ makes every odd harmonic contribution nonnegative, so projecting onto $\ell = 1$ (where $|\langle Y_{1, 1}, e^{i\phi}\rangle_{L^2(S^2)}|^2 / \|e^{i\phi}\|_{L^2(S^2)}^2 = \frac{3\pi^2}{32}$) gives the rigorous lower bound
$$V_{\alpha\alpha}(\alpha) = \frac{1}{2}\int_{\mathbb{R}^3} \frac{|\check\alpha(z)|^2}{|z|^{3+a}}\,dz \ge \frac{C_a}{8\pi^4}\cdot \frac{3\pi^2}{32} \int_0^\infty \int_0^\infty G_1(p, q; a)\,\alpha_r(p)\alpha_r(q)\,dp\,dq, \tag{5.1}$$
where, for $0 < p \le q$ (and symmetrically for $p > q$),
$$G_1(p, q; a) := \frac{p^2 q^2}{2}\int_{-1}^1 (p^2 + q^2 - 2pq u)^{a/2}(-u)\,du = \frac{1}{8}\left[\frac{(q+p)^{a+4} - (q-p)^{a+4}}{a/2 + 2} - (p^2 + q^2)\frac{(q+p)^{a+2} - (q-p)^{a+2}}{a/2 + 1}\right].$$
On the Fermi surface $p = q = 1$, a direct evaluation yields
$$G_1(1, 1; a) = \frac{2^{a+1} a}{(a + 2)(a + 4)} > 0 \qquad \text{for every } a \in (0, 2).$$
Choose $\varepsilon_0 \in (0, 1/2]$ small enough that $G_1(p, q; a) \ge \frac{1}{2} G_1(1, 1; a) > 0$ for all $p, q \in [1 - \varepsilon_0, 1 + \varepsilon_0]$. For small $\delta \in (0, \varepsilon_0/2)$, set $u(s) := \frac{\delta^2}{s^2 + \delta^2}$ and define
$$n_\delta(p) := \begin{cases} 1 - \frac{1}{2} u(1 - |p|), & 1 - \varepsilon_0 \le |p| \le 1, \\ \frac{1}{2} u(|p| - 1), & 1 < |p| \le 1 + \varepsilon_0, \\ n_0(p), & \text{otherwise}, \end{cases} \qquad \alpha_r(|p|) := \sqrt{n_\delta(|p|)(1 - n_\delta(|p|))}\,\mathbf{1}_{||p| - 1| \le \varepsilon_0}.$$
Clearly $0 \le n_\delta \le 1$ and $|\alpha_\delta|^2 = n_\delta(1 - n_\delta)$ everywhere. Setting $h = n_\delta - n_0$, we have $\int |h(p)|\,dp = O(\delta)$ and
$$K(n_\delta) - F(a) V_{nn}(n_\delta) = \int \xi(p) h(p)\,\frac{dp}{(2\pi)^3} - F(a) V_{nn}(h) \le C_2(a) \int_0^{\varepsilon_0} \frac{s\,\delta^2}{s^2 + \delta^2}\,ds + C_3(a)\delta^2 = O_a\bigl(\delta^2 \ln(1/\delta)\bigr).$$
Meanwhile, since $\alpha_r(|p|) \ge \frac{\delta}{2\sqrt{(|p|-1)^2 + \delta^2}}$ on $[1 - \varepsilon_0, 1 + \varepsilon_0]$, (5.1) gives
$$V_{\alpha\alpha}(\alpha_\delta) \ge \frac{3 C_a}{512 \pi^2} G_1(1, 1; a) \left(\int_0^{\varepsilon_0} \frac{\delta}{\sqrt{s^2 + \delta^2}}\,ds\right)^2 = c_4(a)\,\delta^2 \left(\operatorname{arsinh}\frac{\varepsilon_0}{\delta}\right)^2 \sim c_4(a)\,\delta^2 \bigl(\ln(2\varepsilon_0/\delta)\bigr)^2.$$
Hence for all sufficiently small $\delta > 0$, $K(n_\delta) - F(a)(V_{nn}(n_\delta) + V_{\alpha\alpha}(\alpha_\delta)) < 0$, so $A(a) \le Q_{\mathrm{BCS}}(n_\delta, \alpha_\delta) < F(a)$. $\square$

---

## 6. Closed-Form Multi-Shell Rational Certification of $A(a) < P(a)$ on $(0, 0.748615]$ (Proof of Theorem 3C)

### 6.1. Analytic Monotonicity of $F(a)/P(a)$ on $(0, 2)$

Applying Legendre's duplication formula $\Gamma(2z) = \pi^{-1/2} 2^{2z-1} \Gamma(z)\Gamma(z + 1/2)$ to $\Gamma(\frac{3+a}{2})$ and $\Gamma(1 - \frac{a}{2})$, together with $\Gamma(2 + \frac{a}{4}) = \frac{4+a}{4}\Gamma(1 + \frac{a}{4})$, yields the exact factorization
$$\frac{F(a)}{P(a)} = \frac{\sqrt{2\pi}}{4}\,\frac{a(3+a)}{4+a} \cdot \frac{\Gamma\!\left(\frac{3+a}{4}\right)\Gamma\!\left(\frac{5+a}{4}\right)}{\Gamma\!\left(1 + \frac{a}{4}\right)^2} \cdot \frac{\Gamma\!\left(\frac{1}{2} - \frac{a}{4}\right)}{\Gamma\!\left(1 - \frac{a}{4}\right)}.$$
Taking the logarithmic derivative with $x := 1 + a/4 \in (1, 3/2)$ gives
$$\frac{d}{da}\ln\frac{F(a)}{P(a)} = \left(\frac{1}{a} + \frac{1}{3+a} - \frac{1}{4+a}\right) + \frac{1}{4}\bigl(\psi(1 - a/4) - \psi(1/2 - a/4)\bigr) + \frac{1}{4}\bigl(\psi(x - 1/4) + \psi(x + 1/4) - 2\psi(x)\bigr).$$
For all $a \in (0, 2)$: the first term exceeds $1/2$; the second is positive because $\psi$ is strictly increasing on $(0, \infty)$; and in the third, $\psi(x + 1/4) - \psi(x) > 0$ while
$$\psi(x) - \psi(x - 1/4) = \sum_{n=0}^\infty \frac{1/4}{(n+x)(n+x-1/4)} < \frac{1}{4}\left(\frac{4}{3} + \sum_{n=1}^\infty \frac{1}{n(n+1)}\right) = \frac{7}{12}.$$
Hence $\frac{d}{da}\ln\frac{F(a)}{P(a)} > \frac{1}{2} - \frac{7}{48} = \frac{17}{48} > 0$ for all $a \in (0, 2)$. Since 50-digit interval arithmetic certifies $F(0.74854895974) < P(0.74854895974)$ and $F(0.74854895975) > P(0.74854895975)$, the unique crossing satisfies $a_c \in (0.74854895974, 0.74854895975)$, and $A(a) < F(a) < P(a)$ holds on all of $(0, 0.74854895974]$ by Theorem 3B.

### 6.2. Exact Elementary Closed-Form Shell Kernels $B_0$ and $B_1$

For $0 < R_1 \le R_2$, define the two radial ball-pair integrals
$$B_0(R_1, R_2; a) := \int_0^{R_1} dp \int_0^{R_2} dq\,p q \frac{(p+q)^{a+2} - |p-q|^{a+2}}{2(a+2)}, \qquad B_1(R_1, R_2; a) := \int_0^{R_1} dp \int_0^{R_2} dq\,G_1(\min(p, q), \max(p, q); a).$$
By homogeneity of degree $6 + a$, $B_k(R_1, R_2; a) = R_2^{6+a} B_k(R_1 / R_2, 1; a)$ for $k \in \{0, 1\}$, where $r = R_1 / R_2 \in (0, 1]$ admits the exact one-line elementary formulas (verified identically by symbolic mixed differentiation $\frac{\partial^2}{\partial R_1 \partial R_2} B_k(R_1, R_2; a)$ and boundary checks $B_k(0, 1; a) = 0$ in `verify_all.py`):
$$B_0(r, 1; a) = \frac{(1 - r)^{4+a}\bigl(r^2 + (a+4)r + 1\bigr) - (1 + r)^{4+a}\bigl(r^2 - (a+4)r + 1\bigr)}{2(a+2)(a+3)(a+4)(a+6)},$$
$$B_1(r, 1; a) = \frac{4(a+4)(1 + r^{6+a}) - (1 - r)^{4+a} P_+(r; a) - (1 + r)^{4+a} P_+(-r; a)}{2(a+2)(a+3)(a+4)(a+5)(a+6)},$$
with $P_+(r; a) := (2a+8)r^2 + (a^2 + 7a + 14)r + (2a+8)$.

### 6.3. Explicit Rational Multi-Shell Certificates and Interval Verification

To cover the band $[0.74854895, 0.748615]$ (which overlaps $(0, a_c)$ on $[0.74854895, a_c)$), we use two independent explicit 32-shell rational trial states on the fixed rational radii
$$R_k \in \Bigl\{\tfrac{1}{2}, \tfrac{3}{4}, \tfrac{7}{8}, \tfrac{15}{16}, 0.96, 0.98, 0.99, 0.995, 0.998, 0.999, 1, 1.001, 1.002, 1.005, 1.01, 1.02, 1.04, 1.08, 1.14, 1.24, 1.4, 1.65, 2, 2.6, 3.5, 5, 7, 10, 15, 22, 33, 50\Bigr\}$$
with $R_0 = 0$ and shells $S_k = \{p \in \mathbb{R}^3 : R_{k-1} < |p| \le R_k\}$.

**Certificate 1 (Chiral $\sin^2\theta$ state with exact $\ell = 2$ Hardy bound, certifying $[0.74854895, 0.748615]$).**
Given rational parameters $t_k \in \mathbb{Q} \cap [0, 1]$, put $\nu_k := \frac{t_k^2}{1+t_k^2} \in \mathbb{Q}$ and $a_{1, k} := \frac{t_k}{1+t_k^2} \in \mathbb{Q}$, and define on each shell $S_k$:
$$n(p) := \begin{cases} 1 - \nu_k \sin^2\theta, & R_k \le 1, \\ \nu_k \sin^2\theta, & R_k > 1, \end{cases} \qquad \alpha(p) := a_{1, k} \sin\theta\,e^{i\phi}.$$
Because $\sin^2\theta \in [0, 1]$, we have $n(p)(1 - n(p)) = \nu_k\sin^2\theta(1 - \nu_k\sin^2\theta) \ge \nu_k(1 - \nu_k)\sin^2\theta = a_{1,k}^2 \sin^2\theta = |\alpha(p)|^2$ pointwise everywhere! Writing $\sin^2\theta = \frac{2}{3} - \frac{2}{3} P_2(\cos\theta)$ decomposes $n(p) = n_0(|p|) + n_2(|p|) P_2(\cos\theta)$, where $n_{0, k} = 1 - \frac{2}{3}\nu_k$ ($R_k \le 1$) or $\frac{2}{3}\nu_k$ ($R_k > 1$), and $n_{2, k} = \pm \frac{2}{3}\nu_k$. Summing by parts with $c_{n_0, k} = n_{0, k} - n_{0, k+1}$ and $c_{a_1, k} = a_{1, k} - a_{1, k+1}$ ($n_{0, 33} = a_{1, 33} = 0$) expresses $K(n)$, the $\ell = 0$ direct/exchange part $V_0$, and the exact $\ell = 1$ pairing part $V_1$ as finite exact algebraic sums:
$$K(n) = \frac{1}{2\pi^2(6+a)}\sum_{k=1}^{32} c_{n_0, k} R_k^{6+a}, \qquad V_0 = \frac{C_a}{8\pi^4}\sum_{i, j=1}^{32} c_{n_0, i} c_{n_0, j} B_0(R_i, R_j; a), \qquad V_1 = \frac{C_a}{12\pi^4}\sum_{i, j=1}^{32} c_{a_1, i} c_{a_1, j} B_1(R_i, R_j; a).$$
By orthogonality of $\ell = 0$ and $\ell = 2$ spherical harmonics on $S^2$ at every $|z| > 0$, the remaining $\ell = 2$ exchange contribution is $V_2 = -\frac{1}{2}\int_{\mathbb{R}^3} \frac{|\check n_2(z)|^2}{|z|^{3+a}}\,dz \le 0$. By Bochner's relation on the $\ell = 2$ subspace of $L^2(\mathbb{R}^3)$, the sharp $\ell = 2$ fractional Hardy constant in $\mathbb{R}^3$ equals the sharp radial Hardy constant in $\mathbb{R}^{3 + 2\cdot 2} = \mathbb{R}^7$, namely $H_7(3+a) := 2^{3+a}\left(\frac{\Gamma((10+a)/4)}{\Gamma((4-a)/4)}\right)^2$ (with $H_7(4) = 441/16$). Since $\frac{1}{4\pi}\int_{S^2} P_2(\cos\theta)^2\,d\hat p = \frac{1}{5}$, this gives the exact upper bound
$$|V_2| \le \frac{1}{2 H_7(3+a)}\int_{\mathbb{R}^3} |p|^{3+a} |n_2(p)|^2 \frac{dp}{(2\pi)^3} = \frac{4}{90 H_7(3+a)} \cdot \frac{1}{2\pi^2(6+a)} \sum_{k=1}^{32} \nu_k^2 \bigl(R_k^{6+a} - R_{k-1}^{6+a}\bigr) =: V_2^{\mathrm{ub}}(a).$$
Hence, whenever $V_0 + V_1 - V_2^{\mathrm{ub}} > 0$, Theorem 3A yields the completely rigorous closed-form upper bound
$$A(a) \le Q_{\mathrm{cert}}(a) := \frac{K(n)}{V_0 + V_1 - V_2^{\mathrm{ub}}}.$$
With the explicit static 32-element rational vector `t_chiral_str` in `verify_all.py`, adaptive rational bisection in 50-digit `mpmath.iv` interval arithmetic covers $[0.74854895, 0.748615]$ in 169 certified cells and proves
$$Q_{\mathrm{cert}}(a) < \min\bigl(P(a), F(a)\bigr) \qquad \text{for all } a \in [0.74854895, 0.748615],$$
with certified uniform margins $\min(P - Q_{\mathrm{cert}}) \ge 3.88123 \times 10^{-7}$ and $\min(F - Q_{\mathrm{cert}}) \ge 6.6038 \times 10^{-5}$, and pointwise margins $P(0.74854896) - Q_{\mathrm{cert}}(0.74854896) \ge 5.1868 \times 10^{-4}$ and $P(0.748615) - Q_{\mathrm{cert}}(0.748615) \ge 8.29529 \times 10^{-6}$. Combining this with $(0, 0.74854895974]$ proves $A(a) < \min(P(a), F(a))$ on all of $(0, 0.748615]$.

**Certificate 2 (Independent zero-$V_2$ pure-radial chiral $e^{i\phi}$ state, certifying $[0.74854895, 0.74859]$).**
Taking purely radial $n_k = \frac{t_k^2}{1+t_k^2}$ and $\alpha(p) = e^{i\phi} \frac{t_k}{1+t_k^2}$ on $S_k$ eliminates all $\ell \ge 2$ density anisotropy ($V_2 \equiv 0$) and retains only the rigorous $\ell = 1$ projection lower bound (5.1), $V_{\alpha\alpha} \ge \frac{C_a}{8\pi^4}\cdot \frac{3\pi^2}{32}\sum_{i,j} c_{\alpha, i} c_{\alpha, j} B_1(R_i, R_j; a)$. With the explicit static rational vector `t_rad_str` in `verify_all.py`, 50-digit `mpmath.iv` adaptive bisection (128 cells) independently certifies $A(a) \le Q_{\mathrm{rad}}(a) < P(a)$ on all of $[0.74854895, 0.74859]$ with uniform margin $\ge 3.45752 \times 10^{-7}$. $\square$

---

## 7. Open Questions Remaining for PC-90203

While Theorems 1 and 2B determine $A(a)$ asymptotically at both endpoints $a \to 0^+$ and $a \to 2^-$, and Theorem 3C certifies $A(a) < P(a)$ on $(0, 0.748615]$, the full interior determination of $A(a)$ on $(0, 2)$ remains open:
1. Does $A(a) < P(a)$ hold for all $a \in (0, 2)$ — in particular at the fourth-order local biharmonic case $a = 1$ ($b = 4$, $P(1) = 25/8$) — or is there a sharp transition point $a_* \in [0.748615, 2)$ above which $A(a) = P(a)$? (Exploratory unconstrained 2D polar BCS computations beat $P(a)$ up to $a \approx 0.74883$ but revert to $P(a)$ at $a = 1$, and exploratory $N = 3$ correlated Gaussian / Jastrow–Slater trials at $a = 1$ all remained strictly above $25/8$.)
2. What is the exact value of $A(a)$ for $a \in (0, 0.748615]$ — does $A(a)$ coincide with the BCS infimum $\inf Q_{\mathrm{BCS}}(a)$ or lie strictly below it due to higher-order many-body correlations?
