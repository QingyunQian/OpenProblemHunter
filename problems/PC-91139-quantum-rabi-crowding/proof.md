# Exact Asymptotic Component Count for Spectral Crowding in the Quantum Rabi Model (PC-91139)

**Problem:** Physics Commons PC-91139 (Proposal issue `#10075`)  
**Verdict:** **Proved (Affirmative)** — for each parity $s \in \{+1, -1\}$, as $m \to \infty$,
$$
K_{s,m} \sim \frac{4}{\sqrt{\pi}}\, G_{s,m} \log G_{s,m}.
$$

---

## 1. Problem Setup and Main Theorem

In oscillator units ($\hbar = \omega = 1$), consider the quantum Rabi Hamiltonian
$$
H = a^\dagger a + g(a + a^\dagger)\sigma_x + \Delta\sigma_z, \qquad g \ge 2,\quad \Delta \ge 0.
$$
In parity sector $\Pi = (-1)^{a^\dagger a}\sigma_z = s \in \{+1, -1\}$, $H$ is unitarily equivalent to the self-adjoint Jacobi operator $H_s(g, \Delta)$ on $\ell^2(\mathbb{N}_0)$ defined on finitely supported sequences by
$$
(H_s(g, \Delta) u)_j = \big(j + s(-1)^j \Delta\big) u_j + g\sqrt{j+1}\, u_{j+1} + g\sqrt{j}\, u_{j-1} \qquad (j \ge 0,\; u_{-1} := 0).
$$
Let $E_0^s(g, \Delta) < E_1^s(g, \Delta) < \cdots$ denote the complete discrete spectrum of $H_s(g, \Delta)$ (every eigenvalue is simple since $g\sqrt{j+1} > 0$). For $n \in \mathbb{Z}_{\ge 0}$ and integer $m \ge 1$, define
$$
\begin{aligned}
B_n^s(g, \Delta) &:= \#\big\{j \in \mathbb{Z}_{\ge 0} : n \le E_j^s(g, \Delta) + g^2 < n + 1\big\}, \\
M_s(g) &:= \sup_{n \in \mathbb{Z}_{\ge 0},\; \Delta \ge 0} B_n^s(g, \Delta), \\
S_{s,m} &:= \{g \in [2, \infty) : M_s(g) \ge m\},
\end{aligned}
$$
and let $K_{s,m}$ be the number of connected components of $S_{s,m}$ in the usual real topology (including isolated points and the unbounded component). Define
$$
A_s := \frac{\pi}{2} + \log 2 - 2\Im\log\Gamma\!\left(\frac{1}{2} + \frac{s}{4} + \frac{i}{4}\right), \qquad
G_{s,m} := \exp\!\big(\pi(m - 1) - A_s\big),
$$
with the analytic branch of $\log\Gamma$ real on $(0,\infty)$ in the right half-plane.

**Theorem 1 (Resolution of PC-91139).** *For each $s \in \{+1, -1\}$, as $m \to \infty$,*
$$
K_{s,m} = \left(\frac{4}{\sqrt{\pi}} + o(1)\right) G_{s,m} \log G_{s,m}.
$$

### Overview of the Proof

The lower bound $\liminf_{m\to\infty} K_{s,m} / (G_{s,m}\log G_{s,m}) \ge 4/\sqrt{\pi}$, together with uniform localization of near-maximizing parameters, the $C^0$ barrier quantization phase estimate, and the transition endpoints $L_{s,m} = \inf S_{s,m}$ and $H_{s,m} = \sup([2,\infty)\setminus S_{s,m})$, were established in the proposers' note [ZC, §§3–29] building on the exact high-cell bound [BL, Eq. (60)]. The obstruction to the matching upper bound was that a $C^0$ phase enclosure alone cannot rule out arbitrarily many tiny switches near arc endpoints or near the ends of the transition interval.

We resolve the problem completely by establishing the matching upper bound $\limsup_{m\to\infty} K_{s,m}/(G_{s,m}\log G_{s,m}) \le 4/\sqrt{\pi}$ via three new ingredients:

1. **Holomorphic extension via exact Jacobi-matrix Kato bounds and $C^2$ upgrading (§§3–4).** Using the exact Fock-space identity $H_s(g_0, \Delta_0) + g_0^2 = b_0^\dagger b_0 + \Delta_0 B$ ($b_0 = a + g_0$), we prove explicit resolvent bounds on a circle around each barrier eigenvalue $E_j^s(g_0, \Delta_0)$, extending $E_j^s(g, \Delta)$ holomorphically to the complex polydisc $|g - g_0| \le (400 g_0 \log g_0)^{-1}$, $|\Delta - \Delta_0| \le (400 \log g_0)^{-1}$ with variation $O((\log g_0)^{-1})$. Combined with the real $C^0$ error $|E_j^s - E_j^{\mathrm{asym}}| = O(g_0^{-2})$ and an elementary 1D holomorphic-real $C^2$ interpolation lemma (proved directly from Cauchy's integral formula and fourth-order Taylor expansion), this yields uniform $C^2$ bounds on all first and second partial derivatives of $E_j^s - E_j^{\mathrm{asym}}$.
2. **Strict concavity and the Single-Interval Theorem (§5).** Writing $S_{s,m} = \bigcup_{n, j_0 \ge 0} S_{s,m}^{(n, j_0)}$, where $S_{s,m}^{(n, j_0)} = \{g \ge 2 : \exists \Delta \ge 0,\; E_{j_0}^s(g,\Delta) + g^2 \ge n \text{ and } E_{j_0+m-1}^s(g,\Delta) + g^2 < n+1\}$, we prove that on the extended transition interval $I_{\mathrm{ext}} = [G - 1, H_{s,m} + 2]$ every $S_{s,m}^{(n, j_0)} \cap I_{\mathrm{ext}}$ coincides with $\{g \in \widetilde{J}_{n, j_0} : H_{n, j_0}(g) > 0\}$ on a single closed interval $\widetilde{J}_{n, j_0}$, where $H_{n, j_0}(g) = \Delta_{j_0}(g, n) - \Delta_{j_0+m-1}(g, n+1)$. Our $C^2$ bounds prove $H''_{n, j_0}(g) \le -4\alpha_s g^2/(\log g)^3 < 0$ uniformly on $\widetilde{J}_{n, j_0}$ (with $\alpha_s > 0$ from the digamma series [DLMF 5.7.6]). Hence every $S_{s,m}^{(n, j_0)} \cap I_{\mathrm{ext}}$ is empty or a single open interval.
3. **Overlap Chain Lemma and injective base counting (§§6–7).** For a fixed integer step $k_0 = \lceil 4 C_* \rceil + 2$, every nonempty $A_{n, j_0} = S_{s,m}^{(n, j_0)} \cap I_{\mathrm{ext}}$ with $n \ge 2k_0$ intersects $A_{n-2k_0, j_0-k_0}$, and the induced chain of phase centers drifts strictly rightward by at most $O(G^{-1})$ down to a base interval $A_{r, j}$ with $r \in \{0, 1\}$. Consequently, every connected component of $S_{s,m}$ intersecting $[g_*, H_{s,m}]$ (where $g_* = G + M G^{-1}\log G$) injects into the base pairs $(r, j)$ with $r \in \{0, 1\}$ and center in $[g_* - 2/G, H_{s,m} + 4/G]$, numbering $(4/\sqrt{\pi} + o(1)) G\log G$. Components inside $[L_{s,m}, g_*)$ number at most $O(\log G)$ and inside $(H_{s,m}, \infty)$ at most $1$.

---

## 2. Preliminary Estimates and Global Constancy of the Phase Offset

Throughout, fix $s \in \{+1, -1\}$ and abbreviate $G := G_{s,m}$. All $O(\cdot)$ constants depend at most on $s$ (and absolute constants) unless noted otherwise, and statements hold for all sufficiently large $m$ (hence sufficiently large $G$).

Let $d = \Delta/g^2$ and $\xi = E + \frac{1}{2} + \Delta$. For $d \in [\frac{7}{8}, \frac{9}{8}]$, set
$$
\begin{aligned}
\kappa(d) &:= \sqrt{\frac{2-d}{d}}, \qquad b_s := 1 + \frac{s}{2}, \qquad a_s := \frac{b_s}{2} = \frac{1}{2} + \frac{s}{4} \in \left\{\frac{1}{4}, \frac{3}{4}\right\}, \\
\theta(d) &:= 2\arccos\sqrt{\frac{d}{2}}, \qquad J(d) := \sqrt{d(2-d)} + (1-d)\theta(d), \\
C(d) &:= \theta(d) + \kappa(d)^{-1}\log\!\big(2d\sqrt{2-d}\big), \\
\gamma_s(x) &:= -\Im\log\Gamma\!\left(a_s + \frac{ix}{2}\right), \\
\Phi_s(g, \Delta, E) &:= g^2 J(d) + \xi\Big[C(d) + \kappa(d)^{-1}\log\!\big(g\sqrt{\kappa(d)}\big)\Big] + \gamma_s\!\left(\frac{\xi}{\kappa(d)}\right) - \frac{\pi(b_s+1)}{4}.
\end{aligned}
$$
Direct differentiation gives $J(1) = 1$, $J'(1) = -\pi/2$, $J''(1) = 1$, $\kappa(1) = 1$, $(\kappa^{-1})'(1) = 1$, and $C(1) = \pi/2 + \log 2$, so $A_s = C(1) + \gamma_s(\frac{1}{2}) - \gamma_s(-\frac{1}{2})$.

We record the verified baseline propositions from [ZC, §§3–29] (using [BL, Eq. (60)] for $B_n^s \le 2$ when $n \ge g^2 + \Delta$).

**Proposition 2.1 (Uniform maximization and localization, [ZC, §§3–16]).** *As $g \to \infty$, $M_s(g) = \pi^{-1}\log g + O(1)$. Along any sequence $(g, n, \Delta)$ with $g \to \infty$ and $B_n^s(g, \Delta) \ge \pi^{-1}\log g - O(1)$, one necessarily has*
$$
n = O(g^2/\log g), \qquad \Delta = g^2 - n + O(1).
$$

**Proposition 2.2 (Sharp $C^0$ barrier phase estimate, [ZC, §§19–24]).** *Fix $M_0 \ge 4$ and $\delta_0 = \frac{1}{16}$. There exists a constant $C_* > 0$ (depending only on $s, M_0$) such that for all sufficiently large $g$, all $d = \Delta/g^2 \in [1-\delta_0, 1+\delta_0]$, and all real $E$ with $\xi = E + \frac{1}{2} + \Delta \in [-M_0, M_0]$, the strict cumulative count $N_s(g, \Delta, E) := \#\{j \ge 0 : E_j^s(g, \Delta) < E\}$ satisfies*
$$
N_s(g, \Delta, E) = m_0(g, d, s) + \left\lceil \frac{\Phi_s(g, \Delta, E) + r_s(g, \Delta, E)}{\pi} \right\rceil, \qquad |r_s(g, \Delta, E)| \le C_* g^{-2}\log g, \tag{2.1}
$$
*where $m_0(g, d, s) \in \mathbb{Z}$ is independent of $\xi \in [-M_0, M_0]$.*

**Proposition 2.3 (Phase increment, transition endpoints, and lower bound, [ZC, §§25–29]).** *Write $u = \Delta - (g^2 - n - 1)$ so that $d = 1 - (n+1-u)/g^2$, and define the cell phase width*
$$
W(g, n, u) := \Phi_s(g, \Delta, n + 1 - g^2) - \Phi_s(g, \Delta, n - g^2).
$$
*Then:*
1. *For bounded $u$ and $|d - 1| \le \delta_0$,*
   $$
   W(g, n, u) = \kappa(d)^{-1}\log g + A_s + O(|1-d|) - D_s(d, u), \tag{2.2}
   $$
   *where $D_s(d, u) := \big[\gamma_s(\frac{1}{2\kappa}) - \gamma_s(-\frac{1}{2\kappa})\big] - \big[\gamma_s(\frac{u+1/2}{\kappa}) - \gamma_s(\frac{u-1/2}{\kappa})\big]$ is smooth, even in $u$, and satisfies $c u^2 \le D_s(d, u) \le C' u^2$ for constants $0 < c \le C'$.*
2. *The transition endpoints $L_{s,m} := \inf S_{s,m}$ and $H_{s,m} := \sup([2,\infty)\setminus S_{s,m})$ are finite for large $m$ and satisfy*
   $$
   L_{s,m} = G + o(\log G), \qquad H_{s,m} = G + (\sqrt{\pi} + o(1))\log G. \tag{2.3}
   $$
   *More precisely, there exist constants $C_L, C_1 > 0$ such that $L_{s,m} \ge G - C_L G^{-1}\log G$, and every witness $(g, n, \Delta)$ for $B_n^s(g, \Delta) \ge m$ with $g \in [G - 1, H_{s,m} + 2]$ satisfies*
   $$
   \log(g/G) \ge (1 + o(1)) n g^{-2}\log g + c u^2 - O(g^{-2}\log g), \tag{2.4}
   $$
   *and in particular $0 \le n \le 3G$ and $|u| \le C_1 \sqrt{(\log G)/G}$.*
3. *The lower bound holds:*
   $$
   \liminf_{m\to\infty} \frac{K_{s,m}}{G_{s,m}\log G_{s,m}} \ge \frac{4}{\sqrt{\pi}}. \tag{2.5}
   $$

We first establish that the integer offset $m_0(g, d, s)$ in (2.1) is globally constant on the connected parameter box $\Omega := [G/2, 2G] \times [1-\delta_0, 1+\delta_0]$.

**Lemma 2.4 (Global constancy of $m_0$).** *For all sufficiently large $m$, there exists a single integer $m_0 \in \mathbb{Z}$ (depending only on $s$ and $m$) such that $m_0(g, d, s) = m_0$ for all $(g, d) \in \Omega$. Moreover, for every $(g, d) \in \Omega$ and every eigenvalue $E_j^s(g, dg^2)$ with $\xi_j := E_j^s(g, dg^2) + \frac{1}{2} + dg^2 \in [-3, 3]$,*
$$
\big|\Phi_s\big(g, dg^2, E_j^s(g, dg^2)\big) - (j - m_0)\pi\big| \le C_* g^{-2}\log g. \tag{2.6}
$$

*Proof.* Take $M_0 = 4$ in Proposition 2.2 and fix $(g_0, d_0) \in \Omega$. For $g$ large, $\partial_\xi \Phi_s(g, dg^2, -dg^2 - \frac{1}{2} + \xi) = \kappa(d)^{-1}\log g + O(1) \in [\frac{1}{2}\log g, 2\log g]$ on $[-4, 4]$, so $\Phi_s$ increases by at least $\log g > 2\pi$ as $\xi$ runs across $[-1, 1]$. Hence there exist $k \in \mathbb{Z}$ and $\xi_0 \in [-1, 1]$ with $\Phi_s(g_0, d_0 g_0^2, -d_0 g_0^2 - \frac{1}{2} + \xi_0) = (k + \frac{1}{2})\pi$. By continuity of $\Phi_s$, there is an open neighborhood $U \subset \Omega$ of $(g_0, d_0)$ on which $\Phi_s(g, dg^2, E_*(g, d)) \in ((k+\frac{1}{4})\pi, (k+\frac{3}{4})\pi)$, where $E_*(g, d) := -dg^2 - \frac{1}{2} + \xi_0$. For $g$ large enough that $C_* g^{-2}\log g < \frac{\pi}{8}$, (2.1) yields $\lceil (\Phi_s + r_s)/\pi \rceil \equiv k + 1$ on $U$. Furthermore, $E_*(g, d)$ cannot be an eigenvalue of $H_s(g, dg^2)$ for any $(g, d) \in U$: at an eigenvalue $E_j^s$, $N_s(E_j^s) = j$ whereas $N_s(E_j^s + \varepsilon) = j + 1$ for small $\varepsilon > 0$, forcing $\Phi_s(E_j^s) + r_s(E_j^s) \le (j - m_0)\pi < \Phi_s(E_j^s + \varepsilon) + r_s(E_j^s + \varepsilon)$; letting $\varepsilon \downarrow 0$ gives
$$
\big|\Phi_s(g, dg^2, E_j^s) - (j - m_0(g, d, s))\pi\big| \le C_* g^{-2}\log g < \frac{\pi}{8},
$$
contradicting $\Phi_s(E_*) \in ((k+\frac{1}{4})\pi, (k+\frac{3}{4})\pi)$. Because each ordered eigenvalue $E_j^s(g, dg^2)$ is continuous in $(g, d)$ (as follows also from Lemma 3.1 below, or standard norm-resolvent continuity of $H_s(g, \Delta)$) and never crosses $E_*(g, d)$ on $U$, the strict count $N_s(g, dg^2, E_*(g, d))$ is constant on $U$. Thus $m_0(g, d, s) = N_s(g, dg^2, E_*(g, d)) - (k + 1)$ is locally constant on the connected set $\Omega$, hence constant. This also yields (2.6). $\square$

---

## 3. Exact Jacobi-Matrix Resolvent Bounds and Holomorphic Extension

In this section we prove directly on $\ell^2(\mathbb{N}_0)$ that each barrier eigenvalue $E_j^s(g, \Delta)$ and its asymptotic counterpart $E_j^{\mathrm{asym}}(g, \Delta)$ extend holomorphically to an explicit complex polydisc around every real parameter point $(g_0, \Delta_0)$.

Write the parity-$s$ Jacobi operator on $\ell^2(\mathbb{N}_0)$ as
$$
H_s(g, \Delta) = N + g A + \Delta B,
$$
where $(N u)_j = j u_j$, $(A u)_j = \sqrt{j+1}\, u_{j+1} + \sqrt{j}\, u_{j-1} = ((a + a^\dagger) u)_j$, and $(B u)_j = s(-1)^j u_j$ (so $\|B\| = 1$). Here $a, a^\dagger$ are the standard Fock ladder operators $(a u)_j = \sqrt{j+1}\, u_{j+1}$, $(a^\dagger u)_j = \sqrt{j}\, u_{j-1}$ satisfying $[a, a^\dagger] = I$ and $N = a^\dagger a$.

**Lemma 3.1 (Explicit Kato resolvent bounds and holomorphic extension of $E_j^s$).** *Let $(g_0, d_0) \in \Omega$ with $\Delta_0 = d_0 g_0^2$, and suppose $E_j^s(g_0, \Delta_0)$ satisfies $\xi_j := E_j^s(g_0, \Delta_0) + \frac{1}{2} + \Delta_0 \in [-2, 2]$. For all sufficiently large $m$, set*
$$
r_j := \frac{1}{10\log g_0}, \qquad R_g := \frac{1}{400 g_0 \log g_0}, \qquad R_\Delta := \frac{1}{400 \log g_0},
$$
*and define the complex polydisc*
$$
D_j(g_0, \Delta_0) := \big\{(g, \Delta) \in \mathbb{C}^2 : |g - g_0| \le R_g,\; |\Delta - \Delta_0| \le R_\Delta\big\}.
$$
*Then $E_j^s(g, \Delta)$ extends uniquely to a holomorphic function on $D_j(g_0, \Delta_0)$ satisfying*
$$
\big|E_j^s(g, \Delta) - E_j^s(g_0, \Delta_0)\big| \le r_j = \frac{1}{10 \log g_0} \qquad \forall (g, \Delta) \in D_j(g_0, \Delta_0). \tag{3.1}
$$

*Proof.* We first bound the spectral gap at $(g_0, \Delta_0)$. On $\xi \in [-3, 3]$, $\partial_E \Phi_s(g_0, \Delta_0, E) = \kappa(d_0)^{-1}\log g_0 + O(1) \in [\frac{1}{2}\log g_0, 2\log g_0]$ for large $g_0$. Since $\Phi_s$ changes by at least $\frac{1}{2}\log g_0 > 2\pi$ over $[\xi_j - 1, \xi_j]$ and $[\xi_j, \xi_j + 1]$, (2.1) ensures that $E_{j-1}^s(g_0, \Delta_0)$ and $E_{j+1}^s(g_0, \Delta_0)$ both have offsets in $[-3, 3]$. By (2.6), $\Phi_s(E_{j+1}^s) - \Phi_s(E_j^s) \ge \pi - 2 C_* g_0^{-2}\log g_0 \ge \frac{\pi}{2}$, and the mean value theorem gives
$$
E_{j+1}^s(g_0, \Delta_0) - E_j^s(g_0, \Delta_0) \ge \frac{\pi/2}{2\log g_0} > \frac{1}{2\log g_0},
$$
and identically $E_j^s(g_0, \Delta_0) - E_{j-1}^s(g_0, \Delta_0) > \frac{1}{2\log g_0}$. Hence on the circle $\Gamma_j := \{z \in \mathbb{C} : |z - E_j^s(g_0, \Delta_0)| = r_j\}$ we have $|\lambda - z| \ge r_j$ for every $\lambda \in \sigma(H_s(g_0, \Delta_0))$, so $R_0(z) := (H_s(g_0, \Delta_0) - z)^{-1}$ obeys $\|R_0(z)\| \le r_j^{-1} = 10\log g_0$ and $\|B R_0(z)\| \le 10\log g_0$.

To bound $\|A R_0(z)\|$, set $b_0 := a + g_0$, so $b_0^\dagger = a^\dagger + g_0$ and $[b_0, b_0^\dagger] = I$. Then
$$
b_0^\dagger b_0 = a^\dagger a + g_0(a + a^\dagger) + g_0^2 = N + g_0 A + g_0^2 = H_s(g_0, \Delta_0) + g_0^2 - \Delta_0 B.
$$
Since $\|B\| = 1$ and $\Delta_0 > 0$, we have the operator inequality
$$
0 \le b_0^\dagger b_0 \le H_s(g_0, \Delta_0) + g_0^2 + \Delta_0, \tag{3.2}
$$
which in particular implies $\lambda + g_0^2 + \Delta_0 \ge 0$ for all $\lambda \in \sigma(H_s(g_0, \Delta_0))$. For any $u \in \mathrm{Dom}(H_s(g_0, \Delta_0))$, (3.2) and $b_0 b_0^\dagger = b_0^\dagger b_0 + I$ give
$$
\|b_0 u\| \le \big\|(H_s(g_0, \Delta_0) + g_0^2 + \Delta_0)^{1/2} u\big\|, \qquad \|b_0^\dagger u\| = \sqrt{\|b_0 u\|^2 + \|u\|^2} \le \|b_0 u\| + \|u\|.
$$
Because $A = a + a^\dagger = b_0 + b_0^\dagger - 2 g_0$, we obtain
$$
\|A u\| \le \|b_0 u\| + \|b_0^\dagger u\| + 2 g_0 \|u\| \le 2\big\|(H_s(g_0, \Delta_0) + g_0^2 + \Delta_0)^{1/2} u\big\| + (2g_0 + 1)\|u\|.
$$
For $z \in \Gamma_j$, we have $z + g_0^2 + \Delta_0 = g_0^2 + \xi_j - \frac{1}{2} + (z - E_j^s)$, so $|z + g_0^2 + \Delta_0| \le 2 g_0^2$ for large $g_0$. By the spectral theorem for the self-adjoint operator $H_s(g_0, \Delta_0)$, for every $\lambda \in \sigma(H_s(g_0, \Delta_0))$:
$$
\frac{\sqrt{\lambda + g_0^2 + \Delta_0}}{|\lambda - z|} \le \frac{\sqrt{|\lambda - z|} + \sqrt{|z + g_0^2 + \Delta_0|}}{|\lambda - z|} \le \frac{1}{\sqrt{r_j}} + \frac{\sqrt{2}\, g_0}{r_j} \le 15 g_0 \log g_0
$$
for large $g_0$. Combining these bounds for $u = R_0(z) f$ gives, for all $z \in \Gamma_j$,
$$
\|A R_0(z)\| \le 30 g_0 \log g_0 + (2 g_0 + 1)(10 \log g_0) \le 51 g_0 \log g_0. \tag{3.3}
$$

Now let $(g, \Delta) \in D_j(g_0, \Delta_0)$ and set $T := H_s(g, \Delta) - H_s(g_0, \Delta_0) = (g - g_0) A + (\Delta - \Delta_0) B$. By (3.3) and $\|B R_0(z)\| \le 10\log g_0$,
$$
\|T R_0(z)\| \le \frac{51}{400} + \frac{10}{400} = \frac{61}{400} < \frac{1}{4} \qquad \forall z \in \Gamma_j.
$$
Hence the Neumann series $(H_s(g, \Delta) - z)^{-1} = R_0(z)\sum_{\ell=0}^\infty (-T R_0(z))^\ell$ converges uniformly on $\Gamma_j \times D_j(g_0, \Delta_0)$ in operator norm, defining a holomorphic bounded-operator-valued function of $(g, \Delta) \in D_j(g_0, \Delta_0)$. The Riesz projection
$$
P_j(g, \Delta) := -\frac{1}{2\pi i}\oint_{\Gamma_j} (H_s(g, \Delta) - z)^{-1}\, dz
$$
is holomorphic on $D_j(g_0, \Delta_0)$ and obeys
$$
\|P_j(g, \Delta) - P_j(g_0, \Delta_0)\| \le \frac{1}{2\pi}(2\pi r_j) \cdot \frac{1}{r_j}\cdot \frac{1/4}{1 - 1/4} = \frac{1}{3} < 1.
$$
Therefore $\operatorname{rank} P_j(g, \Delta) = \operatorname{rank} P_j(g_0, \Delta_0) = 1$ on $D_j(g_0, \Delta_0)$, so $H_s(g, \Delta)$ has a unique simple eigenvalue $E_j^s(g, \Delta)$ inside $\Gamma_j$. Letting $\psi_0$ be a unit eigenvector of $H_s(g_0, \Delta_0)$ for $E_j^s(g_0, \Delta_0)$, we have $|\langle \psi_0, P_j(g, \Delta)\psi_0 \rangle - 1| \le \frac{1}{3}$, so $\langle \psi_0, P_j(g, \Delta)\psi_0 \rangle \neq 0$, and since $H_s P_j = -\frac{1}{2\pi i}\oint_{\Gamma_j} z (H_s - z)^{-1} dz$,
$$
E_j^s(g, \Delta) = \frac{\oint_{\Gamma_j} z \langle \psi_0, (H_s(g, \Delta) - z)^{-1} \psi_0 \rangle\, dz}{\oint_{\Gamma_j} \langle \psi_0, (H_s(g, \Delta) - z)^{-1} \psi_0 \rangle\, dz}
$$
is holomorphic on $D_j(g_0, \Delta_0)$ and satisfies $|E_j^s(g, \Delta) - E_j^s(g_0, \Delta_0)| < r_j$. $\square$

**Lemma 3.2 (Holomorphic extension of $E_j^{\mathrm{asym}}$ and real $C^0$ error).** *Under the hypotheses of Lemma 3.1, let $k := j - m_0 \in \mathbb{Z}$. For all sufficiently large $m$, the quantization equation $\Phi_s(g, \Delta, E) = k\pi$ admits a unique holomorphic solution $E_j^{\mathrm{asym}}(g, \Delta)$ on $D_j(g_0, \Delta_0)$ satisfying*
$$
\big|E_j^{\mathrm{asym}}(g, \Delta) - E_j^{\mathrm{asym}}(g_0, \Delta_0)\big| \le \frac{1}{10\log g_0} \qquad \forall (g, \Delta) \in D_j(g_0, \Delta_0). \tag{3.4}
$$
*Moreover, the discrepancy $f_j(g, \Delta) := E_j^s(g, \Delta) - E_j^{\mathrm{asym}}(g, \Delta)$ is holomorphic on $D_j(g_0, \Delta_0)$ and satisfies:*
$$
|f_j(g, \Delta)| \le \frac{1}{4\log g_0} \quad \forall (g, \Delta) \in D_j(g_0, \Delta_0), \qquad |f_j(g, \Delta)| \le \frac{2 C_*}{g_0^2} \quad \forall (g, \Delta) \in D_j(g_0, \Delta_0) \cap \mathbb{R}^2. \tag{3.5}
$$

*Proof.* Analytically continue $\gamma_s(z) = -\frac{1}{2i}\big[\log\Gamma(a_s + \frac{iz}{2}) - \log\Gamma(a_s - \frac{iz}{2})\big]$ via Schwarz reflection. For real $(g, \Delta) \in D_j(g_0, \Delta_0) \cap \mathbb{R}^2$, by (3.1) we have $E_j^s(g, \Delta) + \frac{1}{2} + \Delta \in [-2.5, 2.5]$, so (2.6) gives $|\Phi_s(g, \Delta, E_j^s(g, \Delta)) - k\pi| \le C_* g^{-2}\log g$. Since $\partial_E \Phi_s(g, \Delta, E) \ge \frac{1}{2}\log g_0$ on $\xi \in [-3, 3]$, there is a unique real root $E_j^{\mathrm{asym}}(g, \Delta)$ of $\Phi_s(g, \Delta, E) = k\pi$ near $E_j^s(g, \Delta)$, and the mean value theorem yields
$$
\big|E_j^s(g, \Delta) - E_j^{\mathrm{asym}}(g, \Delta)\big| \le \frac{C_* g^{-2}\log g}{\frac{1}{2}\log g_0} \le \frac{2 C_*}{g_0^2}
$$
for large $g_0$ (using $g = g_0(1 + O(g_0^{-2}))$).

Now let $E_0 := E_j^{\mathrm{asym}}(g_0, \Delta_0)$ and consider $(g, \Delta) \in D_j(g_0, \Delta_0)$ and $|E - E_0| \le r_0 := \frac{1}{10\log g_0}$. Here $d = \Delta/g^2 = d_0 + O(g_0^{-2}(\log g_0)^{-1})$ lies in $|d - 1| \le \frac{1}{8}$, where $\kappa(d), \theta(d), J(d), C(d)$ are holomorphic with uniformly bounded derivatives; likewise $\xi = E + \frac{1}{2} + \Delta = \xi_0 + O((\log g_0)^{-1})$ satisfies $\Re(a_s \pm \frac{i\xi}{2\kappa}) \ge \frac{1}{4} - O((\log g_0)^{-1}) \ge \frac{1}{8} > 0$, so $\Phi_s(g, \Delta, E)$ is holomorphic on this domain. Setting $F(E; g, \Delta) := \Phi_s(g, \Delta, E) - k\pi$:
- On $|E - E_0| = r_0$, $\partial_E F(E; g_0, \Delta_0) = \kappa(d_0)^{-1}\log g_0 + O(1)$ and $\partial_{EE} F = O(1)$, so $|F(E; g_0, \Delta_0)| \ge \frac{1}{2}(\log g_0) r_0 - O(r_0^2) \ge \frac{1}{30}$.
- Since $|\partial_g \Phi_s| \le 10 g_0$ and $|\partial_\Delta \Phi_s| \le 2\log g_0$ on the polydisc, for all $(g, \Delta) \in D_j(g_0, \Delta_0)$ and $|E - E_0| = r_0$,
  $$
  |F(E; g, \Delta) - F(E; g_0, \Delta_0)| \le 10 g_0 R_g + 2(\log g_0) R_\Delta = \frac{1}{40\log g_0} + \frac{1}{200} < \frac{1}{100} < \frac{1}{30}.
  $$
By Rouché's theorem, $F(E; g, \Delta) = 0$ has a unique simple root $E_j^{\mathrm{asym}}(g, \Delta)$ inside $|E - E_0| < r_0$, which is holomorphic on $D_j(g_0, \Delta_0)$ by the argument principle formula. Finally, combining (3.1), (3.4), and $|E_j^s(g_0, \Delta_0) - E_0| \le 2 C_* g_0^{-2}$ yields $|f_j(g, \Delta)| \le \frac{1}{5\log g_0} + \frac{2 C_*}{g_0^2} \le \frac{1}{4\log g_0}$ on $D_j(g_0, \Delta_0)$. $\square$

---

## 4. Upgrading $C^0$ to $C^2$ Bounds via Holomorphic-Real Interpolation

**Lemma 4.1 (1D holomorphic-real $C^2$ interpolation).** *Let $h$ be holomorphic on the closed disc $\{w \in \mathbb{C} : |w| \le 2\}$, real-valued on $[-1, 1]$, and satisfy*
$$
\sup_{|w| \le 2} |h(w)| \le M_1, \qquad \sup_{x \in [-1, 1]} |h(x)| \le M_0,
$$
*with $0 < M_0 \le 10^{-4} M_1$. Then*
$$
|h'(0)| \le 3 M_0^{3/4} M_1^{1/4}, \qquad |h''(0)| \le 3 M_0^{1/2} M_1^{1/2}. \tag{4.1}
$$

*Proof.* For every $x \in [-\frac{1}{2}, \frac{1}{2}]$, the circle $\{|w - x| = \frac{3}{2}\}$ lies in $\{|w| \le 2\}$, so Cauchy's integral formula gives
$$
|h^{(4)}(x)| \le \frac{4!\, M_1}{(3/2)^4} = \frac{128}{27} M_1 < 5 M_1.
$$
For any $x \in [-\frac{1}{4}, \frac{1}{4}]$ and $\delta \in (0, \frac{1}{4}]$, averaging the fourth-order Taylor expansions of $h(x + \delta)$ and $h(x - \delta)$ about $x$ yields
$$
h(x + \delta) + h(x - \delta) - 2 h(x) = \delta^2 h''(x) + \frac{\delta^4}{24}\big(h^{(4)}(\xi_+) + h^{(4)}(\xi_-)\big)
$$
with $\xi_\pm \in (x - \delta, x + \delta) \subset (-\frac{1}{2}, \frac{1}{2})$, hence
$$
|h''(x)| \le \frac{4 M_0}{\delta^2} + \frac{5}{12} M_1 \delta^2.
$$
Setting $\delta := \big(\frac{48 M_0}{5 M_1}\big)^{1/4}$ gives $\delta \le (9.6 \times 10^{-4})^{1/4} < 0.18 < \frac{1}{4}$ and
$$
\sup_{x \in [-1/4, 1/4]} |h''(x)| \le \sqrt{\frac{20}{3} M_0 M_1} < 3 M_0^{1/2} M_1^{1/2}.
$$
In particular, $|h''(0)| \le 3 M_0^{1/2} M_1^{1/2}$. Next, for any $\eta \in (0, \frac{1}{4}]$, second-order Taylor expansion gives
$$
h(\eta) - h(-\eta) = 2\eta h'(0) + \frac{\eta^2}{2}\big(h''(\zeta_+) - h''(\zeta_-)\big), \qquad \zeta_\pm \in (-\eta, \eta),
$$
so $|h'(0)| \le \frac{M_0}{\eta} + \frac{3}{2} M_0^{1/2} M_1^{1/2} \eta$. Choosing $\eta := \big(\frac{4 M_0}{9 M_1}\big)^{1/4} < 0.09 < \frac{1}{4}$ gives $|h'(0)| \le \sqrt{6}\, M_0^{3/4} M_1^{1/4} < 3 M_0^{3/4} M_1^{1/4}$. $\square$

**Proposition 4.2 (Uniform $C^2$ error bounds for $E_j^s - E_j^{\mathrm{asym}}$).** *Under the hypotheses of Lemma 3.1, the discrepancy $f_j = E_j^s - E_j^{\mathrm{asym}}$ satisfies at $(g_0, \Delta_0)$, uniformly across all $(g_0, d_0) \in \Omega$ and $\xi_j \in [-2, 2]$:*
$$
\begin{aligned}
|f_j| &= O(g_0^{-2}), &
|\partial_\Delta f_j| &= O\big(g_0^{-3/2}(\log g_0)^{3/4}\big), &
|\partial_g f_j| &= O\big(g_0^{-1/2}(\log g_0)^{3/4}\big), \\
|\partial_{\Delta\Delta} f_j| &= O\big(g_0^{-1}(\log g_0)^{3/2}\big), &
|\partial_{g\Delta} f_j| &= O\big((\log g_0)^{3/2}\big), &
|\partial_{gg} f_j| &= O\big(g_0(\log g_0)^{3/2}\big).
\end{aligned} \tag{4.2}
$$

*Proof.* Set $M_0 = 2 C_* g_0^{-2}$ and $M_1 = (4\log g_0)^{-1}$, so $M_0 / M_1 = 8 C_* g_0^{-2}\log g_0 \le 10^{-4}$ for large $m$. Define four one-variable functions holomorphic on $\{|w| \le 2\}$ (since $(g_0 + \frac{R_g}{2} w, \Delta_0 + \frac{R_\Delta}{2} w') \in D_j(g_0, \Delta_0)$ whenever $|w|, |w'| \le 2$):
$$
\begin{aligned}
h_1(w) &:= f_j\!\left(g_0 + \frac{R_g}{2} w,\; \Delta_0\right), &
h_2(w) &:= f_j\!\left(g_0,\; \Delta_0 + \frac{R_\Delta}{2} w\right), \\
h_\pm(w) &:= f_j\!\left(g_0 + \frac{R_g}{2} w,\; \Delta_0 \pm \frac{R_\Delta}{2} w\right).
\end{aligned}
$$
Applying Lemma 4.1 to $h_1$ and $h_2$ gives
$$
|\partial_g f_j| \le \frac{6 M_0^{3/4} M_1^{1/4}}{R_g}, \qquad |\partial_\Delta f_j| \le \frac{6 M_0^{3/4} M_1^{1/4}}{R_\Delta}, \qquad
|\partial_{gg} f_j| \le \frac{12 M_0^{1/2} M_1^{1/2}}{R_g^2}, \qquad |\partial_{\Delta\Delta} f_j| \le \frac{12 M_0^{1/2} M_1^{1/2}}{R_\Delta^2}.
$$
For the mixed derivative, polarization gives $h_+''(0) - h_-''(0) = R_g R_\Delta\, \partial_{g\Delta} f_j(g_0, \Delta_0)$, so Lemma 4.1 applied to $h_\pm$ yields
$$
|\partial_{g\Delta} f_j(g_0, \Delta_0)| \le \frac{|h_+''(0)| + |h_-''(0)|}{R_g R_\Delta} \le \frac{6 M_0^{1/2} M_1^{1/2}}{R_g R_\Delta}.
$$
Substituting $M_0 = O(g_0^{-2})$, $M_1 = O((\log g_0)^{-1})$, $R_g = \frac{1}{400 g_0 \log g_0}$, and $R_\Delta = \frac{1}{400 \log g_0}$ yields all six estimates in (4.2). $\square$

---

## 5. Strict Concavity and the Single-Interval Theorem

Set the extended transition interval
$$
I_{\mathrm{ext}} := [G - 1,\; H_{s,m} + 2].
$$
By (2.3), $I_{\mathrm{ext}} \subset [G - 1, G + 3\log G]$ for large $m$. For each $(n, j_0) \in \mathbb{Z}_{\ge 0}^2$, define the cell-branch set
$$
S_{s,m}^{(n, j_0)} := \Big\{g \ge 2 : \exists \Delta \ge 0,\; E_{j_0}^s(g, \Delta) + g^2 \ge n \;\text{ and }\; E_{j_0+m-1}^s(g, \Delta) + g^2 < n + 1\Big\},
$$
and put $A_{n, j_0} := S_{s,m}^{(n, j_0)} \cap I_{\mathrm{ext}}$. Clearly $S_{s,m} \cap I_{\mathrm{ext}} = \bigcup_{n, j_0 \ge 0} A_{n, j_0}$.

For fixed $n \in \{0, 1, \dots, \lfloor 3G \rfloor\}$ and $u \in [-\frac{1}{2}, \frac{1}{2}]$, write $\Delta(g, n, u) := g^2 - n - 1 + u$ and define the asymptotic left/right endpoint phases
$$
\begin{aligned}
\Phi_L(g, u) &:= \Phi_s\big(g,\; g^2 - n - 1 + u,\; n - g^2\big), \\
\Phi_R(g, u) &:= \Phi_s\big(g,\; g^2 - n - 1 + u,\; n + 1 - g^2\big) - \pi(m - 1),
\end{aligned}
$$
so that $\Phi_R(g, u) - \Phi_L(g, u) = W(g, n, u) - \pi(m - 1)$ and the corresponding barrier offsets are $\xi_L = u - \frac{1}{2}$ and $\xi_R = u + \frac{1}{2}$.

**Theorem 5.1 (Single-Interval Theorem).** *For all sufficiently large $m$ and every $(n, j_0) \in \mathbb{Z}_{\ge 0}^2$, the set $A_{n, j_0} = S_{s,m}^{(n, j_0)} \cap I_{\mathrm{ext}}$ is either empty or a single interval (connected).*

*Proof.* Suppose $A_{n, j_0} \neq \emptyset$. By Proposition 2.3(2), every $g \in A_{n, j_0}$ has $0 \le n \le 3G$ and admits a witness $\Delta_* = g^2 - n - 1 + u_*$ with $|u_*| \le C_1\sqrt{(\log G)/G} < \frac{1}{16}$ for large $m$.

**Step 1: Reduction to a single closed domain $\widetilde{J}_{n, j_0}$.** Let $k_0 := j_0 - m_0 \in \mathbb{Z}$ (with $m_0$ from Lemma 2.4) and define
$$
\widetilde{J}_{n, j_0} := \Big\{g \in I_{\mathrm{ext}} : \Phi_L(g, -\tfrac{1}{4}) + 1 \le k_0 \pi \le \Phi_L(g, \tfrac{1}{4}) - 1\Big\}.
$$
We compute the partial derivatives of $\Phi_L(g, u)$ for $g \in I_{\mathrm{ext}}$, $0 \le n \le 3G$, and $|u| \le \frac{1}{2}$, where $1 - d = \frac{n+1-u}{g^2} = O(g^{-1})$, $\partial_g d = \frac{2(n+1-u)}{g^3} = O(g^{-2})$, $\partial_{gg} d = O(g^{-3})$, $\partial_u d = g^{-2}$, $\partial_{gu} d = -2g^{-3}$, and $\partial_{uu} d = 0$. Since $J(d) + (1-d)J'(d) = 1 + O((1-d)^2)$ (its value at $d = 1$ is $J(1) = 1$ and its $d$-derivative is $(1-d)J''(d) = O(|1-d|)$), differentiating $g^2 J(d)$ and the remaining terms yields
$$
\begin{aligned}
\partial_g \Phi_L(g, u) &= 2g\big[J(d) + (1-d)J'(d)\big] + O(g^{-1}) = 2g + O(g^{-1}), \\
\partial_u \Phi_L(g, u) &= \log g + C(1) - \frac{\pi}{2} + \gamma_s'\!\left(u - \frac{1}{2}\right) + O\!\left(\frac{\log g}{g}\right) = \log g + O(1), \\
\partial_{gg} \Phi_L(g, u) &= 2 + O(g^{-2}), \qquad \partial_{gu} \Phi_L(g, u) = O(g^{-1}), \\
\partial_{uu} \Phi_L(g, u) &= \gamma_s''\!\left(u - \frac{1}{2}\right) + O(g^{-1}),
\end{aligned} \tag{5.1}
$$
and identically for $\Phi_R(g, u)$ with $u - \frac{1}{2}$ replaced by $u + \frac{1}{2}$.

Because $\partial_g \Phi_L(g, \pm\frac{1}{4}) = 2g + O(g^{-1}) > 0$, both $g \mapsto \Phi_L(g, -\frac{1}{4})$ and $g \mapsto \Phi_L(g, \frac{1}{4})$ are strictly increasing on $I_{\mathrm{ext}}$; therefore $\widetilde{J}_{n, j_0}$ is a single closed interval.

We verify $A_{n, j_0} \subset \widetilde{J}_{n, j_0}$. For any $g \in A_{n, j_0}$ with witness $u_* \in [-\frac{1}{16}, \frac{1}{16}]$, we have $E_{j_0}^s(g, \Delta_*) + g^2 \ge n$ and $E_{j_0+m-1}^s(g, \Delta_*) + g^2 < n + 1$, so by (2.1) at $E = n - g^2$ and $E = n + 1 - g^2$:
$$
\Phi_L(g, u_*) \le k_0 \pi + C_* g^{-2}\log g, \qquad \Phi_R(g, u_*) \ge k_0 \pi - C_* g^{-2}\log g.
$$
By (2.2) and (2.3), $\Phi_R(g, u_*) - \Phi_L(g, u_*) = W(g, n, u_*) - \pi(m-1) \le \log(g/G) + O(g^{-1}) = O(g^{-1}\log g)$, whence $|\Phi_L(g, u_*) - k_0\pi| = O(g^{-1}\log g)$. Since $\partial_u \Phi_L = \log g + O(1)$ and $|u_*| \le \frac{1}{16}$,
$$
\Phi_L(g, -\tfrac{1}{4}) + \frac{1}{8}\log g \le \Phi_L(g, u_*) \le \Phi_L(g, \tfrac{1}{4}) - \frac{1}{8}\log g,
$$
so $\Phi_L(g, -\frac{1}{4}) + 1 \le k_0\pi \le \Phi_L(g, \frac{1}{4}) - 1$ for large $m$, proving $g \in \widetilde{J}_{n, j_0}$.

**Step 2: Exact implicit functions $u_L(g), u_R(g)$ on $\widetilde{J}_{n, j_0}$.** Fix any $g \in \widetilde{J}_{n, j_0}$. For any $u \in [-\frac{3}{8}, \frac{3}{8}]$, since $|\Phi_L(g, u) - k_0\pi| \le \frac{3}{8}\log g + O(1)$ whereas shifting $E$ from $n - g^2$ by $\pm 1$ shifts $\Phi_s$ by $\pm(\log g + O(1))$, (2.1) implies $E_{j_0}^s(g, \Delta(g, n, u)) + g^2 \in [n - 1, n + 1]$ and $E_{j_0+m-1}^s(g, \Delta(g, n, u)) + g^2 \in [n, n + 2]$; thus both eigenvalues have barrier offsets in $[-2, 2]$ for every $(g, u) \in \widetilde{J}_{n, j_0} \times [-\frac{3}{8}, \frac{3}{8}]$.

By Proposition 4.2 and $\partial_\Delta E_j^{\mathrm{asym}} = -\partial_\Delta \Phi_s / \partial_E \Phi_s = -1 + O((\log g)^{-1})$, for both $j \in \{j_0, j_0 + m - 1\}$ we have
$$
\frac{\partial}{\partial u}\big(E_j^s(g, \Delta(g, n, u)) + g^2\big) = \partial_\Delta E_j^s(g, \Delta(g, n, u)) = -1 + O\!\left(\frac{1}{\log g}\right) < -\frac{1}{2} \tag{5.2}
$$
throughout $\widetilde{J}_{n, j_0} \times [-\frac{3}{8}, \frac{3}{8}]$. At $u = -\frac{1}{4}$, $\Phi_L(g, -\frac{1}{4}) \le k_0\pi - 1$, so (2.1) gives $N_s(n - g^2) \le j_0$, i.e., $E_{j_0}^s + g^2 \ge n$; at $u = \frac{1}{4}$, $\Phi_L(g, \frac{1}{4}) \ge k_0\pi + 1$, so $N_s(n - g^2) \ge j_0 + 1$, i.e., $E_{j_0}^s + g^2 < n$. Similarly, because $|\Phi_R(g, u) - \Phi_L(g, u)| = |W(g, n, u) - \pi(m-1)| \le 1$ on $[-\frac{3}{8}, \frac{3}{8}]$ (by (2.2) and $D_s(1, \pm\frac{3}{8}) < 1$ or simply taking $\delta_1$ small enough that $D_s(d, \pm\frac{3}{8}) \le C'$ is bounded while $\frac{1}{8}\log g \gg C' + 2$), at $u = -\frac{3}{8}$ we have $\Phi_R(g, -\frac{3}{8}) \le \Phi_L(g, -\frac{1}{4}) - \frac{1}{8}\log g + O(1) < k_0\pi - 1$, giving $E_{j_0+m-1}^s + g^2 \ge n + 1$, while at $u = \frac{3}{8}$ we have $\Phi_R(g, \frac{3}{8}) > k_0\pi + 1$, giving $E_{j_0+m-1}^s + g^2 < n + 1$.

By (5.2) and the implicit function theorem, there exist unique $C^2$ (in fact real-analytic) functions $u_L : \widetilde{J}_{n, j_0} \to (-\frac{1}{4}, \frac{1}{4})$ and $u_R : \widetilde{J}_{n, j_0} \to (-\frac{3}{8}, \frac{3}{8})$ solving
$$
E_{j_0}^s\big(g, g^2 - n - 1 + u_L(g)\big) + g^2 = n, \qquad
E_{j_0+m-1}^s\big(g, g^2 - n - 1 + u_R(g)\big) + g^2 = n + 1.
$$
By strict decrease (5.2), for every $g \in \widetilde{J}_{n, j_0}$ there exists $u \in [-\frac{3}{8}, \frac{3}{8}]$ with $E_{j_0}^s + g^2 \ge n$ and $E_{j_0+m-1}^s + g^2 < n + 1$ if and only if $u_R(g) < u \le u_L(g)$ for some $u$, i.e., if and only if $H_{n, j_0}(g) := u_L(g) - u_R(g) > 0$. Since every witness in $A_{n, j_0}$ has $|u_*| < \frac{1}{16} < \frac{3}{8}$, we obtain the exact characterization
$$
A_{n, j_0} = \big\{g \in \widetilde{J}_{n, j_0} : H_{n, j_0}(g) > 0\big\}, \qquad H_{n, j_0}(g) := u_L(g) - u_R(g) = \Delta_L(g) - \Delta_R(g), \tag{5.3}
$$
where $\Delta_L(g) := g^2 - n - 1 + u_L(g)$ and $\Delta_R(g) := g^2 - n - 1 + u_R(g)$. Moreover, since $|\Phi_R(g, u) - \Phi_L(g, u)| = O(1)$ and $\partial_u \Phi_R = \log g + O(1)$, we have
$$
|u_R(g) - u_L(g)| = O\!\left(\frac{1}{\log g}\right) \qquad \forall g \in \widetilde{J}_{n, j_0}. \tag{5.4}
$$

**Step 3: Asymptotic second derivative of $u_L^{\mathrm{asym}} - u_R^{\mathrm{asym}}$.** Let $u_L^{\mathrm{asym}}(g), u_R^{\mathrm{asym}}(g)$ solve $\Phi_L(g, u_L^{\mathrm{asym}}(g)) = k_0\pi$ and $\Phi_R(g, u_R^{\mathrm{asym}}(g)) = k_0\pi$ on $\widetilde{J}_{n, j_0}$, and put $\Delta_L^{\mathrm{asym}}(g) := g^2 - n - 1 + u_L^{\mathrm{asym}}(g)$, $\Delta_R^{\mathrm{asym}}(g) := g^2 - n - 1 + u_R^{\mathrm{asym}}(g)$. Implicit differentiation of $\Phi_L(g, u_L^{\mathrm{asym}}(g)) = k_0\pi$ using (5.1) gives
$$
(u_L^{\mathrm{asym}})'(g) = -\frac{\partial_g \Phi_L}{\partial_u \Phi_L} = -\frac{2g}{\log g}\left(1 + O\!\left(\frac{1}{\log g}\right)\right),
$$
and
$$
\begin{aligned}
(u_L^{\mathrm{asym}})''(g) &= -\frac{\partial_{gg}\Phi_L + 2\partial_{gu}\Phi_L\cdot (u_L^{\mathrm{asym}})' + \partial_{uu}\Phi_L\cdot \big((u_L^{\mathrm{asym}})'\big)^2}{\partial_u \Phi_L} \\
&= -\frac{4 g^2}{(\log g)^3}\,\gamma_s''\!\left(u_L^{\mathrm{asym}}(g) - \frac{1}{2}\right) + O\!\left(\frac{g^2}{(\log g)^4}\right).
\end{aligned}
$$
Identically,
$$
(u_R^{\mathrm{asym}})''(g) = -\frac{4 g^2}{(\log g)^3}\,\gamma_s''\!\left(u_R^{\mathrm{asym}}(g) + \frac{1}{2}\right) + O\!\left(\frac{g^2}{(\log g)^4}\right).
$$
Subtracting gives
$$
(u_L^{\mathrm{asym}})''(g) - (u_R^{\mathrm{asym}})''(g) = \frac{4 g^2}{(\log g)^3}\left[\gamma_s''\!\left(u_R^{\mathrm{asym}}(g) + \frac{1}{2}\right) - \gamma_s''\!\left(u_L^{\mathrm{asym}}(g) - \frac{1}{2}\right)\right] + O\!\left(\frac{g^2}{(\log g)^4}\right). \tag{5.5}
$$
From the digamma series [DLMF 5.7.6], for $a > 0$ and $y \in \mathbb{R}$,
$$
\gamma_s'(x) = -\frac{1}{2}\Re\psi\!\left(a_s + \frac{ix}{2}\right) = \frac{\gamma_{\mathrm{EM}}}{2} - \frac{1}{2}\sum_{k=0}^\infty\left(\frac{1}{k+1} - \frac{k + a_s}{(k + a_s)^2 + x^2/4}\right),
$$
so termwise differentiation gives the strictly convergent series
$$
\gamma_s''(x) = -\frac{1}{4}\sum_{k=0}^\infty \frac{(k + a_s) x}{\big((k + a_s)^2 + x^2/4\big)^2}. \tag{5.6}
$$
Hence $\gamma_s''$ is odd in $x$ and strictly negative on $(0, \infty)$. Set $\alpha_s := \min_{x \in [1/8, 7/8]} (-\gamma_s''(x)) > 0$ (explicitly $\alpha_- \approx 0.9687$, $\alpha_+ \approx 0.0818$). Since $|u_L(g)| < \frac{1}{4}$, $|u_L - u_L^{\mathrm{asym}}| = O(g^{-2})$, and $|u_R - u_L| = O((\log g)^{-1})$ by (5.4), for large $m$ we have $u_R^{\mathrm{asym}}(g) + \frac{1}{2} \in [\frac{1}{8}, \frac{7}{8}]$ and $u_L^{\mathrm{asym}}(g) - \frac{1}{2} \in [-\frac{7}{8}, -\frac{1}{8}]$ on all of $\widetilde{J}_{n, j_0}$. Therefore
$$
\gamma_s''\!\left(u_R^{\mathrm{asym}}(g) + \frac{1}{2}\right) - \gamma_s''\!\left(u_L^{\mathrm{asym}}(g) - \frac{1}{2}\right) \le -2\alpha_s,
$$
and (5.5) gives
$$
(u_L^{\mathrm{asym}})''(g) - (u_R^{\mathrm{asym}})''(g) \le -\frac{6\alpha_s g^2}{(\log g)^3} \qquad \forall g \in \widetilde{J}_{n, j_0}. \tag{5.7}
$$

**Step 4: Controlling the discrepancy $\delta_L''(g) - \delta_R''(g)$.** Let $j \in \{j_0, j_0 + m - 1\}$, $n_* \in \{n, n + 1\}$, and write $F(g, \Delta) := E_j^s(g, \Delta) + g^2$, $F_0(g, \Delta) := E_j^{\mathrm{asym}}(g, \Delta) + g^2$, so $F = F_0 + f_j$. Let $\Delta(g)$ solve $F(g, \Delta(g)) = n_*$, $\Delta^{\mathrm{asym}}(g)$ solve $F_0(g, \Delta^{\mathrm{asym}}(g)) = n_*$, and $\delta(g) := \Delta(g) - \Delta^{\mathrm{asym}}(g)$.

First record the derivative bounds for $F_0(g, \Delta) = E_j^{\mathrm{asym}}(g, \Delta) + g^2$ at $(g, \Delta)$ with $\Delta = g^2 - n - 1 + u$ ($|u| \le \frac{1}{2}$). Differentiating $\Phi_s(g, \Delta, E_0) = k\pi$ (where $\partial_E \Phi_s = \log g + O(1)$, $\partial_\Delta \Phi_s = \log g + O(1)$, $\partial_g \Phi_s = 2g(1 + \frac{\pi}{2}) + O(1)$, every $\partial_E^p \partial_\Delta^q \Phi_s$ with $p+q \ge 2$ is $O(1)$, every $\partial_g \partial_E^p \partial_\Delta^q \Phi_s$ with $p+q \ge 1$ is $O(g^{-1})$, and $\partial_{gg}\partial_E^p\partial_\Delta^q \Phi_s = O(g^{-2})$ for $p+q \ge 1$ while $\partial_{gg}\Phi_s = O(1)$) yields
$$
\begin{aligned}
F_{0,\Delta} &= -1 + O((\log g)^{-1}), & F_{0,g} &= 2g + O(g/\log g), \\
\partial_\Delta^p F_{0,\Delta\Delta} &= O((\log g)^{-1}), & \partial_\Delta^p F_{0,g\Delta} &= O(g/(\log g)^2), & \partial_\Delta^p F_{0,gg} &= O(g^2/(\log g)^3) \quad (p \in \{0, 1\}).
\end{aligned} \tag{5.8}
$$
From (3.5) and $F_{0,\Delta} \le -\frac{1}{2}$, we get $|\delta(g)| \le 2|f_j(g, \Delta(g))| = O(g^{-2})$. Comparing $\Delta' = -F_g / F_\Delta$ with $(\Delta^{\mathrm{asym}})' = -F_{0,g} / F_{0,\Delta}$ using (4.2), (5.8), and $|\delta| = O(g^{-2})$ gives $|\Delta'|, |(\Delta^{\mathrm{asym}})'| \le 4g$ and
$$
|\delta'(g)| \le C\Big(|f_{j,g}| + |F_{0,g\Delta}||\delta| + g(|f_{j,\Delta}| + |F_{0,\Delta\Delta}||\delta|)\Big) = O\!\left(g^{-1/2}(\log g)^{3/4}\right).
$$
Finally, compare
$$
\Delta'' = -\frac{F_{gg} + 2 F_{g\Delta}\Delta' + F_{\Delta\Delta}(\Delta')^2}{F_\Delta}
$$
evaluated at $(g, \Delta)$ against the corresponding expression for $(\Delta^{\mathrm{asym}})''$ with $F_0$ evaluated at $(g, \Delta^{\mathrm{asym}})$. By (4.2), (5.8), $|\delta| = O(g^{-2})$, $|\delta'| = O(g^{-1/2}(\log g)^{3/4})$, and $|\Delta'|, |(\Delta^{\mathrm{asym}})'| \le 4g$:
- $|F_{gg}(g,\Delta) - F_{0,gg}(g,\Delta^{\mathrm{asym}})| \le |f_{j,gg}| + |\partial_\Delta F_{0,gg}||\delta| = O\big(g(\log g)^{3/2}\big)$,
- $|F_{g\Delta}(g,\Delta)\Delta' - F_{0,g\Delta}(g,\Delta^{\mathrm{asym}})(\Delta^{\mathrm{asym}})'| \le C\big(|f_{j,g\Delta}| g + |\partial_\Delta F_{0,g\Delta}||\delta|g + |F_{0,g\Delta}||\delta'|\big) = O\big(g(\log g)^{3/2}\big)$,
- $|F_{\Delta\Delta}(g,\Delta)(\Delta')^2 - F_{0,\Delta\Delta}(g,\Delta^{\mathrm{asym}})((\Delta^{\mathrm{asym}})')^2| \le C\big(|f_{j,\Delta\Delta}| g^2 + |\partial_\Delta F_{0,\Delta\Delta}||\delta|g^2 + |F_{0,\Delta\Delta}| g |\delta'|\big) = O\big(g(\log g)^{3/2}\big)$,
- $|F_\Delta(g,\Delta) - F_{0,\Delta}(g,\Delta^{\mathrm{asym}})|\cdot |(\Delta^{\mathrm{asym}})''| = O\big(g^{-3/2}(\log g)^{3/4}\cdot g^2(\log g)^{-3}\big) = O\big(g^{1/2}(\log g)^{-9/4}\big)$.

Hence $|\delta_L''(g)| + |\delta_R''(g)| = O\big(g(\log g)^{3/2}\big)$. Combining this with (5.7) yields, for all sufficiently large $m$ and all $g \in \widetilde{J}_{n, j_0}$,
$$
H''_{n, j_0}(g) = \big((u_L^{\mathrm{asym}})''(g) - (u_R^{\mathrm{asym}})''(g)\big) + \delta_L''(g) - \delta_R''(g) \le -\frac{4\alpha_s g^2}{(\log g)^3} < 0. \tag{5.9}
$$
Thus $H_{n, j_0}$ is strictly concave on the closed interval $\widetilde{J}_{n, j_0}$. By (5.3), $A_{n, j_0} = \{g \in \widetilde{J}_{n, j_0} : H_{n, j_0}(g) > 0\}$ is either empty or a single interval (connected). $\square$

---

## 6. The Overlap Chain Lemma

By Theorem 5.1, every nonempty $A_{n, j_0}$ is a single connected interval inside $I_{\mathrm{ext}} = [G - 1, H_{s,m} + 2]$. We now show that intervals with $n \ge 2$ chain together into parity-matched base intervals $A_{r, j}$ ($r \in \{0, 1\}$).

Fix the integer step size $k_0 := \lceil 4 C_* \rceil + 2$ (where $C_*$ is the constant in Proposition 2.2), set $K := \sqrt{(10 C_* + 10)/c}$ (where $0 < c \le C'$ are the quadratic constants in Proposition 2.3(1)), and define the cutoff
$$
g_* := G + M \frac{\log G}{G}, \qquad M := \max\!\big(10 k_0 + 20 C_* + 20,\; 4 C' K^2 + 4 C_* + 10\big).
$$
For any $(n, j_0)$ with $0 \le n \le 3G$ and $\widetilde{J}_{n, j_0} \neq \emptyset$, note that since $u_L'(g) = -\frac{2g}{\log g}(1 + o(1)) < 0$ on $\widetilde{J}_{n, j_0}$, the equation $u_L^{(n, j_0)}(g) = 0$ has at most one root $g_0(n, j_0) \in \widetilde{J}_{n, j_0}$ (its **phase center**). Whenever $A_{n, j_0}$ contains a point $g_1 \in [G - \frac{1}{2}, H_{s,m} + 1]$, we have $|u_L^{(n, j_0)}(g_1)| \le C_1\sqrt{(\log G)/G} + O(G^{-1})$, so moving from $g_1$ to $u_L = 0$ changes $g$ by
$$
|g_0(n, j_0) - g_1| = O\!\left(\frac{|u_L^{(n, j_0)}(g_1)| \log G}{G}\right) = O\!\left(\frac{(\log G)^{3/2}}{G^{3/2}}\right) \ll \frac{1}{G}, \tag{6.1}
$$
whence $g_0(n, j_0)$ exists uniquely and lies in $(G - 1, H_{s,m} + 2) = \operatorname{int}(I_{\mathrm{ext}})$.

Recall from (2.1) and the definition of $u_L^{(n, j_0)}(g)$ (where $E_{j_0}^s(g, g^2 - n - 1 + u_L) + g^2 = n$ exactly, hence $|\Phi_L(g, u_L) - (j_0 - m_0)\pi| \le C_* g^{-2}\log g$):
- **Necessity:** $g \in A_{n, j_0} \implies W\big(g, n, u_L^{(n, j_0)}(g)\big) - \pi(m-1) \ge -2 C_* g^{-2}\log g$.
- **Sufficiency:** if $g \in \widetilde{J}_{n, j_0}$ satisfies $W\big(g, n, u_L^{(n, j_0)}(g)\big) - \pi(m-1) > 2 C_* g^{-2}\log g$, then at $\Delta = g^2 - n - 1 + u_L^{(n, j_0)}(g)$ we have $E_{j_0}^s + g^2 = n$ and $\Phi_s(g, \Delta, n+1-g^2) + r_2 > (j_0 - m_0 + m - 1)\pi$, so $N_s(n+1-g^2) \ge j_0 + m$, giving $E_{j_0+m-1}^s + g^2 < n + 1$ and hence $g \in A_{n, j_0}$.

**Lemma 6.1 (Overlap Step).** *For all sufficiently large $m$, suppose $2 k_0 \le n \le 3G$ and $A_{n, j_0}$ contains a point $g_1 \in [g_* - G^{-1}, H_{s,m} + G^{-1}]$. Set $(n', j_0') := (n - 2k_0, j_0 - k_0)$. Then:*
1. $A_{n, j_0} \cap A_{n', j_0'} \neq \emptyset$,
2. $g_0(n', j_0') \in A_{n', j_0'}$, and
3. *The center shift satisfies*
   $$
   0 < g_0(n', j_0') - g_0(n, j_0) \le \frac{k_0 n + k_0 \log G}{G^3}. \tag{6.2}
   $$

*Proof.* Recall $K = \sqrt{(10 C_* + 10)/c}$ and write $u_1 := u_L^{(n, j_0)}(g_1)$.

*Case 1: $|u_1| \le K g_1^{-1}\sqrt{\log g_1}$.* Evaluate $(n', j_0')$ at the same coupling $g_1$. Shifting $n \to n - 2k_0$ at fixed $(g_1, u_1)$ increases $d$ by $\delta d = 2k_0 / g_1^2$. Since $J'(1) = -\pi/2$, $J''(1) = 1$, and $1 - d = (n+1-u_1)/g_1^2$,
$$
\begin{aligned}
g_1^2\big(J(d + \delta d) - J(d)\big) &= 2k_0 J'(d) + O(k_0^2 g_1^{-2}) = -k_0 \pi - \frac{2 k_0 n}{g_1^2} + O\!\left(\frac{k_0 n^2}{g_1^4} + \frac{k_0^2}{g_1^2}\right) \\
&= -k_0 \pi + O(k_0 g_1^{-1}),
\end{aligned}
$$
and the remaining terms of $\Phi_L$ change by $O(k_0 g_1^{-2}\log g_1)$. Hence $|\Phi_L^{(n', j_0')}(g_1, u_1) - (j_0' - m_0)\pi| = O(k_0 g_1^{-1})$. Because $\partial_u \Phi_L^{(n', j_0')} = \log g_1 + O(1)$, we have $g_1 \in \widetilde{J}_{n', j_0'}$ and $u_2 := u_L^{(n', j_0')}(g_1)$ satisfies $|u_2 - u_1| = O\big(k_0/(g_1\log g_1)\big)$.

Now subtract the exact phase width formula directly at $g_1$: setting $d_1 = 1 - (n+1-u_1)/g_1^2$ and $d_2 = 1 - (n'+1-u_2)/g_1^2$, we have $d_2 - d_1 = (2k_0 + u_2 - u_1)/g_1^2$. Since $(\kappa^{-1})'(1) = 1$ and the smooth $O(1)$-part of $W$ has derivative $O(1)$ in $d$,
$$
W(g_1, n', u_2) - W(g_1, n, u_1) = \frac{2k_0 \log g_1}{g_1^2}\big(1 + o(1)\big) - \big(D_s(d_1, u_2) - D_s(d_1, u_1)\big) + O(k_0 g_1^{-2}).
$$
Because $D_s(d_1, 0) = \partial_u D_s(d_1, 0) = 0$ and $|\partial_{uu} D_s| = O(1)$, the mean value theorem gives
$$
|D_s(d_1, u_2) - D_s(d_1, u_1)| \le C(|u_1| + |u_2|)|u_2 - u_1| = O\!\left(\frac{K k_0}{g_1^2 \sqrt{\log g_1}}\right) = o\!\left(\frac{\log g_1}{g_1^2}\right).
$$
Since $g_1 \in A_{n, j_0}$ implies $W(g_1, n, u_1) - \pi(m-1) \ge -2 C_* g_1^{-2}\log g_1$ and $2k_0 \ge 8 C_* + 4$, we obtain
$$
W(g_1, n', u_2) - \pi(m-1) \ge (6 C_* + 3)\frac{\log g_1}{g_1^2} > 2 C_* \frac{\log g_1}{g_1^2}.
$$
By sufficiency, $g_1 \in A_{n, j_0} \cap A_{n', j_0'}$, proving (1). Moreover, $|u_2| \le |u_1| + |u_2 - u_1| = O(K g_1^{-1}\sqrt{\log g_1})$, so $g_0' := g_0(n', j_0')$ satisfies $|g_0' - g_1| = O(K g_1^{-2}(\log g_1)^{3/2})$. Moving from $(g_1, u_2)$ to $(g_0', 0)$ changes $W(\cdot, n', 0)$ by $O(g_1^{-1}|g_0' - g_1|) = o(g_1^{-2}\log g_1)$ and eliminates $-D_s(d_2, u_2) \le 0$, so $W(g_0', n', 0) - \pi(m-1) > 2 C_* (g_0')^{-2}\log g_0'$, proving (2): $g_0' \in A_{n', j_0'}$.

*Case 2: $|u_1| > K g_1^{-1}\sqrt{\log g_1}$.* Consider the center $g_0 := g_0(n, j_0)$. By (6.1), $|g_0 - g_1| = O(g_1^{-3/2}(\log g_1)^{3/2})$, so moving $g_1 \to g_0$ changes $W(\cdot, n, 0)$ by $O(g_1^{-5/2}(\log g_1)^{3/2}) = o(g_1^{-2}\log g_1)$, while moving $u_1 \to 0$ recovers $D_s(d_1, u_1) \ge c u_1^2 > (10 C_* + 10) g_1^{-2}\log g_1$. Thus
$$
W(g_0, n, 0) - \pi(m-1) \ge (8 C_* + 9)\frac{\log g_1}{g_1^2} > 2 C_* \frac{\log g_0}{g_0^2},
$$
so $g_0 \in A_{n, j_0}$. Since $u_L^{(n, j_0)}(g_0) = 0$ satisfies Case 1, applying Case 1 at $g_0$ gives $g_0 \in A_{n, j_0} \cap A_{n', j_0'}$ and $g_0(n', j_0') \in A_{n', j_0'}$.

*Proof of (3).* At $g = g_0 := g_0(n, j_0)$ (where $u = 0$), $\Phi_L^{(n, j_0)}(g_0, 0) = (j_0 - m_0)\pi + r_L$ with $|r_L| \le C_* g_0^{-2}\log g_0$. Expanding $\Phi_L^{(n', j_0')}(g_0, 0) - \Phi_L^{(n, j_0)}(g_0, 0) + k_0\pi$ to order $g_0^{-2}$ (noting that at $u = 0$, $\xi_L = -\frac{1}{2}$ contributes $-\frac{1}{2}\cdot \frac{2k_0}{g_0^2}\log g_0 = -k_0 g_0^{-2}\log g_0$) gives
$$
\Phi_L^{(n', j_0')}(g_0, 0) - (j_0' - m_0)\pi = -\frac{2 k_0 n + k_0 \log g_0}{g_0^2} + r_L + O\!\left(\frac{k_0 n^2}{g_0^4} + \frac{k_0^2}{g_0^2}\right).
$$
Since $g_0' := g_0(n', j_0')$ solves $\Phi_L^{(n', j_0')}(g_0', 0) = (j_0' - m_0)\pi + r_L'$ with $|r_L'| \le C_* (g_0')^{-2}\log g_0'$ and $\partial_g \Phi_L = 2g + O(g^{-1})$, dividing by $2 g_0(1 + o(1))$ gives
$$
g_0' - g_0 = \frac{2 k_0 n + k_0 \log g_0 + (r_L' - r_L) g_0^2 + O(k_0^2)}{2 g_0^3}\big(1 + o(1)\big).
$$
Because $|r_L' - r_L| g_0^2 \le 2 C_* \log g_0$ and $k_0 \ge 4 C_* + 2$, the numerator is strictly positive (at least $2k_0 n + 2\log g_0 - O(k_0^2) > 0$) and at most $2k_0 n + (k_0 + 2C_* + 1)\log g_0 < 2 k_0 n + 2 k_0 \log G$ for large $m$. This proves (6.2). $\square$

**Lemma 6.2 (Base Reduction).** *For all sufficiently large $m$, every connected component $C$ of $S_{s,m}$ intersecting $[g_*, H_{s,m}]$ contains at least one base interval $A_{r, j}$ with $r \in \{0, 1\}$ and phase center*
$$
g_0(r, j) \in \left[g_* - \frac{2}{G},\; H_{s,m} + \frac{4}{G}\right]. \tag{6.3}
$$

*Proof.* Pick $g_1 \in C \cap [g_*, H_{s,m}]$. Since $g_1 \in S_{s,m}$, there exists $(n, j_0)$ with $g_1 \in A_{n, j_0}$. By (2.4) at $g_1 \le H_{s,m} = G + (\sqrt{\pi} + o(1))\log G$, we have $0 \le n \le 2 G$ for large $m$. By Theorem 5.1, $A_{n, j_0}$ is connected and contained in $S_{s,m}$, so $A_{n, j_0} \subset C$.

Write $n = n_{\mathrm{base}} + 2 k_0 T$ with $T = \lfloor n / (2 k_0) \rfloor \ge 0$ and $n_{\mathrm{base}} = r + 2q$, where $r \in \{0, 1\}$ and $0 \le q < k_0$. By (6.1), $g_0(n, j_0) \in [g_* - (2G)^{-1}, H_{s,m} + (2G)^{-1}]$. Applying Lemma 6.1 inductively for $t = 0, 1, \dots, T - 1$ to $(n_t, j_t) := (n - 2 t k_0, j_0 - t k_0)$:
- At each step, $A_{n_t, j_t} \cap A_{n_{t+1}, j_{t+1}} \neq \emptyset$, and since every $A_{n_{t+1}, j_{t+1}}$ is connected (Theorem 5.1) and lies in $S_{s,m}$, induction yields $A_{n_t, j_t} \subset C$ for all $0 \le t \le T$.
- By (6.2), the centers $g_0(n_t, j_t)$ are strictly increasing, and their total drift satisfies
  $$
  0 \le g_0(n_T, j_T) - g_0(n, j_0) \le \sum_{t=0}^{T-1} \frac{k_0(n - 2 t k_0) + k_0 \log G}{G^3} \le \frac{n^2}{4 G^3} + O\!\left(\frac{\log G}{G^2}\right) \le \frac{2}{G},
  $$
  using $n \le 2G$. Hence every intermediate center lies in $[g_* - (2G)^{-1}, H_{s,m} + 3/G] \subset [g_* - G^{-1}, H_{s,m} + 3/G]$ (note Lemma 6.1 holds with $H_{s,m} + 3/G$ in place of $H_{s,m} + G^{-1}$ since $H_{s,m} + 3/G < H_{s,m} + 1$).

Thus we reach $(n_{\mathrm{base}}, j_{\mathrm{base}}) = (r + 2q, j_T)$ with $A_{r+2q, j_{\mathrm{base}}} \subset C$, $g_{\mathrm{base}} := g_0(r+2q, j_{\mathrm{base}}) \in [g_* - G^{-1}, H_{s,m} + 3/G]$, and (if $T \ge 1$) $g_{\mathrm{base}} \in A_{r+2q, j_{\mathrm{base}}}$.

It remains to reduce $r + 2q \to r$. If $q = 0$, we are done (take $j = j_{\mathrm{base}}$). If $1 \le q < k_0$:
- First obtain a point $\tilde{g} \in A_{r+2q, j_{\mathrm{base}}} \cap [g_* - G^{-1}, H_{s,m} + 3/G]$ with $|u_L^{(r+2q, j_{\mathrm{base}})}(\tilde{g})| \le K \tilde{g}^{-1}\sqrt{\log \tilde{g}}$: if $T \ge 1$, take $\tilde{g} = g_{\mathrm{base}}$ (where $u_L = 0$); if $T = 0$, either $g_1$ itself satisfies $|u_L(g_1)| \le K g_1^{-1}\sqrt{\log g_1}$ (take $\tilde{g} = g_1$), or else Case 2 of Lemma 6.1 yields $g_{\mathrm{base}} \in A_{r+2q, j_{\mathrm{base}}}$ (take $\tilde{g} = g_{\mathrm{base}}$).
- Now test $(r, j) := (r, j_{\mathrm{base}} - q)$ at $\tilde{g}$. Since $0 \le r + 2q < 2k_0 = O(1)$, shifting $r + 2q \to r$ changes $\Phi_L - (j - m_0)\pi$ at fixed $(\tilde{g}, u)$ by $O(k_0 \tilde{g}^{-2}\log \tilde{g})$, so $\tilde{g} \in \widetilde{J}_{r, j}$ and $u_2 := u_L^{(r, j)}(\tilde{g})$ satisfies $|u_2 - u_L^{(r+2q, j_{\mathrm{base}})}(\tilde{g})| = O(k_0 \tilde{g}^{-2})$. Consequently $|u_2| \le K \tilde{g}^{-1}\sqrt{\log \tilde{g}} + O(k_0 \tilde{g}^{-2})$, so $D_s(d, u_2) \le C' u_2^2 \le 2 C' K^2 \tilde{g}^{-2}\log \tilde{g}$ for large $m$. By our choice of $M \ge 4 C' K^2 + 4 C_* + 10$ in $g_* = G + M G^{-1}\log G$, and noting $\tilde{g} \ge g_* - G^{-1}$ and $r \le 1$, (2.2) gives
  $$
  W(\tilde{g}, r, u_2) - \pi(m-1) = \log(\tilde{g}/G) - r \tilde{g}^{-2}\log \tilde{g} - D_s(d, u_2) + O(\tilde{g}^{-2}) \ge (M - 2 C' K^2 - 2) G^{-2}\log G > 2 C_* \tilde{g}^{-2}\log \tilde{g}.
  $$

Hence $\tilde{g} \in A_{r+2q, j_{\mathrm{base}}} \cap A_{r, j}$. Since $A_{r, j}$ is connected (Theorem 5.1) and lies in $S_{s,m}$, we conclude $A_{r, j} \subset C$. Finally, $|g_0(r, j) - \tilde{g}| = O(|u_2| G^{-1}\log G) = O(G^{-2}(\log G)^{3/2}) < G^{-1}$, giving (6.3). $\square$

---

## 7. Proof of Theorem 1 (Matching Upper and Lower Bounds)

We now assemble the upper bound on $K_{s,m}$ and combine it with the lower bound (2.5), keeping $g_* = G + M G^{-1}\log G$ from §6.

Partition the set $\mathcal{C}$ of all connected components of $S_{s,m} \subset [2, \infty)$ into three disjoint subfamilies:
1. $\mathcal{C}_1 := \{C \in \mathcal{C} : C \subset [L_{s,m}, g_*)\}$,
2. $\mathcal{C}_2 := \{C \in \mathcal{C} : C \cap [g_*, H_{s,m}] \neq \emptyset\}$,
3. $\mathcal{C}_3 := \{C \in \mathcal{C} : C \subset (H_{s,m}, \infty)\}$.

Since $S_{s,m} \subset [L_{s,m}, \infty)$, we have $K_{s,m} = |\mathcal{C}_1| + |\mathcal{C}_2| + |\mathcal{C}_3|$.

**Bound on $|\mathcal{C}_1|$.** Every $C \in \mathcal{C}_1$ contains some $g \in [L_{s,m}, g_*)$, hence belongs to some $A_{n, j_0}$ intersecting $[L_{s,m}, g_*)$. Since each $A_{n, j_0}$ is connected (Theorem 5.1) and contained in $S_{s,m}$, distinct components in $\mathcal{C}_1$ must contain distinct pairs $(n, j_0)$ with $A_{n, j_0} \cap [L_{s,m}, g_*) \neq \emptyset$. For any $g \in [L_{s,m}, g_*)$, we have $\log(g/G) \le M G^{-2}\log G$, so (2.4) forces $n \le M + O(1) = O(1)$. For each such $n$, as $g$ varies over $[L_{s,m}, g_*] \subset [G - C_L G^{-1}\log G, G + M G^{-1}\log G]$ (length $(M + C_L) G^{-1}\log G$) and $u \in [-\frac{1}{4}, \frac{1}{4}]$, (5.1) shows that $\Phi_L(g, u)$ varies over an interval of total length at most
$$
(2G + O(1))(M + C_L) G^{-1}\log G + O(\log G) = O(\log G).
$$
Hence for each $n = O(1)$ there are at most $O(\log G)$ integers $j_0$ such that $A_{n, j_0} \cap [L_{s,m}, g_*) \neq \emptyset$. Therefore
$$
|\mathcal{C}_1| = O(\log G). \tag{7.1}
$$

**Bound on $|\mathcal{C}_2|$.** By Lemma 6.2, to each $C \in \mathcal{C}_2$ we can assign a pair $(r, j) \in \{0, 1\} \times \mathbb{Z}_{\ge 0}$ such that $A_{r, j} \subset C$ and $g_0(r, j) \in [g_{\mathrm{left}}, g_{\mathrm{right}}]$, where $g_{\mathrm{left}} := g_* - 2/G$ and $g_{\mathrm{right}} := H_{s,m} + 4/G$. Because distinct connected components $C \in \mathcal{C}_2$ are disjoint and each assigned $A_{r, j}$ is nonempty, the map $C \mapsto (r, j)$ is **injective**.

For each fixed $r \in \{0, 1\}$, set $\varphi_r(g) := \Phi_s(g, g^2 - r - 1, r - g^2)$. By (5.1), $\varphi_r'(g) = 2g + O(g^{-1}) > 0$ on $[g_{\mathrm{left}}, g_{\mathrm{right}}]$. At every phase center $g_0(r, j)$, we have $|\varphi_r(g_0(r, j)) - (j - m_0)\pi| \le C_* g_0^{-2}\log g_0 < \frac{\pi}{4}$. Therefore the integers $j$ for which $g_0(r, j) \in [g_{\mathrm{left}}, g_{\mathrm{right}}]$ satisfy $(j - m_0)\pi \in [\varphi_r(g_{\mathrm{left}}) - \frac{\pi}{4},\; \varphi_r(g_{\mathrm{right}}) + \frac{\pi}{4}]$, so the number of such $j$ is at most
$$
\frac{\varphi_r(g_{\mathrm{right}}) - \varphi_r(g_{\mathrm{left}})}{\pi} + 2.
$$
Evaluating the increment of $\varphi_r$ using $\varphi_r'(g) = 2g + O(g^{-1})$, $g_{\mathrm{left}} = G + O(G^{-1}\log G)$, and $g_{\mathrm{right}} = G + (\sqrt{\pi} + o(1))\log G$ (from (2.3)) yields
$$
\begin{aligned}
\varphi_r(g_{\mathrm{right}}) - \varphi_r(g_{\mathrm{left}})
&= \big(g_{\mathrm{right}}^2 - g_{\mathrm{left}}^2\big) + O\!\left(\frac{\log G}{G}\right) \\
&= (g_{\mathrm{right}} + g_{\mathrm{left}})(g_{\mathrm{right}} - g_{\mathrm{left}}) + O\!\left(\frac{\log G}{G}\right) \\
&= (2G + O(\log G))\cdot (\sqrt{\pi} + o(1))\log G \\
&= (2\sqrt{\pi} + o(1)) G \log G.
\end{aligned}
$$
Dividing by $\pi$ and summing over $r \in \{0, 1\}$ gives
$$
|\mathcal{C}_2| \le \sum_{r \in \{0, 1\}} \left(\frac{2\sqrt{\pi} + o(1)}{\pi} G\log G + 2\right) = \left(\frac{4}{\sqrt{\pi}} + o(1)\right) G\log G. \tag{7.2}
$$

**Bound on $|\mathcal{C}_3|$.** By definition of $H_{s,m} = \sup([2, \infty) \setminus S_{s,m})$, the open ray $(H_{s,m}, \infty)$ is entirely contained in $S_{s,m}$. Since $(H_{s,m}, \infty)$ is connected, it lies in a single connected component of $S_{s,m}$, so
$$
|\mathcal{C}_3| \le 1. \tag{7.3}
$$

**Conclusion.** Combining (7.1), (7.2), and (7.3) yields
$$
\limsup_{m\to\infty} \frac{K_{s,m}}{G_{s,m}\log G_{s,m}} \le \frac{4}{\sqrt{\pi}}.
$$
Together with the matching lower bound (2.5) (from [ZC, §29]: for any fixed $0 < \alpha < \beta < \sqrt{\pi}$, in each of the $(4/\pi + o(1))(\beta - \alpha) G\log G$ complete circuits of $-P_0(g) \bmod (\pi/2)$ across $[G + \alpha\log G, G + \beta\log G]$, a witness with $n/g = \sqrt{2r_1} + O(1/g)$ succeeds at an interior phase $r_1 \in (0, \alpha^2/2)$ while all $(n, \Delta)$ fail at a complementary phase $r_2 \in (\beta^2/2, \pi/2)$; letting $\alpha \downarrow 0$ and $\beta \uparrow \sqrt{\pi}$ gives $\liminf_{m\to\infty} K_{s,m}/(G\log G) \ge 4/\sqrt{\pi}$), we obtain
$$
\lim_{m\to\infty} \frac{K_{s,m}}{\frac{4}{\sqrt{\pi}}\, G_{s,m}\log G_{s,m}} = 1 \qquad (s \in \{+1, -1\}).
$$
This completes the proof of Theorem 1. $\square$

---

## 8. Independent Numerical Verification Summary

The companion script `verify_all.py` (with full output logged in `verification_output.txt`) independently checks every analytical pillar against the exact parity-$s$ Rabi Jacobi operator:

1. **Special functions & concavity constants (50-digit arithmetic):** Confirms $J(1) = 1$, $J'(1) = -\pi/2$, $J''(1) = 1$, $(\kappa^{-1})'(1) = 1$, and exact series positivity $-\gamma_s''(x) \ge \alpha_s > 0$ on $[\frac{1}{8}, \frac{7}{8}]$ with $\alpha_- \approx 0.968697$ and $\alpha_+ \approx 0.081819$.
2. **Exact Jacobi operator identity & Kato resolvent bounds:** Directly verifies $H_s(g_0, \Delta_0) + g_0^2 = b_0^\dagger b_0 + \Delta_0 B$ to machine precision ($< 10^{-14}$) and confirms the spectral-theorem bounds $\|b_0 R_0(z)\| < 15 g_0 \log g_0$ and $\|A R_0(z)\| < 51 g_0 \log g_0$ on $\Gamma_j$ for both parities.
3. **1D holomorphic-real $C^2$ interpolation:** Confirms Lemma 4.1 explicitly on oscillatory holomorphic test families.
4. **Exact Quantum Rabi concavity $H''_{n, j_0}(g) < 0$:** Directly solves $E_{j_0}^s(g, \Delta_L) + g^2 = n$ and $E_{j_0+m-1}^s(g, \Delta_R) + g^2 = n+1$ on the exact tridiagonal Jacobi matrix for both parities ($g \approx 32$, $m = 3$, matching the analytical formula for $H''$ to $0.04\%$–$0.07\%$) and right at the transition-regime witness $g = 246, n = 119, s = -1, m = 4$ ($G_{-,4} \approx 240.59$), confirming $H = +0.001341 > 0$ and $H'' = -2603.5$ vs. the asymptotic prediction $-2596.0$ ($0.29\%$ relative agreement).
5. **Overlap chain & component-count scaling:** Directly verifies across $m \in \{5, 6, 7\}$ ($G$ up to $9.5 \times 10^6$) for both parities that the union of all active even-$n$ phase intervals merges into a single connected arc per cycle and that the base-pair count matches $\frac{4}{\sqrt{\pi}} G_{s,m}\log G_{s,m}$ to $10^{-6}$ relative accuracy.

---

## References

- **[BL]** M. T. Batchelor and Z.-M. Li, *Spectral rigidity beyond Braak's conjecture in the quantum Rabi model*, `https://arxiv.org/abs/2611.38075v1` (Eq. (60) for $B_n^s \le 2$ when $n \ge g^2 + |\Delta|$).
- **[ZC]** X. Zhang and Z. Cui, *Switching of spectral crowding in the quantum Rabi model* (pinned proposer note for PC-91139), `https://github.com/DelicateNorman/rabi-crowding/blob/646d438d6d0744a9d90ba60c16eb4ddd281ae65f/proof.md` (§§3–29).
- **[DLMF]** NIST Digital Library of Mathematical Functions, Eq. 5.7.6, `https://dlmf.nist.gov/5.7#E6`.
