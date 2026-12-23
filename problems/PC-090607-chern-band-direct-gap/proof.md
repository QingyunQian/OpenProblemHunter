# Proof of Uniform Direct-Gap Positivity, Nondegenerate Dirac-Cone Structure at $B=\pi$, and Super-Linear $O(h^{2/3})$ Small-$h$ Positivity for the Infinite Chern Band Model (`PC-90607`)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

---

## 1. Model, Conventions, and Main Results

For parameters $h > 0$, $B \in [0, \pi]$, and quasimomentum $k = (k_1, k_2) \in [0, 1)^2$, the Bloch fiber of the infinite Chern band model (Guo [arXiv:2610.21462v2, Eq. (1.4) & Conjecture 1]; Guo–Zworski [arXiv:2605.08481v2]) is the unbounded self-adjoint operator $H_B(k)$ on $\ell^2(\mathbb{Z}^2)$ with domain $\mathcal{D} = \{u \in \ell^2(\mathbb{Z}^2) : \sum_{m,n}(m^2 + n^2)^2 |u_{m,n}|^2 < \infty\}$ defined by
$$(H_B(k) u)_{m,n} = h^2\big[(m - k_1)^2 + (n - k_2)^2\big] u_{m,n} + \frac{1}{2}\big(e^{i B n} u_{m+1,n} + e^{-i B n} u_{m-1,n} + u_{m,n+1} + u_{m,n-1}\big). \tag{1.1}$$
Because $h^2[(m-k_1)^2 + (n-k_2)^2] \to +\infty$ as $|m| + |n| \to \infty$ and the hopping operator is bounded with operator norm at most $2$, $H_B(k)$ has compact resolvent and purely discrete spectrum bounded below by $-2$:
$$-2 \le E_1(k; B, h) \le E_2(k; B, h) \le E_3(k; B, h) \le \cdots \to +\infty,$$
counted with multiplicity. Conjecture 1 of Guo [arXiv:2610.21462v2, p. 33] (Problem `PC-90607`, [issue #4485](https://github.com/OpenRSI-Foundation/physics-commons/issues/4485)) asks whether the first direct gap satisfies
$$E_2(k; B, h) - E_1(k; B, h) > 0 \qquad \text{for every } h > 0,\ B \in [0, \pi),\ k \in [0, 1)^2.$$
At $B = \pi$, an exact anti-unitary symmetry forces a Kramers-type twofold degeneracy $E_1((1/2, 1/2); \pi, h) = E_2((1/2, 1/2); \pi, h)$ for every $h > 0$; the companion open question of Guo–Zworski [arXiv:2605.08481v2, p. 6] ("cone going up") asks whether this crossing remains an isolated, strictly nondegenerate circular Dirac cone as $h$ varies.

Earlier partial solution [#5234](https://github.com/OpenRSI-Foundation/physics-commons/issues/5234) established positivity for $h \ge 1, B \in [0, \pi)$ (with lower bound $\cos(B/2)/400000$), for the linear small-flux wedge $0 < h \le 1, 0 \le B \le h/2$ (with lower bound $h/32$), and on the coordinate axes $k_1 \in \mathbb{Z}$ or $k_2 \in \mathbb{Z}$.

We prove three main theorems that substantially advance the problem on every front:

### Main Theorem A (Uniform Large- and Intermediate-$h$ Positivity and Full Resolution of the $B=\pi$ Dirac-Cone Problem for All $h \ge 1/5$)
Combining **Theorem 1** (pure analytic, $h \ge 4$) and **Theorem 2** (computer-assisted directed-rounding proof, $1/5 \le h \le 4$):

1. **Uniform Direct Gap ($0 \le B < \pi$, including all irrational fluxes):** For every $h \ge 1/5$, every $B \in [0, \pi)$, and every $k \in [0, 1)^2$,
   $$E_2(k; B, h) - E_1(k; B, h) \ge \begin{cases} \dfrac{9}{100}\cos\!\left(\dfrac{B}{2}\right), & h \ge 4, \\[8pt] \dfrac{1}{50}\cos\!\left(\dfrac{B}{2}\right), & h \ge 1, \\[8pt] \dfrac{1}{18000}\cos\!\left(\dfrac{B}{2}\right), & h \ge \dfrac{1}{5}. \end{cases} \tag{1.2}$$
   In particular, this extends uniform all-flux positivity by a factor of $25$ in the dimensionless coupling $\gamma = h^{-2}$ ($\gamma \le 25$ vs. $\gamma \le 1$ in [#5234]), and sharpens the quantitative $h \ge 1$ lower bound by a factor of $8{,}000$.

2. **Complete Resolution of Guo–Zworski's "Cone Going Up" Problem at $B = \pi$ for All $h \ge 1/5$:** For every $h \ge 1/5$ at $B = \pi$:
   - $E_1(k; \pi, h) = E_2(k; \pi, h)$ if and only if $k = k_0 := (1/2, 1/2)$ (i.e., $E_2(k; \pi, h) > E_1(k; \pi, h)$ for every $k \in [0, 1)^2 \setminus \{k_0\}$);
   - the degenerate doublet is uniformly isolated from the third band:
     $$E_3(k_0; \pi, h) - E_1(k_0; \pi, h) \ge \begin{cases} \dfrac{13}{10}, & h \ge 4, \\[6pt] 0.1880009, & \dfrac{1}{5} \le h \le 4; \end{cases}$$
   - the touching at $(k_0, \pi)$ is a strictly nondegenerate 3D circular Weyl/Dirac cone: in local coordinates $\kappa = k - k_0$ and $\delta = \pi - B \ge 0$, there exist strictly positive Fermi velocity $v(h) > 0$, mass slope $b(h) > 0$, cone constant $c_{\mathrm{cone}}(h) > 0$, and radii $r_k(h), r_B(h) > 0$ such that
     $$E_2(k_0 + \kappa; \pi - \delta, h) - E_1(k_0 + \kappa; \pi - \delta, h) \ge c_{\mathrm{cone}}(h)\sqrt{v(h)^2 |\kappa|^2 + b(h)^2 \delta^2}$$
     for all $|\kappa_1|, |\kappa_2| \le r_k(h)$ and $0 \le \delta \le r_B(h)$, with certified global lower bounds $v(h) \ge 3.723338 \times 10^{-3}$ and $b(h) \ge 2.313032 \times 10^{-4}$ on $[1/5, 4]$, and $v(h) \ge \frac{1}{2} h^2$, $b(h) \ge \frac{1}{8}$ on $[4, \infty)$.

3. **Benchmark Enclosure:** At the proposal reference point $(h, B, k) = (3/10, \pi/2, (1/2, 1/2))$, directed-rounding certification proves
   $$0.097652551222 \le E_2 - E_1 \le 0.097652551223 \subset (0.09765253, 0.09765256).$$

### Main Theorem B (Pure Analytic Super-Linear $O(h^{2/3})$ Small-$h$ Breakthrough via Magnetic-Covariant Bilinear FEM)
Let $\omega := \sqrt{2 h^2 + B^2/4}$ and $\Omega_- := \omega - B/2 = \dfrac{2 h^2}{\omega + B/2}$. For every $0 < h \le 1/5$, every $B \in [0, 3/5]$, and every $k \in [0, 1)^2$,
$$E_2(k; B, h) - E_1(k; B, h) \ge \frac{5}{8}\left[\Omega_- - \left(\frac{B}{3} + \frac{B^2}{10}\right)\omega - \left(\frac{1}{3} + \frac{B}{12}\right)\omega(\omega + \Omega_-) - \frac{h^2}{3}\right]. \tag{1.3}$$
Consequently:
- **Uniform Monomial Wedge ($0 < h \le 1/5$):** For every $0 < h \le 1/5$, every $0 \le B \le \dfrac{6}{5} h^{2/3}$, and every $k \in [0, 1)^2$,
  $$E_2(k; B, h) - E_1(k; B, h) \ge \frac{1}{40} h^{4/3} > 0,$$
  and for $0 \le B \le h^{2/3}$, $E_2 - E_1 \ge \dfrac{5}{32} h^{4/3} > 0$.
- **Asymptotic Wedge ($0 < h \le 1/100$):** For every $0 < h \le 1/100$, every $0 \le B \le \dfrac{9}{5} h^{2/3}$, and every $k \in [0, 1)^2$,
  $$E_2(k; B, h) - E_1(k; B, h) \ge \frac{1}{32} h^{4/3} > 0.$$
As $h \to 0^+$, positivity in (1.3) holds up to $B_{\max}(h) = (2 - o(1)) h^{2/3}$, enlarging the linear zero-field wedge $B \le h/2$ of [#5234] by an unbounded factor $\sim 4 h^{-1/3} \to \infty$ as $h \to 0^+$.

### Scope Note (Remaining Open Regime)
Together, Main Theorems A and B leave open only the deep semiclassical strong-flux corner $0 < h < 1/5$ with $B_{\max}(h) < B < \pi$ (where $B \gg h^{2/3}$, i.e., the magnetic length is much smaller than the harmonic confinement length and Hofstadter subband structure dominates). Our exploratory high-resolution numerical scans across rational and irrational fluxes down to $h = 0.015$ found no counterexample and confirm Fock–Darwin scaling $E_2 - E_1 \approx \Omega_-$ away from $B = \pi$ and tunneling decay $\sim e^{-2S/h}$ near $B = \pi$.

---

## 2. Gauge Transformations, Symmetry Reduction, and the Exact Anti-Unitary Involution $\mathcal{T}$

### Lemma 2.1 (Symmetry Reduction to the Fundamental Triangle)
For every $h > 0$ and $B \in [0, \pi]$, the spectrum of $H_B(k)$ is invariant under the symmetries:
1. **Periodicity:** $k \mapsto k + (1, 0)$ (via $e_{m,n} \mapsto e_{m+1,n}$) and $k \mapsto k + (0, 1)$ (via $e_{m,n} \mapsto e^{-i B m} e_{m,n+1}$).
2. **Coordinate reflections:** $k_1 \mapsto 1 - k_1$ (via $u_{m,n} \mapsto \overline{u_{1-m,n}}$) and $k_2 \mapsto 1 - k_2$ (via $u_{m,n} \mapsto \overline{u_{m,1-n}}$ combined with $B \mapsto -B$, followed by complex conjugation).
3. **Diagonal exchange:** $(k_1, k_2) \mapsto (k_2, k_1)$ (via $(m, n) \mapsto (n, m)$ composed with the Landau-to-Landau gauge transform $e_{m,n} \mapsto e^{-i B m n} e_{m,n}$ and complex conjugation).
4. **Hopping sign flip:** The bipartite unitary $(U_{\mathrm{bip}} u)_{m,n} = (-1)^{m+n} u_{m,n}$ maps $H_B(k)$ to the operator with off-diagonal weight $-\frac{1}{2}$ instead of $+\frac{1}{2}$ while leaving the diagonal potential unchanged.

Hence it suffices to prove all spectral bounds on the fundamental triangle
$$\Delta_{\mathrm{fund}} := \left\{k = (k_1, k_2) \in \mathbb{R}^2 : 0 \le k_2 \le k_1 \le \frac{1}{2}\right\}. \tag{2.1}$$

### Lemma 2.2 (Centered Symmetric Gauge and Exact $C_4$ / $\mathcal{T}$ Symmetries)
Relabel sites by half-integers $(x, y) := (m - \frac{1}{2}, n - \frac{1}{2}) \in (\mathbb{Z} + \frac{1}{2})^2$ and set $\kappa := (k_1 - \frac{1}{2}, k_2 - \frac{1}{2}) \in [-\frac{1}{2}, 0]^2$ (with $-\frac{1}{2} \le \kappa_2 \le \kappa_1 \le 0$ on $\Delta_{\mathrm{fund}}$). Applying $U_{\mathrm{bip}}$, complex conjugation (which flips $B \to -B$ and preserves the spectrum), and the diagonal gauge unitary $u_{m,n} \mapsto e^{-i \frac{B}{2} m n + i \frac{B}{4}(m - n)} u_{m,n}$ transforms $H_B(k)$ into the unitarily equivalent **centered symmetric-gauge operator** on $\ell^2((\mathbb{Z} + \frac{1}{2})^2)$:
$$H^{\mathrm{ctr}}(\kappa, B, h) = h^2\big[(X - \kappa_1)^2 + (Y - \kappa_2)^2\big] + T(B), \tag{2.2}$$
where $(X u)(x, y) = x u(x, y)$, $(Y u)(x, y) = y u(x, y)$, and
$$(T(B) u)(x, y) = -\frac{1}{2}\Big(e^{-i\frac{B}{2} y} u(x+1, y) + e^{+i\frac{B}{2} y} u(x-1, y) + e^{+i\frac{B}{2} x} u(x, y+1) + e^{-i\frac{B}{2} x} u(x, y-1)\Big). \tag{2.3}$$
Let $R^2 := X^2 + Y^2$ and define the unitary $\pi/2$-rotation $(C_4 u)(x, y) := u(y, -x)$ and the anti-unitary operator
$$(\mathcal{T} u)(x, y) := e^{i \pi (x y + y)} \overline{u(x, y)}. \tag{2.4}$$
Then:
1. $C_4^4 = I$, $C_4 R^2 C_4^{-1} = R^2$, $C_4 T(B) C_4^{-1} = T(B)$ for **every** $B \in \mathbb{R}$, $C_4 X C_4^{-1} = -Y$, $C_4 Y C_4^{-1} = X$, and $C_4^2 (X, Y) C_4^{-2} = (-X, -Y)$.
2. $\mathcal{T}$ is an anti-unitary involution: $\mathcal{T}^2 = +I$ (since $|e^{i\pi(xy+y)}| = 1$).
3. At $B = \pi$, with $H_0 := H^{\mathrm{ctr}}(0, \pi, h_0)$ and $Q := \left.\partial_\delta T(\pi - \delta)\right|_{\delta=0} = -\left.\partial_B T(B)\right|_{B=\pi}$:
   $$\mathcal{T} H_0 \mathcal{T}^{-1} = H_0, \qquad \mathcal{T} R^2 \mathcal{T}^{-1} = R^2, \qquad \mathcal{T} X \mathcal{T}^{-1} = X, \qquad \mathcal{T} Y \mathcal{T}^{-1} = Y, \tag{2.5}$$
   $$\mathcal{T} T(\pi - \delta) \mathcal{T}^{-1} = T(\pi + \delta), \qquad \mathcal{T} Q \mathcal{T}^{-1} = -Q, \qquad \mathcal{T} C_4 \mathcal{T}^{-1} = -i C_4. \tag{2.6}$$

*Proof.* Direct verification on half-integers $x = m - \frac{1}{2}, y = n - \frac{1}{2}$:
- For the horizontal hop $(x, y) \to (x+1, y)$ with $\phi(x, y) = \pi(xy + y)$,
  $$\phi(x, y) - \phi(x+1, y) = -\pi y, \qquad e^{i(\phi(x,y)-\phi(x+1,y))} \overline{e^{-i\frac{\pi}{2} y}} = e^{-i\pi y} e^{+i\frac{\pi}{2} y} = e^{-i\frac{\pi}{2} y},$$
  and for $\pi - \delta$, $e^{-i\pi y} \overline{e^{-i\frac{\pi-\delta}{2} y}} = e^{-i\frac{\pi+\delta}{2} y}$.
- For the vertical hop $(x, y) \to (x, y+1)$, since $2x = 2m - 1$ is an odd integer, $-2\pi x - \pi = -2\pi m \equiv 0 \pmod{2\pi}$, hence
  $$\phi(x, y) - \phi(x, y+1) = -\pi x - \pi \equiv +\pi x \pmod{2\pi}, \qquad e^{i\pi x} \overline{e^{+i\frac{\pi-\delta}{2} x}} = e^{+i\frac{\pi+\delta}{2} x}.$$
- For $C_4$, $(\mathcal{T} C_4 \mathcal{T}^{-1} u)(x, y) = e^{i\pi(xy + y)} e^{-i\pi(y(-x) + (-x))} u(y, -x) = e^{i\pi(2xy + x + y)} (C_4 u)(x, y)$. Since $x = m - \frac{1}{2}$ and $y = n - \frac{1}{2}$,
  $$2xy + x + y = 2mn - m - n + \frac{1}{2} + m + n - 1 = 2mn - \frac{1}{2},$$
  so $e^{i\pi(2xy+x+y)} = e^{-i\pi/2} = -i$. $\square$

### Corollary 2.3 (Exact $C_4$-Sector Isospectrality and Kramers Doublet Structure at $B = \pi$)
Decompose $\ell^2((\mathbb{Z}+\frac{1}{2})^2) = \bigoplus_{q=0}^3 \mathcal{H}_q$ into $C_4$-eigenspaces $C_4|_{\mathcal{H}_q} = i^q I$. Since $C_4 \mathcal{T} = i \mathcal{T} C_4$, $\mathcal{T}$ maps $\mathcal{H}_0$ anti-unitarily onto $\mathcal{H}_1$ and $\mathcal{H}_2$ anti-unitarily onto $\mathcal{H}_3$. Therefore $H_0|_{\mathcal{H}_0} \cong H_0|_{\mathcal{H}_1}$ and $H_0|_{\mathcal{H}_2} \cong H_0|_{\mathcal{H}_3}$ are exactly isospectral. If $\psi^{(0)} \in \mathcal{H}_0$ is a simple ground state of $H_0|_{\mathcal{H}_0}$ with energy $E_0$, then $\psi^{(1)} := \mathcal{T} \psi^{(0)} \in \mathcal{H}_1$ is an orthonormal ground state of $H_0|_{\mathcal{H}_1}$ with the same energy $E_0$.

### Lemma 2.4 (Symmetry-Protected Traceless Cancellation on the $B=\pi$ Doublet)
Let $P_0 = |\psi^{(0)}\rangle\langle\psi^{(0)}| + |\psi^{(1)}\rangle\langle\psi^{(1)}|$ with $\psi^{(1)} = \mathcal{T}\psi^{(0)}$. Let $A$ be any self-adjoint operator (bounded on $\operatorname{Ran} P_0$).
1. If $C_4^2 A C_4^{-2} = A$ and $\mathcal{T} A \mathcal{T}^{-1} = A$, then $P_0 A P_0 = \alpha I_2$ is a pure scalar multiple of the identity on $\operatorname{Ran} P_0$.
2. If $C_4^2 A C_4^{-2} = -A$ and $\mathcal{T} A \mathcal{T}^{-1} = -A$, then $P_0 A P_0 = 0$ identically.

*Proof.* (1) Since $C_4^2 \psi^{(0)} = +\psi^{(0)}$ and $C_4^2 \psi^{(1)} = -\psi^{(1)}$, commutation with $C_4^2$ gives $\langle \psi^{(0)}, A \psi^{(1)} \rangle = 0$. By anti-unitarity of $\mathcal{T}$ and self-adjointness of $A$,
$$\langle \psi^{(1)}, A \psi^{(1)} \rangle = \langle \mathcal{T}\psi^{(0)}, \mathcal{T} A \psi^{(0)} \rangle = \overline{\langle \psi^{(0)}, A \psi^{(0)} \rangle} = \langle \psi^{(0)}, A \psi^{(0)} \rangle.$$
(2) Anti-commutation with $C_4^2$ gives $\langle \psi^{(0)}, A \psi^{(0)} \rangle = \langle \psi^{(1)}, A \psi^{(1)} \rangle = 0$. Using $\mathcal{T}^2 = +I$ and $\mathcal{T} A \mathcal{T}^{-1} = -A$,
$$\langle \psi^{(0)}, A \psi^{(1)} \rangle = \langle \psi^{(0)}, A \mathcal{T}\psi^{(0)} \rangle = \langle \mathcal{T}(A\mathcal{T}\psi^{(0)}), \mathcal{T}\psi^{(0)} \rangle = -\langle A \psi^{(0)}, \psi^{(1)} \rangle = -\langle \psi^{(0)}, A \psi^{(1)} \rangle,$$
so $\langle \psi^{(0)}, A \psi^{(1)} \rangle = 0$. $\square$

---

## 3. Theorem 1: Pure Analytic Proof for All $h \ge 4$ ($H := h^2 \ge 16$)

### Theorem 1
Let $h \ge 4$ ($H := h^2 \ge 16$), $B \in [0, \pi]$, and $k \in [0, 1)^2$. Then:
1. For every $B \in [0, \pi)$ and $k \in [0, 1)^2$,
   $$E_2(k; B, h) - E_1(k; B, h) \ge \frac{9}{100}\cos\!\left(\frac{B}{2}\right).$$
2. At $B = \pi$, $E_1(k; \pi, h) = E_2(k; \pi, h)$ if and only if $k = k_0 = (1/2, 1/2)$, $E_3(k_0; \pi, h) - E_1(k_0; \pi, h) \ge \frac{13}{10}$, and for all $k, B$ with $H|k - k_0| \le \frac{1}{10}$ and $B \in [\frac{3\pi}{4}, \pi]$,
   $$E_2(k; B, h) - E_1(k; B, h) \ge \frac{1}{4}\sqrt{(\pi - B)^2 + 16 H^2 |k - k_0|^2}. \tag{3.1}$$
   In particular, the Dirac crossing at $(k_0, \pi)$ is strictly nondegenerate with Fermi velocity $v(h) \ge \frac{1}{2} h^2$ and mass slope $b(h) \ge \frac{1}{8}$.

### Proof of Theorem 1
By Lemma 2.1, assume $k \in \Delta_{\mathrm{fund}}$ ($0 \le k_2 \le k_1 \le \frac{1}{2}$). Work in the sign-flipped operator $H^{\mathrm{neg}} = V + T$ where $V_{m,n} = H[(m-k_1)^2 + (n-k_2)^2]$ and $\|T\|_{\mathrm{op}} \le 2$. Every rational inequality below is verified in exact arithmetic by Part 1 of `verify_all.py`.

#### Case 1: $0 \le k_2 \le k_1 \le \frac{1}{4}$
For every $(m, n) \ne (0, 0)$, $V_{m,n} - V_{0,0} \ge H(1 - 2 k_1) \ge \frac{H}{2} \ge 8$. Since $\|T\|_{\mathrm{op}} \le 2$, Weyl's inequality yields
$$E_2 - E_1 \ge \frac{H}{2} - 4 \ge 4 \qquad (\text{all } B \in [0, \pi]).$$

#### Case 2: $\frac{1}{4} \le k_1 \le \frac{1}{2}$ and $0 \le k_2 \le k_1$
Partition $\mathbb{Z}^2 = Q \sqcup O$ with 4-site core $Q = \{(0,0), (1,0), (0,1), (1,1)\}$ (equivalently $\{\pm\frac{1}{2}\}^2$ in centered coordinates) and exterior $O = \mathbb{Z}^2 \setminus Q$.

**Exact Biquadratic Spectrum of $H_Q$.** In centered coordinates $(x, y) \in \{\pm\frac{1}{2}\}^2$ with $\kappa_j = k_j - \frac{1}{2} \in [-\frac{1}{2}, 0]$, drop the pure scalar $H(\frac{1}{2} + |\kappa|^2) I$ from the full operator $H^{\mathrm{ctr}}$ so that the shifted 4-site core $H_Q$ has diagonal entries $\operatorname{diag}(-(A+C), A-C, A+C, C-A)$ along the 4-cycle $(-\frac12,-\frac12), (+\frac12,-\frac12), (+\frac12,+\frac12), (-\frac12,+\frac12)$, where $A := H|\kappa_1| = H(\frac12 - k_1)$ and $C := H|\kappa_2| = H(\frac12 - k_2)$ satisfy $0 \le A \le C$. The four hopping edges carry total flux $B$ and magnitude $\frac{1}{2}$. Direct determinant expansion yields the exact biquadratic characteristic polynomial
$$\det(\lambda I_4 - H_Q) = \lambda^4 - (2 A^2 + 2 C^2 + 1)\lambda^2 + (A^2 - C^2)^2 + \frac{1 - \cos B}{8}, \tag{3.2}$$
whose four eigenvalues are $\pm \lambda_+, \pm \lambda_-$ with $\lambda_+ \ge \lambda_- \ge 0$ given by
$$\lambda_\pm^2 = A^2 + C^2 + \frac{1}{2} \pm \sqrt{4 A^2 C^2 + A^2 + C^2 + \frac{\cos^2(B/2)}{4}}. \tag{3.3}$$
Hence $E_1(H_Q) = -\lambda_+$, $E_2(H_Q) = -\lambda_- \le 0$, and since $\lambda_+ + \lambda_- \le \sqrt{2(\lambda_+^2 + \lambda_-^2)} = \sqrt{4 A^2 + 4 C^2 + 2}$,
$$E_2(H_Q) - E_1(H_Q) = \lambda_+ - \lambda_- = \frac{2\sqrt{4 A^2 C^2 + A^2 + C^2 + \frac{1}{4}\cos^2(B/2)}}{\lambda_+ + \lambda_-} \ge \frac{2\sqrt{4 A^2 C^2 + A^2 + C^2 + \frac{1}{4}\cos^2(B/2)}}{\sqrt{4 A^2 + 4 C^2 + 2}}. \tag{3.4}$$

**Exterior Schur Complement.** For any real $z < \inf \sigma(H_{OO})$, the exact $4 \times 4$ Schur complement on $Q$ is
$$S_Q(z) := H_Q + \Delta_Q(z), \qquad \Delta_Q(z) := -H_{QO}(H_{OO} - z)^{-1} H_{OQ}. \tag{3.5}$$
Every corner of $Q$ has exactly two exterior neighbors in $O$, and no exterior site is adjacent to two distinct corners of $Q$; hence $H_{QO} H_{OQ} = \frac{1}{2} I_4$ and $\|H_{QO}\|_{\mathrm{op}} = \frac{1}{\sqrt{2}}$. If $H_{OO} - z \succeq \gamma_O I_O > 0$ for all $z \le E_2$, then
$$-\frac{1}{2\gamma_O} I_4 \preceq \Delta_Q(z) \preceq 0, \qquad 0 \preceq -\frac{d}{dz} \Delta_Q(z) = H_{QO}(H_{OO} - z)^{-2} H_{OQ} \preceq \frac{1}{2\gamma_O^2} I_4.$$
Because $E_1$ and $E_2$ are the unique roots of $\lambda_1(S_Q(z) - z I_4) = 0$ and $\lambda_2(S_Q(z) - z I_4) = 0$, the Mean Value Theorem gives the standard Schur-complement gap transfer:
$$E_2 - E_1 \ge \frac{\lambda_2(S_Q(E_1)) - \lambda_1(S_Q(E_1))}{M_S}, \qquad M_S := 1 + \frac{1}{2\gamma_O^2}. \tag{3.6}$$

**Subcase 2a ($\frac{1}{4} \le k_1 \le \frac{1}{2}$, $0 \le k_2 \le \frac{3}{8}$).**
By min-max on the 2-site subspace $\{(0,0), (1,0)\}$, $E_2(H) \le V_{1,0} + \frac{1}{2}$. For every $(m, n) \in O$, direct case-checking on $m \le -1$, $m \ge 2$, $n \ge 2$, and $n \le -1$ gives $V_{m,n} - V_{1,0} \ge \frac{H}{2}$ (with the tightest site being $(0, -1)$: $(1+2k_2) + (2k_1 - 1) \ge \frac{1}{2}$). Hence for all $z \le E_2$,
$$\gamma_O \ge \frac{H}{2} - \frac{1}{2} - 2 = \frac{H - 5}{2} \ge \frac{11}{2}, \qquad \|\Delta_Q(z)\|_{\mathrm{op}} \le \frac{1}{11}, \qquad M_S \le \frac{123}{121}.$$
Here $C = H(\frac{1}{2} - k_2) \ge \frac{H}{8} \ge 2$. Since $\frac{4 C^2(4 A^2 + 1)}{4 A^2 + 4 C^2 + 2}$ is strictly increasing in $A^2 \ge 0$, (3.4) gives $E_2(H_Q) - E_1(H_Q) \ge \sqrt{\frac{4 C^2}{4 C^2 + 2}} \ge \frac{2\sqrt{2}}{3} > \frac{94}{100}$. By Weyl's inequality and (3.6),
$$E_2 - E_1 \ge \frac{\frac{94}{100} - \frac{2}{11}}{123/121} > 0.745 > \frac{7}{10} \qquad (\text{all } B \in [0, \pi]).$$

**Subcase 2b ($\frac{3}{8} \le k_2 \le k_1 \le \frac{1}{2}$, i.e., $|\kappa_1|, |\kappa_2| \le \frac{1}{8}$).**
Work in shifted centered coordinates (subtracting scalar $H(\frac{1}{2} + |\kappa|^2) I$). Since $E_2(H_Q) = -\lambda_- \le 0$, min-max on $Q$ gives $E_2 \le 0$. For every $(x, y) \in O$, $\max(|x|, |y|) \ge \frac{3}{2}$ and $\min(|x|, |y|) \ge \frac{1}{2}$, so
$$(x^2 + y^2 - \tfrac{1}{2}) - 2\kappa_1 x - 2\kappa_2 y \ge 2 - 2\left(\tfrac{1}{8}\right)\left(\tfrac{3}{2}\right) - 2\left(\tfrac{1}{8}\right)\left(\tfrac{1}{2}\right) = \frac{3}{2}.$$
Hence for all $z \le E_2 \le 0$,
$$\gamma_O \ge \frac{3}{2} H - 2 \ge 22, \qquad \|\Delta_Q(z)\|_{\mathrm{op}} \le \frac{1}{44}, \qquad M_S \le \frac{969}{968}.$$
We split Subcase 2b into three parts:

- *Subcase 2b-i ($H|\kappa| \ge \frac{1}{10}$).* By (3.4) with $A^2 + C^2 = H^2 |\kappa|^2 \ge \frac{1}{100}$,
  $$E_2(H_Q) - E_1(H_Q) \ge \sqrt{\frac{4(A^2+C^2)}{4(A^2+C^2)+2}} \ge \frac{1}{\sqrt{51}} > \frac{14}{100}.$$
  Weyl's inequality and (3.6) give $E_2 - E_1 \ge \frac{14/100 - 2/44}{969/968} > 0.094 > \frac{9}{100}$ (all $B \in [0, \pi]$).

- *Subcase 2b-ii ($H|\kappa| \le \frac{1}{10}$ and $0 \le B \le \frac{3\pi}{4}$).* Here $\sqrt{4 A^2 + 4 C^2 + 2} \le \sqrt{2.04} < \frac{143}{100}$ and $\cos(B/2) \ge \cos(3\pi/8) = \frac{\sqrt{2-\sqrt{2}}}{2} > \frac{38}{100}$, so (3.4) gives $E_2(H_Q) - E_1(H_Q) \ge \frac{38/100}{143/100}$ and
  $$E_2 - E_1 \ge \frac{38/143 - 2/44}{969/968} > 0.220 > \frac{21}{100}.$$

- *Subcase 2b-iii ($H|\kappa| \le \frac{1}{10}$ and $\frac{3\pi}{4} \le B \le \pi$).* Here $|\kappa| \le \frac{1}{10 H} \le \frac{1}{160}$. For every $(x, y) \in O$ ($r^2 = x^2 + y^2 \ge \frac{5}{2}$, $r \ge \sqrt{5/2}$), the diagonal minus $\|T_{OO}\| \le 2$ satisfies
  $$H\left(r^2 - \frac{1}{2}\right) - \frac{1}{5} r - 2 \ge 2 H - \frac{1}{5}\left(\frac{8}{5}\right) - 2 = 2 H - \frac{58}{25} \ge \frac{742}{25} = 29.68 =: \gamma_{O,\mathrm{in}},$$
  and similarly $H_{OO}(\kappa, B) - z \succeq c_{R^2} R_O^2$ with $c_{R^2} := \frac{4}{5} H - \frac{116}{125} > 11$ for all $z \le E_2 \le 0$ (and the same bounds hold at $\kappa = 0$). By Cauchy–Schwarz on $R_O (H_{OO} - z)^{-1} = \big[R_O(H_{OO}-z)^{-1/2}\big](H_{OO}-z)^{-1/2}$,
  $$\|R_O (H_{OO} - z)^{-1}\|_{\mathrm{op}} \le \frac{1}{\sqrt{c_{R^2} \gamma_{O,\mathrm{in}}}} < \frac{1}{18}. \tag{3.7}$$

  Decompose $S_Q(z; \kappa, B) = S_Q(z; 0, B) + V_Q(\kappa) + D_\kappa(z; \kappa, B)$, where $V_Q(\kappa) = -2 H(\kappa_1 X_Q + \kappa_2 Y_Q)$ and $D_\kappa := \Delta_Q(z; \kappa, B) - \Delta_Q(z; 0, B)$.

  1. **Exact 4-Point DFT Diagonalization at $\kappa = 0$.** Label $Q$ in $C_4$-order $s_0 = (\frac12,\frac12), s_1 = (-\frac12,\frac12), s_2 = (-\frac12,-\frac12), s_3 = (\frac12,-\frac12)$, with orthonormal $C_4$-eigenbasis $u_q(s_r) = \frac{1}{2}(-i)^{qr}$ ($q \in \{0,1,2,3\}$). Since both $H_Q(0, B)$ and $\Delta_Q(z; 0, B)$ commute with $C_4$, $S_Q(z; 0, B)$ is **exactly diagonal** in $\{u_0, u_1, u_2, u_3\}$ with eigenvalues $s_q(z, B) = \mu_q(B) + \delta_q(z, B)$, where $\mu_q(B) = -\cos(\frac{B}{4} - \frac{\pi q}{2})$. In particular,
     $$\mu_1(B) - \mu_0(B) = \cos\!\left(\frac{B}{4}\right) - \sin\!\left(\frac{B}{4}\right) = \sqrt{2}\sin\!\left(\frac{\pi - B}{4}\right) \ge \frac{31}{100}(\pi - B)$$
     for all $B \in [\frac{3\pi}{4}, \pi]$. By Corollary 2.3, $\delta_1(z, \pi) = \delta_0(z, \pi)$ identically. Differentiating $\Delta_Q(z; 0, B) = -H_{QO}(B)(H_{OO}(0, B) - z)^{-1} H_{OQ}(B)$ with respect to $B$:
     - On the eight boundary edges connecting $Q$ to $O$, $|x| = \frac{1}{2}$ or $|y| = \frac{1}{2}$, so $\|\partial_B H_{QO}\|_{\mathrm{op}} = \frac{1}{4}\|H_{QO}\|_{\mathrm{op}} = \frac{1}{4\sqrt{2}}$;
     - On $O$, $\partial_B T_{OO}(B) = \frac{i}{2} Y A_x - \frac{i}{2} X A_y$ with $\|A_x\|, \|A_y\| \le 1$ commuting with $Y, X$ respectively, so $\|(\partial_B T_{OO})\phi\| \le \frac{1}{\sqrt{2}}\|R_O \phi\|$.
     Combining with (3.7) gives
     $$\|\partial_B \Delta_Q(z; 0, B)\|_{\mathrm{op}} \le \frac{1}{4\gamma_{O,\mathrm{in}}} + \frac{1}{2\sqrt{2}\gamma_{O,\mathrm{in}}}\|R_O(H_{OO}-z)^{-1}\|_{\mathrm{op}} < \frac{1}{100}.$$
     By the Mean Value Theorem on $[B, \pi]$, $|\delta_1(z, B) - \delta_0(z, B)| \le \frac{2}{100}(\pi - B)$, hence
     $$s_1(z, B) - s_0(z, B) \ge \frac{29}{100}(\pi - B). \tag{3.8}$$

  2. **Exact $\kappa$-Perturbation and $2 \times 2$ Schur Reduction.** By the second resolvent identity,
     $$D_\kappa = H_{QO}(H_{OO}(\kappa, B) - z)^{-1} \big[-2 H(\kappa_1 X_O + \kappa_2 Y_O)\big] (H_{OO}(0, B) - z)^{-1} H_{OQ},$$
     so (3.7) yields $\|D_\kappa\|_{\mathrm{op}} \le \frac{1}{2\gamma_{O,\mathrm{in}}} \cdot 2 H |\kappa| \cdot \frac{1}{18} < \frac{1}{500} H |\kappa|$.

     In the $C_4$-basis $\{u_0, u_1\} \oplus \{u_2, u_3\}$, direct evaluation gives $\langle u_0, V_Q(\kappa) u_0 \rangle = \langle u_1, V_Q(\kappa) u_1 \rangle = 0$, $|\langle u_1, V_Q(\kappa) u_0 \rangle| = \frac{H}{\sqrt{2}}|\kappa|$, and $\|P_{23} V_Q(\kappa) P_{01}\|_{\mathrm{op}} = \|P_{23} V_Q(\kappa) P_{23}\|_{\mathrm{op}} = \frac{H}{\sqrt{2}}|\kappa|$. For $B \in [\frac{3\pi}{4}, \pi]$ and $H|\kappa| \le \frac{1}{10}$, (3.3) gives $E_2(H_Q) = -\lambda_- \le -\frac{51}{100}$ while $\mu_2(B), \mu_3(B) \ge \sin(3\pi/16) > \frac{55}{100}$, so the $\{u_2, u_3\}$ block $C(z) - z$ satisfies
     $$C(z) - z \succeq \left(\frac{55}{100} - \frac{1}{2\gamma_{O,\mathrm{in}}} - \frac{8}{100} - \frac{1}{5000} + \frac{51}{100}\right) I_2 \succeq \frac{95}{100} I_2.$$
     Reducing $\{u_2, u_3\}$ onto $U := \operatorname{span}\{u_0, u_1\}$ gives the exact $2 \times 2$ effective operator $M_{\mathrm{eff}}(z) = P_U(S_Q(z) - z)P_U - B(z)(C(z) - z)^{-1} B(z)^*$, which coincides with the single-step Schur complement of the full infinite operator $H$ onto $U$ (with complement $U^\perp = \operatorname{span}\{u_2, u_3\} \oplus O$). Its off-diagonal coupling satisfies $\|B(z)\|_{\mathrm{op}} \le (\frac{1}{\sqrt{2}} + \frac{1}{500}) H|\kappa| < \frac{71}{100} H|\kappa|$, so the total perturbation $E_{01} := P_U D_\kappa P_U - B(C-z)^{-1} B^*$ satisfies
     $$\|E_{01}\|_{\mathrm{op}} \le \left(\frac{1}{500} + \frac{(71/100)^2}{10 \cdot (95/100)}\right) H|\kappa| < 0.0551\, H|\kappa|.$$
     The leading $2 \times 2$ matrix $\operatorname{diag}(s_0, s_1) + P_U V_Q(\kappa) P_U$ has exact eigenvalue splitting $\sqrt{(s_1 - s_0)^2 + 2 H^2 |\kappa|^2}$. Subtracting $2\|E_{01}\|_{\mathrm{op}} < \frac{8}{100} \cdot \sqrt{2} H |\kappa|$ and dividing by the exact block-inverse Lipschitz factor $M_{S,\mathrm{in}} = 1 + \|(P_{U^\perp}(H-z)P_{U^\perp})^{-1} P_{U^\perp} H P_U\|^2 < \frac{101}{100}$ yields
     $$E_2 - E_1 \ge \frac{92}{101}\sqrt{\left(\frac{29}{100}\right)^2(\pi - B)^2 + 2 H^2 |\kappa|^2} \ge \frac{1}{4}\sqrt{(\pi - B)^2 + 16 H^2 |\kappa|^2}.$$
     Since $\pi - B \ge 2\sin(\frac{\pi - B}{2}) = 2\cos(B/2)$, this gives $E_2 - E_1 \ge \frac{1}{2}\cos(B/2)$.

3. **Spectral Isolation at $(k_0, \pi)$.** At $\kappa = 0, B = \pi$, $E_1 \le -\frac{1}{\sqrt{2}}$ and $E_3 \le +\frac{1}{\sqrt{2}} < \frac{3}{4}$ (since $\Delta_Q(z) \preceq 0$ for $z < 2H - 2$). At $z = E_3$, $H_{OO} - E_3 \succeq (2H - 2 - \frac{3}{4}) I_O \ge \frac{117}{4} I_O$, so $\|\Delta_Q(E_3)\|_{\mathrm{op}} \le \frac{2}{117}$, giving $E_3 - E_1 \ge \sqrt{2} - \frac{2}{117} > \frac{13}{10}$. Combining all cases completes the proof of Theorem 1. $\square$

---

## 4. Theorem 2: Rigorous C++20 Directed-Rounding CAP on $h \in [1/5, 4]$

### Theorem 2
For every $h \in [1/5, 4]$, every $B \in [0, \pi]$, and every $k \in [0, 1)^2$:
1. $E_2(k; B, h) - E_1(k; B, h) \ge 5.615863 \times 10^{-5} \cos(B/2) > \frac{1}{18000}\cos(B/2)$ on $h \in [1/5, 4]$, and $E_2(k; B, h) - E_1(k; B, h) \ge 2.047858 \times 10^{-2} \cos(B/2) > \frac{1}{50}\cos(B/2)$ on $h \in [1, 4]$.
2. At $B = \pi$, $E_1(k; \pi, h) = E_2(k; \pi, h) \iff k = (1/2, 1/2)$, $E_3((1/2,1/2); \pi, h) - E_1((1/2,1/2); \pi, h) \ge 0.1880009$, and $(k_0, \pi)$ is a strictly nondegenerate 3D circular Weyl/Dirac cone with $v(h) \ge 3.723338 \times 10^{-3}$, $b(h) \ge 2.313032 \times 10^{-4}$, and $c_{\mathrm{cone}}(h) \ge 0.5675919$ inside $|\kappa_j| \le r_k(h)$ ($\ge 9.5427 \times 10^{-3}$), $0 \le \pi - B \le r_B(h)$ ($\ge 1.8289 \times 10^{-3}$).

The rigorous proof combines two infinite-dimensional operator-theoretic theorems with strict IEEE-754 `FE_UPWARD` directed-rounding interval arithmetic implemented in `certify_cap_affine.cpp` (compiled with `-O2 -frounding-math -fno-fast-math -fopenmp -std=c++20`, using a self-contained degree-21 Horner Taylor evaluation of $\sin/\cos$ with rigorous Lagrange remainder so no untrusted `libm` trigonometric functions enter any certified bound).

### 4.1 Stage 1: Infinite-Dimensional Symmetry-Protected Cubic-Remainder Weyl-Cone Theorem
Fix an $h$-slice $[h_a, h_b]$ with midpoint $h_0 = \frac{h_a + h_b}{2}$ and $\eta_0 := \max(h_b^2 - h_0^2, h_0^2 - h_a^2)$. Let $H_0 := H^{\mathrm{ctr}}(0, \pi, h_0)$ on $\ell^2((\mathbb{Z}+\frac12)^2)$, with exact ground doublet $\psi^{(0)} \in \mathcal{H}_0$, $\psi^{(1)} = \mathcal{T}\psi^{(0)} \in \mathcal{H}_1$, $P_0 = |\psi^{(0)}\rangle\langle\psi^{(0)}| + |\psi^{(1)}\rangle\langle\psi^{(1)}|$, and $P_\perp = I - P_0$.

**Finite-to-Infinite Spectral Enclosures at $H_0$.** On the $M \times M$ first-quadrant truncation of $C_4$-sectors $q \in \{0, 1, 2\}$, we compute approximate normalized eigenstates $\tilde{\psi}^{(0)} \in \mathcal{H}_0$, $\tilde{\psi}^{(1)} \in \mathcal{H}_1$ (zero-padded to $\ell^2((\mathbb{Z}+\frac12)^2)$) and certify:
- **Exact infinite-operator residuals** $r_q := \|(H_0 - \tilde{E}_q)\tilde{\psi}^{(q)}\|_{\ell^2}$, including the exact boundary spill $\frac{1}{4}\sum_{\text{bdry}} \mathrm{ext\_deg}(i) |\tilde{\psi}_i|^2$ (no two first-quadrant boundary sites map to the same exterior site);
- **Exact infinite-dimensional lower bound $\lambda_3(H_0) \ge \lambda_{3,\mathrm{lo}}$:** By Corollary 2.3, it suffices to certify $\lambda_2(H_0|_{\mathcal{H}_0}) \ge \lambda_{3,\mathrm{lo}}$ and $\lambda_1(H_0|_{\mathcal{H}_2}) \ge \lambda_{3,\mathrm{lo}}$. Applying the boundary-penalty Schur reduction ($H_{OO} - \lambda_{3,\mathrm{lo}} \succeq (h_0^2((M+\frac12)^2 + \frac14) - 2 - \lambda_{3,\mathrm{lo}}) I_O$) and certifying $B_0 + \tau \tilde{\psi}^{(0)}(\tilde{\psi}^{(0)})^* \succ 0$ and $B_2 \succ 0$ via congruence preconditioning $\|I - Z B Z^*\|_\infty < 1$ proves $\lambda_3(H_0) \ge \lambda_{3,\mathrm{lo}}$ on the full infinite lattice.
- **Temple–Kato, Davis–Kahan, and Operator-Domain Bounds:** Setting $\mathrm{gap}_q := \lambda_{3,\mathrm{lo}} - \tilde{E}_q > 2 r_q$, we obtain $E_0 \in [\tilde{E}_0 - r_0^2/\mathrm{gap}_0, \tilde{E}_0]$, $\|\psi^{(q)} - \tilde{\psi}^{(q)}\| \le \varepsilon_{\psi,q} := \frac{\sqrt{2} r_q}{\mathrm{gap}_q}$, and (since $h_0^2 R^2 = H_0 - T(\pi)$ with $\|T(\pi)\| \le 2$)
  $$\|R^2(\psi^{(0)} - \tilde{\psi}^{(0)})\| \le \varepsilon_{R^2} := \frac{r_0 + r_0^2/\mathrm{gap}_0 + (|E_0|_{\max} + 2)\varepsilon_{\psi,0}}{h_0^2}, \qquad \|R(\psi^{(0)} - \tilde{\psi}^{(0)})\| \le \varepsilon_{R^1} := \sqrt{\varepsilon_{\psi,0}\varepsilon_{R^2}}.$$
  These rigorously enclose $v_0 = |\langle \psi^{(1)}, (-2 h_0^2 X)\psi^{(0)}\rangle|$, $b_0 = -\langle \psi^{(0)}, Q\psi^{(0)}\rangle$, $\mu_{R^2} = \langle \psi^{(0)}, R^2 \psi^{(0)}\rangle$, $\|R^2\psi^{(0)}\|$, $n_{R^2,\perp} = \|P_\perp R^2 \psi^{(0)}\|$, $n_{K,\perp} = \sqrt{2 h_0^4 \mu_{R^2} - v_0^2}$, and $n_{Q,\perp} = \|P_\perp Q \psi^{(0)}\|$.

**Proposition 4.1 (Exact Symmetry-Protected Cubic-Remainder Cone Theorem).**
Write $H^{\mathrm{ctr}}(\kappa, \pi - \delta, h) - h^2|\kappa|^2 I = H_0 + W_\eta + V$, where $W_\eta := (h^2 - h_0^2) R^2$, $H_\eta := H_0 + W_\eta$, and $V := V_{\mathrm{lin}} + V_{\mathrm{nl}}$ with $V_{\mathrm{lin}} := K(\kappa) + \delta Q$ ($K(\kappa) = -2 h^2(\kappa_1 X + \kappa_2 Y)$) and $V_{\mathrm{nl}} := T(\pi - \delta) - T(\pi) - \delta Q = V_{\mathrm{ev2}} + V_{\mathrm{od3}}$ (even/odd decomposition in $\delta$). Let $R_\eta(z) := (P_\perp (H_\eta - z) P_\perp)^{-1}$ and $R(z) := (P_\perp (H - z) P_\perp)^{-1}$.
Applying the second resolvent identity $R(z) = R_\eta(z) - R_\eta(z) (P_\perp V P_\perp) R(z)$ to the exact $2 \times 2$ Schur complement $M_{\mathrm{eff}}(z) = P_0(H - z)P_0 - P_0(W_\eta + V) R(z) (W_\eta + V) P_0$ yields
$$M_{\mathrm{eff}}(z) = M_{\mathrm{scalar}}(z) + P_0 V_{\mathrm{lin}} P_0 + T_A + T_B + T_C + T_D, \tag{4.1}$$
where:
- By Lemma 2.4 (since both $H_0$ and $W_\eta$, hence $R_\eta(z)$, commute with $C_4$ and $\mathcal{T}$), every one of the operators $P_0(H_\eta - z)P_0$, $P_0 W_\eta R_\eta(z) W_\eta P_0$, $P_0 V_{\mathrm{ev2}} P_0$, and **all quadratic Schur terms** $P_0 V_{\mathrm{lin}} R_\eta(z) V_{\mathrm{lin}} P_0$ ($K R_\eta K$, $\delta^2 Q R_\eta Q$, and $\delta(K R_\eta Q + Q R_\eta K)$) has **identically zero traceless part**, and is absorbed into $M_{\mathrm{scalar}}(z) \propto I_2$;
- $T_A = P_0 V_{\mathrm{od3}} P_0$ satisfies $\|T_A\|_{\mathrm{op}} \le \frac{\delta^3}{48}\|R\psi^{(0)}\|\|R^2\psi^{(0)}\|$ (using $|\sin u - u| \le |u|^3/6$ and Cauchy–Schwarz);
- $T_B = -P_0(W_\eta R_\eta(z) V + V R_\eta(z) W_\eta)P_0$ satisfies $\|T_B\|_{\mathrm{op}} \le \frac{2\eta_0 n_{R^2,\perp}}{\gamma_\eta}(K_c |\kappa| + Q_c \delta)$, where $K_c = \frac{h_b^2}{h_0^2} n_{K,\perp}$, $\tilde{c}_{\mathrm{nl}} = \frac{\sqrt{2}}{8}\|R^2\psi^{(0)}\|$, and $Q_c = n_{Q,\perp} + \tilde{c}_{\mathrm{nl}} r_B$ (using $|e^{iu} - 1 - iu| \le u^2/2$ and exact $C_4/C_4^2$-sector orthogonality of images of $\psi^{(0)}, \psi^{(1)}$);
- $T_C = -P_0(V_{\mathrm{lin}} R_\eta V_{\mathrm{nl}} + V_{\mathrm{nl}} R_\eta V_{\mathrm{lin}} + V_{\mathrm{nl}} R_\eta V_{\mathrm{nl}}) P_0$ satisfies $\|T_C\|_{\mathrm{op}} \le \frac{2\tilde{c}_{\mathrm{nl}} r_B^2}{\gamma_\eta} K_c |\kappa| + \frac{\tilde{c}_{\mathrm{nl}} r_B^2 (2 n_{Q,\perp} + \tilde{c}_{\mathrm{nl}} r_B)}{\gamma_\eta} \delta$;
- $T_D = P_0(W_\eta + V) R_\eta^{1/2} S_V (I + S_V)^{-1} R_\eta^{1/2} (W_\eta + V) P_0$, where $S_V := R_\eta(z)^{1/2} (P_\perp V P_\perp) R_\eta(z)^{1/2}$ is bounded by Kato's form inequality $\|S_V\| \le \theta_V(\kappa, \delta) := C_{\mathrm{lin}}(2 h_b^2 |\kappa| + \frac{\delta}{\sqrt{2}})$ with $C_{\mathrm{lin}} = \frac{1}{h_a \sqrt{\gamma_\eta}}\sqrt{1 + \frac{\max(0, E_2^{\mathrm{hi}} + 2)}{\gamma_\eta}}$. Using the exact algebraic identity $(P + U)^2(B_1|\kappa| + B_2\delta) = P^2 B_2 \delta + [(P+U)^2 B_1 + (2P+U) K_c B_2 \delta]|\kappa|$ (with $P = \eta_0 n_{R^2,\perp} + Q_c r_B$, $U = K_c r_{k,\mathrm{eucl}}$), the $\delta$-error coefficient $\alpha_\delta^{(D)}$ is completely decoupled from $r_k$.

Whenever $\theta_V^{\max} < 1$ and $\rho_{\mathrm{cone}} := \sqrt{(\alpha_k/v_{\min})^2 + (\alpha_\delta/b_{\min})^2} < 1$, we obtain for all $h \in [h_a, h_b]$, $|\kappa_j| \le r_k$, and $0 \le \delta \le r_B$:
$$E_2 - E_1 \ge \frac{2(1 - \rho_{\mathrm{cone}})}{M_S}\sqrt{v_{\min}^2 |\kappa|^2 + b_{\min}^2 \delta^2}, \qquad M_S := 1 + \frac{W_{\max}^2}{(1 - \theta_V^{\max})^2 \gamma_\eta^2}. \tag{4.2}$$

### 4.2 Stage 2: Exact 4D Affine Convexity Certification on the Complement
Dropping the pure scalar $h^2 |\kappa|^2 I$ from $H^{\mathrm{ctr}}(\kappa, \pi - \delta, h)$ and introducing the coordinates
$$(p_0, p_1, p_2, \delta) := \big(h^2,\ h^2\kappa_1,\ h^2\kappa_2,\ \pi - B\big),$$
the physical domain $\Delta_{\mathrm{fund}} \times [0, \pi] \times [h_{\min}, h_{\max}]$ is covered by the polytope $h_{\min}^2 \le p_0 \le h_{\max}^2$, $-\frac{1}{2} p_0 \le p_2 \le p_1 \le 0$, $0 \le \delta \le \pi$. On any 4D coordinate box $\mathcal{B} = [p_{0a}, p_{0b}] \times [p_{1a}, p_{1b}] \times [p_{2a}, p_{2b}] \times [\delta_a, \delta_b]$ with midpoint $\delta_0$ and half-width $d_\delta := \max(\delta_b - \delta_0, \delta_0 - \delta_a)$, fix a finite core $F_M = \{-(M-\frac12), \dots, M-\frac12\}^2$ and an untrusted midpoint witness vector $v_1$ supported on $F_M$.

1. **Exact Quadratic $\delta$-Linearization:** On $F_M$, $T(\pi - \delta) = T(\pi - \delta_0) + (\delta - \delta_0) Q(\delta_0) + R(\delta)$ satisfies $-\frac{d_\delta^2}{8} R^2 \preceq R(\delta) \preceq +\frac{d_\delta^2}{8} R^2$ (since $|e^{i\theta} - 1 - i\theta| \le \theta^2/2$ on every edge and every site touches at most 2 edges in each direction).
2. **Exact Affine Rayleigh Upper Bound on $E_1$:** Evaluating the normalized Rayleigh quotient of $v_1$ on $p_0 R^2 - 2 p_1 X - 2 p_2 Y + T(\pi - \delta_0) + (\delta - \delta_0) Q(\delta_0) + \frac{d_\delta^2}{8} R^2$ and enclosing all interval widths into a point constant yields an **exact affine function** $U_{\mathrm{exact}}(p, \delta)$ satisfying $E_1(p, \delta) \le U_{\mathrm{exact}}(p, \delta)$ throughout $\mathcal{B}$.
3. **Exact Exterior Reduction and 16-Corner Convexity:** On the exterior $O = (\mathbb{Z}+\frac12)^2 \setminus F_M$, $\widetilde{H}_{OO}(p, \delta) \succeq \mu_{O,\min} I_O$ where $\mu_{O,\min} = p_{0a}((M+\frac12 - k_{\max})^2 - 2 k_{\max}^2) - 2$. For a target gap $g > 0$ with $\Lambda(p, \delta) := U_{\mathrm{exact}}(p, \delta) + g \le \Lambda_{\max} < \mu_{O,\min}$, set $\gamma_{\mathrm{pen}} := (\mu_{O,\min} - \Lambda_{\max})^{-1}$. Then the exact exterior Schur complement is bounded below on $F_M$ by the **strictly affine Hermitian matrix pencil**
   $$S_{\mathrm{aff}}(p, \delta) := (p_0 - \tfrac{d_\delta^2}{8}) R^2 - 2 p_1 X - 2 p_2 Y + T(\pi - \delta_0) + (\delta - \delta_0) Q(\delta_0) - \gamma_{\mathrm{pen}} D_{\mathrm{bdry}} - \Lambda(p, \delta) I,$$
   where $(D_{\mathrm{bdry}})_{ii} = \frac{1}{4}\mathrm{ext\_deg}(i)$. Because $S_{\mathrm{aff}}(p, \delta)$ is affine in $(p_0, p_1, p_2, \delta)$:
   - Either deleting a single site `drop_idx` and certifying $(S_{\mathrm{aff}})_{\mathrm{sub}}(c) \succ 0$ via banded directed-rounding $LDL^*$ at all 16 corners $c \in \{0, \dots, 15\}$ of $\mathcal{B}$ (by convexity and Cauchy interlacing), or
   - Certifying $S_{\mathrm{aff}}(c) + \tau v_1 v_1^* \succ 0$ via congruence preconditioning $\|I - Z B Z^*\|_\infty < 1$ at all 16 corners (for fixed $\tau > 0, v_1$, by convexity and rank-1 interlacing),
   proves $E_2(p, \delta) \ge \Lambda(p, \delta) = U_{\mathrm{exact}}(p, \delta) + g \ge E_1(p, \delta) + g$ at **every point $(p, \delta) \in \mathcal{B}$**.

Running `certify_cap_affine` on $h \in [0.20, 4.00]$ (outward-rounded via `FE_DOWNWARD`/`FE_UPWARD` so $[h_{\min}, h_{\max}] \supset [1/5, 4]$ strictly) certifies 1,352 contiguous Stage 1 slices in 2.37s and 22,800 complement boxes (with 574 cone-skipped, **0 failed**, max depth 25) in 23.80s (total 26.17s), completing the proof of Theorem 2. $\square$

---

## 5. Theorem 3: Pure Analytic Small-$h$ Proof via Magnetic-Covariant Bilinear FEM

### Theorem 3
Let $0 < h \le 1/5$, $B \in [0, 3/5]$, and $k \in [0, 1)^2$. Let $\omega := \sqrt{2 h^2 + B^2/4}$ and $\Omega_- := \omega - B/2 = \frac{2 h^2}{\omega + B/2}$. Then
$$E_2(k; B, h) - E_1(k; B, h) \ge \frac{5}{8}\left[\Omega_- - \left(\frac{B}{3} + \frac{B^2}{10}\right)\omega - \left(\frac{1}{3} + \frac{B}{12}\right)\omega(\omega + \Omega_-) - \frac{h^2}{3}\right]. \tag{5.1}$$
In particular:
1. For all $0 < h \le 1/5$ and $0 \le B \le \frac{6}{5} h^{2/3}$, $E_2(k; B, h) - E_1(k; B, h) \ge \frac{1}{40} h^{4/3} > 0$ (and for $0 \le B \le h^{2/3}$, $\ge \frac{5}{32} h^{4/3}$);
2. For all $0 < h \le 1/100$ and $0 \le B \le \frac{9}{5} h^{2/3}$, $E_2(k; B, h) - E_1(k; B, h) \ge \frac{1}{32} h^{4/3} > 0$.

### Proof of Theorem 3
Set $x_m := m - k_1$, $y_n := n - k_2$, and $\mathbf{A}(x, y) := \frac{B}{2}(y, -x)$ ($\nabla \times \mathbf{A} = -B$). Applying the sign-flip unitary $U_{\mathrm{bip}}$ and the diagonal gauge unitary $u_{m,n} \mapsto e^{i(-\frac{B}{2} x_m y_n - B k_2 m)} u_{m,n}$ transforms $H_B(k) + 2 I$ into the non-negative operator $\widetilde{H}_B(k)$ with exact quadratic form
$$\langle u, \widetilde{H}_B(k) u \rangle = T_{\mathrm{lat}}(u) + h^2 V_{\mathrm{lat}}(u), \tag{5.2}$$
where
$$T_{\mathrm{lat}}(u) := \frac{1}{2}\sum_{m,n \in \mathbb{Z}}\Big(\big|u_{m+1,n} - e^{-i\frac{B}{2} y_n} u_{m,n}\big|^2 + \big|u_{m,n+1} - e^{+i\frac{B}{2} x_m} u_{m,n}\big|^2\Big), \qquad V_{\mathrm{lat}}(u) := \sum_{m,n \in \mathbb{Z}}(x_m^2 + y_n^2)|u_{m,n}|^2.$$

#### Step 1: Magnetic-Covariant Bilinear FEM Embedding $\mathcal{I}_B : \ell^2(\mathbb{Z}^2) \hookrightarrow H^1(\mathbb{R}^2)$
Partition $\mathbb{R}^2$ into unit cells $C_{m,n} = [x_m, x_m + 1] \times [y_n, y_n + 1]$ with center $(x_c, y_c) = (x_m + \frac{1}{2}, y_n + \frac{1}{2})$ and local coordinates $(s, t) = (x - x_c, y - y_c) \in [-\frac{1}{2}, \frac{1}{2}]^2$. Label the four cell corners $\nu \in \{0, 1, 2, 3\}$ counter-clockwise at $(s_\nu, t_\nu) \in \{(-\frac12,-\frac12), (+\frac12,-\frac12), (+\frac12,+\frac12), (-\frac12,+\frac12)\}$, with bilinear hat functions $w_\nu(s, t) := (\frac{1}{2} + 2 s_\nu s)(\frac{1}{2} + 2 t_\nu t) \ge 0$ ($\sum_{\nu=0}^3 w_\nu \equiv 1$). For any finitely supported (or $\mathcal{D}$-domain) sequence $u$, define $F_u = \mathcal{I}_B u$ on each cell $C_{m,n}$ by parallel-transported bilinear interpolation:
$$F_u(x, y) := \sum_{\nu=0}^3 w_\nu(s, t)\,\exp\!\left(i \int_{\gamma_\nu(x,y)} \mathbf{A} \cdot d\mathbf{r}\right) u_\nu, \tag{5.3}$$
where $\gamma_\nu(x, y)$ is the straight line segment from corner $(x_c + s_\nu, y_c + t_\nu)$ to $(x, y)$.
- **Continuity and Injectivity:** Along any shared cell edge, the two opposite weights vanish and the remaining two straight segments $\gamma_\nu(x, y)$ lie inside the shared edge itself, so $F_u$ agrees identically from both sides. Thus $F_u \in C^0(\mathbb{R}^2) \cap H^1_{\mathrm{loc}}(\mathbb{R}^2)$. Moreover $F_u(x_m, y_n) = u_{m,n}$ at every vertex, so $\mathcal{I}_B$ is strictly injective.
- **Exact Magnetic Translation Covariance:** Explicit evaluation of the straight-line integral gives
  $$\int_{\gamma_\nu(x,y)} \mathbf{A} \cdot d\mathbf{r} = \frac{B}{2}(y_c s - x_c t) + \frac{B}{2}(t_\nu s - s_\nu t) + \frac{B}{2}(x_c t_\nu - y_c s_\nu).$$
  Defining the cell-centered gauged corner vector $\tilde{u}_\nu := e^{i\frac{B}{2}(x_c t_\nu - y_c s_\nu)} u_\nu$ (note $|\tilde{u}_\nu| = |u_\nu|$), the global factor $e^{i\frac{B}{2}(y_c s - x_c t)}$ intertwines $-i\nabla_{x,y} - \mathbf{A}(x, y)$ exactly with $-i\nabla_{s,t} - \mathbf{A}(s, t)$! Consequently, the cell center $(x_c, y_c)$ drops out identically from both the local $L^2$ mass and the local magnetic kinetic energy:
  $$\iint_{C_{m,n}} |F_u|^2\,dx\,dy = \tilde{u}^* M_{\mathrm{mass}}(B) \tilde{u}, \qquad \frac{1}{2}\iint_{C_{m,n}} |(-i\nabla - \mathbf{A}) F_u|^2\,dx\,dy = \tilde{u}^* M_{\mathrm{kin}}(B) \tilde{u},$$
  while half-weighting the four edges of $C_{m,n}$ (each edge belongs to two cells) and quarter-weighting its four vertices (each vertex belongs to four cells) gives the local lattice forms
  $$\frac{1}{4}\sum_{\nu=0}^3 |\tilde{u}_{\nu+1} - e^{i B/4} \tilde{u}_\nu|^2 = \tilde{u}^* M_{\mathrm{lat}}(B) \tilde{u}, \qquad \frac{1}{4}\sum_{\nu=0}^3 |\tilde{u}_\nu|^2 = \tilde{u}^* M_I \tilde{u} \quad (M_I = \tfrac{1}{4} I_4).$$

#### Step 2: Exact $4 \times 4$ Circulant Matrix Inequalities on $B \in [0, 3/5]$
By $C_4$-rotational symmetry of the reference square $[-\frac12, \frac12]^2$, all four $4 \times 4$ Hermitian matrices $M_{\mathrm{mass}}(B), M_{\mathrm{kin}}(B), M_{\mathrm{lat}}(B), M_I$ are **Hermitian circulants**, hence simultaneously diagonalized by the 4-point DFT $v_q = \frac{1}{2}(1, i^q, i^{2q}, i^{3q})^T$ ($q \in \{0, 1, 2, 3\}$). Every entry of row 0 separates into products of elementary 1D integrals $\int_{-1/2}^{1/2} P(x) e^{\pm i (B/2) x}\,dx$ with explicit polynomials $P(x)$:
- $(M_{\mathrm{mass}})_{0,0} = \frac{1}{9}$, $(M_{\mathrm{mass}})_{0,1} = \frac{1}{6}\int_{-1/2}^{1/2}(\frac12 - x)^2 e^{i\frac{B}{2}x}\,dx$, $(M_{\mathrm{mass}})_{0,2} = \left(\int_{-1/2}^{1/2}(\frac14 - x^2)\cos(\frac{B}{2} x)\,dx\right)^2$;
- $(M_{\mathrm{kin}})_{0,0} = \frac{1}{3} + \frac{B^2}{360}$, and $(M_{\mathrm{kin}})_{0,1}$, $(M_{\mathrm{kin}})_{0,2}$ are finite sums of products of the same 1D polynomial-exponential integrals;
- $(M_{\mathrm{lat}})_{0,0} = \frac{1}{2}$, $(M_{\mathrm{lat}})_{0,1} = -\frac{1}{4} e^{-i B/4}$, $(M_{\mathrm{lat}})_{0,2} = 0$.

Expanding each entire function in its Maclaurin series up to degree $6$ in $B$ with rigorous exact rational remainder bounds for $n \ge 7$ on $B \in [0, 3/5]$ (verified in exact `fractions.Fraction` arithmetic in Part 3 of `verify_all.py`) proves that for every $q \in \{0, 1, 2, 3\}$ and every $B \in [0, 3/5]$:
$$\lambda_q\big(M_{\mathrm{kin}}(B)\big) \le \left(1 + \frac{B}{3} + \frac{B^2}{10}\right)\lambda_q\big(M_{\mathrm{lat}}(B)\big), \qquad \lambda_q\big(M_{\mathrm{mass}}(B)\big) \ge \frac{1}{4} - \left(\frac{1}{3} + \frac{B}{12}\right)\lambda_q\big(M_{\mathrm{lat}}(B)\big).$$
Summing over all unit cells $C_{m,n}$ yields the global operator inequalities (setting $c_K(B) := 1 + \frac{B}{3} + \frac{B^2}{10}$ and $c_M(B) := \frac{1}{3} + \frac{B}{12}$):
$$\frac{1}{2}\int_{\mathbb{R}^2} |(-i\nabla - \mathbf{A}) F_u|^2 \le c_K(B)\, T_{\mathrm{lat}}(u), \qquad \|F_u\|_{L^2(\mathbb{R}^2)}^2 \ge \|u\|_{\ell^2}^2 - c_M(B)\, T_{\mathrm{lat}}(u). \tag{5.4}$$

#### Step 3: Exact 3-Line Jensen Bound for the Harmonic Trap
Since $w_\nu \ge 0$ and $\sum_{\nu=0}^3 w_\nu = 1$, convexity of $|\cdot|^2$ gives $|F_u(x, y)|^2 \le \sum_{\nu=0}^3 w_\nu(s, t) |u_\nu|^2$ pointwise on every cell. Summing the weight of each vertex $(x_m, y_n)$ over its four incident cells, the linear terms $\pm \frac{1}{3} x_m$ and $\pm \frac{1}{3} y_n$ cancel identically:
$$\int_0^1 (1 - \xi)\big[(x_m + \xi)^2 + (x_m - \xi)^2\big]\,d\xi = x_m^2 + \frac{1}{6}.$$
Adding the $x$ and $y$ parts yields the exact bound
$$\int_{\mathbb{R}^2} (x^2 + y^2) |F_u(x, y)|^2\,dx\,dy \le V_{\mathrm{lat}}(u) + \frac{1}{3}\|u\|_{\ell^2}^2. \tag{5.5}$$

#### Step 4: Continuum Fock–Darwin Min-Max Lower Bound on $E_2 + 2$
The continuum Fock–Darwin operator $H_{\mathrm{FD}} := \frac{1}{2}(-i\nabla - \mathbf{A})^2 + h^2(x^2 + y^2) = \frac{1}{2}(-\Delta + \omega^2 r^2) + \frac{B}{2} L_z$ on $L^2(\mathbb{R}^2)$ has exact discrete spectrum $\lambda_{n_+, n_-}(H_{\mathrm{FD}}) = \omega + (\omega + \frac{B}{2}) n_+ + (\omega - \frac{B}{2}) n_-$ ($n_+, n_- \in \mathbb{Z}_{\ge 0}$), so $\lambda_1(H_{\mathrm{FD}}) = \omega$ and $\lambda_2(H_{\mathrm{FD}}) = \omega + \Omega_-$. Let $\tilde{E}_j := E_j(k; B, h) + 2$, and let $W = \operatorname{span}\{u_1, u_2\}$ be the 2D subspace spanned by the two lowest eigenstates of $\widetilde{H}_B(k)$. Since $\mathcal{I}_B$ is injective, $\mathcal{I}_B(W)$ is 2-dimensional; by the min-max principle there exists a unit vector $u \in W$ ($\|u\| = 1$, $\langle u, \widetilde{H}_B(k) u\rangle \le \tilde{E}_2$) with $\langle F_u, H_{\mathrm{FD}} F_u\rangle \ge (\omega + \Omega_-)\|F_u\|_{L^2}^2$. Substituting (5.4)–(5.5) and using $c_K(B) \ge 1$ and $T_{\mathrm{lat}}(u) \le \tilde{E}_2$ gives
$$(\omega + \Omega_-)\big(1 - c_M(B)\tilde{E}_2\big) \le c_K(B)\tilde{E}_2 + \frac{h^2}{3} \implies \tilde{E}_2 \ge \frac{\omega + \Omega_- - h^2/3}{c_K(B) + c_M(B)(\omega + \Omega_-)}. \tag{5.6}$$

#### Step 5: Exact Discrete Gaussian Poisson-Summation Upper Bound $\tilde{E}_1 < \omega$
Evaluate the Rayleigh quotient of $\widetilde{H}_B(k)$ on the separable real discrete Gaussian $u_{m,n} := e^{-\frac{\omega}{2}(x_m^2 + y_n^2)}$:
$$\tilde{E}_1 \le R(k) = h^2\left(\frac{S_2(k_1)}{S_0(k_1)} + \frac{S_2(k_2)}{S_0(k_2)}\right) + 2 - e^{-\omega/4}\frac{S_0(k_1 - \frac12) C_0(k_2) + C_0(k_1) S_0(k_2 - \frac12)}{S_0(k_1) S_0(k_2)},$$
where $S_0(\alpha) = \sum_m e^{-\omega(m-\alpha)^2}$, $S_2(\alpha) = \sum_m (m-\alpha)^2 e^{-\omega(m-\alpha)^2}$, and $C_0(\alpha) = \sum_n \cos(\frac{B}{2}(n-\alpha)) e^{-\omega(n-\alpha)^2}$. By 1D Poisson summation, setting $u := \frac{\omega}{4} + \frac{B^2}{16\omega}$ (which satisfies $\frac{\omega}{4} \le u \le \frac{\omega}{2}$ and $\frac{h^2}{\omega} + 2 u = \omega$ identically!), the zeroth Poisson mode is
$$R_0(\omega, B) = \frac{h^2}{\omega} + 2(1 - e^{-u}) \le \omega - u^2 + \frac{u^3}{3} \le \omega - \frac{1}{18}\omega^2$$
for all $0 < h \le 1/5$, $0 \le B \le 3/5$ (where $\omega \le \sqrt{17/100} < \frac{21}{50}$ and $1 - u/3 \ge 0.93$). Since $\pi^2 r^2 - \frac{\pi B}{2} r > 8 r^2$ for all $r \ge 1$ and $B \le 3/5$, every nonzero Poisson mode decays at least as $e^{-8/\omega}$, and a direct ratio estimate bounds the total Poisson excess by $64 e^{-8/\omega}$. Using only $e^x > x^5 / 120$ for $x = 8/\omega > 0$:
$$64 e^{-8/\omega} < \frac{64 \cdot 120}{8^5}\omega^5 = \frac{15}{64}\omega^5 \le \frac{15}{64}\left(\frac{21}{50}\right)^3 \omega^2 < 0.0174\,\omega^2 < \frac{1}{18}\omega^2.$$
Therefore $\tilde{E}_1 < \omega$ strictly for all $0 < h \le 1/5$, $0 \le B \le 3/5$, and $k \in [0, 1)^2$!

#### Step 6: Conclusion and Explicit Monomial Wedges
Subtracting $\tilde{E}_1 < \omega$ from (5.6) and noting $c_K(B) + c_M(B)(\omega + \Omega_-) \le 1.558 < \frac{8}{5}$ yields (5.1). Writing $u = h^{2/3}$, $s = B / h^{2/3}$, and $W = \sqrt{s^2/4 + 2 u}$, the normalized numerator $\mathcal{N}(h, B)/h^{4/3} = \frac{2}{W + s/2} - (\frac{s}{3} + \frac{s^2 u}{10}) W - (\frac{1}{3} + \frac{s u}{12}) W(2W - \frac{s}{2}) - \frac{u}{3}$ is strictly decreasing in $u$ at every fixed $s \ge 0$. Evaluating exact rational outer bounds on 4 (resp. 2, 8) subintervals of $s$ at the upper endpoint $u_0 > h_{\max}^{2/3}$ (verified in `fractions.Fraction` by Part 3 of `verify_all.py`) proves the explicit lower bounds $\frac{1}{40} h^{4/3}$ on $B \le \frac{6}{5} h^{2/3}$ ($h \le 1/5$), $\frac{5}{32} h^{4/3}$ on $B \le h^{2/3}$ ($h \le 1/5$), and $\frac{1}{32} h^{4/3}$ on $B \le \frac{9}{5} h^{2/3}$ ($h \le 1/100$). $\square$

---

## 6. Verified References

1. Tyler Guo, *Semiclassical Band Splitting in the Infinite Chern Band Model*, `arXiv:2610.21462v2` (submitted 15 Oct 2026; revised 28 Oct 2026), Eq. (1.4), Eq. (3.2), Conjecture 1 (p. 33), Appendix A.2–A.3.
2. Tyler Guo and Maciej Zworski, *A mathematical study of periodic band inversion*, `arXiv:2605.08481v2` (submitted 8 May 2026; revised 14 Jul 2026), Theorems 1–5 and open Dirac-cone question (pp. 5–6), §4, §6.
3. Physics Commons Problem Proposal `PC-90607`, [https://github.com/OpenRSI-Foundation/physics-commons/issues/4485](https://github.com/OpenRSI-Foundation/physics-commons/issues/4485).
4. Physics Commons Earlier Partial Solution `#5234`, [https://github.com/OpenRSI-Foundation/physics-commons/issues/5234](https://github.com/OpenRSI-Foundation/physics-commons/issues/5234).
