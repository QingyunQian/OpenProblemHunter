# Complete Proof of the Critical Collision-Count Asymptotic for Three Inelastic Hard Disks (PC-91149)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem:** Physics Commons **PC-91149** (GitHub proposal issue `#10190`)  
**Verdict:** **Affirmative (Full Proof)** — $\displaystyle\lim_{N\to\infty} \frac{N^{3/2} P_N}{\log N} = C_* = \frac{p(1 - p^2)^4 \sqrt{\pi/a}\,\zeta(3/2)}{64 q (p - p^2)^3} = 0.02275732256\ldots$

---

## Executive Summary and Main Theorem

Three identical smooth hard disks of diameter $1$ and unit mass move freely in $\mathbb{R}^2$ between instantaneous binary collisions governed by the normal restitution coefficient at the Zhou–Kadanoff stability threshold:
$$v_i' = v_i - \alpha G e, \qquad v_j' = v_j + \alpha G e, \qquad e = x_j - x_i, \qquad G = (v_i - v_j)\cdot e > 0,$$
where
$$p = \frac{3 - \sqrt{5}}{2}, \qquad r = p^3 = 9 - 4\sqrt{5}, \qquad \alpha = \frac{1 + r}{2} = p + p^2 = 5 - 2\sqrt{5}.$$
Writing $e_\varphi = (\cos\varphi, \sin\varphi)$ and $J$ for counterclockwise rotation by $\pi/2$, draw independently
$$b, d \sim \mathrm{Unif}(0, 1), \qquad \theta \sim \mathrm{Unif}(-\pi, \pi], \qquad u, v \sim \mathrm{Unif}(-1, 1),$$
with joint density $\frac{1}{8\pi}$ on $\Omega_0 := (0,1)^2 \times (-\pi,\pi] \times (-1,1)^2$, and initialize just after a `01` impact of incoming normal speed $1$:
$$x_0 = v_0 = 0, \qquad x_1 = e_0, \qquad v_1 = r e_0 + u J e_0, \qquad x_2 = (1 + d) e_{\pi + \theta}, \qquad v_2 = -b e_{\pi + \theta} + v J e_{\pi + \theta}.$$
Let $S_N \subset \Omega_0$ be the event that $|x_2(0) - x_1(0)| > 1$ and the next $N$ physical impacts exist, are isolated and nongrazing, and occur with pair labels `02, 01, 02, 01, ...` in alternating order, and let $P_N = \Pr(S_N)$. Put
$$A(b) = \frac{b - p^2}{p - p^2}, \qquad a = \frac{3(1 + p)}{2(1 - p)}, \qquad q = \frac{(1 + p)(1 + 4p + p^2)}{4 p^3 (1 - p)},$$
$$C_* := \frac{p (1 - p^2)^4 \sqrt{\pi / a}\,\zeta(3/2)}{64 q (p - p^2)^3} = 0.02275732256355348860997\ldots.$$

**Theorem 1 (Main Result).** *As $N \to \infty$,*
$$\lim_{N\to\infty} \frac{N^{3/2} P_N}{\log N} = C_*.$$

### Reduction to the Global Outer-Tail Bound

In the companion paper by X. Zhang and Z. Cui (*Long collision runs at the stability threshold*, pinned repository `DelicateNorman/critical-rebounds` at commit `6394cc611220fdab4da220e4478ce25515b21703`, Sections 3–18), the authors introduce scaled launch coordinates $(b, s, t, U, V)$ via
$$d = N^{-s}, \qquad \theta = \frac{t}{\sqrt{N}}, \qquad (u, v) = \frac{(U, V)}{\sqrt{N d}},$$
and prove that on every compact interior box
$$Q_K := \left\{ 0 < b < 1,\quad \frac{1}{K} \le s \le 1 - \frac{1}{K},\quad \max(|t|, |U|, |V|) \le K \right\} \qquad (K > 3),$$
the scaled survival probability converges:
$$\lim_{N\to\infty} \frac{N^{3/2}}{\log N} \Pr(S_N \cap Q_K) = C_*(K), \qquad \text{with} \qquad \lim_{K\to\infty} C_*(K) = C_*.$$
In particular, $\liminf_{N\to\infty} \frac{N^{3/2} P_N}{\log N} \ge C_*$, and Theorem 1 is equivalent (Section 18 of Zhang–Cui) to establishing the global outer-tail bound:
$$\lim_{K\to\infty} \limsup_{N\to\infty} \frac{N^{3/2}}{\log N} \Pr(S_N \setminus Q_K) = 0. \tag{0.1}$$

### Overview of Our Proof Strategy

The obstacles identified in Section 18 of Zhang–Cui are: (i) potential large-angle cancellations and impulse cancellations before entering the small-speed regime; (ii) translating late-time chord bounds on transverse velocities into measure bounds on initial launch parameters $(u_0, v_0)$; and (iii) controlling gaps $d_0$ near $1$ and in $(N^{-3/2}, N^{-1})$. We overcome all three obstacles unconditionally through five modular steps:

1. **Unconditional exponential gap decay (Lemma 1):** A 5-line convex-combination identity across two consecutive alternating flights proves $d_{n+1} < \alpha d_n$ for every $0 \le n \le N - 2$ on every valid trajectory, with zero small-angle, small-gap, or velocity assumptions.
2. **Global chord-driven smallness of $L_n u_n^2, L_n v_n^2$ (Lemma 2):** Combining the chord bound with the universal lower bound $L_n / L_k \ge c_0 := p^2/(1+p)^3$ shows that for any fixed $\eta_0 > 0$, every trajectory surviving $N$ steps satisfies $L_n u_n^2 \le \max(\eta_0, 700 d_n)$ and $L_n v_n^2 \le 20 \max(\eta_0, 700 d_0)$ up to $n \le N - C_0(\eta_0) - 1$, regardless of the initial $(u_0, v_0) \in \mathbb{R}^2$.
3. **No small-gap angle cancellation and Gaussian angular cutoff (Lemma 3):** For $d_0 \le \delta_0 = 10^{-11}$, backward telescoping of transverse velocities from $m_2 = \lfloor N/4 \rfloor$ uses the exact cancellation $g_j \tau_k \le \alpha^{j - k - 1} d_k$ ($j \ge k+1$) to bound total angular drift by $\frac{1}{4}|\theta_0| + O(\sqrt{d_0/N})$, ruling out angle cancellation and forcing $L_{m_2} \ge c_0' d_0 e^{c_5 N \theta_0^2}$, hence $u_{m_2}^2 + v_{m_2}^2 \le \frac{C_3}{N d_0} e^{-c_5 N \theta_0^2} + C_4 p^{N/2}$.
4. **Finite-difference 6-variable Lyapunov contraction (Lemma 4):** Comparing *any two* surviving trajectories with identical $(b_0, d_0, \theta_0)$ ($d_0 \le \delta_0$) directly in undivided variables using the multiplicative relative metric $d(x, y) = |x - y|/\max(x, y)$ and a weighted $\ell_1$ Lyapunov functional $\mathcal{E}_n$ with explicit contraction rate $\rho < 0.75$ proves $\max(|u_0 - \tilde{u}_0|, |v_0 - \tilde{v}_0|) \le \frac{3}{2}\max(|u_{m_2} - \tilde{u}_{m_2}|, |v_{m_2} - \tilde{v}_{m_2}|)$. This immediately yields a uniform 2D slice area bound without needing convexity or Sard's theorem.
5. **Exact 5D rescaled Jacobian and large-gap reduction (Lemma 5):** The rescaled one-step collision map $T(b, d, \theta, \tilde{u}, \tilde{v}) = (b', d', \theta', \tilde{u}', \tilde{v}')$ is globally injective on valid flights with exact Jacobian $|\det DT| = \frac{r^2(1 + d)}{P^5(1 + d')}$. Iterating $k_0 = 40$ steps (an even constant satisfying $\alpha^{40} < \delta_0$) maps the entire large-gap region $S_N \cap \{d_0 > \delta_0\}$ diffeomorphically into the small-gap region $S_{N-40}^{\text{all}} \cap \{c_1 \le d < \delta_0\}$ with constant Jacobian factor $\le 2 / r^{80}$, reducing its probability to $O(N^{-3/2}) = o(\frac{\log N}{N^{3/2}})$. Exhausting the remaining complement pieces of $Q_K$ completes the proof of (0.1).

---

## 1. Exact Polar and Undivided Equations of Motion

We work with the exact flight equations of Sections 5–6 of Zhang–Cui, together with a generalized launch domain that drops the box restriction $|u_0|, |v_0| < 1$.

**Definition 1.1.** Let $S_N^{\text{all}} \subset (0, 1) \times (0, 1) \times (-\pi, \pi] \times \mathbb{R}^2$ denote the set of all initial parameters $(b_0, d_0, \theta_0, u_0, v_0)$ for which the initial separation satisfies $|x_2(0) - x_1(0)| > 1$ and the next $N$ physical impacts exist, are isolated and nongrazing, and have pair labels `02, 01, 02, 01, ...` in that order. Clearly $S_N = S_N^{\text{all}} \cap \{|u_0| < 1, |v_0| < 1\}$. Since every point of $S_N^{\text{all}}$ has strictly positive pair separations away from isolated nongrazing binary contacts, $S_N^{\text{all}}$ and $S_N$ are open (hence Borel measurable) sets.

Along any trajectory in $S_N^{\text{all}}$, index impacts by $n = 0, 1, \dots, N$, where $n = 0$ is the initial post-`01` state ($t_0 = 0$, $g_0 = 1$) and impact $n$ occurs at time $t_n = \sum_{j=0}^{n-1} \tau_j$ with incoming normal speed $g_n > 0$. At each post-impact state $n \in \{0, \dots, N - 1\}$, rotate the frame so the last colliding arm lies along $e_0$ and subtract the velocity of disk $0$. The state is described by $(g_n, b_n, d_n, \theta_n, u_n, v_n)$, where $d_n > 0$ is the gap of the incoming arm, $\theta_n \in (-\pi, \pi]$ is its angular offset from $-e_0$, $r g_n$ and $u_n$ are the radial and transverse velocities of the outgoing arm, and $-b_n g_n$ and $v_n$ are the radial and transverse velocities of the incoming arm. Set
$$h_n = \frac{d_n}{g_n^2}, \qquad P_n = \frac{g_{n+1}}{g_n}, \qquad L_n = \frac{\tau_n}{g_n}, \qquad B_n = b_n g_n, \qquad z_n = r^2 g_n^2 + u_n^2.$$
For every valid flight $n \in \{0, \dots, N - 1\}$:
$$P_n = \sqrt{b_n^2 - h_n (2 + d_n) v_n^2} > 0, \qquad L_n = \frac{h_n (2 + d_n)}{b_n (1 + d_n) + P_n}, \qquad \tau_n = g_n L_n, \tag{1.1}$$
$$\gamma_n = \arctan\frac{u_n \tau_n}{1 + r g_n \tau_n} \in \left(-\frac{\pi}{2}, \frac{\pi}{2}\right), \qquad \beta_n = \arcsin(v_n \tau_n) \in \left(-\frac{\pi}{2}, \frac{\pi}{2}\right), \tag{1.2}$$
$$\theta_{n+1} \equiv \gamma_n - \theta_n - \beta_n \pmod{2\pi}, \tag{1.3}$$
$$m_n = \sqrt{(1 + r g_n \tau_n)^2 + u_n^2 \tau_n^2} = \sqrt{1 + g_n^2 L_n (2 r + z_n L_n)}, \qquad d_{n+1} = m_n - 1, \tag{1.4}$$
$$g_{n+1} = g_n P_n, \qquad b_{n+1} = \alpha \cos\theta_{n+1} - \frac{r + z_n L_n}{m_n P_n}, \tag{1.5}$$
$$u_{n+1} = (1 + d_n) v_n, \qquad v_{n+1} = \frac{u_n}{m_n} + \alpha g_{n+1} \sin\theta_{n+1}. \tag{1.6}$$
In the undivided variables $(g_n, B_n, d_n, \tau_n, \theta_n, u_n, v_n)$, equations (1.1) and (1.5) read:
$$g_{n+1} = \sqrt{B_n^2 - d_n (2 + d_n) v_n^2}, \qquad \tau_n = \frac{d_n (2 + d_n)}{B_n (1 + d_n) + g_{n+1}}, \tag{1.7}$$
$$B_{n+1} = \alpha g_{n+1} \cos\theta_{n+1} - \frac{r g_n + (r^2 g_n^2 + u_n^2)\tau_n}{m_n}. \tag{1.8}$$

Let us verify unconditionally that the branches in (1.2) hold without any small-angle hypothesis. On flight $n$, the outgoing arm moves along $(1 + r g_n t) e + (u_n t) J e$ with $1 + r g_n \tau_n > 1 > 0$, so its rotation angle $\gamma_n$ lies strictly in $(-\pi/2, \pi/2)$ and satisfies $\tan\gamma_n = u_n \tau_n / (1 + r g_n \tau_n)$. For the incoming arm, its radial coordinate along $e_{\pi + \theta_n}$ at contact time $\tau_n$ is
$$(1 + d_n) - b_n g_n \tau_n = (1 + d_n) - \frac{b_n d_n (2 + d_n)}{b_n (1 + d_n) + P_n} = \frac{b_n + (1 + d_n) P_n}{b_n (1 + d_n) + P_n} > 0, \tag{1.9}$$
so its contact point lies strictly in the positive half-plane of its launch direction, proving $\beta_n = \arcsin(v_n \tau_n) \in (-\pi/2, \pi/2)$ unconditionally.

---

## 2. Global Comparison Bounds and Unconditional Exponential Gap Decay

Define $F(P) := \alpha - r / P$ for $P > 0$, with fixed points $p^2 < p$ (since $p + p^2 = \alpha$ and $p \cdot p^2 = p^3 = r$), and $h(P) := P^2 F(P) = \alpha P^2 - r P$. Put
$$P_{\min} := \frac{r}{\alpha} = \frac{p^2}{1 + p} \approx 0.1055728, \qquad c_0 := \frac{1}{p A(1)^3} = \frac{p^2}{(1 + p)^3} \approx 0.0552786.$$

**Lemma 1 (Global Monotonicity and Exponential Gap Decay).** *Let $N \ge 2$ and $(b_0, d_0, \theta_0, u_0, v_0) \in S_N^{\text{all}}$. Then:*
1. *(Speed ratios and normal speeds)* $P_0 \le b_0 < 1$, and for all $0 \le n \le N - 2$,
   $$P_{n+1} \le b_{n+1} \le F(P_n) - \alpha (1 - \cos\theta_{n+1}) \le F(P_n). \tag{2.1}$$
   Consequently:
   - $P_n \le F^n(b_0) \le F^n(1) \le p + (1 - p) p^n$ for all $0 \le n \le N - 1$, and $P_n \le \alpha$ for all $1 \le n \le N - 1$;
   - $P_{\min} < P_n \le b_n$ for all $0 \le n \le N - 2$;
   - $g_n \le g_n^{\text{coll}}(b_0) := A(b_0) p^n + (1 - A(b_0)) p^{2n} \le A(1) p^n$ for all $0 \le n \le N$, where $A(1) = (1 + p)/p$;
   - $g_j \le \alpha^{j - k - 1} g_{k+1}$ for all $0 \le k < j \le N$.
2. *(Flight-ratio lower bounds)* For all $0 \le n \le N - 2$,
   $$\frac{L_{n+1}}{L_n} \ge \frac{r}{P_n^2 F(P_n)} = \frac{r}{h(P_n)}, \tag{2.2}$$
   and for all $0 \le k \le n \le N - 1$,
   $$L_n \ge c_0 d_0, \qquad \frac{L_n}{L_k} \ge c_0, \qquad \frac{L_{n+1}}{L_n} \ge \frac{1}{1 + C_p p^n} \quad (n \le N - 2), \tag{2.3}$$
   where $C_p := \frac{(1 - p)(2 p^2 + p^3 + \alpha(1 - p))}{r} < 9$.
3. *(Exact flight-length and geometric angle bounds)* For every $0 \le n \le N - 1$,
   $$g_n \tau_n \le \frac{d_n}{P_n}, \qquad g_{n+1} \tau_n \le d_n, \tag{2.4}$$
   $$|\sin\beta_n| = |v_n \tau_n| < \frac{\sqrt{d_n (2 + d_n)}}{1 + d_n} \le \sqrt{2 d_n}, \qquad |\sin\gamma_n| < \frac{\sqrt{d_{n+1}(2 + d_{n+1})}}{1 + d_{n+1}} \le \sqrt{2 d_{n+1}}, \tag{2.5}$$
   $$|u_n \tau_n| \le \sqrt{d_{n+1}(2 + d_{n+1})}. \tag{2.6}$$
4. *(Unconditional exponential gap decay)* For every $0 \le n \le N - 2$,
   $$d_{n+1} < \alpha d_n, \qquad \text{and hence} \qquad d_n < \alpha^n d_0 \quad \text{for all } 0 \le n \le N - 1. \tag{2.7}$$

*Proof.*  
**(1)** From (1.1), $P_n \le b_n$. By direct algebra (verified symbolically in `verify_all.py`),
$$(r + z_n L_n)^2 - r^2 m_n^2 = u_n^2 L_n (2 r + z_n L_n) \ge 0,$$
so $(r + z_n L_n)/m_n \ge r$. Substituting this into (1.5) gives $b_{n+1} \le \alpha\cos\theta_{n+1} - r/P_n = F(P_n) - \alpha(1 - \cos\theta_{n+1}) \le F(P_n)$, establishing (2.1). Since $F$ is strictly increasing on $(0, \infty)$, induction yields $P_n \le F^n(b_0) \le F^n(1)$. For $P \ge p$, $F(P) - p = \frac{r}{p P}(P - p) \le \frac{r}{p^2}(P - p) = p(P - p)$, so $F^n(1) \le p + (1 - p) p^n$. For $n \ge 1$, $P_n \le F(P_{n-1}) < \alpha$. For $0 \le n \le N - 2$, flight $n + 1$ succeeds, so $0 < b_{n+1} \le \alpha - r/P_n$, which gives $P_n > r/\alpha = P_{\min}$. Multiplying $P_j \le F^j(b_0)$ gives $g_n = \prod_{j=0}^{n-1} P_j \le g_n^{\text{coll}}(b_0) = A(b_0)p^n + (1 - A(b_0))p^{2n} \le A(1) p^n$ (since $g_n^{\text{coll}}(b_0)$ is increasing in $b_0$ and $1 - A(1) < 0$). Finally, for $j > k \ge 0$, $g_j = g_{k+1}\prod_{i=k+1}^{j-1} P_i \le \alpha^{j - k - 1} g_{k+1}$.

**(2)** From (1.4), $m_n \ge 1 + r g_n \tau_n$, so $d_{n+1} \ge r g_n \tau_n$. Since $P_{n+1} \le b_{n+1}$, we have $b_{n+1}(1 + d_{n+1}) + P_{n+1} \le b_{n+1}(2 + d_{n+1})$, whence (1.1) yields
$$L_{n+1} = \frac{d_{n+1}(2 + d_{n+1})}{g_{n+1}^2(b_{n+1}(1 + d_{n+1}) + P_{n+1})} \ge \frac{d_{n+1}}{g_{n+1}^2 b_{n+1}} \ge \frac{r g_n \tau_n}{P_n^2 g_n^2 F(P_n)} = \frac{r}{h(P_n)} L_n,$$
proving (2.2). On $(P_{\min}, \infty)$, $h'(P) = 2\alpha P - r > \alpha P > 0$, so $h$ is strictly increasing and $h(P_j) \le h(F^j(1))$. In the collinear sequence starting at $b = 1, d = 1$, $L_n^{\text{coll}}(1, 1) = \frac{p^{3n}}{g_n^{\text{coll}}(1)^2 g_{n+1}^{\text{coll}}(1)}$ satisfies $L_{j+1}^{\text{coll}}(1,1)/L_j^{\text{coll}}(1,1) = r/h(F^j(1)) < 1$ (because $F^j(1) > p \implies h(F^j(1)) > h(p) = r$) and decreases from $L_0^{\text{coll}}(1, 1) = 1$ to $\frac{1}{p A(1)^3} = c_0$. Therefore, for any $0 \le k \le n \le N - 1$,
$$\frac{L_n}{L_k} \ge \prod_{j=k}^{n-1} \frac{r}{h(F^j(1))} = \frac{L_n^{\text{coll}}(1, 1)}{L_k^{\text{coll}}(1, 1)} \ge \frac{c_0}{1} = c_0.$$
Since $L_0 = \frac{d_0(2 + d_0)}{b_0(1 + d_0) + P_0} \ge \frac{d_0}{b_0} > d_0$, this gives $L_n \ge c_0 L_0 > c_0 d_0$. Moreover, with $x_n := F^n(1) - p \le (1 - p) p^n$, we have $h(p + x_n) = r + (2\alpha p - r) x_n + \alpha x_n^2 \le r (1 + C_p p^n)$, yielding the third inequality of (2.3).

**(3)** Since $b_n \ge P_n$, we have $b_n(1 + d_n) + P_n \ge P_n(2 + d_n)$, so (1.7) gives
$$g_n \tau_n = \frac{d_n(2 + d_n)}{b_n(1 + d_n) + P_n} \le \frac{d_n}{P_n}, \qquad g_{n+1} \tau_n = P_n (g_n \tau_n) \le d_n,$$
which is (2.4). Using $h_n(2 + d_n) v_n^2 < b_n^2$ from (1.1),
$$(v_n \tau_n)^2 = g_n^2 L_n^2 v_n^2 = \frac{d_n(2 + d_n) \cdot h_n(2 + d_n) v_n^2}{(b_n(1 + d_n) + P_n)^2} < \frac{d_n(2 + d_n) b_n^2}{b_n^2 (1 + d_n)^2} = \frac{d_n(2 + d_n)}{(1 + d_n)^2} \le 2 d_n,$$
giving the first bound of (2.5). From (1.4), $(1 + d_{n+1})^2 = (1 + r g_n \tau_n)^2 + (u_n \tau_n)^2 \ge 1 + (u_n \tau_n)^2$, giving (2.6) and $|\sin\gamma_n| = \frac{|u_n \tau_n|}{1 + d_{n+1}} < \frac{\sqrt{d_{n+1}(2 + d_{n+1})}}{1 + d_{n+1}} \le \sqrt{2 d_{n+1}}$.

**(4)** Fix $0 \le n \le N - 2$. Let $q(t) := x_{i_n}(t) - x_0(t)$ be the relative position of the disk $i_n \in \{1, 2\}$ that collides with disk $0$ at impact $n$ (time $t_n$) and collides with disk $0$ again at impact $n + 2$ (time $t_{n+2} = t_n + \tau_n + \tau_{n+1}$). On $(t_n, t_{n+1})$, $q(t)$ moves with constant velocity $v_{\text{out}}$; at impact $n + 1$ (time $t_{n+1}$), disk $0$ collides with the other outer disk and receives impulse $-\alpha g_{n+1} e_{n+1}$, so $q$'s velocity jumps by $D := +\alpha g_{n+1} e_{n+1}$ with $|D| = \alpha g_{n+1}$; on $(t_{n+1}, t_{n+2})$, $q(t)$ moves with constant velocity $v_{\text{out}} + D$. Thus
$$q(t_{n+1}) - q(t_n) = \tau_n v_{\text{out}}, \qquad q(t_{n+2}) - q(t_{n+1}) = \tau_{n+1}(v_{\text{out}} + D).$$
Eliminating $v_{\text{out}}$ by taking $\tau_{n+1}$ times the first equation minus $\tau_n$ times the second gives
$$q(t_{n+1}) = \frac{\tau_{n+1}}{\tau_n + \tau_{n+1}} q(t_n) + \frac{\tau_n}{\tau_n + \tau_{n+1}} q(t_{n+2}) - \frac{\tau_n \tau_{n+1}}{\tau_n + \tau_{n+1}} D.$$
Since $|q(t_n)| = |q(t_{n+2})| = 1$, $|q(t_{n+1})| = 1 + d_{n+1}$, and $\tau_n, \tau_{n+1} > 0$, the triangle inequality yields
$$1 + d_{n+1} \le \frac{\tau_{n+1}}{\tau_n + \tau_{n+1}} + \frac{\tau_n}{\tau_n + \tau_{n+1}} + \frac{\tau_n \tau_{n+1}}{\tau_n + \tau_{n+1}} \alpha g_{n+1} < 1 + \alpha g_{n+1} \tau_n.$$
Subtracting $1$ and applying (2.4) ($g_{n+1} \tau_n \le d_n$) gives $d_{n+1} < \alpha d_n$, and induction yields (2.7). $\square$

---

## 3. Global Chord Bound and Uniform Smallness of $L_n u_n^2, L_n v_n^2$

**Lemma 2 (Chord Bound and Uniform Transverse Energy Control).** *Let $(b_0, d_0, \theta_0, u_0, v_0) \in S_N^{\text{all}}$.*
1. *For every $0 \le n \le N - 2$ with $|u_n| \ge 2 \alpha g_n$,*
   $$L_n u_n^2 \le 8 \alpha. \tag{3.1}$$
   *If moreover $|u_n| \ge 8 \alpha g_n$, then*
   $$\frac{L_{n+1}}{L_n} \ge \frac{r}{h(P_n)} \left(1 + \frac{L_n u_n^2}{54 r}\right). \tag{3.2}$$
2. *For any $\eta_0 \in (0, 1)$, let*
   $$C_0(\eta_0) := 4 + 2 \left\lceil \frac{\log(32 \alpha / (c_0 \eta_0))}{\log(1 + c_0 \eta_0 / (216 r))} \right\rceil.$$
   *Then for every $N > C_0(\eta_0) + 5$ and every $0 \le n \le N - C_0(\eta_0)$,*
   $$L_n u_n^2 \le \max(\eta_0,\; 700 d_n), \tag{3.3}$$
   *and for every $0 \le n \le N - C_0(\eta_0) - 1$,*
   $$L_n v_n^2 \le 20 \max(\eta_0,\; 700 d_0). \tag{3.4}$$

*Proof.*  
**(1)** Fix $0 \le n \le N - 2$. In the notation of Lemma 1(4), let $e = q(t_n)$ (so $|e| = 1$) and $Z_* := q(t_{n+2}) - q(t_n) = (\tau_n + \tau_{n+1})(r g_n e + u_n J e) + \tau_{n+1} D$, where $|D| = \alpha g_{n+1} \le \alpha g_n$. Since $|e + Z_*| = 1$,
$$|Z_*|^2 = -2 e \cdot Z_* = -2 r g_n (\tau_n + \tau_{n+1}) - 2 \tau_{n+1} (e \cdot D) \le 2 \alpha g_n (\tau_n + \tau_{n+1}).$$
On the other hand, projecting onto $J e$ gives $|Z_*| \ge |Z_* \cdot J e| \ge (\tau_n + \tau_{n+1})(|u_n| - \alpha g_n)$. When $|u_n| \ge 2\alpha g_n$, this gives $|Z_*| \ge \frac{1}{2}|u_n|(\tau_n + \tau_{n+1})$, hence
$$\frac{1}{4} u_n^2 (\tau_n + \tau_{n+1})^2 \le 2 \alpha g_n (\tau_n + \tau_{n+1}) \implies \tau_n + \tau_{n+1} \le \frac{8 \alpha g_n}{u_n^2} \implies L_n u_n^2 = \frac{\tau_n u_n^2}{g_n} \le 8 \alpha.$$
If $|u_n| \ge 8\alpha g_n$, then for all $t \in [0, \tau_n]$ the radial length $r(t) = |q(t_n + t)|$ satisfies
$$r(t) \le 1 + \tau_n (r g_n + |u_n|) \le 1 + \frac{8\alpha g_n}{u_n^2} \cdot 2 |u_n| = 1 + \frac{16 \alpha g_n}{|u_n|} \le 3.$$
Since $\ddot{r}(t) = u_n^2 / r(t)^3 \ge u_n^2 / 27$ on $[0, \tau_n]$ and $\dot{r}(0) = r g_n$, integrating twice yields $d_{n+1} = r(\tau_n) - 1 \ge r g_n \tau_n + \frac{1}{54} u_n^2 \tau_n^2 = r g_n \tau_n (1 + \frac{L_n u_n^2}{54 r})$. Repeating the proof of (2.2) with this sharpened lower bound on $d_{n+1}$ gives (3.2).

**(2)** Suppose for contradiction that for some $0 \le n \le N - C_0(\eta_0)$, both $|u_n| > 16 \alpha g_n$ and $L_n u_n^2 > \eta_0$. For any $k \ge n$ of the same parity as $n$, the same outer disk $i_n$ is outgoing at impacts $n$ and $k$, and the total change in its relative velocity vector $w_{i_n} = v_{i_n} - v_0$ between impacts $n$ and $k$ satisfies
$$|w_{i_n}^{(k)} - w_{i_n}^{(n)}| \le \sum_{j=n}^{k-1} 2 \alpha g_{j+1} \le 2 \alpha g_n \left(1 + \alpha + \alpha^2 + \cdots\right) = \frac{2\alpha}{1 - \alpha} g_n < 2.24 g_n,$$
since $g_{j+1} \le \alpha^{j - n} g_{n+1} \le \alpha^{j - n} g_n$. Since $|w_{i_n}^{(k)}| = \sqrt{r^2 g_k^2 + u_k^2}$ and $|w_{i_n}^{(n)}| \ge |u_n|$, we have
$$|u_k| \ge |w_{i_n}^{(k)}| - r g_k \ge |u_n| - (2.24 + r) g_n > |u_n| - 2.30 g_n > \frac{1}{2} |u_n| > 8 \alpha g_n \ge 8 \alpha g_k$$
(using $16\alpha \approx 8.446$). By Lemma 1(2), $L_k \ge c_0 L_n$ for all $k \ge n$, so on every step $k \in [n, N - 2]$ of the same parity as $n$,
$$L_k u_k^2 \ge \frac{c_0}{4} L_n u_n^2 > \frac{c_0 \eta_0}{4},$$
and (3.2) applies at step $k$. Multiplying (3.2) on steps of the same parity and (2.2) on steps of opposite parity from $n$ to $k_* \in \{N - 3, N - 2\}$ (chosen with $k_* \equiv n \pmod 2$), and noting that the product of $\frac{r}{h(P_j)}$ from $n$ to $k_* - 1$ is at least $c_0$ (as in Lemma 1(2)), we obtain
$$L_{k_*} \ge c_0 L_n \left(1 + \frac{c_0 \eta_0}{216 r}\right)^{(k_* - n)/2}.$$
Multiplying by $u_{k_*}^2 \ge \frac{1}{4} u_n^2$ and comparing with the upper bound $L_{k_*} u_{k_*}^2 \le 8\alpha$ from (3.1) yields
$$\frac{c_0 \eta_0}{4} \left(1 + \frac{c_0 \eta_0}{216 r}\right)^{(N - 3 - n)/2} \le 8\alpha,$$
forcing $N - n < C_0(\eta_0)$, a contradiction.

Hence for every $0 \le n \le N - C_0(\eta_0)$, either $L_n u_n^2 \le \eta_0$ or $|u_n| \le 16 \alpha g_n$. In the latter case, (2.4) gives
$$L_n u_n^2 \le 256 \alpha^2 g_n^2 L_n = 256 \alpha^2 (g_n \tau_n) \le \frac{256 \alpha^2}{P_{\min}} d_n = \frac{256 \alpha^3}{r} d_n < 700 d_n,$$
proving (3.3). Finally, for $0 \le n \le N - C_0(\eta_0) - 1$, equation (1.6) gives $v_n^2 \le u_{n+1}^2$, and (2.3) gives $L_n \le c_0^{-1} L_{n+1} < 20 L_{n+1}$ (since $c_0^{-1} \approx 18.09 < 20$), so $L_n v_n^2 \le 20 L_{n+1} u_{n+1}^2 \le 20 \max(\eta_0, 700 d_{n+1}) \le 20 \max(\eta_0, 700 d_0)$, proving (3.4). $\square$

---

## 4. Late-Time Velocity Control, Absence of Angle Cancellation, and Gaussian Angular Cutoff

Fix once and for all the explicit constants
$$\eta_0 := 10^{-8}, \qquad \delta_0 := 10^{-11}, \qquad C_0 := C_0(\eta_0), \qquad c_5 := \frac{\alpha}{40 \pi^2 p} \approx 0.0035015,$$
noting that $700 \delta_0 = 7 \times 10^{-9} < \eta_0$, so Lemma 2 gives $L_n u_n^2 \le \eta_0$ and $L_n v_n^2 \le 20 \eta_0$ whenever $d_0 \le \delta_0$ and $0 \le n \le N - C_0 - 1$. Set $m_2 := \lfloor N / 4 \rfloor$.

**Lemma 3 (Small-Gap Angle Stability and Gaussian Velocity Cutoff).** *There exist explicit absolute constants $N_1 \ge 4(C_0 + 100)$, $C_3 > 0$, $C_4 > 0$, and $C_A' > 0$ such that for all $N \ge N_1$ and every $(b_0, d_0, \theta_0, u_0, v_0) \in S_N^{\text{all}}$ with $d_0 \le \delta_0$:*
1. *(Late velocity bound in terms of $L_{m_2}$)*
   $$u_{m_2}^2 + v_{m_2}^2 \le \frac{60}{N L_{m_2}} + C_2 g_{m_2}^2, \tag{4.1}$$
   *with $C_2 := 100$.*
2. *(Absence of angle cancellation)* $|\theta_0| < 1$, $|\theta_j| < 1.3$ for all $0 \le j \le N - 1$ (so $\theta_{n+1} = \gamma_n - \theta_n - \beta_n$ holds in $\mathbb{R}$ without wraparound), and
   $$\left|(-1)^j \theta_j - \theta_0\right| \le \frac{1}{4}|\theta_0| + 2300 \sqrt{\frac{d_0}{N}} + C_A' m_2 \alpha^{m_2} d_0 \qquad (0 \le j \le N - 1). \tag{4.2}$$
   *In particular, if $|\theta_0| \ge 1/\sqrt{N}$, then $|\theta_j| \ge \frac{1}{2}|\theta_0|$ for all $0 \le j \le N - 1$.*
3. *(Gaussian cutoff)*
   $$u_{m_2}^2 + v_{m_2}^2 \le \frac{C_3}{N d_0} e^{-c_5 N \theta_0^2} + C_4 p^{N/2}. \tag{4.3}$$

*Proof.*  
**(Step 1: Proof of (4.1)).** Let $M := N - C_0 - 1$, and assume $N$ is large enough that $m_2 \ge 20$ and $M - m_2 \ge N / 2$. Define $D_n := 1 / L_n > 0$. By Lemma 1(2), $h(P_n)/r \le 1 + C_p p^n$. For each $n \in [m_2, M]$:
- If $|u_n| \ge 8\alpha g_n$, Lemma 2 gives $L_n u_n^2 \le \eta_0$ and (3.2). Setting $c_{\text{curv}} := \frac{1}{54 r + \eta_0} > 0.33$, we have $\frac{1}{1 + L_n u_n^2/(54 r)} \le 1 - c_{\text{curv}} L_n u_n^2$, so taking reciprocals of (3.2) yields
  $$D_{n+1} \le (1 + C_p p^n) D_n (1 - c_{\text{curv}} L_n u_n^2) \le (1 + C_p p^n) D_n - c_{\text{curv}} u_n^2.$$
- If $|u_n| < 8\alpha g_n$, then $u_n^2 < 64 \alpha^2 g_n^2 \le 64 \alpha^2 \alpha^{2(n - m_2)} g_{m_2}^2$, while (2.3) gives $D_{n+1} \le (1 + C_p p^n) D_n$, so
  $$D_{n+1} \le (1 + C_p p^n) D_n - c_{\text{curv}} u_n^2 + 64 \alpha^2 c_{\text{curv}} \alpha^{2(n - m_2)} g_{m_2}^2.$$
Thus the latter inequality holds for all $n \in [m_2, M]$. Set $\Pi_n := \prod_{j=m_2}^{n-1}(1 + C_p p^j)$; since $m_2 \ge 20$ and $C_p < 9$, we have $1 \le \Pi_n \le \Pi_\infty := \exp(\frac{C_p p^{20}}{1 - p}) < 1.01$. Dividing by $\Pi_{n+1}$ and telescoping from $n = m_2$ to $M$ (using $D_{M+1} > 0$) yields
$$\frac{c_{\text{curv}}}{\Pi_\infty} \sum_{n=m_2}^{M} u_n^2 \le D_{m_2} + \frac{64 \alpha^2 c_{\text{curv}}}{1 - \alpha^2} g_{m_2}^2.$$
Now relate $u_n$ to $(u_{m_2}, v_{m_2})$. For any $n \in [m_2, M]$ with $n \equiv m_2 \pmod 2$, the total change in the relative velocity of the outgoing arm from impact $m_2$ to impact $n$ is at most $\sum_{j=m_2}^{n-1} 2\alpha g_{j+1} \le \frac{2\alpha^2}{1 - \alpha} g_{m_2} < 1.18 g_{m_2}$ (since $m_2 \ge 1$ implies $P_j \le \alpha$ for all $j \ge m_2$). Hence $|u_n| \ge |u_{m_2}| - (1.18 + r) g_{m_2} \ge |u_{m_2}| - 1.3 g_{m_2}$, giving $u_n^2 \ge \frac{1}{2} u_{m_2}^2 - 2 g_{m_2}^2$. For $n \in [m_2, M]$ with $n \equiv m_2 + 1 \pmod 2$, the other arm becomes outgoing at step $m_2 + 1$ with $|u_{m_2+1}| = (1 + d_{m_2})|v_{m_2}| \ge |v_{m_2}|$, so by the same argument $u_n^2 \ge \frac{1}{2} v_{m_2}^2 - 2 g_{m_2}^2$. Since $[m_2, M]$ contains at least $K_{\text{step}} := \lfloor (M - m_2)/2 \rfloor \ge N / 4$ indices of each parity,
$$K_{\text{step}} \left(\frac{1}{2}(u_{m_2}^2 + v_{m_2}^2) - 4 g_{m_2}^2\right) \le \sum_{n=m_2}^{M} u_n^2 \le \frac{\Pi_\infty}{c_{\text{curv}}} \frac{1}{L_{m_2}} + \frac{64 \alpha^2 \Pi_\infty}{1 - \alpha^2} g_{m_2}^2.$$
Dividing by $K_{\text{step}}/2 \ge N/8$ gives $u_{m_2}^2 + v_{m_2}^2 \le \frac{8 \Pi_\infty}{c_{\text{curv}} N L_{m_2}} + (8 + \frac{512 \alpha^2 \Pi_\infty}{(1-\alpha^2) N}) g_{m_2}^2 \le \frac{60}{N L_{m_2}} + 100 g_{m_2}^2$ for all large $N$, proving (4.1).

**(Step 2: Proof of (4.2)).** First note from (2.5) and (2.7) that for any $0 \le j \le N - 1$,
$$\sum_{k=0}^{N-2} (|\gamma_k| + |\beta_k|) \le \frac{\pi}{2} \sum_{k=0}^{N-2} (\sqrt{2 d_{k+1}} + \sqrt{2 d_k}) \le \frac{\pi \sqrt{2}}{1 - \sqrt{\alpha}} \sqrt{d_0} < 20 \sqrt{\delta_0} < 10^{-4}. \tag{4.4}$$
Hence the distance on $\mathbb{R}/(2\pi\mathbb{Z})$ between $(-1)^j \theta_j$ and $\theta_0$ is $< 10^{-4}$ for all $0 \le j \le N - 1$. If $\mathrm{dist}_{\mathbb{R}/(2\pi\mathbb{Z})}(\theta_0, 0) \ge 0.55$, then $\cos\theta_j \le \cos(0.54) < 0.858$, so $\alpha\cos\theta_j < 0.453 < 2\sqrt{r} - 0.019$, and (2.1) implies $P_j - P_{j+1} \ge \frac{(P_j - 0.2265)^2 + 0.004}{P_j} \ge 0.004$ (for $P_j \le 1$), forcing failure within $250$ steps. Thus for $N > 250$, $|\theta_0| < 0.55 < 1$ and $|\theta_j| < 0.56$ for all $0 \le j \le N - 1$, so (1.3) holds in $\mathbb{R}$ without wraparound.

Now sharpen the angular drift bound using (4.1). From (1.6), $|u_n| + |v_n| \le (1 + d_{n+1})(|u_{n+1}| + |v_{n+1}| + \alpha g_{n+1}|\sin\theta_{n+1}|)$ for all $n$. Since $\prod_{n=0}^{\infty} (1 + d_n) \le \exp(\frac{\delta_0}{1-\alpha}) < 2$, telescoping backward from $m_2$ to any $0 \le k \le m_2 - 1$ gives
$$|u_k| + |v_k| \le 2 \left(|u_{m_2}| + |v_{m_2}| + \alpha \sum_{j=k+1}^{m_2} g_j |\sin\theta_j|\right).$$
From (1.2), $|\gamma_k| \le |u_k|\tau_k$ and $|\beta_k| \le \frac{\pi}{2} |v_k| \tau_k$, so $|\gamma_k| + |\beta_k| \le 2(|u_k| + |v_k|)\tau_k$. Using (4.1), $|u_{m_2}| + |v_{m_2}| \le \sqrt{2(u_{m_2}^2 + v_{m_2}^2)} \le \frac{11}{\sqrt{N L_{m_2}}} + 15 g_{m_2}$. Multiply by $4 \tau_k$ and bound each of the three resulting pieces using Lemma 1:
- **Velocity piece:** Using $L_k / L_{m_2} \le c_0^{-1} < 18.1$ and (2.4) ($g_k \tau_k \le d_k / P_{\min}$),
  $$4 \tau_k \cdot \frac{11}{\sqrt{N L_{m_2}}} = 44 \sqrt{g_k \tau_k} \sqrt{\frac{L_k}{N L_{m_2}}} \le 44 \sqrt{\frac{d_k}{P_{\min} c_0 N}} < 600 \sqrt{\frac{d_k}{N}}.$$
- **Normal-speed error piece:** By Lemma 1(1) ($g_{m_2} \le \alpha^{m_2 - k - 1} g_{k+1}$) and (2.4) ($g_{k+1}\tau_k \le d_k < \alpha^k d_0$),
  $$4 \tau_k \cdot 15 g_{m_2} \le 60 \alpha^{m_2 - k - 1} (g_{k+1} \tau_k) < 60 \alpha^{m_2 - 1} d_0.$$
- **Impulse piece:** Putting $\Theta_{\max} := \max_{0 \le j \le m_2} |\theta_j|$ and using $g_j \tau_k \le \alpha^{j - k - 1} g_{k+1} \tau_k \le \alpha^{j - k - 1} d_k$ for every $j \ge k + 1$,
  $$4 \alpha \tau_k \sum_{j=k+1}^{m_2} g_j |\sin\theta_j| \le \frac{4 \alpha}{1 - \alpha} d_k \Theta_{\max}.$$
Summing over $k = 0, \dots, m_2 - 1$ using $d_k < \alpha^k d_0$ ($\sum_{k=0}^\infty \alpha^{k/2} = \frac{1}{1-\sqrt{\alpha}} < 3.66$) gives
$$\sum_{k=0}^{m_2-1} (|\gamma_k| + |\beta_k|) \le 2200 \sqrt{\frac{d_0}{N}} + 60 m_2 \alpha^{m_2 - 1} d_0 + 10 d_0 \Theta_{\max}.$$
Also, for $k \ge m_2$, (4.4) gives $\sum_{k=m_2}^{N-2}(|\gamma_k| + |\beta_k|) \le 20 \alpha^{m_2/2} \sqrt{d_0} \ll 100 \sqrt{d_0/N}$ (for large $N$). Since $\Theta_{\max} \le |\theta_0| + \sum_{k=0}^{m_2-1}(|\gamma_k| + |\beta_k|)$ and $10 d_0 \le 10^{-10} < 1/5$, solving for $\Theta_{\max}$ gives $10 d_0 \Theta_{\max} \le \frac{1}{4}|\theta_0| + 10^{-9}(2200\sqrt{d_0/N} + 60 m_2 \alpha^{m_2-1} d_0)$, proving (4.2). When $|\theta_0| \ge 1/\sqrt{N}$, we have $2300 \sqrt{d_0 / N} \le 2300 \sqrt{\delta_0}/\sqrt{N} < 0.008/\sqrt{N} < \frac{1}{8}|\theta_0|$ and $C_A' m_2 \alpha^{m_2} d_0 < \frac{1}{8\sqrt{N}} \le \frac{1}{8}|\theta_0|$ (for large $N$), whence $|\theta_j| \ge |\theta_0| - (\frac{1}{4} + \frac{1}{8} + \frac{1}{8})|\theta_0| = \frac{1}{2}|\theta_0|$.

**(Step 3: Proof of (4.3)).** If $|\theta_0| < 1/\sqrt{N}$, then $L_{m_2} \ge c_0 d_0 \ge c_0 e^{-c_5} d_0 e^{c_5 N \theta_0^2}$, and (4.1) together with $g_{m_2} \le A(1) p^{m_2}$ yields (4.3). Now suppose $1/\sqrt{N} \le |\theta_0| < 1$. By Step 2, $|\theta_j| \ge \frac{1}{2}|\theta_0|$ for all $0 \le j \le N - 1$, so $1 - \cos\theta_j \ge \frac{2}{\pi^2}(\frac{|\theta_0|}{2})^2 = \frac{1}{2\pi^2} \theta_0^2 =: \delta_{\min}$ for all $j$. Put $x := \frac{1}{2}\alpha\delta_{\min} \in (0, p)$ and
$$k_1 := \left\lceil \frac{\log(1 / x)}{\log(1 / p)} \right\rceil \le \left\lceil \frac{\log(4\pi^2 N / \alpha)}{\log(1 / p)} \right\rceil.$$
For large $N$, $k_1 \le N / 8$. By Lemma 1(1), $P_{k_1} \le p + (1 - p) p^{k_1} < p + x$. Then (2.1) and the concavity of $F$ ($F(p) = p$, $F'(p) = p$, $F'' < 0$) give
$$P_{k_1 + 1} \le F(P_{k_1}) - 2 x \le p + p x - 2 x = p - (2 - p) x < p - x,$$
and inductively for every $k \in [k_1 + 1, N - 2]$, $P_k \le p - x \implies P_{k+1} \le F(p - x) - 2 x \le p - p x - 2 x < p - x$. Now note the exact polynomial identity for $h(P) = \alpha P^2 - r P$ (using $h(p) = r$ and $\alpha p - r = p^2 = r/p$):
$$h(p) - h(p - x) = (2\alpha p - r) x - \alpha x^2 = \frac{r}{p} x + \alpha x (p - x) \ge \frac{r}{p} x \qquad (0 \le x \le p).$$
Since $h$ is strictly increasing on $(P_{\min}, \infty)$ and $P_k \in (P_{\min}, p - x]$ for all $k \in [k_1 + 1, m_2]$,
$$\frac{L_{k+1}}{L_k} \ge \frac{r}{h(P_k)} \ge \frac{r}{h(p - x)} \ge \frac{1}{1 - x / p} \ge \exp\!\left(\frac{x}{p}\right) = \exp\!\left(\frac{\alpha}{4\pi^2 p} \theta_0^2\right).$$
Multiplying over $k = k_1 + 1, \dots, m_2 - 1$ (at least $N/10$ steps for large $N$) and using $L_{k_1 + 1} \ge c_0 d_0$ gives
$$L_{m_2} \ge c_0 d_0 \exp\!\left(\frac{\alpha}{40\pi^2 p} N \theta_0^2\right) = c_0 d_0 e^{c_5 N \theta_0^2}.$$
Substituting this and $g_{m_2} \le A(1) p^{m_2} \le A(1) p^{-1} p^{N/4}$ into (4.1) gives (4.3) with $C_3 := \frac{60 e^{c_5}}{c_0}$ and $C_4 := 100 A(1)^2 p^{-2}$. $\square$

---

## 5. Finite-Difference 6-Variable Lyapunov Contraction and Slice Area Bound

For fixed $(b_0, d_0, \theta_0)$, denote the 2D fiber of surviving transverse velocities by
$$S_N^{\text{all}}(b_0, d_0, \theta_0) := \left\{ (u_0, v_0) \in \mathbb{R}^2 : (b_0, d_0, \theta_0, u_0, v_0) \in S_N^{\text{all}} \right\}.$$

**Lemma 4 (Diameter Contraction and 2D Slice Area Bound).** *For all $N \ge N_1$, every $b_0 \in (0, 1)$, $d_0 \in (0, \delta_0]$, $\theta_0 \in (-\pi, \pi]$, and any two trajectories $(u_0, v_0), (\tilde{u}_0, \tilde{v}_0) \in S_N^{\text{all}}(b_0, d_0, \theta_0)$,*
$$\max(|u_0 - \tilde{u}_0|,\; |v_0 - \tilde{v}_0|) \le \frac{3}{2} \max(|u_{m_2} - \tilde{u}_{m_2}|,\; |v_{m_2} - \tilde{v}_{m_2}|). \tag{5.1}$$
*Consequently, the 2D Lebesgue measure of the fiber satisfies*
$$\mathrm{Area}_2\!\left(S_N^{\text{all}}(b_0, d_0, \theta_0)\right) \le \frac{9 C_3}{N d_0} e^{-c_5 N \theta_0^2} + 9 C_4 p^{N/2}. \tag{5.2}$$

*Proof.* We first record the elementary metric property of the relative distance on $(0, \infty)$:
$$\mathrm{d}(x, y) := \frac{|x - y|}{\max(x, y)} = 1 - e^{-|\log(x/y)|} \in [0, 1).$$
Since $t \mapsto 1 - e^{-t}$ is nondecreasing and concave on $[0, \infty)$ with value $0$ at $0$, $\mathrm{d}$ is a metric on $(0, \infty)$ satisfying
$$\mathrm{d}(x_1 x_2, y_1 y_2) \le \mathrm{d}(x_1, y_1) + \mathrm{d}(x_2, y_2), \qquad \mathrm{d}(x_1 / x_2, y_1 / y_2) \le \mathrm{d}(x_1, y_1) + \mathrm{d}(x_2, y_2), \tag{5.3}$$
and for all $a, \tilde{a} > 0$ and $\xi \in [0, 1]$,
$$\max(a, \tilde{a}) \, \xi \le \min(a, \tilde{a}) \, \xi + |a - \tilde{a}|. \tag{5.4}$$

Now let $X = (g_n, B_n, d_n, \tau_n, \theta_n, u_n, v_n)$ and $\tilde{X} = (\tilde{g}_n, \tilde{B}_n, \tilde{d}_n, \tilde{\tau}_n, \tilde{\theta}_n, \tilde{u}_n, \tilde{v}_n)$ be the orbits of $(u_0, v_0)$ and $(\tilde{u}_0, \tilde{v}_0)$ in $S_N^{\text{all}}(b_0, d_0, \theta_0)$ for $0 \le n \le m_2$. Because $d_0 \le \delta_0 = 10^{-11}$ and $700 \delta_0 < \eta_0 = 10^{-8}$, Lemmas 1–3 give for all $0 \le n \le m_2$:
$$d_n, \tilde{d}_n < \alpha^n d_0 \le \delta_0, \qquad P_{\min} < P_n, \tilde{P}_n \le b_n, \tilde{b}_n \le \begin{cases} 1 & (n = 0), \\ \alpha & (n \ge 1), \end{cases}$$
$$L_n u_n^2, \tilde{L}_n \tilde{u}_n^2 \le \eta_0, \qquad L_n v_n^2, \tilde{L}_n \tilde{v}_n^2 \le 20 \eta_0,$$
and $\theta_{n+1} = \gamma_n - \theta_n - \beta_n$ holds in $\mathbb{R}$. Denote
$$\Delta X_n := X_n - \tilde{X}_n, \qquad g_n^- := \min(g_n, \tilde{g}_n), \qquad g_n^+ := \max(g_n, \tilde{g}_n), \qquad d_n^+ := \max(d_n, \tilde{d}_n) < \alpha^n d_0,$$
$$R_n := g_n^- \mathrm{d}(d_n, \tilde{d}_n), \qquad T_n := g_{n+1}^- \mathrm{d}(\tau_n, \tilde{\tau}_n), \qquad \Psi_n := g_n^- |\theta_n - \tilde{\theta}_n|,$$
$$W_{\max} := \max_{0 \le k \le m_2} \max(|\Delta u_k|, |\Delta v_k|).$$
Note that for all $n \ge 1$, $g_{n+1}^- = \min(P_n g_n, \tilde{P}_n \tilde{g}_n) \le \alpha g_n^-$, and for all $n \ge 0$, $g_{n+1}^- \mathrm{d}(g_n, \tilde{g}_n) \le \frac{g_{n+1}^-}{g_n^+} |\Delta g_n| \le \max(P_n, \tilde{P}_n) |\Delta g_n|$. By (5.4), $g_n^+ \mathrm{d}(d_n, \tilde{d}_n) \le R_n + |\Delta g_n|$ and $g_{n+1}^+ \mathrm{d}(\tau_n, \tilde{\tau}_n) \le T_n + |\Delta g_{n+1}|$.

We derive six step-by-step finite-difference inequalities valid for every $0 \le n \le m_2 - 1$:

**Step 1 (Bounding $|\Delta g_{n+1} - \Delta B_n|$).** From (1.7), $g_{n+1} = B_n - E_n^{(1)}$ where $E_n^{(1)} := \frac{d_n(2 + d_n) v_n^2}{B_n + g_{n+1}}$. Without loss of generality (swapping $X$ and $\tilde{X}$ if needed), assume $B_n + g_{n+1} \ge \tilde{B}_n + \tilde{g}_{n+1}$; since $B_n \ge g_{n+1}$ and $\tilde{B}_n \ge \tilde{g}_{n+1}$, we have $B_n + g_{n+1} \ge g_{n+1} + \tilde{g}_{n+1}$. Write
$$\Delta g_{n+1} - \Delta B_n = -(E_n^{(1)} - \tilde{E}_n^{(1)}) = -\frac{d_n(2 + d_n) v_n^2 - \tilde{d}_n(2 + \tilde{d}_n) \tilde{v}_n^2}{B_n + g_{n+1}} + \tilde{E}_n^{(1)} \frac{\Delta B_n + \Delta g_{n+1}}{B_n + g_{n+1}}.$$
Notice $h_n(2 + d_n) v_n^2 = L_n(b_n(1 + d_n) + P_n) v_n^2 \le 2(1 + \delta_0) \cdot 20 \eta_0$, so
$$\frac{\tilde{E}_n^{(1)}}{B_n + g_{n+1}} \le \frac{\tilde{E}_n^{(1)}}{\tilde{B}_n + \tilde{g}_{n+1}} \le \frac{\tilde{h}_n(2 + \tilde{d}_n)\tilde{v}_n^2}{4 \tilde{P}_n^2} \le \frac{10 (1 + \delta_0)}{P_{\min}^2} \eta_0.$$
For the numerator of the first fraction, assume by symmetry $d_n \le \tilde{d}_n$ (the case $\tilde{d}_n < d_n$ is identical with the roles of $d_n, \tilde{d}_n$ reversed) and split:
$$d_n(2 + d_n) v_n^2 - \tilde{d}_n(2 + \tilde{d}_n)\tilde{v}_n^2 = d_n(2 + d_n)(v_n + \tilde{v}_n)\Delta v_n + (d_n - \tilde{d}_n)(2 + d_n + \tilde{d}_n) \tilde{v}_n^2.$$
Since $d_n |v_n| = \sqrt{d_n} g_n \sqrt{h_n v_n^2} \le \sqrt{d_n} \frac{g_{n+1}}{P_{\min}} \sqrt{20(1 + \delta_0)\eta_0}$ and $d_n |\tilde{v}_n| \le \sqrt{d_n} \sqrt{\tilde{d}_n}|\tilde{v}_n| \le \sqrt{d_n} \frac{\tilde{g}_{n+1}}{P_{\min}} \sqrt{20(1 + \delta_0)\eta_0}$, the first piece divided by $B_n + g_{n+1} \ge g_{n+1} + \tilde{g}_{n+1}$ is at most $C_{1,W} \sqrt{\eta_0 d_n^+} W_{\max}$ with $C_{1,W} := \frac{(2 + \delta_0)\sqrt{20(1 + \delta_0)}}{P_{\min}} < 86$. For the second piece, $\frac{|d_n - \tilde{d}_n|(2 + d_n + \tilde{d}_n)\tilde{v}_n^2}{B_n + g_{n+1}} \le \frac{3}{2} \mathrm{d}(d_n, \tilde{d}_n) \frac{\tilde{h}_n \tilde{v}_n^2}{\tilde{P}_n} \tilde{g}_n \le C_{1,\eta} \eta_0 (R_n + |\Delta g_n|)$ by (5.4), where $C_{1,\eta} := \frac{30 (1 + \delta_0)}{P_{\min}^2} < 2700$. Setting $\varepsilon_1 := C_{1,\eta} \eta_0 < 3 \times 10^{-5}$, we obtain
$$|\Delta g_{n+1} - \Delta B_n| \le \varepsilon_1 (|\Delta B_n| + |\Delta g_{n+1}| + |\Delta g_n| + R_n) + C_{1,W} \sqrt{\eta_0 d_n^+} W_{\max}. \tag{5.5}$$
In particular, at $n = 0$ (where $\Delta B_0 = \Delta g_0 = R_0 = 0$), $|\Delta g_1| \le \frac{C_{1,W}}{1 - \varepsilon_1} \sqrt{\eta_0 d_0} W_{\max}$.

**Step 2 (Bounding $T_n = g_{n+1}^- \mathrm{d}(\tau_n, \tilde{\tau}_n)$).** Write $\tau_n = \frac{d_n(2 + d_n)}{D_n}$ with $D_n := B_n(1 + d_n) + g_{n+1} \ge 2 g_{n+1}$. By (5.3),
$$\mathrm{d}(\tau_n, \tilde{\tau}_n) \le \mathrm{d}(d_n, \tilde{d}_n) + \mathrm{d}(2 + d_n, 2 + \tilde{d}_n) + \mathrm{d}(D_n, \tilde{D}_n).$$
Here $\mathrm{d}(2 + d_n, 2 + \tilde{d}_n) \le \frac{d_n^+}{2} \mathrm{d}(d_n, \tilde{d}_n)$. Assuming WLOG $d_n \le \tilde{d}_n$, $|D_n - \tilde{D}_n| \le (1 + \tilde{d}_n)|\Delta B_n| + |\Delta g_{n+1}| + B_n |d_n - \tilde{d}_n|$, and since $\max(D_n, \tilde{D}_n) \ge 2 g_{n+1}^+$ and $\frac{B_n}{\max(D_n, \tilde{D}_n)} \le \frac{B_n}{D_n} \le 1$, we get $\mathrm{d}(D_n, \tilde{D}_n) \le \frac{1 + d_n^+}{2 g_{n+1}^+} |\Delta B_n| + \frac{1}{2 g_{n+1}^+} |\Delta g_{n+1}| + d_n^+ \mathrm{d}(d_n, \tilde{d}_n)$. Multiplying by $g_{n+1}^-$ yields
$$T_n \le \begin{cases} \frac{1}{2}|\Delta g_1| & (n = 0), \\ (\alpha + 2 \delta_0) R_n + |\Delta B_n| + \frac{1}{2}|\Delta g_{n+1}| & (n \ge 1). \end{cases} \tag{5.6}$$

**Step 3 (Bounding $R_{n+1} = g_{n+1}^- \mathrm{d}(d_{n+1}, \tilde{d}_{n+1})$).** From (1.4), $d_{n+1}(2 + d_{n+1}) = (2 r g_n \tau_n)(1 + \xi_n)$ with $\xi_n := \frac{r}{2} g_n \tau_n + \frac{1}{2r} L_n u_n^2 \ge 0$. For $0 < d_{n+1} \le \tilde{d}_{n+1}$, $\frac{2 + d_{n+1} + \tilde{d}_{n+1}}{2 + \tilde{d}_{n+1}} \ge 1$, so $\mathrm{d}(d_{n+1}, \tilde{d}_{n+1}) \le \mathrm{d}(d_{n+1}(2 + d_{n+1}), \tilde{d}_{n+1}(2 + \tilde{d}_{n+1}))$. By (5.3),
$$\mathrm{d}(d_{n+1}, \tilde{d}_{n+1}) \le \mathrm{d}(g_n, \tilde{g}_n) + \mathrm{d}(\tau_n, \tilde{\tau}_n) + |\xi_n - \tilde{\xi}_n|.$$
In $|\xi_n - \tilde{\xi}_n|$, first $\frac{r}{2} g_{n+1}^- |g_n \tau_n - \tilde{g}_n \tilde{\tau}_n| \le \frac{r}{2} \frac{d_n^+}{P_{\min}} g_{n+1}^-(\mathrm{d}(g_n, \tilde{g}_n) + \mathrm{d}(\tau_n, \tilde{\tau}_n)) \le 5 r \delta_0 (|\Delta g_n| + T_n)$. Second, assuming WLOG $L_n \le \tilde{L}_n$,
$$|L_n u_n^2 - \tilde{L}_n \tilde{u}_n^2| \le L_n (|u_n| + |\tilde{u}_n|) |\Delta u_n| + (\tilde{L}_n \tilde{u}_n^2) \mathrm{d}(L_n, \tilde{L}_n).$$
Here $g_{n+1}^- L_n |u_n| \le g_{n+1} L_n |u_n| = P_n \sqrt{g_n \tau_n} \sqrt{L_n u_n^2} \le \sqrt{\eta_0 d_n}$ and $g_{n+1}^- L_n |\tilde{u}_n| \le \tilde{g}_{n+1} \tilde{L}_n |\tilde{u}_n| \le \sqrt{\eta_0 \tilde{d}_n}$, while $\mathrm{d}(L_n, \tilde{L}_n) \le \mathrm{d}(\tau_n, \tilde{\tau}_n) + \mathrm{d}(g_n, \tilde{g}_n)$. Dividing by $2r$ and setting $\varepsilon_3 := 5 r \delta_0 + \frac{\eta_0}{2 r} < 10^{-7}$ gives
$$R_{n+1} \le (1 + \varepsilon_3) T_n + (\alpha + \varepsilon_3) |\Delta g_n| + \frac{1}{r} \sqrt{\eta_0 d_n^+} W_{\max} \qquad (n \ge 0). \tag{5.7}$$

**Step 4 (Bounding $\Psi_{n+1} = g_{n+1}^- |\theta_{n+1} - \tilde{\theta}_{n+1}|$).** From $\theta_{n+1} = \gamma_n - \theta_n - \beta_n$, we have $\Psi_{n+1} \le g_{n+1}^- |\theta_n - \tilde{\theta}_n| + g_{n+1}^- |\beta_n - \tilde{\beta}_n| + g_{n+1}^- |\gamma_n - \tilde{\gamma}_n|$. By (2.5), $|v_n \tau_n|, |\tilde{v}_n \tilde{\tau}_n| \le \sqrt{2 \delta_0} < 1/2$, on which $|\arcsin'(s)| \le 2$. Assuming WLOG $\tau_n \le \tilde{\tau}_n$,
$$g_{n+1}^- |\beta_n - \tilde{\beta}_n| \le 2 g_{n+1}^- \big(\tau_n |\Delta v_n| + |\tilde{v}_n \tilde{\tau}_n| \mathrm{d}(\tau_n, \tilde{\tau}_n)\big) \le 2 d_n^+ W_{\max} + 2 \sqrt{2 d_n^+} T_n.$$
Similarly, putting $x_n := \frac{u_n \tau_n}{1 + r g_n \tau_n}$, since $|\arctan'| \le 1$ and $|x_n| \le |u_n \tau_n| \le \sqrt{3 d_{n+1}^+}$ by (2.6),
$$g_{n+1}^- |\gamma_n - \tilde{\gamma}_n| \le g_{n+1}^- |u_n \tau_n - \tilde{u}_n \tilde{\tau}_n| + r \sqrt{3 d_{n+1}^+} g_{n+1}^- |g_n \tau_n - \tilde{g}_n \tilde{\tau}_n| \le d_n^+ W_{\max} + \sqrt{3 d_n^+} T_n + 10 r \sqrt{3} (d_n^+)^{3/2} (|\Delta g_n| + T_n).$$
Hence, for all $n \ge 1$ (and with $\Psi_0 = \Delta g_0 = 0$ at $n = 0$),
$$\Psi_{n+1} \le \alpha \Psi_n + (2\sqrt{2} + \sqrt{3} + 10 r \sqrt{3} \delta_0) \sqrt{\delta_0} \, T_n + 10 r \sqrt{3} \delta_0^{3/2} |\Delta g_n| + 3 d_n^+ W_{\max}. \tag{5.8}$$

**Step 5 (Bounding $|\Delta B_{n+1}|$).** From (1.8) and the exact algebraic identity $m_n - (1 + r g_n \tau_n) = \frac{u_n^2 \tau_n^2}{1 + m_n + r g_n \tau_n}$, we have
$$B_{n+1} = \alpha g_{n+1} \cos\theta_{n+1} - r g_n - E_n^{(2)}, \qquad E_n^{(2)} := u_n^2 \tau_n \, \varphi_n, \qquad \varphi_n := \frac{1 + m_n}{m_n(1 + m_n + r g_n \tau_n)} \in \left(\frac{1}{3}, 1\right]. \tag{5.9}$$
(Verified symbolically in `verify_all.py`.) For the first term, writing $g_{n+1}\cos\theta_{n+1} - \tilde{g}_{n+1}\cos\tilde{\theta}_{n+1}$ with the cosine of the larger $g$ multiplying $\Delta g_{n+1}$ gives
$$\alpha |g_{n+1}\cos\theta_{n+1} - \tilde{g}_{n+1}\cos\tilde{\theta}_{n+1}| \le \alpha |\Delta g_{n+1}| + \alpha \Psi_{n+1}.$$
For $E_n^{(2)} - \tilde{E}_n^{(2)}$, assume WLOG $\tau_n \le \tilde{\tau}_n$ and split $E_n^{(2)} - \tilde{E}_n^{(2)} = \varphi_n (u_n^2 \tau_n - \tilde{u}_n^2 \tilde{\tau}_n) + (\varphi_n - \tilde{\varphi}_n) \tilde{u}_n^2 \tilde{\tau}_n$:
- Using $\varphi_n \le 1$, $\tau_n |u_n| \le \sqrt{\eta_0 d_n / P_{\min}}$, $\tau_n |\tilde{u}_n| \le \tilde{\tau}_n |\tilde{u}_n| \le \sqrt{\eta_0 \tilde{d}_n / P_{\min}}$, and $\tilde{u}_n^2 \tilde{\tau}_n = \tilde{g}_n (\tilde{L}_n \tilde{u}_n^2) \le \frac{\eta_0}{P_{\min}} \tilde{g}_{n+1}$,
  $$|\varphi_n (u_n^2 \tau_n - \tilde{u}_n^2 \tilde{\tau}_n)| \le \frac{2}{\sqrt{P_{\min}}} \sqrt{\eta_0 d_n^+} W_{\max} + \frac{\eta_0}{P_{\min}} (T_n + |\Delta g_{n+1}|).$$
- For $\varphi(m, s) = \frac{1}{m(1 + s/(1+m))}$ ($m \ge 1, s \ge 0$), elementary partial differentiation gives $|\partial_m \varphi| \le \frac{3}{2}$ and $|\partial_s \varphi| \le \frac{1}{2}$, so $|\varphi_n - \tilde{\varphi}_n| \le \frac{3}{2} \delta_0 \mathrm{d}(d_{n+1}, \tilde{d}_{n+1}) + \frac{r \delta_0}{2 P_{\min}}(\mathrm{d}(g_n, \tilde{g}_n) + \mathrm{d}(\tau_n, \tilde{\tau}_n))$. Multiplying by $\tilde{u}_n^2 \tilde{\tau}_n \le \frac{\eta_0}{P_{\min}} \tilde{g}_{n+1}$ and applying (5.4) yields
  $$|(\varphi_n - \tilde{\varphi}_n) \tilde{u}_n^2 \tilde{\tau}_n| \le \frac{10 \eta_0 \delta_0}{P_{\min}} (R_{n+1} + T_n + |\Delta g_n| + |\Delta g_{n+1}|).$$
Combining these bounds gives
$$|\Delta B_{n+1}| \le \alpha |\Delta g_{n+1}| + r |\Delta g_n| + \alpha \Psi_{n+1} + \frac{\eta_0}{P_{\min}}(T_n + |\Delta g_{n+1}|) + \frac{10 \eta_0 \delta_0}{P_{\min}}(R_{n+1} + T_n + |\Delta g_n| + |\Delta g_{n+1}|) + \frac{2}{\sqrt{P_{\min}}} \sqrt{\eta_0 d_n^+} W_{\max}. \tag{5.10}$$

**Lyapunov Contraction.** Define the nonnegative 4-vector $V_n := (|\Delta g_{n+1}|, |\Delta g_n|, R_n, \Psi_n)^\top$ and weighted $\ell_1$ Lyapunov functional
$$\mathcal{E}_n := w^\top V_n = |\Delta g_{n+1}| + 0.2 |\Delta g_n| + 0.01 R_n + 3 \Psi_n, \qquad w := (1,\; 0.2,\; 0.01,\; 3)^\top.$$
Substituting (5.5) into (5.6)–(5.8) and (5.10), and then using (5.5) at index $n + 1$ to bound $|\Delta g_{n+2}|$ from $|\Delta B_{n+1}|$, yields for every $1 \le n \le m_2 - 2$ the componentwise inequality $V_{n+1} \le M V_n + f \sqrt{\eta_0 d_n^+} W_{\max}$, where $M \in \mathbb{R}_{\ge 0}^{4 \times 4}$ is an explicit constant matrix depending only on $r, \alpha, \eta_0, \delta_0$. Direct arithmetic evaluation (verified in `verify_all.py`, Section 3) shows that at $\eta_0 = 10^{-8}, \delta_0 = 10^{-11}$,
$$\frac{(w^\top M)_j}{w_j} \in \{0.742991,\; 0.305080,\; 0.531319,\; 0.620747\} \le \rho := 0.743 < \frac{3}{4} \qquad (j = 1, 2, 3, 4),$$
and $w^\top f < 160$, while at $n = 0 \to 1$ we obtain $\mathcal{E}_1 \le 200 \sqrt{\eta_0 d_0} W_{\max}$. Hence for every $1 \le n \le m_2 - 1$,
$$\mathcal{E}_{n+1} \le \rho \, \mathcal{E}_n + 160 \sqrt{\eta_0} \alpha^{n/2} \sqrt{d_0} \, W_{\max}.$$
Summing over $n = 1, \dots, m_2 - 1$ gives
$$\sum_{n=1}^{m_2} \mathcal{E}_n \le \frac{1}{1 - \rho} \left(\mathcal{E}_1 + \frac{160 \sqrt{\alpha}}{1 - \sqrt{\alpha}} \sqrt{\eta_0 d_0} W_{\max}\right) \le 2500 \sqrt{\eta_0 d_0} W_{\max}. \tag{5.11}$$

**Step 6 (Closing on $(\Delta u_n, \Delta v_n)$).** Set $Z_n := \mathcal{S}^n (\Delta u_n, \Delta v_n)^\top$, where $\mathcal{S}(x, y) = (y, x)$. From (1.6), swapping $X, \tilde{X}$ if needed so the larger gap multiplies its own velocity:
- $|\Delta u_{n+1} - \Delta v_n| \le d_n^+ |\Delta v_n| + \mathrm{d}(d_n, \tilde{d}_n) \cdot (d_n^+ |v_n^*|)$, where $d_n^+ |v_n^*| \le \sqrt{d_n^+} \sqrt{20 (1 + \delta_0)\eta_0} g_n^+ \le 6 \sqrt{\eta_0 d_n^+} g_n^+$, so by (5.4),
  $$|\Delta u_{n+1} - \Delta v_n| \le d_n^+ W_{\max} + 6 \sqrt{\eta_0 d_n^+} (R_n + |\Delta g_n|).$$
- Similarly, since $d_{n+1} u_n^2 < \alpha d_n u_n^2 \le 2 \alpha g_n^2 L_n u_n^2 \le \frac{2\alpha \eta_0}{P_{\min}^2} g_{n+1}^2 < 100 \eta_0 g_{n+1}^2$, we have $\sqrt{d_{n+1}} |u_n| \le 10 \sqrt{\eta_0} g_{n+1}$, and therefore
  $$|\Delta v_{n+1} - \Delta u_n| \le d_{n+1}^+ W_{\max} + 10 \sqrt{\eta_0 d_{n+1}^+} (R_{n+1} + |\Delta g_{n+1}|) + \alpha |\Delta g_{n+1}| + \alpha \Psi_{n+1}.$$
Since $R_n \le 100 \mathcal{E}_n$, $|\Delta g_n| \le 5 \mathcal{E}_n$, $|\Delta g_{n+1}| \le \mathcal{E}_n$, and $\Psi_{n+1} \le \frac{1}{3}\mathcal{E}_{n+1}$, summing $\|Z_{n+1} - Z_n\|_\infty$ over $0 \le n < k \le m_2$ and applying (5.11) yields (verified in `verify_all.py`)
$$\|Z_k - Z_0\|_\infty \le \frac{d_0}{1 - \alpha} W_{\max} + (\alpha + 1100 \sqrt{\eta_0 \delta_0})\left(|\Delta g_1| + \sum_{n=1}^{m_2} \mathcal{E}_n\right) \le 10^{-5} W_{\max} < \frac{1}{4} W_{\max}.$$
Taking the maximum over $0 \le k \le m_2$ gives $W_{\max} \le \|Z_0\|_\infty + \frac{1}{4} W_{\max} \implies W_{\max} \le \frac{4}{3}\|Z_0\|_\infty$, and therefore at $k = m_2$,
$$\|Z_{m_2} - Z_0\|_\infty \le \frac{1}{4} \cdot \frac{4}{3} \|Z_0\|_\infty = \frac{1}{3} \|Z_0\|_\infty \implies \|Z_{m_2}\|_\infty \ge \frac{2}{3} \|Z_0\|_\infty,$$
which is (5.1).

Finally, if $S_N^{\text{all}}(b_0, d_0, \theta_0)$ is nonempty, Lemma 3(3) implies that every point in it satisfies $|u_{m_2}|, |v_{m_2}| \le R := \sqrt{\frac{C_3}{N d_0} e^{-c_5 N \theta_0^2} + C_4 p^{N/2}}$, so for any two points $(u_0, v_0), (\tilde{u}_0, \tilde{v}_0) \in S_N^{\text{all}}(b_0, d_0, \theta_0)$,
$$\max(|u_0 - \tilde{u}_0|, |v_0 - \tilde{v}_0|) \le \frac{3}{2} \cdot 2 R = 3 R.$$
Thus $S_N^{\text{all}}(b_0, d_0, \theta_0)$ is contained in a closed axis-aligned square of side length at most $3 R$, whose 2D Lebesgue measure is at most $(3 R)^2 = 9 R^2$, proving (5.2). $\square$

---

## 6. Exact 5D Rescaled Collision Jacobian and Reduction of Large Gaps

Consider the rescaled one-step collision map $T(b, d, \theta, \tilde{u}, \tilde{v}) = (b', d', \theta', \tilde{u}', \tilde{v}')$ obtained by setting $g = 1$ in (1.1)–(1.6) and normalizing the post-impact transverse velocities by $P = g'$:
$$P = \sqrt{b^2 - d(2 + d)\tilde{v}^2}, \qquad L = \frac{d(2 + d)}{b(1 + d) + P}, \qquad \delta = \arctan\frac{\tilde{u} L}{1 + r L} - \theta - \arcsin(\tilde{v} L),$$
$$m = \sqrt{1 + L(2 r + (r^2 + \tilde{u}^2)L)}, \qquad d' = m - 1, \qquad b' = \alpha\cos\delta - \frac{r + (r^2 + \tilde{u}^2)L}{m P},$$
$$\tilde{u}' = \frac{(1 + d)\tilde{v}}{P}, \qquad \tilde{v}' = \frac{\tilde{u}}{m P} + \alpha\sin\delta.$$

**Lemma 5 (Exact 5D Jacobian and Large-Gap Tail Bound).**
1. *On the open domain $U_1$ of valid isolated nongrazing one-step physical flights, $T$ is a smooth injective diffeomorphism onto its image with exact Jacobian determinant*
   $$|\det DT(b, d, \theta, \tilde{u}, \tilde{v})| = \frac{r^2 (1 + d)}{P^5 (1 + d')}. \tag{6.1}$$
2. *For the even constant $k_0 := 40$ (satisfying $\alpha^{40} \approx 7.959 \times 10^{-12} < \delta_0 = 10^{-11}$),*
   $$\Pr\!\left(S_N \cap \{d_0 > \delta_0\}\right) = O\!\left(N^{-3/2}\right) = o\!\left(\frac{\log N}{N^{3/2}}\right). \tag{6.2}$$

*Proof.*  
**(1) Injectivity:** Given $(b', d', \theta', \tilde{u}', \tilde{v}') \in T(U_1)$, set $g' = 1$ and place the post-`02` contact axis along $e_0$; this determines the relative positions and post-collision velocities $(q_1', q_2', w_1^+, w_2^+)$ uniquely up to global rotation and scaling. Inverting the binary `02` inelastic collision is a unique linear bijection ($w_2^- = w_2^+ + (1 + 1/r)(w_2^+ \cdot e_0) e_0$, $w_1^- = w_1^+ + (\alpha/r)(w_2^+ \cdot e_0) e_0$). Flowing backward in free flight from $t = \tau$ to $t = 0$, all three pair distances remain strictly $> 1$ on $(0, \tau)$ (because the forward flight in $U_1$ had no intervening collisions and $|q_1(t)|$ is strictly increasing on $[0, \tau]$) and the `01` pair hits distance $1$ uniquely at $t = 0$. Rotating $q_1(0)$ to $e_0$ and normalizing the pre-flight incoming normal speed to $1$ uniquely recovers $(b, d, \theta, \tilde{u}, \tilde{v})$. Hence $T$ (and every iterate $T^k$) is globally injective on valid physical $k$-step trajectories.

**(1) Exact Jacobian:** Write $b' = \alpha\cos\delta + f_0$ and $\tilde{v}' = \alpha\sin\delta + f_4$, where $f_0 := -\frac{r + (r^2 + \tilde{u}^2)L}{m P}$ and $f_4 := \frac{\tilde{u}}{m P}$ are independent of $\theta$. In the $5 \times 5$ Jacobian matrix $DT = \frac{\partial(b', d', \delta, \tilde{u}', \tilde{v}')}{\partial(b, d, \theta, \tilde{u}, \tilde{v})}$, performing the two unit-determinant row operations $\mathrm{row}_1 \leftarrow \mathrm{row}_1 + \alpha\sin\delta \cdot \mathrm{row}_3$ and $\mathrm{row}_5 \leftarrow \mathrm{row}_5 - \alpha\cos\delta \cdot \mathrm{row}_3$ cancels $\mathrm{d}(\alpha\cos\delta)$ and $\mathrm{d}(\alpha\sin\delta)$ identically across every column. Column $3$ ($\theta$-derivatives) becomes $(0, 0, -1, 0, 0)^\top$, leaving $|\det DT| = |\det J_4|$ where $J_4 = \frac{\partial(f_0, d', \tilde{u}', f_4)}{\partial(b, d, \tilde{u}, \tilde{v})}$ has no trigonometric functions. Factoring $J_4$ through the intermediate coordinates $(L, P, \tilde{u}, \tilde{u}')$ gives $\det J_4 = \det J_A \cdot \det J_B$, where (as verified symbolically over $\mathbb{Q}(b, d, \tilde{u}, \tilde{v}, r)[P, m]$ in `verify_all.py`, Section 2):
$$\det J_A = \det\frac{\partial(L, P, \tilde{u}')}{\partial(b, d, \tilde{v})} = -\frac{1 + d}{P^2}, \qquad \det J_B = \det\frac{\partial(f_0, d', f_4)}{\partial(L, P, \tilde{u})} = -\frac{r^2}{P^3 m}.$$
Since $m = 1 + d'$, multiplying yields $|\det DT| = \frac{r^2 (1 + d)}{P^5 (1 + d')}$, proving (6.1). (This also agrees with the 8D Cartesian Liouville flux identity $g_{\text{in}}' d\sigma' dq_1' dw_1^+ dw_2^+ = r^2 g_{\text{in}} d\sigma dq_2 dw_1^+ dw_2^+$.)

**(2) Large-gap reduction:** Take $N \ge N_1 + k_0$ and apply the smooth injective diffeomorphism $T^{k_0}$ to $A_N := S_N \cap \{d_0 > \delta_0\}$. By the chain rule and (6.1), since $g_{k_0} = \prod_{n=0}^{k_0 - 1} P_n \le 1$, $1 + d_0 > 1$, and $1 + d_{k_0} < 1 + \delta_0 < 2$,
$$|\det DT^{k_0}| = \prod_{n=0}^{k_0 - 1} \frac{r^2 (1 + d_n)}{P_n^5 (1 + d_{n+1})} = \frac{r^{2 k_0} (1 + d_0)}{g_{k_0}^5 (1 + d_{k_0})} \ge \frac{r^{2 k_0}}{2}.$$
Because $k_0 = 40$ is even, after $40$ alternating impacts (`02, 01, ...`) the state is again post-`01`, with $N' := N - 40$ further alternating impacts `02, 01, ...` remaining, $b_{k_0} \in (0, \alpha) \subset (0, 1)$, and $d_{k_0} < \alpha^{40} d_0 < \alpha^{40} < \delta_0$ by Lemma 1(4). Moreover, by Lemma 1(1)–(2), $g_{k_0} > P_{\min}^{k_0}$, $P_{k_0} > P_{\min}$, and $L_{k_0} \ge c_0 d_0 > c_0 \delta_0$, so (1.1) gives
$$3 d_{k_0} > d_{k_0}(2 + d_{k_0}) = g_{k_0}^2 L_{k_0}\big(b_{k_0}(1 + d_{k_0}) + P_{k_0}\big) \ge 2 g_{k_0}^2 P_{k_0} L_{k_0} > 2 P_{\min}^{2 k_0 + 1} c_0 \delta_0,$$
whence $d_{k_0} \in [c_1, \delta_0)$ with the strictly positive constant $c_1 := \frac{2}{3} P_{\min}^{81} c_0 \delta_0$ independent of $N$. Thus
$$T^{k_0}(A_N) \subset S_{N'}^{\text{all}} \cap \left\{ 0 < b < 1,\; c_1 \le d < \delta_0,\; |\theta| < 1 \right\}.$$
Applying the change-of-variables formula, Fubini–Tonelli, and Lemma 4's slice bound (5.2) at horizon $N' = N - 40$,
$$\begin{aligned}
\Pr(A_N) &= \frac{\mathrm{Vol}_5(A_N)}{8\pi} \le \frac{2}{8\pi r^{80}} \mathrm{Vol}_5(T^{k_0}(A_N)) \\
&\le \frac{1}{4\pi r^{80}} \int_0^1 \int_{c_1}^{\delta_0} \int_{-1}^{1} \left(\frac{9 C_3}{N' d} e^{-c_5 N' \theta^2} + 9 C_4 p^{N'/2}\right) d\theta\, dd\, db \\
&\le \frac{1}{4\pi r^{80}} \left(\frac{9 C_3 \sqrt{\pi / c_5}}{(N')^{3/2}} \log\!\left(\frac{\delta_0}{c_1}\right) + 18 C_4 \delta_0 p^{N'/2}\right) = O(N^{-3/2}),
\end{aligned}$$
proving (6.2). $\square$

---

## 7. Proof of Theorem 1: Exhaustion of $S_N \setminus Q_K$

Fix $K > K_0 := \max\!\left(4,\; 4\sqrt{C_3}\right)$, where $C_3$ is the constant in Lemma 3(3). Take $N \ge N_1 + 40$ large enough that $N^{-1/K} < \delta_0$, $N^{-1/(2K)} < \frac{1}{16\alpha A(1)/(1 - p)}$, and $p^{N/4} < \frac{1}{N^2}$. Every point $(b_0, d_0, \theta_0, u_0, v_0) \in S_N \setminus Q_K$ falls into at least one of the following six measurable regions:

1. **Set 1 ($d_0 > \delta_0$):** By Lemma 5(2),
   $$\Pr(S_N \cap \{d_0 > \delta_0\}) = O(N^{-3/2}) = o\!\left(\frac{\log N}{N^{3/2}}\right).$$

2. **Set 2 ($N^{-1/K} < d_0 \le \delta_0$):** By Lemma 4 (equation (5.2)) and Fubini–Tonelli,
   $$\begin{aligned}
   \Pr(S_N \cap \{N^{-1/K} < d_0 \le \delta_0\}) &\le \frac{1}{8\pi} \int_0^1 \int_{N^{-1/K}}^{\delta_0} \int_{-1}^{1} \left(\frac{9 C_3}{N d_0} e^{-c_5 N \theta_0^2} + 9 C_4 p^{N/2}\right) d\theta_0\, dd_0\, db_0 \\
   &\le \frac{9 C_3}{8\sqrt{\pi c_5}} \frac{1}{N^{3/2}} \log\!\left(\delta_0 N^{1/K}\right) + O(p^{N/2}) \le \frac{C_7}{K} \frac{\log N}{N^{3/2}} + O(p^{N/2}),
   \end{aligned}$$
   where $C_7 := \frac{9 C_3}{8\sqrt{\pi c_5}}$ is independent of $N$ and $K$.

3. **Set 3 ($N^{-1} \le d_0 < N^{-(1 - 1/K)}$):** By the identical integration of (5.2),
   $$\Pr(S_N \cap \{N^{-1} \le d_0 < N^{-(1 - 1/K)}\}) \le \frac{C_7}{N^{3/2}} \log\!\left(\frac{N^{-(1 - 1/K)}}{N^{-1}}\right) + O(p^{N/2}) = \frac{C_7}{K} \frac{\log N}{N^{3/2}} + O(p^{N/2}).$$

4. **Set 4 ($0 < d_0 < N^{-1}$):** Split at $d_0 = N^{-3/2}$. Trivially $\Pr(d_0 < N^{-3/2}) = N^{-3/2} = o(\frac{\log N}{N^{3/2}})$. For $N^{-3/2} \le d_0 < N^{-1}$, since $(u_0, v_0) \in (-1, 1)^2$ has area $4$, Lemma 4 gives
   $$\mathrm{Area}_2(S_N(b_0, d_0, \theta_0)) \le \min\!\left(4,\; \frac{9 C_3}{N d_0} e^{-c_5 N \theta_0^2} + 9 C_4 p^{N/2}\right).$$
   Split the $\theta_0$-integral at $\theta_{\text{cut}} := \sqrt{\frac{2 \log N}{c_5 N}}$:
   - For $|\theta_0| \le \theta_{\text{cut}}$, the integral is at most $4 \cdot 2 \theta_{\text{cut}} = 8 \sqrt{\frac{2 \log N}{c_5 N}}$.
   - For $|\theta_0| > \theta_{\text{cut}}$, we have $e^{-c_5 N \theta_0^2} = e^{-(c_5/2)N\theta_0^2} e^{-(c_5/2)N\theta_0^2} \le N^{-1} e^{-(c_5/2)N\theta_0^2}$, so using $d_0 \ge N^{-3/2}$,
     $$\int_{|\theta_0| > \theta_{\text{cut}}} \frac{9 C_3}{N d_0} e^{-c_5 N \theta_0^2}\, d\theta_0 \le \frac{9 C_3}{N \cdot N^{-3/2} \cdot N} \sqrt{\frac{2\pi}{c_5 N}} = \frac{9 C_3 \sqrt{2\pi / c_5}}{N}.$$
   Integrating over $b_0 \in (0, 1)$ and $d_0 \in [N^{-3/2}, N^{-1})$ yields
   $$\Pr(S_N \cap \{0 < d_0 < N^{-1}\}) \le N^{-3/2} + \frac{1}{8\pi} N^{-1} \left(8 \sqrt{\frac{2 \log N}{c_5 N}} + \frac{9 C_3 \sqrt{2\pi/c_5}}{N} + 18 C_4 p^{N/2}\right) = O\!\left(\frac{\sqrt{\log N}}{N^{3/2}}\right) = o\!\left(\frac{\log N}{N^{3/2}}\right).$$

5. **Set 5 ($N^{-(1 - 1/K)} \le d_0 \le N^{-1/K}$ and $|\theta_0| > K / \sqrt{N}$):** Using the standard Gaussian tail $\int_K^\infty e^{-c_5 t^2}\, dt \le \frac{1}{2 c_5 K} e^{-c_5 K^2} \le \frac{1}{2 c_5} e^{-c_5 K^2}$ in (5.2),
   $$\begin{aligned}
   \Pr(\text{Set 5}) &\le \frac{1}{8\pi} \int_0^1 \int_{N^{-(1-1/K)}}^{N^{-1/K}} \left(2 \int_{K/\sqrt{N}}^{1} \frac{9 C_3}{N d_0} e^{-c_5 N \theta_0^2}\, d\theta_0 + 18 C_4 p^{N/2}\right) dd_0\, db_0 \\
   &\le \frac{9 C_3}{8\pi c_5} e^{-c_5 K^2} \frac{\log N}{N^{3/2}} + O(p^{N/2}).
   \end{aligned}$$

6. **Set 6 ($N^{-(1 - 1/K)} \le d_0 \le N^{-1/K}$, $|\theta_0| \le K / \sqrt{N}$, and $\max(|u_0|, |v_0|) > K / \sqrt{N d_0}$):** By Step 2 of Lemma 3 (backward telescoping of (1.6) from $m_2$ to $0$), every point of $S_N$ with $d_0 \le \delta_0$ satisfies
   $$|u_0| + |v_0| \le 2 \left(|u_{m_2}| + |v_{m_2}| + \alpha \sum_{j=1}^{m_2} g_j |\sin\theta_j|\right).$$
   By Lemma 3(2)–(3), when $|\theta_0| \le K/\sqrt{N}$ and $N$ is sufficiently large, $|\theta_j| \le \frac{5}{4}|\theta_0| + 2300\sqrt{\delta_0/N} + O(m_2\alpha^{m_2}) \le \frac{2 K}{\sqrt{N}}$ for all $0 \le j \le m_2$, and $|u_{m_2}| + |v_{m_2}| \le \sqrt{2(u_{m_2}^2 + v_{m_2}^2)} \le \sqrt{\frac{2 C_3}{N d_0}} + \sqrt{2 C_4} p^{N/4}$. Since $\sum_{j=1}^{m_2} g_j \le \frac{A(1)}{1 - p}$ and $d_0 \le N^{-1/K}$, our choice of $K > 4\sqrt{C_3}$ and large $N$ gives
   $$\max(|u_0|, |v_0|) \le |u_0| + |v_0| \le 2\sqrt{\frac{2 C_3}{N d_0}} + \frac{4\alpha A(1)}{1 - p} \frac{K}{\sqrt{N}} + 2\sqrt{2 C_4} p^{N/4} < \frac{3}{4} \frac{K}{\sqrt{N d_0}} + \frac{1}{4} \frac{K}{\sqrt{N d_0}} = \frac{K}{\sqrt{N d_0}}.$$
   Therefore Set 6 is empty for all sufficiently large $N$, so $\Pr(\text{Set 6}) = 0$.

Summing the bounds for Sets 1–6 gives, for every fixed $K > K_0$,
$$\limsup_{N\to\infty} \frac{N^{3/2}}{\log N} \Pr(S_N \setminus Q_K) \le \frac{2 C_7}{K} + \frac{9 C_3}{8\pi c_5} e^{-c_5 K^2}.$$
Letting $K \to \infty$ establishes (0.1):
$$\lim_{K\to\infty} \limsup_{N\to\infty} \frac{N^{3/2}}{\log N} \Pr(S_N \setminus Q_K) = 0.$$
Combining (0.1) with Zhang and Cui's interior convergence $\lim_{N\to\infty} \frac{N^{3/2}}{\log N} \Pr(S_N \cap Q_K) = C_*(K) \uparrow C_*$, we obtain for every $K > K_0$:
$$C_*(K) \le \liminf_{N\to\infty} \frac{N^{3/2} P_N}{\log N} \le \limsup_{N\to\infty} \frac{N^{3/2} P_N}{\log N} \le C_*(K) + \frac{2 C_7}{K} + \frac{9 C_3}{8\pi c_5} e^{-c_5 K^2}.$$
Sending $K \to \infty$ completes the proof of Theorem 1:
$$\lim_{N\to\infty} \frac{N^{3/2} P_N}{\log N} = C_* = \frac{p (1 - p^2)^4 \sqrt{\pi / a}\,\zeta(3/2)}{64 q (p - p^2)^3} = 0.02275732256\ldots. \qquad \blacksquare$$

---

## 8. Independent Symbolic and Numerical Verification

The companion script `verify_all.py` (with full output recorded in `verification_output.txt`) independently verifies every algebraic identity, constant, and dynamical estimate in the proof:
1. **Symbolic algebraic identities (SymPy):** Exact verification of $r = p^3$, $\alpha = p + p^2$, $\alpha^2 = 5 r$, $A(F(P)) = (p/P)A(P)$, $h(p) - h(p - x) = (r/p)x + \alpha x(p - x)$, $(r + z L)^2 - r^2 m^2 = u^2 L (2 r + z L)$, $(1 + d) - b g \tau = \frac{b + (1+d)P}{b(1+d)+P}$, and $E_n^{(2)} = (u^2 \tau / m)\frac{1 + m}{1 + m + r g \tau}$.
2. **Exact 5D rescaled Jacobian (SymPy + 55-digit mpmath):** Exact symbolic proof in $\mathbb{Q}(b, d, \tilde{u}, \tilde{v}, r)[P, m]$ that $\det J_A = -(1 + d)/P^2$ and $\det J_B = -r^2/(P^3 m)$, hence $|\det DT| = \frac{r^2(1 + d)}{P^5(1 + d')}$, cross-checked directly on the unreduced $5 \times 5$ trigonometric Jacobian to $< 10^{-45}$ across four generic points.
3. **Explicit Lyapunov contraction constants (Lemma 4):** Verified at $\eta_0 = 10^{-8}, \delta_0 = 10^{-11}, k_0 = 40$, giving exact weighted $\ell_1$ contraction factor $\rho = 0.742991 < 0.75$ and Step 6 closure constant $2.181 \times 10^{-7} \ll 1/4$.
4. **Empirical stress-test across 5,798 surviving trajectories and 25,747 trajectory pairs:** Zero violations of Lemmas 1–4 across $d_0 \in [10^{-12}, 1]$, including large gaps $d_0 \in [0.1, 1]$, near-threshold $b_0 \approx p^2$, and horizons up to $N = 800$; max observed $d_{n+1}/d_n = 0.3791 < \alpha$, min observed $\|( \Delta u_m, \Delta v_m )\|_\infty / \|(\Delta u_0, \Delta v_0)\|_\infty = 0.9999955 \gg 2/3$.
5. **High-precision check of $C_*$ (55-digit mpmath):** Closed form matches direct numerical quadrature to $< 10^{-57}$, confirming $C_* = 0.02275732256355348860997\ldots$.

---

## References

1. Physics Commons Problem Proposal **PC-91149** (GitHub issue `#10190`): https://github.com/OpenRSI-Foundation/physics-commons/issues/10190
2. X. Zhang and Z. Cui, *Long collision runs at the stability threshold*, companion repository (pinned commit `6394cc611220fdab4da220e4478ce25515b21703`): https://github.com/DelicateNorman/critical-rebounds/tree/6394cc611220fdab4da220e4478ce25515b21703
3. T. Zhou and L. P. Kadanoff, *Inelastic Collapse of Three Particles*, Phys. Rev. E **54**, 623 (1996): https://arxiv.org/abs/mtrl-th/9604003
4. T. Dolmaire and J. J. L. Velázquez, *Collapse of inelastic hard spheres in dimension $d \ge 2$*: https://arxiv.org/abs/2402.13803v2
5. T. Dolmaire and J. J. L. Velázquez, *Properties of some dynamical systems for three collapsing inelastic particles*: https://arxiv.org/abs/2403.16905v1
