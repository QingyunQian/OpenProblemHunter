# Two-Sided Boundary Resolution and Variational Theory for Sixth-Order Acoustic Dispersion (PC-90216)

## Abstract & Exact Scope of Results

Consider a $1$-periodic binary string of unit tension with contrast $0 < \delta < 1$ and density $w \in \{1 - \delta, 1 + \delta\}$ taking each value on half the unit cell $\mathbb{T} = \mathbb{R}/\mathbb{Z}$. For real Bloch quasimomentum $k$ near $0$, let $\lambda(k) = k^2 + r_1 k^4 + r_2 k^6 + O(k^8)$ be the lowest eigenvalue of $-y'' = \lambda w y$ with $(y, y')(1) = e^{ik}(y, y')(0)$, and set $F = -48 r_1 / \delta^2$. For any integer $N \ge 3$ and any $F \in (1/N^2, 1/(N-1)^2)$, the minimum number of alternating layers on $\mathbb{T}$ feasible at $(F, \delta)$ is $2N$. Problem PC-90216 asks whether a $2N$-layer stack always attains the supremum of $r_2$ over **all** finite stacks with the same $(F, \delta)$, with no upper bound on the layer count $2m$ and no reflection symmetry imposed.

Equivalently, introducing $f \in W^{2,\infty}(\mathbb{T})$ with $\langle f \rangle = 0$ and $u = f'' = (1 - w)/\delta$, one minimizes
$$J[u] := 48^2 \int_{\mathbb{T}} (4 - \delta u)\, f^2 \, dx = 48^2 \int_{\mathbb{T}} \big(4 f^2 + 2\delta f (f')^2\big)\, dx$$
at fixed $F[u] := 48 \int_{\mathbb{T}} (f')^2 \, dx$. We embed all finite binary stacks into the weak-$*$ compact relaxed control set $K := \{u \in L^\infty(\mathbb{T}, [-1, 1]) : \langle u \rangle = 0\}$, and denote the relaxed infimum by $J_{\mathrm{rel}}^*(F, \delta)$.

**Honest Scope Statement.** We do **not** resolve the entire open interval $(1/N^2, 1/(N-1)^2)$ for all $F$; global optimality in the interior away from both endpoints remains open (Section 7 explains the exact structural obstruction: $J^*$ is strictly concave on each open interval, and interior multi-layer critical points satisfying the first-order Pontryagin condition do exist, though all detected ones have positive constrained Morse index). Instead, we prove **three unconditional infinite-dimensional theorems** holding for **every** integer $N \ge 3$ and **every** contrast $\delta \in (0, 1)$, resolving PC-90216 (and the strictly stronger relaxed $L^\infty$ problem) on **both** open boundary neighborhoods of every interval $(1/N^2, 1/(N-1)^2)$:

1. **Theorem 1 (Global Relaxed Existence and Normality — all $F \in (1/N^2, 1/(N-1)^2)$).** For every $\delta \in (0, 1)$ and every $F \in (0, 1)$, the relaxed minimum $J_{\mathrm{rel}}^*(F, \delta)$ is attained in $K$. Moreover, whenever $F \notin \{1/k^2 : k \in \mathbb{N}\}$, **no abnormal extremal exists**: every global (or local) minimizer $u^* \in K$ satisfies the normal Pontryagin necessary condition with switching function $\Phi^* = p^* - \delta (f^*)^2 + 2\mu f^* - \lambda \in C^{1,1}(\mathbb{T})$, where $u^* = -\operatorname{sgn}(\Phi^*)$ a.e. on $\{\Phi^* \ne 0\}$.

2. **Theorem 2 (Unconditional Right-Endpoint Optimality and Exact Cusp Slope).** For every integer $N \ge 3$ and every $\delta \in (0, 1)$, there exists $\varepsilon_+(N, \delta) > 0$ such that for every $F \in (1/N^2,\; 1/N^2 + \varepsilon_+(N, \delta))$, **every** global minimizer of the relaxed problem $J_{\mathrm{rel}}^*(F, \delta)$ over $K$ (and hence every supremizer of $r_2$ over all finite stacks of arbitrarily many layers) is a binary stack with **exactly $2N$ layers**. Furthermore, $J^*(F, \delta)$ has the exact closed-form right-hand derivative
   $$\left.\frac{d J^*}{dF}\right|_{F = (1/N^2)^+} = \frac{1}{N^2}\, K_-\!\big(1 - \cos(2\pi/N),\, \delta\big), \qquad K_-(u, \delta) := 4 + \frac{288 - 8\delta^2}{12 + \sqrt{144 - (72 - 2\delta^2)u}},$$
   with large-$N$ limit $\lim_{N \to \infty} N^2 (dJ^*/dF)|_{(1/N^2)^+} = 16 - \delta^2/3$.

3. **Theorem 3 (Unconditional Left-Endpoint Optimality and Exact Defect-Interaction Curvature).** Fix any integer $N \ge 3$, set $M = N - 1 \ge 2$, and fix any $\delta \in (0, 1)$. There exists $\varepsilon_-(N, \delta) > 0$ such that for every $F \in (1/M^2 - \varepsilon_-(N, \delta),\; 1/M^2)$, **every** global minimizer of the relaxed problem $J_{\mathrm{rel}}^*(F, \delta)$ over $K$ (and hence the supremizer of $r_2$ over all finite stacks) is a binary stack with **exactly $2N$ layers**, obtained by inserting a single light defect near the center of one heavy layer of the uniform $2M$-layer stack. Furthermore, as $\varepsilon = 1/M^2 - F \to 0^+$,
   $$J^*\!\left(\frac{1}{M^2} - \varepsilon,\, \delta\right) = \frac{24}{5 M^4} - \frac{5 + \delta}{M^2}\, \varepsilon + \frac{M^4}{72}\, Q_{0, 0}(M, \delta)\, \varepsilon^2 + O(\varepsilon^3),$$
   where the circulant defect-interaction matrix $Q_{\mathrm{eff}}(M, \delta)$ has exact discrete Fourier eigenvalues $\lambda_0 = -96(1-\delta)/M^3$ and
   $$\lambda_q = \frac{1}{M^3}\, \Lambda\!\big(1 - \cos(2\pi q/M),\, \delta\big) < 0 \qquad (q = 1, \dots, M - 1),$$
   $$\Lambda(u, \delta) := -\frac{192 (6 - \delta)^2 (23 - 5\delta)}{(1 + \delta)^2 u + 1056 - 96\delta - 32\delta^2}.$$
   In particular, $Q_{0, 0}(M, \delta) < 0$ and every pair of distinct defects repels with $Q_{0, k} - Q_{0, 0} > 81 / M^3 > 0$ ($1 \le k \le M - 1$), proving strict concavity of $J^*$ on the left neighborhood of every $1/M^2$ even as $\delta \to 1^-$.

All algebraic, symbolic, exact-rational, transfer-matrix, and asymptotic identities are independently verified in `verify_all.py` (captured in `verification_output.txt`).

---

## 1. Independent Derivation of the Variational Reduction

Let $w \in L^\infty(\mathbb{T})$ be positive, bounded away from zero, with $\langle w \rangle := \int_{\mathbb{T}} w(x)\,dx = 1$. Writing $t = ik$ and $y(x) = e^{tx} \psi(x)$ with $\psi$ $1$-periodic and normalized by $\langle \psi \rangle = 1$, the Bloch problem $-y'' = \lambda w y$ becomes
$$(D + t)^2 \psi = -\lambda(t)\, w \psi, \qquad \lambda(t) = -t^2 + r_1 t^4 - r_2 t^6 + O(t^8),$$
where $D = d/dx$. Integrating over $\mathbb{T}$ yields $\langle (D+t)^2 \psi \rangle = t^2 \langle \psi \rangle = t^2$, hence
$$1 = \big(1 - r_1 t^2 + r_2 t^4 + O(t^6)\big)\, \langle w \psi \rangle.$$
Expanding $\psi = 1 + \sum_{j \ge 1} \psi_j t^j$ with $1$-periodic mean-zero functions $\psi_j$ (justified analytically since the Hill discriminant satisfies $\Delta(\lambda) = 2 - \lambda + c_2 \lambda^2 - c_3 \lambda^3 + O(\lambda^4) = 2\cos k$ with simple isolated zero eigenvalue at $k = 0$), matching powers of $t$ in $(D + t)^2 \psi = (t^2 - r_1 t^4 + r_2 t^6 + \dots) w\psi$ gives:
- Order $t^1$: $\psi_1'' = 0 \implies \psi_1 = 0$.
- Order $t^2$: $\psi_2'' + 1 = w \implies \psi_2 = -v$, where $v \in W^{2,\infty}(\mathbb{T})$ is the unique mean-zero periodic solution of $-v'' = w - 1$.
- Order $t^3$: $\psi_3'' + 2 \psi_2' = 0 \implies \psi_3'' = 2 v' \implies \psi_3' = 2v$ (since $\langle \psi_3' \rangle = 0 = \langle 2v \rangle$).
- Order $t^4$: $\psi_4'' + 2\psi_3' + \psi_2 = w\psi_2 - r_1 w \implies \psi_4'' = -3v - wv - r_1 w$.

From $1 = (1 - r_1 t^2 + r_2 t^4 + O(t^6))(1 + \langle w\psi_2 \rangle t^2 + \langle w\psi_4 \rangle t^4 + O(t^6))$:
- Order $t^2$: $r_1 = \langle w \psi_2 \rangle = -\langle w v \rangle = -\langle (1 - v'') v \rangle = \langle v'' v \rangle = -\langle (v')^2 \rangle =: -A$.
- Order $t^4$: $r_2 = r_1^2 - \langle w \psi_4 \rangle$. Using $w = 1 - v''$ and $\langle \psi_4 \rangle = 0$, integration by parts twice gives
  $$\langle w \psi_4 \rangle = -\langle v'' \psi_4 \rangle = -\langle v \psi_4'' \rangle = \langle v (3v + wv - A w) \rangle = 3 \langle v^2 \rangle + \langle w v^2 \rangle - A \langle w v \rangle = 3\langle v^2 \rangle + \langle w v^2 \rangle - A^2.$$
  Therefore $r_2 = 2 A^2 - 3\langle v^2 \rangle - \langle w v^2 \rangle$.

Now specialize to the binary medium $w = 1 - \delta u$ with $u \in \{-1, +1\}$ (or more generally $u \in [-1, 1]$) and $\langle u \rangle = 0$. Setting $f := v / \delta$ gives $f'' = u$, $\langle f \rangle = 0$, $A = \delta^2 a$ where $a := \langle (f')^2 \rangle$, and
$$3\langle v^2 \rangle + \langle w v^2 \rangle = \delta^2 \langle (4 - \delta u) f^2 \rangle.$$
With $F := 48 a = -48 r_1 / \delta^2$ and $J := 48^2 \langle (4 - \delta u) f^2 \rangle$, we obtain
$$r_1 = -\frac{\delta^2}{48} F, \qquad r_2 = 2 r_1^2 - \frac{\delta^2}{48^2} J.$$
Hence maximizing $r_2$ at fixed $(F, \delta)$ is strictly equivalent to **minimizing $J$** at fixed $(F, \delta)$. Moreover, integrating by parts on $\mathbb{T}$ yields $\langle u f^2 \rangle = \langle f'' f^2 \rangle = -2 \langle f (f')^2 \rangle$, so
$$J[u] = 48^2 \int_{\mathbb{T}} \big(4 f^2 + 2\delta f (f')^2\big)\, dx.$$

This exact reduction is cross-checked in `verify_all.py` Part 1 against direct $O(\lambda^3)$ Hill transfer-matrix trace expansion and alternating-sample moments on 40 random asymmetric rational stacks (4 to 12 layers) with zero discrepancy.

---

## 2. Relaxed Existence, Normality, and Pontryagin Condition (Theorem 1)

Let $B := \{u \in L^\infty(\mathbb{T}) : \|u\|_\infty \le 1\}$ and $K := \{u \in B : \langle u \rangle = 0\}$. Let $T : L^\infty(\mathbb{T}) \to W^{2,\infty}(\mathbb{T})$ denote the bounded linear operator sending any $u \in L^\infty(\mathbb{T})$ to the unique mean-zero periodic solution $f = Tu$ of $f'' = u - \langle u \rangle$. Define smooth ($C^\infty$) polynomial functionals on the Banach space $L^\infty(\mathbb{T})$ by
$$I(u) := \int_{\mathbb{T}} \big(4 (Tu)^2 + 2\delta (Tu)((Tu)')^2\big)\, dx, \qquad G_1(u) := \int_{\mathbb{T}} ((Tu)')^2\, dx - a, \qquad G_2(u) := \int_{\mathbb{T}} u\, dx,$$
where $a = F / 48 \in (0, 1/48)$. On $K = \{u \in B : G_2(u) = 0\}$, we have $F[u] = 48 (G_1(u) + a)$ and $J[u] = 48^2 I(u)$.

### Lemma 2.1 (Existence in the Relaxed Class $K$)
For every $\delta \in (0, 1)$ and $F \in (0, 1)$, the feasible set $K_F := \{u \in K : F[u] = F\}$ is nonempty and weak-$*$ compact in $L^\infty(\mathbb{T})$, and $J$ attains its global minimum $J_{\mathrm{rel}}^*(F, \delta)$ on $K_F$.

*Proof.* Nonemptiness follows either from finite stacks (linearly interpolating the uniform $2N$-layer stack to a single bilayer) or directly from $u = \sqrt{F}\, u_1 \in K$, where $u_1$ is the single equal-width bilayer with $F[u_1] = 1$. Since $L^1(\mathbb{T})$ is separable, $B$ is weak-$*$ compact and metrizable by Banach–Alaoglu. If $u_n \stackrel{*}{\rightharpoonup} u$ in $L^\infty(\mathbb{T})$ with $u_n \in K_F$, then $u \in K$ since $\langle u_n \rangle = 0$. Moreover, $f_n = Tu_n$ satisfies $\|f_n''\|_\infty = \|u_n\|_\infty \le 1$ and $\langle f_n \rangle = \langle f_n' \rangle = 0$, so $\{f_n\}$ is bounded in $W^{2,\infty}(\mathbb{T})$. By Arzelà–Ascoli, every subsequence of $f_n$ has a $C^1(\mathbb{T})$-convergent subsequence, whose limit must be $f = Tu$ by weak-$*$ uniqueness of $f'' = u$. Hence $f_n \to f$ strongly in $C^1(\mathbb{T})$, which implies $F[u_n] = 48 \langle (f_n')^2 \rangle \to F[u]$ and $J[u_n] = 48^2 \langle 4 f_n^2 + 2\delta f_n (f_n')^2 \rangle \to J[u]$. Thus $K_F$ is weak-$*$ compact and $J$ is weak-$*$ continuous on $K_F$, so $J$ attains its minimum on $K_F$. $\square$

### Lemma 2.2 (Fréchet Derivatives on $L^\infty(\mathbb{T})$)
At any $u^* \in K$ with $f^* = T u^*$, define $p^* := T\big(2(4 - \delta u^*) f^*\big) \in W^{2,\infty}(\mathbb{T})$, so that $\langle p^* \rangle = 0$ and
$$(p^*)'' = 2(4 - \delta u^*) f^* - c_0, \qquad c_0 := \langle 2(4 - \delta u^*) f^* \rangle = -2\delta \langle u^* f^* \rangle = 2\delta \langle ((f^*)')^2 \rangle = 2\delta a.$$
Then for every $v \in L^\infty(\mathbb{T})$,
$$D G_2(u^*)[v] = \langle v \rangle, \qquad D G_1(u^*)[v] = -2 \langle f^* v \rangle, \qquad D I(u^*)[v] = \langle (p^* - \delta (f^*)^2) v \rangle + \delta \langle (f^*)^2 \rangle \langle v \rangle.$$

*Proof.* Set $g = Tv$, so $g'' = v - \langle v \rangle$ and $\langle g \rangle = 0$. Then $D G_1(u^*)[v] = 2\langle (f^*)' g' \rangle = -2\langle f^* g'' \rangle = -2\langle f^* (v - \langle v \rangle) \rangle = -2\langle f^* v \rangle$ since $\langle f^* \rangle = 0$. For $I$, note that $I(u) = \langle (4 - \delta(u - \langle u \rangle))(Tu)^2 \rangle$ for all $u \in L^\infty(\mathbb{T})$ by integration by parts on $\mathbb{T}$. Differentiating at $u^* \in K$ gives
$$D I(u^*)[v] = \langle -\delta (v - \langle v \rangle)(f^*)^2 + 2(4 - \delta u^*) f^* g \rangle = -\delta \langle (f^*)^2 v \rangle + \delta \langle (f^*)^2 \rangle \langle v \rangle + \langle ((p^*)'' + c_0) g \rangle.$$
Since $\langle g \rangle = 0$ and $\langle p^* \rangle = 0$, integration by parts twice yields $\langle (p^*)'' g \rangle = \langle p^* g'' \rangle = \langle p^* (v - \langle v \rangle) \rangle = \langle p^* v \rangle$, proving the formula. $\square$

### Lemma 2.3 (Global Absence of Abnormal Extremals)
Let $F \in (0, 1) \setminus \{1/k^2 : k \in \mathbb{N}\}$ and $u^* \in K_F$. Define the convex set
$$C := \Big\{ \big(D G_1(u^*)[u - u^*],\; D G_2(u^*)[u - u^*]\big) \;:\; u \in B \Big\} \subset \mathbb{R}^2.$$
Then $0 \in \operatorname{int}(C)$.

*Proof.* Suppose to the contrary that $0 \notin \operatorname{int}(C)$. Since $C \subset \mathbb{R}^2$ is convex and $0 \in C$, by the Separating Hyperplane Theorem in $\mathbb{R}^2$ there exists $(\alpha, \beta) \in \mathbb{R}^2 \setminus \{(0, 0)\}$ such that
$$\alpha D G_1(u^*)[u - u^*] + \beta D G_2(u^*)[u - u^*] = \langle -2\alpha f^* + \beta,\, u - u^* \rangle \ge 0 \qquad \forall u \in B.$$
If $\alpha = 0$, then $\beta \ne 0$ and $\beta \langle u - u^* \rangle \ge 0$ for all $u \in B$, which is impossible because $\langle u^* \rangle = 0$ while $\langle B \rangle = [-1, 1]$. Thus $\alpha \ne 0$. Dividing by $2|\alpha|$ and setting $c := \beta / (2\alpha)$, we have either $\langle f^* - c,\, u - u^* \rangle \le 0$ for all $u \in B$ (Case 1) or $\langle f^* - c,\, u - u^* \rangle \ge 0$ for all $u \in B$ (Case 2).

- **Case 1 ($\langle f^* - c, u - u^* \rangle \le 0$ for all $u \in B$):** Testing pointwise on measurable subsets of $\mathbb{T}$ gives $u^* = +1$ a.e. on $\{f^* > c\}$ and $u^* = -1$ a.e. on $\{f^* < c\}$. On $\{f^* = c\}$, Stampacchia's lemma for $f^* \in W^{2,\infty}(\mathbb{T})$ gives $(f^*)' = 0$ and $u^* = (f^*)'' = 0$ a.e. Multiplying $u^* = (f^*)''$ by $(f^* - c)$ and integrating over $\mathbb{T}$ yields
  $$-\frac{F}{48} = -\int_{\mathbb{T}} ((f^*)')^2 \, dx = \int_{\mathbb{T}} (f^* - c)(f^*)'' \, dx = \int_{\mathbb{T}} |f^* - c| \, dx \ge 0,$$
  contradicting $F > 0$.

- **Case 2 ($\langle f^* - c, u - u^* \rangle \ge 0$ for all $u \in B$):** Here $u^* = -1$ a.e. on $\{f^* > c\}$, $u^* = +1$ a.e. on $\{f^* < c\}$, and (by Stampacchia's lemma) $(f^*)' = u^* = 0$ a.e. on $\{f^* = c\}$. Consider the Lipschitz function
  $$E(x) := \frac{1}{2} ((f^*)'(x))^2 + |f^*(x) - c|.$$
  Differentiating a.e. on $\mathbb{T}$ gives $E' = (f^*)'(f^*)'' + \operatorname{sgn}(f^* - c)(f^*)' = 0$ a.e. on $\{f^* > c\}$, $\{f^* < c\}$, and $\{f^* = c\}$. Hence $E(x) \equiv E_0$ is constant on $\mathbb{T}$. Since $F > 0$, $f^*$ is non-constant, so $E_0 > 0$. Whenever $f^*(x) = c$, we have $|(f^*)'(x)| = \sqrt{2 E_0} > 0$, so $\{f^* = c\}$ consists of isolated transverse crossings and $(f^*)'' = -\operatorname{sgn}(f^* - c)$ a.e. Between consecutive crossings of $c$, each positive arch ($f^* > c$, $f'' = -1$) has exact length $2\sqrt{2 E_0}$ and each negative arch ($f^* < c$, $f'' = +1$) also has exact length $2\sqrt{2 E_0}$. Periodicity on $\mathbb{T}$ forces $4 k \sqrt{2 E_0} = 1$ for some positive integer $k$, so $f^* - c$ is a translate of the uniform $2k$-layer Euler spline $f_k$ (which has mean zero, forcing $c = 0$), and therefore $F = F[u^*] = 1/k^2$, contradicting $F \notin \{1/k^2 : k \in \mathbb{N}\}$.

Both cases are impossible, so $0 \in \operatorname{int}(C)$. $\square$

### Proof of Theorem 1 (Normal Pontryagin Minimum Principle)
Existence in $K_F$ is Lemma 2.1. Let $u^* \in K_F$ be any local (or global) minimizer of $I$ on $K_F$ with $F \notin \{1/k^2 : k \in \mathbb{N}\}$. By Lemma 2.3, there exist $u_1, u_2, u_3 \in B$ whose derivative images $w_j := (DG_1(u^*)[u_j - u^*], DG_2(u^*)[u_j - u^*]) \in \mathbb{R}^2$ ($j=1,2,3$) satisfy $0 \in \operatorname{int}\operatorname{conv}\{w_1, w_2, w_3\}$. Hence there exist $\alpha_1, \alpha_2, \alpha_3 > 0$ with $\sum_{j=1}^3 \alpha_j = 1$ and $\sum_{j=1}^3 \alpha_j w_j = 0$, and the $2 \times 2$ matrix $[w_1 - w_3 \;\; w_2 - w_3]$ is invertible.

We claim that the convex set
$$K_3 := \Big\{ \big(D I(u^*)[u - u^*],\; D G_1(u^*)[u - u^*],\; D G_2(u^*)[u - u^*]\big) \;:\; u \in B \Big\} \subset \mathbb{R}^3$$
does not intersect the open negative ray $\{(z, 0, 0) : z < 0\}$. Suppose for contradiction that some $u_0 \in B$ satisfies $DI(u^*)[u_0 - u^*] < 0$ and $DG_1(u^*)[u_0 - u^*] = DG_2(u^*)[u_0 - u^*] = 0$. Fix $\varepsilon > 0$ small enough that
$$DI(u^*)[u_0 - u^*] + \varepsilon \sum_{j=1}^3 \alpha_j DI(u^*)[u_j - u^*] < 0.$$
For $(t, r_1, r_2) \in \mathbb{R}^3$ near $0$ with $t \ge 0$, set
$$u(t, r_1, r_2) := u^* + t(u_0 - u^*) + t\varepsilon\big((\alpha_1 + r_1)(u_1 - u^*) + (\alpha_2 + r_2)(u_2 - u^*) + (\alpha_3 - r_1 - r_2)(u_3 - u^*)\big).$$
For $t > 0$ and $|r_1|, |r_2|$ sufficiently small, the convex combination weights are all positive and sum to $1$, so $u(t, r_1, r_2) \in B$. Define $\tilde{\phi}(t, r_1, r_2) := t^{-1}(G_1(u(t, r_1, r_2)), G_2(u(t, r_1, r_2)))$ for $t > 0$, extended smoothly to $t = 0$ via Taylor's theorem since $G_1, G_2$ are polynomial functionals vanishing at $u^*$. Then $\tilde{\phi}(0, 0, 0) = 0$ and $\partial_{(r_1, r_2)} \tilde{\phi}(0, 0, 0) = \varepsilon [w_1 - w_3 \;\; w_2 - w_3]$ is invertible. By the 2-variable Implicit Function Theorem, there exist smooth $r_1(t), r_2(t)$ with $r_j(0) = 0$ such that $u(t) := u(t, r_1(t), r_2(t)) \in K_F$ for all sufficiently small $t > 0$, while
$$\left.\frac{d}{dt} I(u(t))\right|_{t=0^+} = DI(u^*)[u_0 - u^*] + \varepsilon \sum_{j=1}^3 \alpha_j DI(u^*)[u_j - u^*] < 0,$$
contradicting local optimality of $u^*$.

Thus $\operatorname{cone}(K_3)$ and $\{(z, 0, 0) : z < 0\}$ are disjoint convex sets in $\mathbb{R}^3$. By finite-dimensional hyperplane separation, there exists $(\lambda_0, -\mu, -\tilde{\lambda}) \in \mathbb{R}^3 \setminus \{0\}$ with $\lambda_0 \ge 0$ such that
$$\lambda_0 DI(u^*)[u - u^*] - \mu DG_1(u^*)[u - u^*] - \tilde{\lambda} DG_2(u^*)[u - u^*] \ge 0 \qquad \forall u \in B.$$
If $\lambda_0 = 0$, then $(-\mu, -\tilde{\lambda}) \ne (0, 0)$ would separate $0$ from $C$, contradicting Lemma 2.3. Hence $\lambda_0 > 0$; dividing by $\lambda_0$ and setting $\lambda := \tilde{\lambda}/\lambda_0 - \delta \langle (f^*)^2 \rangle$, Lemma 2.2 yields
$$\int_{\mathbb{T}} \Phi^*(x)\, (u(x) - u^*(x)) \, dx \ge 0 \qquad \forall u \in B,$$
where $\Phi^*(x) := p^*(x) - \delta (f^*(x))^2 + 2\mu f^*(x) - \lambda \in W^{2,\infty}(\mathbb{T}) \subset C^{1,1}(\mathbb{T})$. Testing $u = \pm 1$ on arbitrary measurable subsets yields $u^*(x) = -1$ a.e. on $\{\Phi^* > 0\}$ and $u^*(x) = +1$ a.e. on $\{\Phi^* < 0\}$. $\square$

---

## 3. Relaxed $W^{2,\infty}(\mathbb{T})$ Arc Inequality and Automatic Strong $L^2$ Stability

To control arbitrary global minimizers $u_k \in K$ near the uniform endpoints $F = 1/M^2$, we extend the proposer's arc-comparison inequality from finite stacks to the entire relaxed space $K$ and prove uniqueness of the equality case in $K$.

### Lemma 3.1 (Relaxed Arc Inequality and Uniqueness at $F = 1/M^2$)
For every $u \in K$ with $F[u] > 0$ and every $\delta \in (0, 1)$,
$$J[u] \ge \frac{24}{5} F[u]^2.$$
Equality holds if and only if $F[u] = 1/M^2$ for some integer $M \ge 1$ and $u$ is a translate of the uniform $2M$-layer binary stack $u_M$.

*Proof.* Set $f = Tu \in W^{2,\infty}(\mathbb{T})$, $s = |f'|$, $a = F[u]/48 > 0$, $L = \sqrt{12a} = \sqrt{F[u]}/2$, and define
$$V(y) := 4y^2 - 2\delta a y + \frac{24}{5} a^2 = 4\left(y - \frac{\delta a}{4}\right)^2 + \left(\frac{24}{5} - \frac{\delta^2}{4}\right) a^2, \qquad W(y) := 2\delta y - \frac{48}{5} a.$$
Note that $\min_{y \in \mathbb{R}} V(y) \ge \frac{91}{20} a^2 > 0$. Since $\langle f \rangle = 0$, $\langle s^2 \rangle = a$, and $\langle u f^2 \rangle = -2 \langle f s^2 \rangle$,
$$\frac{J[u] - \frac{24}{5} F[u]^2}{48^2} = \int_{\mathbb{T}} \big(V(f(x)) + W(f(x))\, s(x)^2\big)\, dx.$$
Partition $\mathbb{T}$ into the closed critical set $K_0 := \{x \in \mathbb{T} : f'(x) = 0\}$ and the open set $U := \{x \in \mathbb{T} : f'(x) \ne 0\} = \bigsqcup_{j \in \mathcal{J}} I_j$, a countable disjoint union of maximal open arcs $I_j$ of lengths $\ell_j$, with $|K_0| + \sum_{j \in \mathcal{J}} \ell_j = 1$. On $K_0$, $s = 0$, so
$$\int_{K_0} (V(f) + W(f) s^2)\, dx \ge \frac{91}{20} a^2 |K_0|.$$
On each arc $I_j$, $f$ is strictly monotone between endpoints where $f' = 0$; reversing orientation if necessary, $f$ increases from $m_j$ to $M_j$ over $[0, \ell_j]$. Since $|f''| \le 1$ a.e. and $f'(0) = f'(\ell_j) = 0$, integrating $2 f' f'' \le 2 f'$ from $0$ and $-2 f' f'' \le 2 f'$ from $\ell_j$ gives the height-parameterized speed bound
$$0 < s(y) \le s_0(y) := \sqrt{2 \min(y - m_j,\, M_j - y)} \qquad \forall y \in (m_j, M_j).$$
The fastest traversal $s_0$ has duration $T_j := \int_{m_j}^{M_j} dy/s_0(y) = 2\sqrt{M_j - m_j} \le \ell_j$. Set $b_j := (M_j + m_j)/2$ and $t_j := T_j^2 / 12$, so $M_j = b_j + 3 t_j / 2$. Changing variables from $x \in I_j$ to $y = f(x) \in (m_j, M_j)$ (valid since $f$ is strictly increasing and $C^1$ with $f' > 0$ on $I_j$),
$$\int_{I_j} (V(f) + W(f) s^2)\, dx = \int_{m_j}^{M_j} \left(\frac{V(y)}{s(y)} + W(y) s(y)\right) dy.$$
Comparing with $s_0$:
- Since $V(y) \ge \frac{91}{20} a^2 > 0$ and $1/s(y) - 1/s_0(y) \ge 0$, we have $\int_{m_j}^{M_j} V(y)(1/s - 1/s_0)\,dy \ge \frac{91}{20} a^2 (\ell_j - T_j)$.
- Where $W(y) \le 0$, $W(y)(s(y) - s_0(y)) \ge 0$. Where $W(y) > 0$, $W(y)(s(y) - s_0(y)) \ge -W_+(y) s_0(y)$.

By exact integration on the symmetric fastest traversal (verified symbolically in `verify_all.py` Part 2),
$$D_j := \frac{1}{T_j} \int_{m_j}^{M_j} \left(\frac{V(y)}{s_0(y)} + W(y) s_0(y)\right) dy = 4 b_j^2 + 2\delta b_j (t_j - a) + \frac{24}{5}(t_j - a)^2 \ge 3 b_j^2 + \frac{19}{5}(t_j - a)^2,$$
while the positive-part loss $R_j := \frac{1}{T_j} \int_{m_j}^{M_j} W_+(y) s_0(y)\, dy$ satisfies (using $\langle (y - b_j)_+ s_0^2 \rangle_0 = 3 t_j^2 / 10$ and $W_+(y) \le 2\delta (b_j - \frac{24 a}{5\delta})_+ + 2\delta (y - b_j)_+$):
$$R_j \le 2\delta t_j \left(b_j - \frac{24 a}{5\delta}\right)_+ + \frac{3}{5}\delta t_j^2.$$
By the three-case elementary estimate:
- If $M_j \le \frac{24 a}{5\delta}$, then $R_j = 0$, so $D_j - R_j \ge 3 b_j^2 + \frac{19}{5}(t_j - a)^2$.
- If $t_j \ge 2a$, then $3 b_j^2 - 2\delta |b_j| t_j \ge -t_j^2/3$ and $(t_j - a)^2 \ge t_j^2/4$, so $D_j - R_j \ge (\frac{19}{20} - \frac{1}{3} - \frac{3}{5}) t_j^2 = \frac{1}{60} t_j^2 \ge \frac{1}{60}(t_j - a)^2$.
- Otherwise $M_j > \frac{24 a}{5\delta} > \frac{24 a}{5}$ and $t_j < 2a$, so $b_j = M_j - \frac{3}{2} t_j > \frac{24}{5} a - 3a = \frac{9}{5} a > \frac{9}{10} t_j$, whence $3 b_j^2 - 2 b_j t_j - \frac{3}{5} t_j^2 > \frac{3}{100} t_j^2 > 0$, leaving $D_j - R_j \ge \frac{19}{5}(t_j - a)^2$.

In all cases $D_j - R_j \ge \frac{1}{60}(t_j - a)^2 = \frac{a^2}{60}((T_j/L)^2 - 1)^2 \ge 0$. Summing over $K_0$ and all $j \in \mathcal{J}$ (absolutely convergent since all terms are bounded below by nonnegative quantities) gives
$$\frac{J[u] - \frac{24}{5} F[u]^2}{48^2} \ge \frac{91}{20} a^2 \left(1 - \sum_{j \in \mathcal{J}} T_j\right) + \frac{a^2}{60} \sum_{j \in \mathcal{J}} T_j \left(\left(\frac{T_j}{L}\right)^2 - 1\right)^2 \ge 0.$$
Now suppose equality holds: $J[u] = \frac{24}{5} F[u]^2$. Then $1 - \sum_{j \in \mathcal{J}} T_j = 0$ and $T_j = L$ for every $j \in \mathcal{J}$. Hence $|K_0| = 0$, $\ell_j = T_j = L$ for every $j$, and $\mathcal{J}$ is finite of cardinality $1/L$. Moreover, on each arc $I_j$, $\int_{m_j}^{M_j} (1/s(y) - 1/s_0(y))\,dy = \ell_j - T_j = 0$ with $0 < s \le s_0$ continuous, forcing $s(y) \equiv s_0(y)$ on $I_j$. Thus $f'' = +1$ a.e. on the accelerating half-arc and $f'' = -1$ a.e. on the decelerating half-arc of each $I_j$. Since $t_j = a$ implies $D_j = 4 b_j^2$ and $M_j \le \frac{24}{5} a$ whenever $b_j = 0$ (indeed $b_j$ must vanish, since if $R_j = 0$ then $4 b_j^2 = 0$, while the case $M_j > \frac{24a}{5\delta}, t_j = a < 2a$ gave $D_j - R_j > \frac{3}{100} a^2 > 0$), every arc has midpoint $b_j = 0$ and spans $[-L^2/8, +L^2/8]$. Consecutive arcs must therefore alternate increasing and decreasing, so $1/L = 2M$ is an even positive integer ($F = 4 L^2 = 1/M^2$), adjacent half-arcs meeting at each extremum carry the same sign of $f''$, and $u = f''$ is a translate of the uniform $2M$-layer binary stack $u_M$. $\square$

### Lemma 3.2 (Strong $L^2$ Convergence of Minimizers near $F = 1/M^2$)
Fix an integer $M \ge 1$ and $\delta \in (0, 1)$. Let $F_k \to 1/M^2$ ($F_k \in (0, 1)$) and let $u_k \in K_{F_k}$ satisfy $J[u_k] = J_{\mathrm{rel}}^*(F_k, \delta)$. Then, after translating each $u_k$ on $\mathbb{T}$, we have $u_k \to u_M$ strongly in $L^2(\mathbb{T})$ and $f_k = Tu_k \to f_M$ strongly in $W^{2,2}(\mathbb{T}) \hookrightarrow C^1(\mathbb{T})$.

*Proof.* We first note $\limsup_{k \to \infty} J_{\mathrm{rel}}^*(F_k, \delta) \le \frac{24}{5 M^4}$: for $F_k > 1/M^2$, smoothly perturbing the widths of $u_M$ yields stacks in $K_{F_k}$ converging in $L^1$ to $u_M$; for $F_k < 1/M^2$, inserting a single tiny light layer of width $w_k \to 0^+$ at the center of one heavy layer of $u_M$ (shortening the $M$ light layers by $w_k/M$) yields $2(M+1)$-layer stacks in $K_{F_k}$ converging in $L^1$ to $u_M$. By weak-$*$ continuity of $J$, in both cases $\limsup J[u_k] \le J[u_M] = \frac{24}{5 M^4}$.

Now pass to any subsequence of $\{u_k\}$. By weak-$*$ compactness of $K$, a further subsequence satisfies $u_k \stackrel{*}{\rightharpoonup} \bar{u} \in K$, and by weak-$*$ continuity $F[\bar{u}] = 1/M^2$ and $J[\bar{u}] = \lim J[u_k] \le \frac{24}{5 M^4} = \frac{24}{5} F[\bar{u}]^2$. By Lemma 3.1, $\bar{u}$ must be a translate of $u_M$; choosing translations $\tau_k \in \mathbb{T}$ so that the translated limit equals $u_M$ (in fact, minimizing $\|u_k(\cdot + \tau) - u_M\|_{L^2}$ over $\tau \in \mathbb{T}$ selects translations for the full sequence without passing to subsequences), we have $u_k \stackrel{*}{\rightharpoonup} u_M$. Because $|u_M| = 1$ a.e. and $|u_k| \le 1$ a.e.,
$$\|u_k - u_M\|_{L^2(\mathbb{T})}^2 = \int_{\mathbb{T}} (u_k^2 - 2 u_k u_M + u_M^2)\, dx \le 2 \int_{\mathbb{T}} (1 - u_k u_M)\, dx \longrightarrow 2 \int_{\mathbb{T}} (1 - u_M^2)\, dx = 0.$$
Since $T: L^2(\mathbb{T}) \to W^{2,2}(\mathbb{T})$ is bounded and $W^{2,2}(\mathbb{T}) \hookrightarrow C^1(\mathbb{T})$, we obtain $f_k \to f_M$ in $C^1(\mathbb{T})$. $\square$

---

## 4. Exact Switching Function at $u_M$ and Bang-Bang Localization

Let $u_M$ be the centered uniform $2M$-layer binary stack, with light layers ($u_M = +1$) of width $\frac{1}{2M}$ centered at $\frac{r}{M}$ and heavy layers ($u_M = -1$) of width $\frac{1}{2M}$ centered at $c_r := \frac{r}{M} + \frac{1}{2M}$ ($r = 0, \dots, M - 1$), and $2M$ interfaces $x_i := \frac{i}{2M} + \frac{1}{4M}$ ($i = 0, \dots, 2M - 1$).

### Lemma 4.1 (Exact Switching Function $\Phi_M$)
On each layer of $u_M$, introduce the local coordinate $t \in [-1, 1]$ via $x = x_{\mathrm{center}} + \frac{t}{4M}$. Then $f_M(t) = \frac{t^2 - 1}{32 M^2}$ on light layers and $f_M(t) = \frac{1 - t^2}{32 M^2}$ on heavy layers, with $a_M = \frac{1}{48 M^2}$. For any $\mu \in \mathbb{R}$, set $K := 48 M^2 \mu$ and normalize $\lambda$ so that $\Phi_M := p_M - \delta f_M^2 + 2\mu f_M - \lambda$ vanishes at all $2M$ interfaces ($t = \pm 1$). Then:
$$\Phi_L(t) = \frac{1 - t^2}{768 M^4}\Big[5 - \delta - K - (1 - \delta) t^2\Big] \qquad (\text{light layer}),$$
$$\Phi_H(t) = \frac{1 - t^2}{768 M^4}\Big[K - 5 - \delta + (1 + \delta) t^2\Big] \qquad (\text{heavy layer}).$$
In particular, with $d/dx = 4M\, d/dt$:
1. At every interface, $|\Phi_M'(x_i)| = \frac{K - 4}{96 M^3}$ (with $\Phi_M' > 0$ at light-to-heavy interfaces and $\Phi_M' < 0$ at heavy-to-light interfaces whenever $K > 4$).
2. If $K > 5 + \delta$, then $\Phi_L(t) < 0$ strictly on $(-1, 1)$ and $\Phi_H(t) > 0$ strictly on $(-1, 1)$, so $\Phi_M$ has **exactly $2M$ simple transverse zeros** at the interfaces $x_i$.
3. If $K = 5 + \delta$ (i.e., $\mu = \mu_M^{\mathrm{crit}} := \frac{5 + \delta}{48 M^2}$), then:
   $$\Phi_L(t) = -\frac{(1 - t^2)\big(2\delta + (1 - \delta) t^2\big)}{768 M^4} < 0 \quad \forall t \in (-1, 1),$$
   $$\Phi_H(t) = +\frac{(1 + \delta)\, t^2 (1 - t^2)}{768 M^4} \ge 0 \quad \forall t \in (-1, 1),$$
   with simple transverse zeros at all $2M$ interfaces ($|\Phi_M'(x_i)| = \frac{1 + \delta}{96 M^3} > 0$) and strict quadratic tangencies at the $M$ heavy centers $c_r$, where $\Phi_M(c_r) = \Phi_M'(c_r) = 0$ and $\Phi_M''(c_r) = \frac{1 + \delta}{24 M^2} > 0$.
4. If $K < 5 + \delta$, then $\Phi_H(0) = \frac{K - 5 - \delta}{768 M^4} < 0$.

*Proof.* On each layer, $p_M''(x) = 2(4 - \delta u_M) f_M(x) - 2\delta a_M$, so $\frac{d^2 p_M}{dt^2} = \frac{1}{16 M^2}(2(4 - \delta u_M) f_M(t) - \frac{\delta}{24 M^2})$. Integrating twice with even symmetry $p_M'(0) = 0$ on each layer and checking continuity $p_L'(1) + p_H'(1) = 0$ yields the unique $C^1$ periodic solution (verified symbolically in `verify_all.py` Part 3). Adding $-\delta f_M^2 + 2\mu f_M$ and choosing $\lambda$ so that $\Phi_M(\pm 1) = 0$ gives the exact polynomials above. Claims 1–4 follow by direct inspection using $0 < \delta < 1$. $\square$

### Lemma 4.2 (Strict-Convexity Bang-Bang Localization at $K_\infty = 5 + \delta$)
Fix $M \ge 1$ and $\delta \in (0, 1)$. Suppose $u_k \in K_{F_k}$ is a sequence of normal Pontryagin extremals (Theorem 1) with $F_k \to 1/M^2$, $u_k \to u_M$ in $L^2(\mathbb{T})$, and switching functions $\Phi_k = p_k - \delta f_k^2 + 2\mu_k f_k - \lambda_k$. Then:
1. $\liminf_{k \to \infty} 48 M^2 \mu_k \ge 5 + \delta$.
2. If along a subsequence either $48 M^2 \mu_k \to K_\infty \in (5 + \delta, +\infty)$ or $|\mu_k| + |\lambda_k| \to \infty$, then for all sufficiently large $k$ in that subsequence, $\Phi_k$ has **exactly $2M$ simple zeros** on $\mathbb{T}$ and $u_k$ is a **$2M$-layer binary stack**.
3. If along a subsequence $48 M^2 \mu_k \to 5 + \delta$, then for all sufficiently large $k$ in that subsequence, $u_k$ is **strictly bang-bang** ($|u_k| = 1$ a.e.) and lies in the $4M$-parameter family of binary stacks obtained from $u_M$ by shifting the $2M$ interfaces by $o(1)$ and inserting at most **one** contiguous light interval of width $w_{r, k} \ge 0$ ($w_{r, k} \to 0$) at offset $s_{r, k} \to 0$ from the center $c_r$ inside each heavy layer $r = 0, \dots, M - 1$.

*Proof.* Since $u_k \to u_M$ in $L^2(\mathbb{T})$, we have $f_k \to f_M$ and $p_k \to p_M$ strongly in $W^{2,2}(\mathbb{T}) \hookrightarrow C^1(\mathbb{T})$. Set $s_k := \sqrt{1 + \mu_k^2 + \lambda_k^2} \ge 1$ and pass to a subsequence so $(1/s_k, \mu_k/s_k, \lambda_k/s_k) \to (\alpha_0, \alpha_1, \alpha_2) \in S^2$ with $\alpha_0 \ge 0$. Then $\tilde{\Phi}_k := \Phi_k / s_k \to \tilde{\Phi}_\infty := \alpha_0 (p_M - \delta f_M^2) + 2\alpha_1 f_M - \alpha_2$ in $C^1(\mathbb{T})$. Because $u_k = -\operatorname{sgn}(\tilde{\Phi}_k)$ a.e. where $\tilde{\Phi}_k \ne 0$ and $u_k \to u_M$ in $L^2(\mathbb{T})$, we must have $\tilde{\Phi}_\infty \le 0$ on every light layer of $u_M$ and $\tilde{\Phi}_\infty \ge 0$ on every heavy layer of $u_M$.

- If $\alpha_0 = 0$, then $\tilde{\Phi}_\infty = 2\alpha_1 f_M - \alpha_2$ with $\alpha_1^2 + \alpha_2^2 = 1$. Since $f_M < 0$ on light layers and $f_M > 0$ on heavy layers with $f_M = 0$ at interfaces, sign compatibility forces $\alpha_1 > 0$ and $\alpha_2 = 0$, so $\tilde{\Phi}_\infty = 2 f_M$, which has exactly $2M$ simple transverse zeros at the interfaces $x_i$ ($|f_M'(x_i)| = \frac{1}{4M} > 0$) and is bounded strictly away from zero elsewhere. By $C^1$ convergence $\tilde{\Phi}_k \to 2 f_M$, for all large $k$, $\tilde{\Phi}_k$ has exactly $2M$ simple zeros, proving Claim 2 in the unbounded-multiplier case.
- If $\alpha_0 > 0$, then $(\mu_k, \lambda_k) \to (\mu_\infty, \lambda_\infty)$ and $\Phi_k \to \Phi_\infty$ in $C^1(\mathbb{T})$, where $\Phi_\infty$ vanishes at all $2M$ interfaces and therefore coincides with $\Phi_M$ from Lemma 4.1 at $K_\infty = 48 M^2 \mu_\infty$. By Lemma 4.1(4), $K_\infty < 5 + \delta$ would give $\Phi_\infty(c_r) < 0$, forcing $u_k = +1$ near $c_r$ and contradicting $u_k \to u_M = -1$ there; this proves Claim 1. If $K_\infty > 5 + \delta$, Lemma 4.1(2) gives exactly $2M$ simple transverse zeros for $\Phi_\infty$, so $C^1$ convergence $\Phi_k \to \Phi_\infty$ forces $\Phi_k$ to have exactly $2M$ simple zeros for large $k$, completing Claim 2.
- Finally, suppose $K_\infty = 5 + \delta$, so $\Phi_k \to \Phi_M^{\mathrm{crit}}$ in $C^1(\mathbb{T})$. Choose $\eta \in (0, \frac{1}{16 M})$ small enough that the closed balls $B(x_i, \eta)$ ($i = 0, \dots, 2M-1$) and $B(c_r, \eta)$ ($r = 0, \dots, M-1$) are pairwise disjoint and on each $B(x_i, \eta)$, $|(\Phi_M^{\mathrm{crit}})'| \ge \frac{1 + \delta}{192 M^3} > 0$. Outside the union of these $3M$ balls, $|\Phi_M^{\mathrm{crit}}|$ is bounded strictly below by a positive constant (Lemma 4.1(3)), so for large $k$, $\Phi_k$ has strict constant sign there and $u_k = u_M$ a.e. Inside each $B(x_i, \eta)$, $C^1$ convergence gives $|\Phi_k'| > 0$, so $\Phi_k$ has **exactly one** simple zero $\tilde{x}_{i, k} \in B(x_i, \eta)$ with $\tilde{x}_{i, k} \to x_i$.

  Now examine each heavy-center ball $B(c_r, \eta)$. Because $f_k, p_k \in W^{2,\infty}(\mathbb{T})$, $\Phi_k \in C^{1,1}(\mathbb{T})$ has weak second derivative a.e. given by
  $$\Phi_k''(x) = \big(8 - 4\delta u_k(x)\big) f_k(x) - 2\delta (f_k'(x))^2 + 2\mu_k u_k(x) - 2\delta a_k = \big(2\mu_k - 4\delta f_k(x)\big) u_k(x) + 8 f_k(x) - 2\delta (f_k'(x))^2 - 2\delta a_k.$$
  As $x \to c_r$ and $k \to \infty$, we have $f_k(x) \to \frac{1}{32 M^2}$, $f_k'(x) \to 0$, $a_k \to \frac{1}{48 M^2}$, and $\mu_k \to \frac{5 + \delta}{48 M^2}$. Hence the coefficient of $u_k(x)$ satisfies
  $$2\mu_k - 4\delta f_k(x) \longrightarrow \frac{5 + \delta}{24 M^2} - \frac{4\delta}{32 M^2} = \frac{10 - 4\delta}{48 M^2} > 0.$$
  Shrinking $\eta > 0$ if necessary, for all large $k$ and all $x \in B(c_r, \eta)$ we have $2\mu_k - 4\delta f_k(x) > 0$. Since $u_k(x) \ge -1$ a.e. (even for arbitrary relaxed controls in $K$!), substituting $u_k(x) = -1$ gives the uniform pointwise lower bound
  $$\Phi_k''(x) \ge (8 + 4\delta) f_k(x) - 2\delta (f_k'(x))^2 - 2\mu_k - 2\delta a_k \longrightarrow \frac{12 + 6\delta - 10 - 2\delta - 2\delta}{48 M^2} = \frac{1 + \delta}{24 M^2} > 0.$$
  Therefore, for all sufficiently large $k$, $\Phi_k''(x) \ge \frac{1 + \delta}{48 M^2} > 0$ for a.e. $x \in B(c_r, \eta)$, so **$\Phi_k$ is strictly convex on $B(c_r, \eta)$**. Because $\Phi_k > 0$ at both endpoints of $B(c_r, \eta)$, the sublevel set $\{x \in B(c_r, \eta) : \Phi_k(x) \le 0\}$ is either empty, a single point (measure zero), or a single closed interval $[c_{r, k}^-, c_{r, k}^+] \subset B(c_r, \eta)$ of length $w_{r, k} > 0$ on whose interior $\Phi_k < 0$. In particular, $\{\Phi_k = 0\}$ has measure zero on $\mathbb{T}$, so $u_k = -\operatorname{sgn}(\Phi_k)$ is strictly bang-bang everywhere, and since $\Phi_k \to \Phi_M^{\mathrm{crit}}$ uniformly with unique zero $c_r$ in $B(c_r, \eta)$, we have $c_{r, k}^\pm \to c_r$, so $w_{r, k} \to 0$ and the relative offset $s_{r, k} \to 0$. $\square$

---

## 5. Exact Universal Bloch-Fourier Second Variation

In light of Lemma 4.2(3), parameterize the $4M$-layer neighborhood of $u_M$ by $(w, s, a, b) \in \mathbb{R}_{\ge 0}^M \times \mathbb{R}^M \times \mathbb{R}^M \times \mathbb{R}^M$ where the $r$-th period ($r = 0, \dots, M - 1$) consists of four alternating widths:
$$\underbrace{\frac{1}{2M} + a_r}_{\text{light}}, \qquad \underbrace{\frac{1}{4M} + \frac{b_r}{2} + s_r}_{\text{heavy (left)}}, \qquad \underbrace{w_r}_{\text{light defect}}, \qquad \underbrace{\frac{1}{4M} + \frac{b_r}{2} - s_r}_{\text{heavy (right)}},$$
subject to $\sum_{r=0}^{M-1} (a_r + w_r) = 0$ and $\sum_{r=0}^{M-1} b_r = 0$. (Whenever $w_r = 0$, the two adjacent heavy sublayers merge into $\frac{1}{2M} + b_r$ independently of $s_r$, and we set $s_r = 0$.)

Define the critical Lagrangian
$$\mathcal{L}_M(w, s, a, b) := J(w, s, a, b) - \frac{5 + \delta}{M^2}\, F(w, s, a, b).$$
At $s = 0$, the uniform $2M$-layer stack is invariant under cyclic shifts $r \mapsto r + 1 \pmod M$, so the Hessian of $(F, J, \mathcal{L}_M)$ at $(0, 0, 0, 0)$ block-diagonalizes under the discrete Fourier transform on $\mathbb{Z}/M\mathbb{Z}$ into $M$ independent blocks indexed by $q = 0, 1, \dots, M - 1$ with Bloch phase $z = e^{2\pi i q / M}$.

To compute all $M \ge 2$ simultaneously, rescale one period $[0, 1/M]$ to the unit cell $t = M x \in [0, 1]$ (light on $[0, 1/2]$, heavy on $[1/2, 1]$) with rescaled profile $F_{\mathrm{sc}}(t) = M^2 f(t/M)$, so $F_{\mathrm{sc}}'' = u$ and
$$F[u] = \frac{48}{M^3} \int_0^M (F_{\mathrm{sc}}')^2\, dt, \qquad J[u] = \frac{48^2}{M^5} \int_0^M (4 - \delta u) F_{\mathrm{sc}}^2\, dt.$$
For each nonzero mode $q \in \{1, \dots, M - 1\}$ ($z = e^{2\pi i q / M} \ne 1$), parameterize the cell perturbations by the three scaled interface/defect shifts $(W, \xi, \eta) = M (w, \xi_{\mathrm{phys}}, \eta_{\mathrm{phys}})$, where $\xi$ shifts the heavy-to-light interface at $t = 0$ (producing distributional charge $Q_0 = -2\xi\, \delta(t)$), $\eta$ shifts the light-to-heavy interface at $t = 1/2$ ($Q_1 = +2\eta\, \delta(t - 1/2)$), and $W$ inserts a centered light defect at $t = 3/4$ ($Q_2 = +2W\, \delta(t - 3/4)$). Notice that the scaled layer-width perturbations $(A, B) = M(a, b)$ satisfy $A = \eta - \xi$ and $B = z\xi - \eta$, which is an **invertible** change of variables for every $z \ne 1$ since $\det\begin{pmatrix}-1 & 1 \\ z & -1\end{pmatrix} = 1 - z \ne 0$ (whereas for $q = 0$, the constraints $\sum(a_r + w_r) = 0$ and $\sum b_r = 0$ fix $a_0 = -w_0$, $b_0 = 0$).

On $[0, 1]$, the linearized displacement $g = \delta F_{\mathrm{sc}}$ satisfies $g'' = Q_0 \delta(t) + Q_1 \delta(t - 1/2) + Q_2 \delta(t - 3/4)$ with Bloch quasi-periodicity $g(1) = z g(0)$ and $g'(1^-) = z(g'(0^+) - Q_0)$. Thus $g$ is piecewise linear on $[0, 1/2]$, $[1/2, 3/4]$, and $[3/4, 1]$ and is solved explicitly by a $2 \times 2$ linear system in $(g(0), g'(0^+))$. Evaluating the exact second variation of $F$ and $J$ (including the diagonal interface-curvature terms coming from moving interfaces across $f_1'(0) = -1/4$ and $|\Phi_1'(0)| = \frac{48\mu_1 - 4}{96}$, and the cross term $-2\delta f_1(3/4) Q_2 g(3/4)$ with $f_1(3/4) = +1/32$; all checked symbolically in `verify_all.py` Part 4) yields exact $3 \times 3$ Hermitian Bloch matrices $M^3 H_J^{(q)}$ and $M H_F^{(q)}$ depending **only** on $u := 1 - \cos(2\pi q/M) \in (0, 2]$ and $\delta \in [0, 1]$.

### Proposition 5.1 (Exact Bloch Spectral Identities)
For every integer $M \ge 2$, every mode $q \in \{1, \dots, M - 1\}$ with $u = 1 - \cos(2\pi q/M) \in (0, 2]$, and every $\delta \in [0, 1]$, let $H_F(u, \delta)$ and $H_J(u, \delta)$ denote the rescaled $2 \times 2$ interface-shift blocks ($M \nabla_{(\xi,\eta)}^2 F$ and $M^3 \nabla_{(\xi,\eta)}^2 J$ in Bloch mode $q$), and let $H_{xx}(u, \delta) := H_J(u, \delta) - (5 + \delta) H_F(u, \delta)$. Then:

1. **Positive definiteness of $H_F$:**
   $$\det H_F(u, \delta) = 2304, \qquad \operatorname{tr} H_F(u, \delta) = \frac{96(4 - u)}{u} > 0.$$

2. **Exact generalized spectrum of $(H_J, H_F)$:**
   $$\det\big(H_J(u, \delta) - K\, H_F(u, \delta)\big) = \frac{2304}{u}\Big(u K^2 - (8u + 96) K + 16 u + 1536 - 32\delta^2\Big).$$
   Its smaller root $K_-(u, \delta)$ is strictly increasing in $u \in (0, 2]$ and equals
   $$K_-(u, \delta) = 4 + \frac{288 - 8\delta^2}{12 + \sqrt{144 - (72 - 2\delta^2) u}} > \lim_{u \to 0^+} K_-(u, \delta) = 16 - \frac{\delta^2}{3} \ge \frac{47}{3} > 5 + \delta.$$
   In particular, for every $M \ge 2$ and $\delta \in [0, 1]$, the smallest generalized eigenvalue over all $q \in \{1, \dots, M - 1\}$ is attained at $q = 1$ ($u_1 = 1 - \cos(2\pi/M)$), and the critical interface Hessian $H_{xx} = H_J - (5 + \delta) H_F$ is **strictly positive definite**, with explicit invariants
   $$\det H_{xx}(u, \delta) = \frac{2304}{u}\Big((1 + \delta)^2 u + 1056 - 96\delta - 32\delta^2\Big) \ge \frac{2304 \cdot 928}{2} > 0,$$
   $$\operatorname{tr} H_{xx}(u, \delta) = \frac{96}{u^2}\Big(384 - 148 u + u^2 + \delta u(u - 4)\Big) \ge \frac{96 \cdot 84}{4} > 0.$$

3. **Universal defect-interaction Schur complement:**
   Let $Q_{\mathrm{eff}}(M, \delta) := H_{ww} - H_{wx} H_{xx}^{-1} H_{xw} \in \mathbb{R}^{M \times M}$ be the Schur complement of the Hessian of $\mathcal{L}_M(w, 0, a, b)$ on the constrained subspace $\{\sum(a_r + w_r) = 0, \sum b_r = 0\}$. Then $Q_{\mathrm{eff}}(M, \delta)$ is a symmetric circulant matrix with exact discrete Fourier eigenvalues:
   - For $q = 0$: $\lambda_0 = -\dfrac{96(1 - \delta)}{M^3} \le 0$.
   - For $q = 1, \dots, M - 1$ ($u_q = 1 - \cos(2\pi q/M) \in (0, 2]$):
     $$\lambda_q = \frac{1}{M^3}\, \Lambda(u_q, \delta), \qquad \Lambda(u, \delta) := -\frac{192 (6 - \delta)^2 (23 - 5\delta)}{(1 + \delta)^2 u + 1056 - 96\delta - 32\delta^2} < 0.$$

4. **Uniform strict vertex optimality on the simplex:**
   For every $M \ge 2$, every $k \in \{1, \dots, M - 1\}$, and every $\delta \in (0, 1)$,
   $$Q_{0, k} - Q_{0, 0} = \frac{1}{M^4} \sum_{q=1}^{M-1} \big(-\Lambda(u_q, \delta)\big)\Big(1 - \cos\!\Big(\frac{2\pi q k}{M}\Big)\Big) \ge \frac{192 \cdot 25 \cdot 18}{1064\, M^3} > \frac{81}{M^3} > 0,$$
   and $Q_{0, 0} < 0$. Consequently, for every $w \in \mathbb{R}_{\ge 0}^M$,
   $$w^T Q_{\mathrm{eff}} w = Q_{0, 0} \|w\|_1^2 + \sum_{r \ne p} \big(Q_{r, p} - Q_{0, 0}\big) w_r w_p \ge Q_{0, 0} \|w\|_1^2 + \frac{81}{M^3} \sum_{r \ne p} w_r w_p.$$

*Proof.* Items 1–3 follow from the closed-form symbolic algebra verified in `verify_all.py` Part 4, and independently cross-checked with exact rational `0/1` residuals against direct truncated-Taylor (`Jet2`) differentiation of the full $4M$-layer polynomial $\mathcal{L}_M$ for $M = 2, 3, 4, 5$ and $\delta \in \{1/4, 1/2, 3/4\}$ in `verify_all.py` Part 5. For $q = 0$, setting $w_0 = \dots = w_{M-1} = w$ and $a_r = -w, b_r = 0$ reproduces the $M$-fold repetition of the optimal $4$-layer stack from `alternation.md`, whose exact objective at $F = \frac{1}{M^2}(1 - 6w + O(w^2))$ is
$$J_{\mathrm{rep} M} = \frac{1}{M^4}\left[\frac{24}{5} - (5 + \delta)(1 - M^2 F) - \frac{4}{3}(1 - \delta)(1 - M^2 F)^2\right],$$
giving $\mathcal{L}_M = \frac{24}{5 M^4} - \frac{5 + \delta}{M^4} - \frac{4}{3 M^4}(1 - \delta)(6 M w)^2 + O(w^3) = \mathcal{L}_M(0) - \frac{48(1-\delta)}{M^2} w^2 + O(w^3)$; since $\frac{1}{2} (w \mathbf{1})^T Q_{\mathrm{eff}} (w \mathbf{1}) = \frac{1}{2} M \lambda_0 w^2$, this gives $\lambda_0 = -\frac{96(1-\delta)}{M^3}$.

For Item 4, since $u \in (0, 2]$ and $\delta \in (0, 1)$, the numerator of $-\Lambda(u, \delta)$ is at least $192 \cdot 5^2 \cdot 18 = 86400$ and the denominator is at most $4 \cdot 2 + 1056 = 1064$, so $-\Lambda(u_q, \delta) \ge \frac{86400}{1064} > 81$. For every $k \not\equiv 0 \pmod M$, $\sum_{q=1}^{M-1} (1 - \cos(2\pi q k / M)) = M$, yielding $Q_{0, k} - Q_{0, 0} > 81 / M^3$. Finally, $Q_{0, 0} = \frac{1}{M}(\lambda_0 + \sum_{q=1}^{M-1} \lambda_q) < 0$ since $\lambda_0 \le 0$ and $\lambda_q < 0$ for all $q \ge 1$. $\square$

---

## 6. Complete Proofs of Theorems 2 and 3

We first record the exact polynomial expansion in the defect offsets $s = (s_0, \dots, s_{M-1})$.

### Lemma 6.1 (Polynomial Telescoping for Defect Offsets)
Fix $M \ge 2$ and $\delta \in (0, 1)$, and parameterize the $4M$-layer neighborhood via unconstrained variables $(w, s, \tilde{a}, b)$ where $a_r = -\frac{1}{M}\sum_{j=0}^{M-1} w_j + \tilde{a}_r$ with $\sum_{r=0}^{M-1} \tilde{a}_r = 0$ and $\sum_{r=0}^{M-1} b_r = 0$. Write $x = (\tilde{a}, b)$ and $R := \|w\|_1 + \|x\|$. Then on a neighborhood $\|w\|_1, \|x\|, \|s\|_\infty \le \eta_0$,
$$\mathcal{L}_M(w, s, x) = \mathcal{L}_M(w, 0, x) + \sum_{r=0}^{M-1} w_r \left[\frac{96(1 + \delta)}{M^2} s_r^2 + O\big(|s_r|^4 + |s_r| R\big)\right],$$
$$F(w, s, x) = F(w, 0, x) + \sum_{r=0}^{M-1} w_r \Big[96 s_r^2 + O\big(|s_r|^4 + |s_r| R\big)\Big],$$
where $F(w, 0, x) = \frac{1}{M^2} - \frac{6}{M^2}\|w\|_1 + \frac{1}{2} x^T H_F^{\mathrm{phys}} x + O(\|w\|_1 R + \|x\|^3)$. Moreover, setting $x = x^*(w) + y$ where $x^*(w) = -(H_{xx}^{\mathrm{phys}})^{-1} H_{xw}^{\mathrm{phys}} w = O(\|w\|_1)$ minimizes the quadratic part of $\mathcal{L}_M(w, 0, x)$, there exist constants $\gamma = \gamma(M, \delta) > 0$ and $C_3 = C_3(M, \delta) > 0$ such that for all sufficiently small $(w, s, x)$ with $w \in \mathbb{R}_{\ge 0}^M$,
$$\mathcal{L}_M(w, s, x^*(w) + y) - \mathcal{L}_M(0) \ge \frac{1}{2} w^T Q_{\mathrm{eff}} w + \frac{\gamma}{4} \|y\|^2 + \frac{48(1 + \delta)}{M^2} \sum_{r=0}^{M-1} w_r s_r^2 - C_3 \|w\|_1^3.$$

*Proof.* Set $P(w, s, x) := \mathcal{L}_M(w, s, x) - \mathcal{L}_M(w, 0, x)$. Telescoping by zeroing $s_0, \dots, s_{M-1}$ sequentially gives $P = \sum_{r=0}^{M-1} P_r$, where $P_r(w, s, x) := \mathcal{L}_M(w, s^{(r)}, x) - \mathcal{L}_M(w, s^{(r+1)}, x)$ and $s^{(r)} = (0, \dots, 0, s_r, \dots, s_{M-1})$. Because setting $w_r = 0$ merges the two heavy sublayers adjacent to $w_r$ and eliminates $s_r$ identically, the polynomial $P_r$ vanishes whenever $w_r = 0$ or $s_r = 0$, hence $P_r(w, s, x) = w_r s_r R_r(w, s, x)$ for a polynomial $R_r$. Furthermore, when $(w, x) = (0, 0)$, all $w_j$ ($j > r$) vanish as well, so $R_r(0, s^{(r)}, 0)$ cannot depend on $s_{r+1}, \dots, s_{M-1}$ and equals the single-defect linear coefficient of $w_r$ divided by $s_r$. By Lemma 4.1(3) (since inserting a light defect of width $w_r$ at $x = c_r + s_r$, i.e. $t = 4M s_r$, changes $\mathcal{L}_M$ at first order by $48^2 \cdot 2 w_r \Phi_H(4M s_r)$ and changes $F$ at first order by $-48 \cdot 4 w_r f_M(c_r + s_r)$; independently verified symbolically for $M = 2, 3, 4$ in `verify_all.py` Part 6):
$$R_r(0, s^{(r)}, 0) = \frac{96(1 + \delta)}{M^2} s_r (1 - 16 M^2 s_r^2).$$
Expanding $R_r$ around $(0, s^{(r)}, 0)$ gives $P_r = w_r [\frac{96(1+\delta)}{M^2} s_r^2 + O(|s_r|^4 + |s_r| R)]$. The identical telescoping applies to $F$, with single-defect linear coefficient $-48 \cdot 4 w_r (\frac{1}{32 M^2} - \frac{1}{2} s_r^2) = (-\frac{6}{M^2} + 96 s_r^2) w_r$.

For the lower bound, note that by Proposition 5.1(2) the physical-coordinate Hessian $H_{xx}^{\mathrm{phys}}$ is strictly positive definite on the $(2M - 2)$-dimensional subspace $\{\sum \tilde{a}_r = \sum b_r = 0\}$ with smallest eigenvalue $\gamma > 0$. By Young's inequality, for $|s_r| \le \eta_0$ sufficiently small,
$$\frac{96(1+\delta)}{M^2} s_r^2 - C |s_r|^4 - C |s_r| R \ge \frac{48(1+\delta)}{M^2} s_r^2 - C' R^2.$$
Multiplying by $w_r \ge 0$, summing over $r$, and combining with the cubic remainder $O((\|w\|_1 + \|y\|)^3)$ of $\mathcal{L}_M(w, 0, x^*(w) + y) = \mathcal{L}_M(0) + \frac{1}{2} w^T Q_{\mathrm{eff}} w + \frac{1}{2} y^T H_{xx}^{\mathrm{phys}} y + O((\|w\|_1 + \|y\|)^3)$ (absorbing $C'' (\|w\|_1 + \|y\|) \|y\|^2 \le \frac{\gamma}{4}\|y\|^2$ for small $\|w\|_1 + \|y\|$) yields the stated inequality. $\square$

### Proof of Theorem 2 (Right-Endpoint Optimality and Exact Cusp Slope)
Fix $N \ge 3$ and $\delta \in (0, 1)$. Suppose for contradiction that there exists a sequence $\varepsilon_k \to 0^+$ with $F_k = \frac{1}{N^2} + \varepsilon_k$ and global minimizers $u_k \in K_{F_k}$ of the relaxed problem $J_{\mathrm{rel}}^*(F_k, \delta)$ that are **not** $2N$-layer binary stacks.

By Theorem 1, each $u_k$ is a normal Pontryagin extremal with multiplier $\mu_k$. By Lemma 3.2, after translations we have $u_k \to u_N$ in $L^2(\mathbb{T})$. Apply Lemma 4.2 with $M = N$:
- By Lemma 4.2(1)–(2), since $u_k$ is not a $2N$-layer binary stack, neither $|\mu_k| + |\lambda_k| \to \infty$ nor $48 N^2 \mu_k \to K_\infty > 5 + \delta$ can occur along any subsequence. Hence the entire sequence must satisfy $48 N^2 \mu_k \to 5 + \delta$.
- By Lemma 4.2(3), for all sufficiently large $k$, $u_k$ is a strictly bang-bang stack in the $4N$-parameter family $(w_k, s_k, \tilde{a}_k, b_k)$ with $(w_k, s_k, x_k) \to 0$.
- Write $x_k = x^*(w_k) + y_k$ as in Lemma 6.1. Evaluating the constraint $F(w_k, s_k, x_k) = \frac{1}{N^2} + \varepsilon_k$ via Lemma 6.1 gives
  $$0 < \varepsilon_k = -\frac{6}{N^2}\|w_k\|_1 + \frac{1}{2} y_k^T H_F^{\mathrm{phys}} y_k + O\big(\|w_k\|_1 (\|w_k\|_1 + \|y_k\| + \|s_k\|_\infty^2) + \|y_k\|^3\big).$$
  Because $s_k, w_k, y_k \to 0$ and $H_F^{\mathrm{phys}} \succ 0$ (Proposition 5.1(1)), for all large $k$ this forces $\|y_k\| > 0$ and
  $$\frac{6}{N^2} \|w_k\|_1 \le C_F \|y_k\|^2 \implies \|w_k\|_1 = O(\|y_k\|^2).$$
- Now recall that $\Phi_k = 0$ at every switching interface of the bang-bang stack $u_k$. Since every interface of $u_k$ lies in the interior of the width positivity constraints for the $2N$ main layers ($\frac{1}{2N} + a_r > 0$, $\frac{1}{4N} + \frac{b_r}{2} \pm s_r > 0$), shifting the $2N$ main layer widths along the feasible tangent vector $y_k$ (which satisfies $\sum y_{a,r} = \sum y_{b,r} = 0$, preserving total light and heavy measures) has zero first variation of $\mathcal{L}_k := J - 48 \mu_k F$:
  $$0 = y_k^T \nabla_y \big(J - 48 \mu_k F\big)(w_k, s_k, x^*(w_k) + y_k).$$
  Expanding $\nabla_y J$ and $\nabla_y F$ using $\|w_k\|_1 = O(\|y_k\|^2)$ gives
  $$0 = y_k^T \big(H_J^{\mathrm{phys}} - 48 \mu_k H_F^{\mathrm{phys}}\big) y_k + O\big(\|y_k\|\,\|w_k\|_1 + \|y_k\|^3\big) = y_k^T \big(H_J^{\mathrm{phys}} - 48 \mu_k H_F^{\mathrm{phys}}\big) y_k + O(\|y_k\|^3).$$
  Since $48 \mu_k \to \frac{5 + \delta}{N^2}$, we have $H_J^{\mathrm{phys}} - 48 \mu_k H_F^{\mathrm{phys}} \to H_{xx}^{\mathrm{phys}} \succeq \gamma I$ with $\gamma > 0$ (Proposition 5.1(2)). Thus for all large $k$, $y_k^T (H_J^{\mathrm{phys}} - 48\mu_k H_F^{\mathrm{phys}}) y_k \ge \frac{\gamma}{2} \|y_k\|^2$, contradicting $O(\|y_k\|^3)$ since $\|y_k\| > 0$ and $\|y_k\| \to 0$.

This contradiction proves that for some $\varepsilon_+(N, \delta) > 0$, every global minimizer in $K_F$ for $F \in (1/N^2, 1/N^2 + \varepsilon_+)$ is a $2N$-layer binary stack.

Finally, on the $2N$-layer manifold near $u_N$, every stack has $w = 0$ and small width perturbation $x = (\tilde{a}, b)$ with $F(x) = \frac{1}{N^2} + \frac{1}{2} x^T H_F^{\mathrm{phys}} x + O(\|x\|^3)$ and $J(x) = \frac{24}{5 N^4} + \frac{1}{2} x^T H_J^{\mathrm{phys}} x + O(\|x\|^3)$. Minimizing the Rayleigh quotient $\frac{x^T H_J^{\mathrm{phys}} x}{x^T H_F^{\mathrm{phys}} x}$ over the $(2N - 2)$-dimensional tangent space yields, by Proposition 5.1(2),
$$\left.\frac{d J^*}{dF}\right|_{F = (1/N^2)^+} = \min_{1 \le q \le N - 1} \frac{1}{N^2}\, K_-\!\big(1 - \cos(2\pi q/N),\, \delta\big) = \frac{1}{N^2}\, K_-\!\big(1 - \cos(2\pi/N),\, \delta\big),$$
since $K_-(u, \delta)$ is strictly increasing in $u \in (0, 2]$. Taking $N \to \infty$ ($u_1 = 1 - \cos(2\pi/N) \to 0^+$) yields $\lim_{N \to \infty} N^2 (dJ^*/dF)|_{(1/N^2)^+} = 16 - \delta^2/3$. $\square$

### Proof of Theorem 3 (Left-Endpoint Optimality and Exact Curvature)
Fix $N \ge 3$, set $M := N - 1 \ge 2$, and fix $\delta \in (0, 1)$. Let $\varepsilon_k \to 0^+$ with $F_k = \frac{1}{M^2} - \varepsilon_k$, and let $u_k \in K_{F_k}$ be any sequence of global minimizers of $J_{\mathrm{rel}}^*(F_k, \delta)$.

**Step 1 (Localization to the $4M$-parameter family).** By Theorem 1, each $u_k$ is a normal Pontryagin extremal with multiplier $\mu_k$. By Lemma 3.2, after translations $u_k \to u_M$ in $L^2(\mathbb{T})$. Apply Lemma 4.2:
- If along any subsequence $|\mu_k| + |\lambda_k| \to \infty$ or $48 M^2 \mu_k \to K_\infty > 5 + \delta$, then Lemma 4.2(2) implies $u_k$ is a $2M$-layer binary stack for large $k$; however, every $2M$-layer binary stack satisfies $F \ge 1/M^2 > F_k$ (by Jensen's inequality on each affine segment of $f'$), a contradiction.
- Combined with Lemma 4.2(1), this forces $48 M^2 \mu_k \to 5 + \delta$, i.e. $\Delta \mu_k := 48 \mu_k - \frac{5 + \delta}{M^2} \to 0$.
- By Lemma 4.2(3), for all large $k$, $u_k$ is a strictly bang-bang stack in the $4M$-parameter family $(w_k, s_k, x_k)$ with $w_k \in \mathbb{R}_{\ge 0}^M$ and $(w_k, s_k, x_k) \to 0$.

**Step 2 (Comparison with the single-defect $2N$-layer competitor).** Consider the explicit $2(M+1) = 2N$-layer single-defect test stack $u_{\mathrm{1def}, k}$ having $w^{(1)} = (w_0, 0, \dots, 0)$, $s = 0$, and $x = x^*(w^{(1)})$. By Lemma 6.1, $F(w^{(1)}, 0, x^*(w^{(1)})) = \frac{1}{M^2} - \frac{6}{M^2} w_0 + O(w_0^2)$, so by the Implicit Function Theorem there is a unique $w_0 = \frac{M^2}{6} \varepsilon_k + O(\varepsilon_k^2) > 0$ attaining $F = F_k$ exactly. Evaluating $\mathcal{L}_M = J - \frac{5+\delta}{M^2} F$ on $u_{\mathrm{1def}, k}$ gives
$$\mathcal{L}_M(u_{\mathrm{1def}, k}) - \mathcal{L}_M(0) = \frac{1}{2} Q_{0, 0}\, w_0^2 + O(\varepsilon_k^3) = \frac{M^4}{72} Q_{0, 0}\, \varepsilon_k^2 + O(\varepsilon_k^3). \tag{A}$$
Now write $x_k = x^*(w_k) + y_k$ for the global minimizer $u_k$. Since $u_k$ and $u_{\mathrm{1def}, k}$ have the same $F = F_k$, global optimality $J[u_k] \le J[u_{\mathrm{1def}, k}]$ is equivalent to $\mathcal{L}_M(u_k) \le \mathcal{L}_M(u_{\mathrm{1def}, k})$. By Lemma 6.1 and Proposition 5.1(4),
$$\frac{1}{2} Q_{0, 0} \|w_k\|_1^2 + \frac{81}{2 M^3} \sum_{r \ne p} w_{r,k} w_{p,k} + \frac{\gamma}{4} \|y_k\|^2 + \frac{48(1+\delta)}{M^2} \sum_{r=0}^{M-1} w_{r,k} s_{r,k}^2 - C_3 \|w_k\|_1^3 \le \mathcal{L}_M(u_k) - \mathcal{L}_M(0) \le \frac{M^4}{72} Q_{0, 0}\, \varepsilon_k^2 + O(\varepsilon_k^3) < 0. \tag{B}$$
Since $Q_{0, 0} < 0$, (B) first implies both $\frac{\gamma}{4} \|y_k\|^2 \le \frac{1}{2} |Q_{0, 0}| \|w_k\|_1^2 + C_3 \|w_k\|_1^3$ and $\frac{48(1+\delta)}{M^2} \sum_{r=0}^{M-1} w_{r,k} s_{r,k}^2 \le \frac{1}{2} |Q_{0,0}| \|w_k\|_1^2 + C_3 \|w_k\|_1^3$, whence $\|y_k\| = O(\|w_k\|_1)$, $R_k = \|w_k\|_1 + \|x_k\| = O(\|w_k\|_1)$, and $\sum_{r=0}^{M-1} w_{r,k} s_{r,k}^2 = O(\|w_k\|_1^2)$. By Young's inequality, $\sum_{r=0}^{M-1} w_{r,k} |s_{r,k}| R_k \le \sum_{r=0}^{M-1} w_{r,k} (s_{r,k}^2 + R_k^2) = O(\|w_k\|_1^2)$, so the entire offset contribution to $F(w_k, s_k, x_k)$ in Lemma 6.1 is $O(\|w_k\|_1^2)$. Substituting these bounds into the $F$-constraint gives
$$-\varepsilon_k = -\frac{6}{M^2} \|w_k\|_1 + O(\|w_k\|_1^2) \implies \|w_k\|_1 = \frac{M^2}{6} \varepsilon_k + O(\varepsilon_k^2).$$
Plugging $\|w_k\|_1^2 = \frac{M^4}{36} \varepsilon_k^2 + O(\varepsilon_k^3)$ back into (B) cancels the leading $O(\varepsilon_k^2)$ term $\frac{M^4}{72} Q_{0, 0} \varepsilon_k^2$ identically, leaving:
$$\frac{81}{2 M^3} \sum_{r \ne p} w_{r,k} w_{p,k} + \frac{\gamma}{4} \|y_k\|^2 + \frac{48(1+\delta)}{M^2} \sum_{r=0}^{M-1} w_{r,k} s_{r,k}^2 \le C_4 \varepsilon_k^3. \tag{C}$$
From (C) and $\|w_k\|_1 = \frac{M^2}{6}\varepsilon_k + O(\varepsilon_k^2)$, we deduce four sharp estimates:
1. $\|y_k\| = O(\varepsilon_k^{3/2})$.
2. There is a unique dominant index $r^* \in \{0, \dots, M - 1\}$ with $w_{r^*, k} = \frac{M^2}{6}\varepsilon_k + O(\varepsilon_k^2)$, while every other index $r \ne r^*$ satisfies $w_{r, k} = O(\varepsilon_k^2)$ (since $w_{r^*, k} \sum_{r \ne r^*} w_{r, k} \le \frac{1}{2} \sum_{r \ne p} w_{r,k} w_{p,k} = O(\varepsilon_k^3)$).
3. For the dominant index $r^*$, $w_{r^*, k} s_{r^*, k}^2 = O(\varepsilon_k^3)$ with $w_{r^*, k} \asymp \varepsilon_k$ gives $|s_{r^*, k}| = O(\varepsilon_k)$.
4. Comparing (A) and (B) immediately establishes the exact second-order expansion $J^*(1/M^2 - \varepsilon_k, \delta) = \frac{24}{5 M^4} - \frac{5 + \delta}{M^2} \varepsilon_k + \frac{M^4}{72} Q_{0,0}(M, \delta)\, \varepsilon_k^2 + O(\varepsilon_k^3)$.

**Step 3 (Exact vanishing $w_{r, k} = 0$ for all $r \ne r^*$).** Suppose for contradiction that for some $r \ne r^*$, $w_{r, k} > 0$. Because $u_k$ is a bang-bang normal Pontryagin extremal whose switching function $\Phi_k$ vanishes at **every** switching point of $u_k$, moving any subset of interfaces while preserving total light and heavy measures gives zero first variation of $\mathcal{L}_k := J - 48 \mu_k F = \mathcal{L}_M - \Delta \mu_k F$. In particular, varying $w \mapsto w + \tau (e_r - e_{r^*})$ at fixed $(s_k, \tilde{a}_k, b_k)$ stays inside $w \ge 0$ for small $|\tau|$ (since both $w_{r,k} > 0$ and $w_{r^*,k} > 0$), preserves $\sum w_j$ and both phase measures, and shifts only active switching points of $u_k$. Hence
$$0 = \left(\frac{\partial}{\partial w_r} - \frac{\partial}{\partial w_{r^*}}\right) \mathcal{L}_k(w_k, s_k, x_k).$$
We evaluate each part of $\mathcal{L}_k = \mathcal{L}_M(w, 0, x) + P(w, s, x) - \Delta \mu_k F(w, s, x)$ at $(w_k, s_k, x^*(w_k) + y_k)$:
1. **Centered quadratic part $\mathcal{L}_M(w, 0, x)$:** Using $\nabla_w \mathcal{L}_M^{(2)}(w, x)|_{x = x^*(w) + y} = Q_{\mathrm{eff}} w + H_{wx}^{\mathrm{phys}} y$, together with $\|y_k\| = O(\varepsilon_k^{3/2})$ and $w_{j, k} = O(\varepsilon_k^2)$ for $j \ne r^*$:
   $$\left(\frac{\partial}{\partial w_r} - \frac{\partial}{\partial w_{r^*}}\right) \mathcal{L}_M(w_k, 0, x_k) = \big(Q_{r, r^*} - Q_{0, 0}\big) w_{r^*, k} + O(\varepsilon_k^{3/2}) \ge \frac{81}{M^3} w_{r^*, k} - O(\varepsilon_k^{3/2}).$$
2. **Offset part $P(w, s, x) = \sum_j w_j s_j R_j(w, s, x)$:**
   - Differentiating the $j = r$ term wrt $w_r$ gives $\frac{96(1+\delta)}{M^2} s_{r,k}^2 + O(|s_{r,k}|^4 + |s_{r,k}| \varepsilon_k) \ge \frac{48(1+\delta)}{M^2} s_{r,k}^2 - O(\varepsilon_k^2)$ by Young's inequality.
   - Differentiating the $j = r^*$ term wrt $w_{r^*}$ gives $O(s_{r^*,k}^2 + |s_{r^*,k}| \varepsilon_k) = O(\varepsilon_k^2)$ since $|s_{r^*,k}| = O(\varepsilon_k)$.
   - Differentiating all remaining cross terms $w_j s_j \frac{\partial R_j}{\partial w_r}$ or $\frac{\partial R_j}{\partial w_{r^*}}$ gives $O(\sum_j w_{j,k} |s_{j,k}|) = O(w_{r^*,k}|s_{r^*,k}| + \sum_{j \ne r^*} w_{j,k}) = O(\varepsilon_k^2)$.
3. **Multiplier-shift part $-\Delta \mu_k F(w, s, x)$:** Because the leading linear terms $-\frac{6}{M^2}$ of $\frac{\partial F}{\partial w_r}$ and $\frac{\partial F}{\partial w_{r^*}}$ cancel identically,
   $$\left(\frac{\partial}{\partial w_r} - \frac{\partial}{\partial w_{r^*}}\right) F(w_k, s_k, x_k) = 96 s_{r,k}^2 - 96 s_{r^*,k}^2 + O\big(|s_{r,k}|^4 + |s_{r,k}| \varepsilon_k + \varepsilon_k\big) = 96 s_{r,k}^2 + O(\varepsilon_k + |s_{r,k}|^4).$$
   Multiplying by $-\Delta \mu_k = o(1)$ gives $o(1)\, s_{r,k}^2 + o(\varepsilon_k)$.

Combining parts 1–3 yields
$$0 = \left(\frac{\partial}{\partial w_r} - \frac{\partial}{\partial w_{r^*}}\right) \mathcal{L}_k(w_k, s_k, x_k) \ge \left(\frac{81}{M^3} \cdot \frac{M^2}{6} - o(1)\right) \varepsilon_k + \left(\frac{48(1+\delta)}{M^2} - o(1)\right) s_{r,k}^2 > 0$$
for all sufficiently large $k$, a contradiction. Therefore $w_{r, k} = 0$ for every $r \ne r^*$. Since $w_{r^*, k} > 0$, the stack $u_k$ has **exactly $2M + 2 = 2N$ layers**. $\square$

---

## 7. Verification Summary and Remaining Open Interior Problem

The accompanying script `verify_all.py` (with full captured output in `verification_output.txt`) runs seven independent verification suites and exits with code 0:
1. **Exact transfer-matrix vs corrector vs IBP vs alternation check** on 40 random asymmetric rational stacks (4–12 layers).
2. **Symbolic proof** of every algebraic identity in the relaxed $W^{2,\infty}$ arc inequality (Lemma 3.1).
3. **Symbolic proof** of the exact switching function $\Phi_M(t)$ and its derivatives (Lemma 4.1).
4. **Symbolic derivation** of the universal Bloch-Fourier matrices $H_F, H_J, H_{xx}$, the right-hand cusp slope $K_-(u, \delta)$, and the defect-interaction Schur complement $\Lambda(u, \delta)$ (Proposition 5.1).
5. **Exact rational `Jet2` (mod $t^3$) verification** of all entries of $Q_{\mathrm{eff}}(M, \delta)$ for $M = 2, 3, 4, 5$ and $\delta \in \{1/4, 1/2, 3/4\}$, confirming exact `0/1` residuals against Proposition 5.1(3).
6. **Symbolic verification** of the exact defect-offset expansions in $F$ and $\mathcal{L}_M$ for $M = 2, 3, 4$ (Lemma 6.1).
7. **Numerical asymptotic checks** for $N = 3, 4, 5$ ($\delta = 0.5$), confirming both the right-hand cusp slope $K_-(1 - \cos(2\pi/N), \delta)$ and the left-hand second-order curvature $\frac{M^4}{72} Q_{0,0}(M, \delta)$ to relative error $2 \times 10^{-5}$–$6 \times 10^{-4}$.

**What remains open.** Establishing whether $2N$ layers attain the global minimum of $J$ across the *entire* interior of $(1/N^2, 1/(N-1)^2)$ away from both endpoints remains open. Numerical experiments across $N = 3, \dots, 10$ (including direct $L^\infty$ relaxed optimal-control discretizations and global Pontryagin switching-function checks) strongly support an affirmative answer everywhere on $(1/N^2, 1/(N-1)^2)$, and reveal the precise analytic barrier: because $J^*(F, \delta)$ is strictly concave on each open interval with downward cusps at $1/k^2$, no linear Lagrangian $J - \mu F$ can globally support $J^*$ at an interior point, and non-global interior critical points with $m > N$ satisfying the first-order Pontryagin condition do exist (e.g., high-index saddle/local-maximum stacks at $N=3, m=4, F=0.13$), ruling out purely first-order proofs in the interior without global second-order or geometric/rearrangement control.
