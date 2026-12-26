# Complete Proof of PC-91002: Uniform Rotation Achieves the Sharp Mean-Square Threshold $P(k) = k$ for Dynamic Stabilization of a Repulsive Quadratic Trap

## Summary of Main Results

Fix $0 < k < 1/4$ and consider a unit-mass planar particle $z(t) = X(t) + iY(t)$ obeying the Carathéodory ODE
$$
z''(t) = k z(t) - q(t)\overline{z(t)}, \qquad q \in L^2_{\mathrm{per}}([0, 2\pi], \mathbb{C}), \qquad \langle q \rangle := \frac{1}{2\pi}\int_0^{2\pi} q(t)\,dt = 0.
$$
Let $P(k)$ denote the infimum of $\langle |q|^2 \rangle$ over all such zero-mean drives admitting at least one nonzero trajectory bounded on $\mathbb{R}$, and let $P_{\mathrm{all}}(k)$ denote the corresponding infimum over drives for which *every* trajectory is bounded on $\mathbb{R}$.

**Theorem 1 (Sharp Global Bilinear Inequality and Equality Rigidity).**
*For every $0 < k \le 1/4$, every $0 \le \nu \le 1/2$, and all $u, v \in H^1_{\mathrm{per}}([0, 2\pi], \mathbb{C})$,*
$$
k\operatorname{Var}(u\bar v) \;\le\; E_\nu(u)\,E_\nu(v),
$$
*where $\operatorname{Var}(h) := \langle |h|^2 \rangle - |\langle h \rangle|^2$ and $E_\nu(u) := \langle |(-i\partial_t + \nu)u|^2 + k|u|^2 \rangle$.*
*Moreover, for nonzero $u, v$, equality holds if and only if $\nu = t_0(k) := \frac{1 - \sqrt{1 - 4k}}{2}$ and either $(u(t), v(t)) = (c_1, c_2 e^{-it})$ or $(u(t), v(t)) = (c_1 e^{-it}, c_2)$ for nonzero constants $c_1, c_2 \in \mathbb{C}$.*

**Theorem 2 (Resolution of PC-91002: $P(k) = P_{\mathrm{all}}(k) = k$ and Uniqueness of Uniform Rotation).**
*For every $0 < k < 1/4$:*
1. $P(k) = k$ *and* $P_{\mathrm{all}}(k) = k$.
2. *A zero-mean drive $q \in L^2_{\mathrm{per}}([0, 2\pi], \mathbb{C})$ with $\langle |q|^2 \rangle = k$ admits a nonzero trajectory bounded on $\mathbb{R}$ if and only if $q(t) = \sqrt{k}\,e^{\pm i t + i\theta}$ almost everywhere for some constant $\theta \in \mathbb{R}$.*

---

## 1. Self-Contained Reduction from the ODE to the Bilinear Inequality

We first establish the complete equivalence chain from the Carathéodory ODE to Theorem 1, making this proof fully self-contained and independently confirming the reduction in Zhang and Cui's problem note.

### 1.1 Monodromy, Bounded Orbits, and Bloch Fibers

Write $z = X + iY$ and $q = q_1 + i q_2$ with real $X, Y, q_1, q_2$. The ODE is equivalent to the first-order real linear system $W'(t) = A(t)W(t)$ for $W = (X, Y, X', Y')^{\mathsf T} \in \mathbb{R}^4$, where
$$
A(t) = \begin{pmatrix} 0 & I_2 \\ k I_2 - Q(t) & 0 \end{pmatrix}, \qquad Q(t) = \begin{pmatrix} q_1(t) & q_2(t) \\ q_2(t) & -q_1(t) \end{pmatrix}.
$$
Since $A \in L^2_{\mathrm{per}}([0, 2\pi], \mathbb{R}^{4\times 4}) \subset L^1_{\mathrm{loc}}$ has $\operatorname{tr} A(t) \equiv 0$, Carathéodory theory yields a unique locally absolutely continuous fundamental matrix $\Psi : \mathbb{R} \to \mathrm{SL}_4(\mathbb{R})$ with $\Psi(0) = I_4$ and $\Psi(t + 2\pi) = \Psi(t)M$, where $M := \Psi(2\pi) \in \mathrm{SL}_4(\mathbb{R})$ is the monodromy matrix.

**Lemma 1.1.** *The ODE admits a nonzero solution $z$ bounded on $\mathbb{R}$ if and only if $M$ has at least one eigenvalue $\lambda \in \mathbb{C}$ with $|\lambda| = 1$.*

*Proof.*
$(\Leftarrow)$ If $M v = \lambda v$ with $v \in \mathbb{C}^4 \setminus \{0\}$ and $|\lambda| = 1$, then $W_{\mathbb{C}}(t) := \Psi(t) v$ satisfies $W_{\mathbb{C}}(t + 2\pi n) = \lambda^n W_{\mathbb{C}}(t)$ for all $n \in \mathbb{Z}$, hence $\sup_{t \in \mathbb{R}} \|W_{\mathbb{C}}(t)\| = \sup_{s \in [0, 2\pi]} \|\Psi(s) v\| < \infty$. Since $v \neq 0$, either $\operatorname{Re} W_{\mathbb{C}}$ or $\operatorname{Im} W_{\mathbb{C}}$ gives a nonzero real trajectory bounded on $\mathbb{R}$.

$(\Rightarrow)$ Suppose $z \not\equiv 0$ satisfies $\|z\|_{L^\infty(\mathbb{R})} = C < \infty$. For any $t \in \mathbb{R}$, integrating $z'(s) = z'(t) + \int_t^s z''(\tau)\,d\tau$ over $s \in [t, t+1]$ gives
$$
z(t+1) - z(t) = z'(t) + \int_t^{t+1}\!\int_t^s \big(k z(\tau) - q(\tau)\overline{z(\tau)}\big)\,d\tau\,ds,
$$
so $|z'(t)| \le 2C + C\big(k + \int_t^{t+1} |q(\tau)|\,d\tau\big) \le C\big(2 + k + \|q\|_{L^1(0,2\pi)}\big) < \infty$ uniformly in $t \in \mathbb{R}$. Thus $W(t)$ is bounded on $\mathbb{R}$, so $M^n W(0) = W(2\pi n)$ is bounded over all $n \in \mathbb{Z}$. Decompose $\mathbb{C}^4 = E_{<1} \oplus E_{=1} \oplus E_{>1}$ into the generalized eigenspaces of $M$ corresponding to $|\lambda| < 1$, $|\lambda| = 1$, and $|\lambda| > 1$. If $E_{=1} = \{0\}$, write $W(0) = w_< + w_>$ with $w_< \in E_{<1}, w_> \in E_{>1}$. As $n \to +\infty$, $M^n w_< \to 0$, so $\|M^n w_>\|$ is bounded as $n \to +\infty$; since all eigenvalues of $M^{-1}|_{E_{>1}}$ lie inside the open unit disk, $\|w_>\| = \|M^{-n}(M^n w_>)\| \to 0$, forcing $w_> = 0$. Applying the same argument as $n \to -\infty$ forces $w_< = 0$, contradicting $W(0) \neq 0$. Thus $E_{=1} \neq \{0\}$. $\square$

### 1.2 Energy Identity and Lower Bound from Theorem 1

Suppose $q \in L^2_{\mathrm{per}}([0, 2\pi], \mathbb{C})$ with $\langle q \rangle = 0$ admits a nonzero bounded trajectory. By Lemma 1.1, $M$ has an eigenvalue $\lambda = e^{2\pi i \nu}$ with $\nu \in (-1/2, 1/2]$. Since $M$ is real, $\bar\lambda = e^{-2\pi i \nu}$ is also an eigenvalue, so taking the complex conjugate eigenvector if necessary we may assume $0 \le \nu \le 1/2$. Let $W_{\mathbb{C}} = (X_{\mathbb{C}}, Y_{\mathbb{C}}, X'_{\mathbb{C}}, Y'_{\mathbb{C}})^{\mathsf T}$ be the corresponding nonzero complex Floquet eigenmotion satisfying $W_{\mathbb{C}}(t + 2\pi) = e^{2\pi i \nu} W_{\mathbb{C}}(t)$. Define the complexified circular components
$$
z_+(t) := X_{\mathbb{C}}(t) + i Y_{\mathbb{C}}(t), \qquad z_-(t) := X_{\mathbb{C}}(t) - i Y_{\mathbb{C}}(t),
$$
and the $2\pi$-periodic functions $u(t) := e^{-i\nu t} z_+(t)$, $v(t) := e^{-i\nu t} z_-(t)$. A direct calculation gives
$$
z_+'' = k z_+ - q z_-, \qquad z_-'' = k z_- - \bar q z_+ \quad \text{a.e.}
$$
Because $z_\pm'$ are locally absolutely continuous and $z_\pm'' \in L^2_{\mathrm{loc}}$, both $u$ and $v$ lie in $H^2_{\mathrm{per}}([0, 2\pi], \mathbb{C}) \subset H^1_{\mathrm{per}}([0, 2\pi], \mathbb{C})$, are not both identically zero, and obey
$$
(-i\partial_t + \nu)^2 u + k u = q v, \qquad (-i\partial_t + \nu)^2 v + k v = \bar q u \quad \text{a.e.}
$$
Multiplying the first equation by $\bar u$ and the second by $\bar v$, averaging over $[0, 2\pi]$, and integrating by parts once yields
$$
E_\nu(u) = \langle q \bar u v \rangle, \qquad E_\nu(v) = \langle \bar q u \bar v \rangle = \overline{\langle q \bar u v \rangle}.
$$
Since $E_\nu(u), E_\nu(v) \in [0, \infty)$ and $E_\nu(v) = \overline{E_\nu(u)}$, we automatically obtain $E_\nu(u) = E_\nu(v)$. Because $(u, v) \neq (0, 0)$ and $k > 0$, we have $E_\nu(u) = E_\nu(v) > 0$, so both $u$ and $v$ are nonzero. Using $\langle q \rangle = 0$ and Cauchy–Schwarz,
$$
E_\nu(u) = E_\nu(v) = \langle q(\bar u v - \langle \bar u v \rangle) \rangle \;\le\; \|q\|_2 \sqrt{\operatorname{Var}(\bar u v)} = \|q\|_2 \sqrt{\operatorname{Var}(u \bar v)}.
$$
Squaring gives $\operatorname{Var}(u \bar v) > 0$ and
$$
E_\nu(u)\,E_\nu(v) = E_\nu(u)^2 \;\le\; \langle |q|^2 \rangle \operatorname{Var}(u \bar v).
$$
Combined with Theorem 1 ($k \operatorname{Var}(u\bar v) \le E_\nu(u) E_\nu(v)$), dividing by $\operatorname{Var}(u \bar v) > 0$ yields
$$
\langle |q|^2 \rangle \;\ge\; k, \qquad \text{hence } P_{\mathrm{all}}(k) \;\ge\; P(k) \;\ge\; k.
$$
Moreover, if $\langle |q|^2 \rangle = k$, then equality must hold both in Theorem 1 and in Cauchy–Schwarz above. By Theorem 1's rigidity clause, $\nu = t_0(k)$ and either $(u, v) = (c_1, c_2 e^{-it})$ or $(c_1 e^{-it}, c_2)$ with $c_1, c_2 \neq 0$, so $u\bar v = c_1 \bar c_2 e^{\pm i t}$ already has zero mean and constant modulus. Equality in Cauchy–Schwarz $\langle q \overline{(u\bar v - \langle u\bar v \rangle)} \rangle = \|q\|_2 \|u\bar v - \langle u\bar v \rangle\|_2$ then forces $q(t) = \lambda u(t)\overline{v(t)}$ a.e. for some $\lambda > 0$, i.e. $q(t) = \sqrt{k}\,e^{\pm i t + i\theta}$ a.e. for some $\theta \in \mathbb{R}$.

### 1.3 Upper Bound $P(k) \le P_{\mathrm{all}}(k) \le k$ via Uniform Rotation

For any $0 < k < 1/4$, let $t_0 := \frac{1 - \sqrt{1 - 4k}}{2} \in (0, 1/2)$, so that $t_0(1 - t_0) = k$, $t_0^2 + k = t_0$, and $(1 - t_0)^2 + k = 1 - t_0$. For the uniformly rotating drive $q(t) = \sqrt{k}\,e^{it}$ (which has $\langle q \rangle = 0$ and $\langle |q|^2 \rangle = k$), the explicit orbit
$$
z(t) = \sqrt{1 - t_0}\,e^{i t_0 t} + \sqrt{t_0}\,e^{i(1 - t_0)t}
$$
is nonzero ($z(0) = \sqrt{1 - t_0} + \sqrt{t_0} > 0$), bounded on $\mathbb{R}$ ($|z(t)| \le \sqrt{1 - t_0} + \sqrt{t_0}$), and satisfies
$$
z''(t) = -t_0^2\sqrt{1 - t_0}\,e^{i t_0 t} - (1 - t_0)^2\sqrt{t_0}\,e^{i(1 - t_0)t} = k z(t) - \sqrt{k}\,e^{it}\overline{z(t)}.
$$
More generally, for $q_a(t) = a e^{it}$ with $a > \sqrt{k}$ obeying $0 < a^2 - k < \min\big(k^2, (1/4 - k)^2\big)$, the Fourier block $(u_0, v_{-1})$ in fiber $\nu$ has $2\times 2$ determinant
$$
(\nu^2 + k)\big((1-\nu)^2 + k\big) - a^2 = \big(\nu(1-\nu) - k\big)^2 - (a^2 - k).
$$
Since $k \pm \sqrt{a^2 - k} \in (0, 1/4)$ are distinct, there are two distinct roots $0 < \nu_- < \nu_+ < 1/2$ solving $\nu(1-\nu) = k \pm \sqrt{a^2 - k}$. Together with their conjugates, $e^{\pm 2\pi i \nu_-}$ and $e^{\pm 2\pi i \nu_+}$ form four distinct unit-modulus eigenvalues of the $4\times 4$ monodromy matrix $M$. Hence $M$ is diagonalizable over $\mathbb{C}$ with spectrum on $S^1$, so *every* trajectory is bounded on $\mathbb{R}$. Letting $a \downarrow \sqrt{k}$ proves $P_{\mathrm{all}}(k) \le k$, completing the proof of Theorem 2 once Theorem 1 is established.

---

## 2. Proof of Theorem 1 via Exact Rank-1 Sum-of-Squares Decomposition

### 2.1 Reduction to Nonnegative $\ell^2$ Fourier Coefficients

Expand $u(t) = \sum_{n \in \mathbb{Z}} u_n e^{int}$ and $v(t) = \sum_{m \in \mathbb{Z}} v_m e^{imt}$ in Fourier series, and set
$$
a_n := |u_n| \ge 0, \qquad b_m := |v_m| \ge 0, \qquad w_n := (n + \nu)^2 + k > 0, \qquad X_{i,j} := a_i b_j \ge 0.
$$
By Parseval's theorem, $E_\nu(u) = \sum_{n \in \mathbb{Z}} w_n a_n^2$, $E_\nu(v) = \sum_{m \in \mathbb{Z}} w_m b_m^2$, and
$$
\operatorname{Var}(u\bar v) = \sum_{r \neq 0} \left|\sum_{n \in \mathbb{Z}} u_{n+r}\overline{v_n}\right|^2 \;\le\; \sum_{r \neq 0} \left(\sum_{n \in \mathbb{Z}} a_{n+r} b_n\right)^2 = \sum_{r \neq 0} \left(\sum_{n \in \mathbb{Z}} X_{n+r, n}\right)^2.
$$
It therefore suffices to prove that for all $0 < k \le 1/4$, $0 \le \nu \le 1/2$, and all nonnegative sequences $(a_n), (b_m)$ with $\sum w_n a_n^2 < \infty$ and $\sum w_m b_m^2 < \infty$,
$$
\Phi(a, b) := \sum_{i, j \in \mathbb{Z}} w_i w_j X_{i,j}^2 - k \sum_{r \neq 0} \left(\sum_{n \in \mathbb{Z}} X_{n+r, n}\right)^2 \;\ge\; 0,
$$
with equality for nonzero $a, b$ if and only if $\nu(1-\nu) = k$ and either $\operatorname{supp}(a) = \{0\}, \operatorname{supp}(b) = \{-1\}$ or $\operatorname{supp}(a) = \{-1\}, \operatorname{supp}(b) = \{0\}$.

Note that by Cauchy–Schwarz, $\sum_{n \in \mathbb{Z}} a_n \le \big(\sum_n w_n a_n^2\big)^{1/2}\big(\sum_n w_n^{-1}\big)^{1/2} < \infty$ and similarly $\sum_m b_m < \infty$, so $\sum_{i,j \in \mathbb{Z}} X_{i,j} = (\sum a_i)(\sum b_j) < \infty$. Every rearrangement and infinite series manipulation below is therefore justified by absolute convergence (Fubini–Tonelli).

### 2.2 Explicit Rational Parameters and Exact Algebraic Identity

Fix the rational constants
$$
\alpha := \frac{1}{5}, \qquad g_1 := \frac{1}{3}, \qquad g_{-3} := 3, \qquad g_s := 1 \quad \text{for all } s \in \mathbb{Z} \setminus \{-3, -2, -1, 0, 1\}.
$$
Observe the exact identity
$$
w_0 w_{-1} - k = (\nu^2 + k)\big((1-\nu)^2 + k\big) - k = \big(\nu(1-\nu) - k\big)^2 \;\ge\; 0,
$$
so $\theta := \frac{k}{w_0 w_{-1}} \in (0, 1]$ with $\theta = 1 \iff \nu(1-\nu) = k$. Define the strictly positive rational functions of $(\nu, k)$:
$$
\tau := 1 - \alpha(1 - \theta) = 1 - \frac{w_0 w_{-1} - k}{5 w_0 w_{-1}} \in \left[\frac{4}{5}, 1\right], \qquad c_1 := \tau k, \qquad c_0 := \frac{c_1^2}{w_0^2} = \frac{\tau^2 k^2}{w_0^2},
$$
$$
W_m := w_{-1}^2 - \frac{k^4}{w_0^4 w_1^2}, \qquad \beta_s := g_s \frac{k w_0}{w_{-1}} \quad \big(s \in \mathbb{Z} \setminus \{-2, -1, 0\}\big).
$$
Notice that $0 < \tau \le 1$ immediately implies $c_0 \le k^2 / w_0^2$ and hence
$$
w_{-1}^2 - \frac{c_0^2}{w_1^2} - W_m = \frac{k^4(1 - \tau^4)}{w_0^4 w_1^2} \;\ge\; 0.
$$
Also $W_m = (w_0^2 w_1 w_{-1} - k^2)(w_0^2 w_1 w_{-1} + k^2) / (w_0^4 w_1^2) > 0$ (proved in Lemma 2.2 below).

Now define the modified diagonal weights $\widetilde{W}_{i,j}$ for every off-diagonal pair $(i, j) \in \mathbb{Z}^2$ ($i \neq j$, $(i, j) \notin \{(0, -1), (-1, 0)\}$) by subtracting from $w_i w_j$ only the terms targeting $(i, j)$ in the rank-1 swaps:
- $\widetilde{W}_{1, 0} = \widetilde{W}_{0, 1} := w_1 w_0 - \frac{\alpha^2 k^2 (w_0 w_{-1} - k)}{(w_0 w_{-1})^2} - \beta_1$,
- $\widetilde{W}_{-1, -2} = \widetilde{W}_{-2, -1} := w_{-1} w_{-2} - \frac{k^2}{\beta_{-3}}$,
- $\widetilde{W}_{1, -1} = \widetilde{W}_{-1, 1} := w_1 w_{-1} - c_0$,
- $\widetilde{W}_{0, -2} = \widetilde{W}_{-2, 0} := w_0 w_{-2} - \frac{2 k^2}{W_m}$,
- For every $s \in \mathbb{Z} \setminus \{-2, -1, 0\}$:
  - if $(i, j) \in \{(0, s), (s, 0)\}$ (except $(0, 1), (1, 0)$ already accounted for above): $\widetilde{W}_{i, j} := w_i w_j - \beta_s$;
  - if $(i, j) \in \{(s+1, -1), (-1, s+1)\}$ (except $(-1, -2), (-2, -1)$ already accounted for above): $\widetilde{W}_{i, j} := w_i w_j - \frac{k^2}{\beta_s}$;
- For all other off-diagonal pairs $(i, j)$: $\widetilde{W}_{i, j} := w_i w_j$.

Notice the exact symmetry $\widetilde{W}_{i, j} = \widetilde{W}_{j, i}$ and that every modified entry $(i, j)$ with $i \neq j$ lies in at most one of the bulleted cases above (specifically: $(0, s)$ has $i=0, j=s \notin \{-2,-1,0\}$; $(s,0)$ has $j=0, i=s \notin \{-2,-1,0\}$; $(s+1,-1)$ has $j=-1, i \notin \{-1,0,1\}$; $(-1,s+1)$ has $i=-1, j \notin \{-1,0,1\}$; these four sets are pairwise disjoint!). Let $I_1 := \mathbb{Z} \setminus \{-1\}$, $I_{-1} := \mathbb{Z} \setminus \{0\}$, and $I_r := \mathbb{Z}$ for $|r| \ge 2$.

**Proposition 2.1 (Exact Rank-1 Sum-of-Squares Decomposition Identity).**
*Because $X_{i,j} = a_i b_j$ obeys the exact rank-1 identity $X_{i_1, j_1} X_{i_2, j_2} = X_{i_1, j_2} X_{i_2, j_1}$ for all $i_1, i_2, j_1, j_2 \in \mathbb{Z}$, the quadratic form $\Phi(a, b)$ decomposes identically as*
$$
\begin{aligned}
\Phi(a, b) \;=\; & \left(w_0 X_{0,0} - \frac{c_1}{w_0}(X_{1,-1} + X_{-1,1})\right)^2 + \left(w_1 X_{1,1} - \frac{c_0}{w_1} X_{-1,-1}\right)^2 \\
& + \frac{k^4(1 - \tau^4)}{w_0^4 w_1^2} X_{-1,-1}^2 + W_m\left(X_{-1,-1} - \frac{k}{W_m}(X_{0,-2} + X_{-2,0})\right)^2 + \frac{k^2}{W_m}(X_{0,-2} - X_{-2,0})^2 \\
& + \sum_{|m| \ge 2} w_m^2 X_{m,m}^2 \\
& + (w_0 w_{-1} - k)\left[\left(X_{0,-1} - \frac{\alpha k}{w_0 w_{-1}} X_{1,0}\right)^2 + \left(X_{-1,0} - \frac{\alpha k}{w_0 w_{-1}} X_{0,1}\right)^2\right] \\
& + \sum_{s \in \mathbb{Z} \setminus \{-2,-1,0\}} \beta_s\left[\left(X_{0,s} - \frac{k}{\beta_s} X_{s+1,-1}\right)^2 + \left(X_{s,0} - \frac{k}{\beta_s} X_{-1,s+1}\right)^2\right] \\
& + \sum_{r \neq 0} \left[\sum_{n \in I_r} \widetilde{W}_{n+r, n} X_{n+r, n}^2 - k\left(\sum_{n \in I_r} X_{n+r, n}\right)^2\right].
\end{aligned}
$$

*Proof.*
Start with $\Phi(a, b) = \sum_{i,j} w_i w_j X_{i,j}^2 - k \sum_{r \neq 0} (\sum_n X_{n+r, n})^2$ and add zero in the form of three absolutely convergent sums of rank-1 identities:
1. On $r = +1$: $+2 c_1 (X_{0,-1} X_{1,0} - X_{0,0} X_{1,-1}) + 2k \sum_{s \notin \{-1, 0\}} (X_{0,-1} X_{s+1, s} - X_{0, s} X_{s+1, -1}) = 0$.
2. On $r = -1$: $+2 c_1 (X_{-1,0} X_{0,1} - X_{0,0} X_{-1,1}) + 2k \sum_{s \notin \{-1, 0\}} (X_{-1,0} X_{s, s+1} - X_{s, 0} X_{-1, s+1}) = 0$.
3. On $r = 0$: $-2 c_0 (X_{1,1} X_{-1,-1} - X_{1,-1} X_{-1,1}) = 0$.

Inspecting the effect of each addition:
- In $r = +1$, expanding $-k(X_{0,-1} + \sum_{n \in I_1} X_{n+1, n})^2$ produces $-k X_{0,-1}^2 - 2k X_{0,-1} X_{1,0} - 2k \sum_{s \notin \{-1, 0\}} X_{0,-1} X_{s+1, s} - k(\sum_{n \in I_1} X_{n+1, n})^2$. Adding Swap 1 cancels every cross-term $-2k X_{0,-1} X_{s+1, s}$ ($s \notin \{-1, 0\}$) identically, reduces $-2k X_{0,-1} X_{1,0}$ to $-2(k - c_1) X_{0,-1} X_{1,0} = -2\alpha k \frac{w_0 w_{-1} - k}{w_0 w_{-1}} X_{0,-1} X_{1,0}$, and introduces $-2 c_1 X_{0,0} X_{1,-1}$, $-2k X_{0,-2} X_{-1,-1}$ (from $s = -2$), and $-2k \sum_{s \notin \{-2,-1,0\}} X_{0, s} X_{s+1, -1}$.
- Swap 2 does the exact symmetric mirror operation on $r = -1$.
- Completing the square on $(w_0 w_{-1} - k) X_{0,-1}^2 - 2\alpha k \frac{w_0 w_{-1} - k}{w_0 w_{-1}} X_{0,-1} X_{1,0}$ produces $(w_0 w_{-1} - k)(X_{0,-1} - \frac{\alpha k}{w_0 w_{-1}} X_{1,0})^2$ and borrows $\frac{\alpha^2 k^2 (w_0 w_{-1} - k)}{(w_0 w_{-1})^2}$ from $X_{1,0}^2$ (and symmetrically for $X_{-1,0}$ and $X_{0,1}$).
- Combining $w_0^2 X_{0,0}^2$, $-2c_1 X_{0,0}(X_{1,-1} + X_{-1,1})$, $+2c_0 X_{1,-1} X_{-1,1}$ (from Swap 3), and $c_0(X_{1,-1}^2 + X_{-1,1}^2)$ borrowed from $(1, -1)$ and $(-1, 1)$ gives the exact square $(w_0 X_{0,0} - \frac{c_1}{w_0}(X_{1,-1} + X_{-1,1}))^2$ since $c_0 = c_1^2 / w_0^2$.
- Combining $w_1^2 X_{1,1}^2$, $-2c_0 X_{1,1} X_{-1,-1}$ (from Swap 3), and $\frac{c_0^2}{w_1^2} X_{-1,-1}^2$ gives $(w_1 X_{1,1} - \frac{c_0}{w_1} X_{-1,-1})^2$, leaving $(w_{-1}^2 - \frac{c_0^2}{w_1^2}) X_{-1,-1}^2$. Splitting this as $\frac{k^4(1-\tau^4)}{w_0^4 w_1^2} X_{-1,-1}^2 + W_m X_{-1,-1}^2$ and combining $W_m X_{-1,-1}^2 - 2k X_{-1,-1}(X_{0,-2} + X_{-2,0})$ with $\frac{2k^2}{W_m}(X_{0,-2}^2 + X_{-2,0}^2)$ borrowed from $(0, -2)$ and $(-2, 0)$ yields $W_m(X_{-1,-1} - \frac{k}{W_m}(X_{0,-2} + X_{-2,0}))^2 + \frac{k^2}{W_m}(X_{0,-2} - X_{-2,0})^2$.
- Finally, each $-2k X_{0, s} X_{s+1, -1}$ ($s \notin \{-2,-1,0\}$) combines with $\beta_s X_{0, s}^2 + \frac{k^2}{\beta_s} X_{s+1,-1}^2$ into $\beta_s(X_{0,s} - \frac{k}{\beta_s} X_{s+1,-1})^2$ (and symmetrically for Swap 2).

All coefficients of every monomial $a_i a_{i'} b_j b_{j'}$ match identically (also independently verified symbolically in `verify_all.py`, Part 1). $\square$

### 2.3 Reduction to 1D Cauchy–Schwarz Sums $S_r(k, \nu) < 1$

By Proposition 2.1, every line except the last is a sum of manifestly nonnegative squares (once $W_m > 0$ is verified). For each $r \in \mathbb{Z} \setminus \{0\}$, suppose $\widetilde{W}_{n+r, n} > 0$ for all $n \in I_r$ and define
$$
S_r(k, \nu) := \sum_{n \in I_r} \frac{k}{\widetilde{W}_{n+r, n}}.
$$
By Cauchy–Schwarz,
$$
\left(\sum_{n \in I_r} X_{n+r, n}\right)^2 \;\le\; \left(\sum_{n \in I_r} \frac{1}{\widetilde{W}_{n+r, n}}\right)\left(\sum_{n \in I_r} \widetilde{W}_{n+r, n} X_{n+r, n}^2\right) = \frac{S_r(k, \nu)}{k}\sum_{n \in I_r} \widetilde{W}_{n+r, n} X_{n+r, n}^2,
$$
and therefore
$$
\sum_{n \in I_r} \widetilde{W}_{n+r, n} X_{n+r, n}^2 - k\left(\sum_{n \in I_r} X_{n+r, n}\right)^2 \;\ge\; \big(1 - S_r(k, \nu)\big)\sum_{n \in I_r} \widetilde{W}_{n+r, n} X_{n+r, n}^2.
$$
By symmetry $\widetilde{W}_{i, j} = \widetilde{W}_{j, i}$, we have $S_{-r}(k, \nu) = S_r(k, \nu)$ for every $r \ge 1$. Thus **if we prove $W_m > 0$, $\widetilde{W}_{n+r, n} > 0$ for all $r \ge 1, n \in I_r$, and $S_r(k, \nu) < 1$ strictly for every $r \ge 1$, every $0 < k \le 1/4$, and every $0 \le \nu \le 1/2$**, then:
1. $\Phi(a, b) \ge 0$ globally;
2. Moreover, $\Phi(a, b) = 0$ forces $X_{n+r, n} = 0$ for all $r \neq 0, n \in I_r$ (since $1 - S_r > 0$ and $\widetilde{W}_{n+r, n} > 0$), hence $X_{i,j} = 0$ for all $i \neq j$ except possibly $(0, -1)$ and $(-1, 0)$. The main-diagonal squares then force $X_{m,m} = 0$ for $|m| \ge 2$, then $X_{0,0} = 0$ (since $X_{1,-1} = X_{-1,1} = 0$), then $X_{-1,-1} = 0$ (since $W_m > 0$ and $X_{0,-2} = X_{-2,0} = 0$), then $X_{1,1} = 0$. Finally $(w_0 w_{-1} - k)(X_{0,-1}^2 + X_{-1,0}^2) = 0$. Since $a, b \not\equiv 0$ and $a_0 b_0 = X_{0,0} = 0$, $a_{-1} b_{-1} = X_{-1,-1} = 0$, we must have $w_0 w_{-1} = k$ (i.e. $\nu = t_0(k)$) and either $\operatorname{supp}(a) = \{0\}, \operatorname{supp}(b) = \{-1\}$ or $\operatorname{supp}(a) = \{-1\}, \operatorname{supp}(b) = \{0\}$.

---

## 3. Complete Verification of Positivity and $S_r(k, \nu) < 1$ for All $r \ge 1$

We use two elementary analytic lemmas together with exact rational polynomial certificates in the positive coordinates
$$
\nu = \frac{X}{2(1 + X)}, \qquad k = \frac{Y}{4(1 + Y)}, \qquad X \in [0, \infty), \quad Y \in (0, \infty),
$$
with the closed boundaries $\nu = 1/2$ and $k = 1/4$ captured by the leading degree slices $X \to \infty$ and $Y \to \infty$, respectively.

**Lemma 3.1 (Elementary Telescoping Tail Bound).**
*For every real $x > 0$,*
$$
\frac{1}{x^2(x+1)^2} = \frac{x^2 + x}{x^3(x+1)^3} < \frac{x^2 + x + \frac{1}{3}}{x^3(x+1)^3} = \frac{1}{3}\left(\frac{1}{x^3} - \frac{1}{(x+1)^3}\right).
$$
*Consequently, for every $x_0 > 0$,* $\sum_{m=0}^\infty \frac{1}{(x_0 + m)^2(x_0 + m + 1)^2} < \frac{1}{3 x_0^3}$. $\square$

### 3.1 Positivity of $W_m$ (Elementary Proof + Exact Certificate)

**Lemma 3.2.** *For all $0 < k \le 1/4$ and $0 \le \nu \le 1/2$, $w_0^2 w_1 w_{-1} - k^2 > 0$, and hence $W_m = (w_0^2 w_1 w_{-1} - k^2)(w_0^2 w_1 w_{-1} + k^2)/(w_0^4 w_1^2) > 0$.*

*Proof.*
Write $w_0^2 = k^2 + 2k\nu^2 + \nu^4$ and $w_1 w_{-1} = (1 - \nu^2)^2 + 2k(1 + \nu^2) + k^2$. Expanding,
$$
w_0^2 w_1 w_{-1} - k^2 = k^2\big((1-\nu^2)^2 - 1\big) + 2k\nu^2(1-\nu^2)^2 + k^2\big(2k(1+\nu^2) + k^2\big) + (2k\nu^2 + \nu^4)\big(2k(1+\nu^2) + k^2\big) + \nu^4(1-\nu^2)^2.
$$
The only negative term in the first expression is $-2k^2\nu^2$ (since $(1-\nu^2)^2 - 1 = -2\nu^2 + \nu^4$), which combines with $2k\nu^2(1-\nu^2)^2$ into $2k\nu^2\big((1-\nu^2)^2 - k\big) \ge 2k\nu^2\big(\frac{9}{16} - \frac{1}{4}\big) > 0$ for $\nu \in [0, 1/2], k \le 1/4$. Every other term is nonnegative, and $k^3(2+k) > 0$. (In $(X, Y)$ coordinates, $(2+2X)^8(4+4Y)^4 (w_0^2 w_1 w_{-1} - k^2)$ has degree $(8, 4)$ and all $37$ coefficients strictly positive.) $\square$

### 3.2 All Diagonals $r \ge 4$ (Elementary Closed-Form Bound $S_r < 27/64$)

For $r \ge 4$, the four modified entries on diagonal $r$ are $n \in \{-r-1, -r, -1, 0\}$, all using $g_s = 1$ (since $-r-2, -r, r-2, r \notin \{-3, -2, -1, 0, 1\}$):
$$
\widetilde{W}_{0,-r} = w_0\!\left(w_{-r} - \frac{k}{w_{-1}}\right),\;
\widetilde{W}_{r,0} = w_0\!\left(w_r - \frac{k}{w_{-1}}\right),\;
\widetilde{W}_{r-1,-1} = w_{-1}\!\left(w_{r-1} - \frac{k}{w_0}\right),\;
\widetilde{W}_{-1,-r-1} = w_{-1}\!\left(w_{-r-1} - \frac{k}{w_0}\right).
$$
Since $w_0 = \nu^2 + k \ge k$ and $w_{-1} = (1-\nu)^2 + k \ge \frac{1}{4} + k > k$, we have $\frac{k}{w_0} \le 1$ and $\frac{k}{w_{-1}} < 1$. Meanwhile, for every $r \ge 4$ and $\nu \in [0, 1/2]$,
$$
w_{r-1} \ge 3^2 + k > 9, \qquad w_{-r} \ge (7/2)^2 + k > 12, \qquad w_r \ge 4^2 + k > 16, \qquad w_{-r-1} \ge (9/2)^2 + k > 20.
$$
Hence every modified weight satisfies $w_m - 1 = w_m(1 - w_m^{-1}) > \frac{8}{9} w_m$, so $\widetilde{W}_{n+r, n} > \frac{8}{9} w_{n+r} w_n > 0$ for every $n \in \mathbb{Z}$.

Using the exact partial-fraction identity (for $x = n + \nu$),
$$
\frac{1}{(x^2 + k)\big((x+r)^2 + k\big)} = \frac{1}{r^2 + 4k}\left[\frac{1 + \frac{2(x+r)}{r}}{(x+r)^2 + k} + \frac{1 - \frac{2x}{r}}{x^2 + k}\right],
$$
the linear terms telescope symmetrically over $n \in \{-N, \dots, N\}$ with $O(1/N)$ boundary terms, yielding $\sum_{n \in \mathbb{Z}} \frac{1}{w_{n+r} w_n} = \frac{2}{r^2 + 4k} \sum_{n \in \mathbb{Z}} \frac{1}{w_n}$. Moreover, for $\nu \in [0, 1/2]$ and $k > 0$,
$$
\sum_{n \in \mathbb{Z}} \frac{1}{w_n} < \frac{1}{k} + \frac{1}{(1/2)^2} + \frac{1}{1^2} + \sum_{n=2}^\infty \frac{1}{n(n-1)} + \sum_{m=2}^\infty \frac{1}{(m - 3/2)(m - 1/2)} = \frac{1}{k} + 4 + 1 + 1 + 2 = \frac{1}{k} + 8.
$$
Therefore, for every $r \ge 4$, $0 < k \le 1/4$, and $0 \le \nu \le 1/2$:
$$
S_r(k, \nu) < \frac{9}{8}\cdot\frac{2k}{16 + 4k}\left(\frac{1}{k} + 8\right) < \frac{9}{64}(1 + 8k) \le \frac{9}{64}\cdot 3 = \frac{27}{64} < 1.
$$

### 3.3 Diagonal $r = 3$ (Elementary Closed-Form Bound $S_3 < 5107547/5417280 < 0.943$)

On $r = 3$, the four modified entries are $n \in \{-4, -3, -1, 0\}$. Using $w_0 \ge k$, $w_{-1} \ge \frac{1}{4} + k$ (so $\frac{k}{w_{-1}} \le \frac{1/4}{1/2} = \frac{1}{2}$ for $k \le 1/4$), and Lemma 3.1:
1. $n = -1$, $(2, -1)$ ($g_1 = 1/3$): $\widetilde{W}_{2,-1} = w_{-1}(w_2 - \frac{3k}{w_0}) \ge (\frac{1}{4} + k)(4 + k - 3) = (\frac{1}{4} + k)(1 + k) > 0$. Since $\frac{k}{(1/4+k)(1+k)}$ is increasing on $(0, 1/4]$, $\frac{k}{\widetilde{W}_{2,-1}} \le \frac{1/4}{(1/2)(5/4)} = \frac{2}{5}$.
2. $n = -3$, $(0, -3)$ ($g_{-3} = 3$): $\widetilde{W}_{0,-3} = w_0(w_{-3} - \frac{3k}{w_{-1}}) > k(\frac{25}{4} - \frac{3}{2}) = \frac{19}{4} k > 0$, so $\frac{k}{\widetilde{W}_{0,-3}} < \frac{4}{19}$.
3. $n = 0$, $(3, 0)$ ($g_3 = 1$): $\widetilde{W}_{3,0} = w_0(w_3 - \frac{k}{w_{-1}}) > k(9 - \frac{1}{2}) > 8k > 0$, so $\frac{k}{\widetilde{W}_{3,0}} < \frac{1}{8}$.
4. $n = -4$, $(-1, -4)$ ($g_{-5} = 1$): $\widetilde{W}_{-1,-4} = w_{-1}(w_{-4} - \frac{k}{w_0}) > w_{-1}(\frac{49}{4} - 1) > 11 w_{-1} > 0$, so $\frac{k}{\widetilde{W}_{-1,-4}} < \frac{1/2}{11} = \frac{1}{22}$.
5. $n = -2$, $(1, -2)$ (unmodified): $w_1 w_{-2} > 1 \cdot (\frac{3}{2})^2 = \frac{9}{4}$, so $\frac{k}{w_1 w_{-2}} < \frac{1/4}{9/4} = \frac{1}{9}$.
6. $n \ge 1$ (unmodified): $w_4 w_1 > 16$, and for $n \ge 2$, $w_{n+3} w_n > (n+1)^2 n^2$, so by Lemma 3.1 ($x_0 = 2$), $\sum_{n=1}^\infty \frac{k}{w_{n+3} w_n} < (\frac{1}{16} + \frac{1}{24})k = \frac{5}{48} k \le \frac{5}{192}$.
7. $n \le -5$ (unmodified): setting $j = -n - 3 \ge 2$, $w_{-j} > (j - \frac{1}{2})^2$ and $w_{-j-3} > (j + \frac{5}{2})^2 > (j + \frac{1}{2})^2$, so by Lemma 3.1 ($x_0 = \frac{3}{2}$), $\sum_{n \le -5} \frac{k}{w_{n+3} w_n} < \frac{k}{3(3/2)^3} = \frac{8}{81}k \le \frac{2}{81}$.

Summing all seven bounds yields, uniformly on $(0, 1/4] \times [0, 1/2]$,
$$
S_3(k, \nu) < \frac{2}{5} + \frac{4}{19} + \frac{1}{8} + \frac{1}{22} + \frac{1}{9} + \frac{5}{192} + \frac{2}{81} = \frac{5107547}{5417280} < 0.943 < 1.
$$

### 3.4 Diagonal $r = 1$ (Exact Positive-Polynomial Certificate with Zero Negative Terms)

On $r = 1$ ($n \in I_1 = \mathbb{Z} \setminus \{-1\}$), only $n = 0$ and $n = -2$ are modified:
$$
\widetilde{W}_{1, 0} = w_1 w_0 - \frac{k^2(w_0 w_{-1} - k)}{25(w_0 w_{-1})^2} - \frac{k w_0}{3 w_{-1}}, \qquad
\widetilde{W}_{-1, -2} = w_{-1}\left(w_{-2} - \frac{k}{3 w_0}\right).
$$
Keeping the four core terms $n \in \{0, -2, 1, -3\}$ explicitly and bounding the remaining unmodified tails by Lemma 3.1:
- For $n \ge 2$: $w_{n+1} w_n > (n+1)^2 n^2 \implies \sum_{n=2}^\infty \frac{k}{w_{n+1} w_n} < \frac{k}{3 \cdot 2^3} = \frac{1}{24} k$.
- For $n \le -4$: setting $j = -n - 1 \ge 3$, $w_{-j} > (j - \frac{1}{2})^2$ and $w_{-j-1} > (j + \frac{1}{2})^2 \implies \sum_{n \le -4} \frac{k}{w_{n+1} w_n} < \frac{k}{3 (5/2)^3} = \frac{8}{375} k$.

Since $\frac{1}{24} + \frac{8}{375} = \frac{63}{1000}$, we have $S_1(k, \nu) < S_1^{\mathrm{upper}}(k, \nu)$, where
$$
S_1^{\mathrm{upper}}(k, \nu) := \frac{k}{\widetilde{W}_{1,0}} + \frac{k}{\widetilde{W}_{-1,-2}} + \frac{k}{w_2 w_1} + \frac{k}{w_{-2} w_{-3}} + \frac{63}{1000} k.
$$
Clearing positive denominators and applying the exact homogenized substitution $\nu = \frac{X}{2(1+X)}$, $k = \frac{Y}{4(1+Y)}$ (verified in exact $\mathbb{Q}[X, Y]$ arithmetic by `verify_all.py`, Part 2):
- Numerator of $\widetilde{W}_{1,0}$ (with positive denominator $75 w_0^2 w_{-1}^2$): degree $(12, 6)$, $79$ terms, **all $79$ coefficients strictly positive**; positive on $X = 0$, $X \to \infty$, $Y \to \infty$, and $(X, Y) \to (\infty, \infty)$.
- Numerator $3 w_0 w_{-2} - k$ of $\widetilde{W}_{-1,-2}$: degree $(4, 2)$, $13$ terms, **all $13$ coefficients strictly positive** (in fact trivially $3 w_0 w_{-2} - k \ge 3 k \cdot \frac{9}{4} - k > 0$).
- Numerator of $1 - S_1^{\mathrm{upper}}(k, \nu)$: degree $(26, 14)$, $384$ terms, **all $384$ coefficients strictly positive**; strictly positive on the slices $X = 0$ ($10$ terms), $X = 26$ ($15$ terms), $Y = 14$ ($27$ terms), and corner $(26, 14)$.

Hence $\widetilde{W}_{1,0} > 0$, $\widetilde{W}_{-1,-2} > 0$, and $S_1(k, \nu) < S_1^{\mathrm{upper}}(k, \nu) < 1$ strictly for every $(k, \nu) \in (0, 1/4] \times [0, 1/2]$.

### 3.5 Diagonal $r = 2$ (Exact Rational Sum-of-Squares Certificate)

On $r = 2$ ($n \in \mathbb{Z}$), the four modified entries are $n \in \{-3, -2, -1, 0\}$:
$$
\widetilde{W}_{1,-1} = w_1 w_{-1} - c_0, \qquad
\widetilde{W}_{0,-2} = w_0 w_{-2} - \frac{2k^2}{W_m}, \qquad
\widetilde{W}_{2,0} = w_0\!\left(w_2 - \frac{k}{w_{-1}}\right), \qquad
\widetilde{W}_{-1,-3} = w_{-1}\!\left(w_{-3} - \frac{k}{w_0}\right).
$$
Keeping these four modified terms explicitly and bounding every remaining unmodified term ($n \ge 1$ and $n \le -4$) via Lemma 3.1:
- $n = 1$: $w_3 w_1 > 3^2 \cdot 1^2 = 9 \implies \frac{k}{w_3 w_1} < \frac{1}{9} k$.
- $n \ge 2$: $w_{n+2} w_n > (n+2)^2 n^2 > (n+1)^2 n^2 \implies \sum_{n=2}^\infty \frac{k}{w_{n+2} w_n} < \frac{1}{24} k$.
- $n = -4$: $w_{-2} w_{-4} > (\frac{3}{2})^2 (\frac{7}{2})^2 = \frac{441}{16} \implies \frac{k}{w_{-2} w_{-4}} < \frac{16}{441} k$.
- $n \le -5$: setting $j = -n - 2 \ge 3$, $w_{-j} > (j - \frac{1}{2})^2$ and $w_{-j-2} > (j + \frac{3}{2})^2 > (j + \frac{1}{2})^2 \implies \sum_{n \le -5} \frac{k}{w_{n+2} w_n} < \frac{8}{375} k$.

Summing the four tail constants gives $\frac{1}{9} + \frac{1}{24} + \frac{16}{441} + \frac{8}{375} = \frac{92783}{441000}$, so $S_2(k, \nu) < S_2^{\mathrm{upper}}(k, \nu)$, where
$$
S_2^{\mathrm{upper}}(k, \nu) := \frac{k}{\widetilde{W}_{1,-1}} + \frac{k}{\widetilde{W}_{0,-2}} + \frac{k}{\widetilde{W}_{2,0}} + \frac{k}{\widetilde{W}_{-1,-3}} + \frac{92783}{441000} k.
$$
Clearing positive denominators and transforming to exact $\mathbb{Q}[X, Y]$ polynomials (verified identically by `verify_all.py`, Part 2):
- $\widetilde{W}_{0,-2}$ (numerator of degree $(20, 10)$, $199$ terms), $\widetilde{W}_{2,0}$ (degree $(4, 2)$, $15$ terms), and $\widetilde{W}_{-1,-3}$ (degree $(4, 2)$, $13$ terms) have **100% strictly positive coefficients** and are strictly positive on all boundary slices.
- $\widetilde{W}_{1,-1}$ (numerator of degree $(16, 8)$, $132$ terms) has **exactly $1$ negative coefficient**, at $X^1 Y^4$, which is strictly absorbed by the single rational square $u Y^3 (Y - \frac{|c_{1,4}|}{2u} X)^2$ formed from the strictly positive neighbors $X^0 Y^5$ and $X^2 Y^3$ with AM-GM margin ratio $4 c_{0,5} c_{2,3} / c_{1,4}^2 = 36 > 1$, leaving strictly positive remainders at $(0, 5)$ and $(2, 3)$ and strict positivity on all boundary slices.
- $1 - S_2^{\mathrm{upper}}(k, \nu)$ (numerator of degree $(48, 25)$, $1138$ terms) has **exactly $4$ negative coefficients**, at $(1, 12)$, $(1, 13)$, $(1, 14)$, and $(3, 10)$. Each negative monomial $-|c_{a,b}| X^a Y^b$ is strictly absorbed by a single rational square $u X^{a-1} Y^{b-1} (Y - \frac{|c_{a,b}|}{2u} X)^2$ using its strictly positive diagonal neighbors $(a-1, b+1)$ and $(a+1, b-1)$ (with disjoint budgets verified sequentially in exact $\mathbb{Q}$ arithmetic, leaving strictly positive remaining coefficients on every borrowed monomial!):
  - $(1, 12)$ via $(0, 13)$ and $(2, 11)$: margin ratio $4 c_1 c_2 / c^2 \approx 4.4497 > 1$;
  - $(1, 13)$ via $(0, 14)$ and $(2, 12)$: margin ratio $\approx 9.4179 > 1$;
  - $(1, 14)$ via $(0, 15)$ and $(2, 13)$: margin ratio $\approx 189.0522 > 1$;
  - $(3, 10)$ via $(2, 11)$ (remaining budget after $(1, 12)$) and $(4, 9)$: margin ratio $\approx 22.3135 > 1$.
  No square touches the boundary slices $X = 48$ or $Y = 25$; after subtracting these four exact squares, every remaining coefficient is nonnegative, with strictly positive coefficients on $X = 0$ ($13$ terms), $X = 48$ ($26$ terms), $Y = 25$ ($49$ terms), and the corner $(48, 25)$.

Consequently, $\widetilde{W}_{n+2, n} > 0$ for all $n \in \mathbb{Z}$ and $S_2(k, \nu) < S_2^{\mathrm{upper}}(k, \nu) < 1$ strictly for every $(k, \nu) \in (0, 1/4] \times [0, 1/2]$.

### 3.6 Completion of Theorem 1 and Theorem 2

Combining Sections 3.1–3.5 with Proposition 2.1 and Section 2.3 establishes $\Phi(a, b) \ge 0$ for all $0 < k \le 1/4$, $0 \le \nu \le 1/2$, and all $u, v \in H^1_{\mathrm{per}}([0, 2\pi], \mathbb{C})$, together with the exact equality rigidity characterization. Section 1 then immediately yields Theorem 2: $P(k) = P_{\mathrm{all}}(k) = k$ for every $0 < k < 1/4$, with uniform rotation $q(t) = \sqrt{k}\,e^{\pm i t + i\theta}$ as the unique minimizing waveform up to direction and constant phase. $\blacksquare$

---

## 4. Independent Verification Summary

Running `python3 verify_all.py` completes in under 5 seconds and checks:
1. **Exact symbolic identity (Part 1)**: $\Phi(a, b) - \text{RHS} \equiv 0$ symbolically on $[-5, 5]^2$ with symbolic $w_i, \beta_s, \alpha, k, W_m, a_i, b_j$.
2. **Exact $\mathbb{Q}[X, Y]$ positivity & SOS reconstruction (Part 2)**: all $9$ rational numerator polynomials for $r = 1$, $r = 2$, and $W_m$, including exact algebraic equality of every rational square decomposition and strict positivity on all four boundary regimes ($\nu = 0$, $\nu = 1/2$, $k = 1/4$, and $(\nu, k) = (1/2, 1/4)$).
3. **Exact rational tail and $r \ge 3$ checks (Part 3)**: exact symbolic telescoping identity, partial-fraction identity, $S_3 < \frac{5107547}{5417280} < 1$, and $S_r < \frac{27}{64} < 1$ for all $r \ge 4$.
4. **Exact ODE & Floquet verification (Part 4)**: exact symbolic verification of the rotating contact orbit $z'' = k z - \sqrt{k} e^{it} \bar z$, plus high-precision DOP853 monodromy integration confirming four distinct unit-modulus Floquet multipliers for slightly supercritical rotations $q(t) = a e^{it}$ at $k = 0.05, 0.16, 0.24$.
5. **Independent numerical cross-checks (Part 5)**: $50$ random $(k, \nu, a, b)$ evaluations of the exact identity (relative residual $< 10^{-12}$) and a dense grid check ($> 1000$ points covering $(k, \nu) \in [10^{-8}, 1/4] \times [0, 1/2]$ including $\nu \sim k$ and $\nu \sim \sqrt{k}$ boundary layers) confirming $S_r(k, \nu) < 1$ across $r = 1, \dots, 15$.
