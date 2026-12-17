# Exact Spectral-Disk Coefficient $c_8 = 9/4$, Improved Bounds for $n \in \{3,\dots,7\}$, and Single-Entry Contraction Barriers for Traceless Pure-Dissipator GKLS Generators (`PC-90183`)

## 1. Problem Statement and Main Results

Let $n \ge 3$ and let $V_1, \dots, V_m \in M_n(\mathbb{C})$ be any finite family of traceless $n \times n$ complex jump operators ($\operatorname{tr} V_j = 0$) with no Hamiltonian term and no normality, commutation, or unitality assumptions. Set
$$
G = \sum_{j=1}^m V_j^\dagger V_j, \qquad
\mathcal{L}(X) = \sum_{j=1}^m V_j X V_j^\dagger - \frac{1}{2}(GX + XG),
$$
and let
$$
\nu(\mathcal{L}) = \max_{\|\psi\|=1} \left(\psi^\dagger G \psi - \sum_{j=1}^m |\psi^\dagger V_j \psi|^2\right), \qquad
R(\mathcal{L}) = \max_{\lambda \in \operatorname{spec}(\mathcal{L})\setminus\{0\}} \frac{|\lambda|^2}{-2\operatorname{Re}\lambda}
$$
(with the empty maximum taken to be $0$). For $\nu(\mathcal{L}) > 0$, define the optimal dimension-dependent spectral-disk coefficient
$$
c_n := \sup_{\nu(\mathcal{L}) > 0} \frac{R(\mathcal{L})}{\nu(\mathcal{L})},
$$
so that every eigenvalue $\lambda$ of every traceless pure-dissipator generator $\mathcal{L}$ on $M_n(\mathbb{C})$ satisfies $|\lambda + c_n \nu(\mathcal{L})| \le c_n \nu(\mathcal{L})$.

Set $k := n - 2$ and $H := (n/k)^2$. Chruściński, Denisov, Tarnowski, and Życzkowski (`arXiv:2611.23556v1`, §6) established $c_2 = 1$, the dimension-independent bound $c_n \le 4$, and a qutrit lower bound $c_3 \ge 9/8$, and posed the determination of the optimal dimension-dependent constant $c_n$. In the problem proposal (`PC-90183` / Issue `#1950`, `DelicateNorman/pc-open-questions-20261216`, `disk/`), it was shown that:
1. Over simultaneously unitarily diagonalizable traceless jump families, the sharp supremum is
$$
L_n := \begin{cases} \dfrac{H}{H - 1}, & 3 \le n \le 6 \quad \left(\dfrac{9}{8},\, \dfrac{4}{3},\, \dfrac{25}{16},\, \dfrac{9}{5}\right), \\[8pt] \dfrac{4}{H}, & n \ge 7 \quad \left(\dfrac{100}{49},\, \dfrac{9}{4},\, \dots\right), \end{cases}
$$
so $c_n \ge L_n$ for all $n \ge 3$.
2. For all $n \ge 9$, $c_n = 4/H = L_n$ exactly (`pair.md`).
3. For $n \in \{3, 4, 5, 6, 7, 8\}$, $c_n \le \frac{1}{H t(1-t)}$ at $t = \frac{H-1}{H - 19/60}$ (`refined.md`).

Subsequently, an accepted partial submission (Issue `#2243`) sharpened the upper bounds on $n \in \{3, 4, 5, 6, 7, 8\}$ to $(1.426292,\, 1.576942,\, 1.738900,\, 1.906777,\, 2.078241,\, 2.252068)$ (with $c_8 \le 55392569067/24596320000 \approx 2.252068$), leaving all six dimensions open.

Our main results resolve **$n = 8$ completely and unconditionally**, strictly improve the best known upper bounds across **$n \in \{4, 5, 6, 7\}$** (improving on both `#1950` and `#2243`, and on `#1950` for $n = 3$ as well), and prove a **structural barrier theorem** showing that any proof relying only on a single matrix entry $\langle u, \mathcal{L}^\dagger(Y) v\rangle$ of an arbitrary contraction $Y$ cannot reach $L_n$ for any $n \in \{3, 4, 5, 6, 7\}$.

---

### Main Theorems

> **Theorem 1 (Exact resolution of $n = 8$).**
> $$
> c_8 = \frac{9}{4}.
> $$
> In particular, every traceless pure-dissipator GKLS generator on $M_8(\mathbb{C})$ satisfies $|\lambda + \frac{9}{4}\nu| \le \frac{9}{4}\nu$ for every eigenvalue $\lambda$, and $\frac{9}{4}$ is sharp (approached by the traceless diagonal family $A_{8,b} = \operatorname{diag}(1+ib, 1-ib, -\frac{1}{3}, \dots, -\frac{1}{3})$ as $b \to 0^+$). Combined with the proposer's resolution for $n \ge 9$, this determines $c_n = 4(n-2)^2/n^2$ for **all $n \ge 8$**.

> **Theorem 2 (Exact rational upper bounds for $n \in \{3, 4, 5, 6, 7\}$).**
> Every traceless pure-dissipator GKLS generator on $M_n(\mathbb{C})$ satisfies the unconditional exact rational upper bounds:
> $$
> c_7 \le \frac{405}{196} \approx 2.066327, \qquad
> c_6 \le \frac{1000000}{529011} \approx 1.890320 \quad \left(\text{and } c_6 \le \frac{256}{135} \approx 1.896296\right),
> $$
> $$
> c_5 \le \frac{40000}{23199} \approx 1.724212, \qquad
> c_4 \le \frac{62500}{39699} \approx 1.574347, \qquad
> c_3 \le \frac{62500}{43281} \approx 1.444052.
> $$
> These strictly improve on Issue `#2243` for **$n = 4, 5, 6, 7, 8$** (closing $n = 8$ completely) and improve on `#1950` (`refined.md`) across all six dimensions $n = 3, \dots, 8$. (For $n = 3$ alone, `#2243`'s bound $1.426292$ remains sharper.)

| $n$ | Lower bound $L_n$ | `#1950` (`refined.md`) | `#2243` (prior best) | **This work (exact rational)** | Status |
|---:|---:|---:|---:|---:|---|
| $8$ | $9/4 = 2.250000$ | $207507/91840 \approx 2.259440$ | $2.252068$ | **$9/4 = 2.250000$** | **EXACT ($c_8 = 9/4$)** |
| $7$ | $100/49 \approx 2.040816$ | $1215245/578592 \approx 2.100349$ | $2.078241$ | **$405/196 \approx 2.066327$** | Strictly improves `#2243` by $0.01191$ |
| $6$ | $9/5 = 1.800000$ | $53824/27675 \approx 1.944860$ | $1.906777$ | **$1000000/529011 \approx 1.890320$** | Strictly improves `#2243` by $0.01646$ |
| $5$ | $25/16 = 1.562500$ | $588747/328000 \approx 1.794960$ | $1.738900$ | **$40000/23199 \approx 1.724212$** | Strictly improves `#2243` by $0.01469$ |
| $4$ | $4/3 \approx 1.333333$ | $48841/29520 \approx 1.654505$ | $1.576942$ | **$62500/39699 \approx 1.574347$** | Strictly improves `#2243` by $0.00260$ |
| $3$ | $9/8 = 1.125000$ | $271441/177120 \approx 1.532526$ | $1.426292$ | $62500/43281 \approx 1.444052$ | Improves `#1950` (`#2243` sharper on $n=3$) |

> **Theorem 3 (Single-Entry Contraction Barrier for $n \in \{3, 4, 5, 6, 7\}$).**
> Define the single-entry contraction supremum (the relaxation used in `pair.md` and `refined.md`, where $Y$ is only required to be a contraction with an orthogonal top singular pair rather than an eigenmatrix of $\mathcal{L}^\dagger$):
> $$
> c_n^{\mathrm{pair}} := \sup_{\nu(\mathcal{L}) > 0}\; \sup_{\substack{\|Y\|_{\mathrm{op}} \le 1 \\ Yv = u,\, Y^\dagger u = v,\, u \perp v}} \frac{r\!\big(\langle u, \mathcal{L}^\dagger(Y) v\rangle\big)}{\nu(\mathcal{L})},
> $$
> where $r(z) = |z|^2/(-2\operatorname{Re} z)$ for $\operatorname{Re} z < 0$. Then **$c_n^{\mathrm{pair}} > L_n$ strictly for every $n \in \{3, 4, 5, 6, 7\}$**, with explicit certified rational witnesses:
> $$
> c_3^{\mathrm{pair}} \ge \frac{25}{22} \approx 1.136364 > \frac{9}{8}, \qquad
> c_4^{\mathrm{pair}} \ge \frac{680}{509} \approx 1.335953 > \frac{4}{3}, \qquad
> c_5^{\mathrm{pair}} \ge \frac{3861900}{2455891} \approx 1.572505 > \frac{25}{16},
> $$
> $$
> c_6^{\mathrm{pair}} \ge \frac{12462}{6883} \approx 1.810548 > \frac{9}{5}, \qquad
> c_7^{\mathrm{pair}} \ge \frac{1043000}{510479} \approx 2.043179 > \frac{100}{49}.
> $$
> Consequently, proving $c_n = L_n$ for any $n \in \{3, 4, 5, 6, 7\}$ **necessarily requires eigenmatrix constraints beyond the single $(u, v)$-entry contraction inequality** (just as our proof of $c_8 = 9/4$ uses the traceless off-pair eigenmatrix identity $\langle v, \mathcal{L}^\dagger(Y) q_1\rangle = a_1\lambda$).

---

## 2. Preliminaries: Centered Eigenmatrix, Block Decomposition, and Escape Ensembles

Let $\mathcal{L}$ be a traceless pure-dissipator GKLS generator on $M_n(\mathbb{C})$ with $\nu = \nu(\mathcal{L}) > 0$, and let $\lambda \in \operatorname{spec}(\mathcal{L}^\dagger)\setminus\{0\}$ (the complex conjugates of nonzero eigenvalues of $\mathcal{L}$, leaving $r(\lambda) = |\lambda|^2/(-2\operatorname{Re}\lambda)$ invariant). Let $Z \in M_n(\mathbb{C})\setminus\{0\}$ satisfy $\mathcal{L}^\dagger(Z) = \lambda Z$, where
$$
\mathcal{L}^\dagger(X) = \sum_{j=1}^m V_j^\dagger X V_j - \frac{1}{2}(GX + XG).
$$

### Lemma 2.1 (Optimal Centering and Orthogonal Top Singular Pair)
*There exists $c \in \mathbb{C}$ such that $s := \|Z - cI\|_{\mathrm{op}} > 0$, the normalized centered observable $Y := (Z - cI)/s$ satisfies $\|Y\|_{\mathrm{op}} = 1$ and $\mathcal{L}^\dagger(Y) = \lambda(Y + \alpha I)$ (with $\alpha := c/s$), and there exist orthonormal vectors $u, v \in \mathbb{C}^n$ ($u \perp v$) such that $Yv = u$ and $Y^\dagger u = v$.*

**Proof.** Since $\mathcal{L}^\dagger(I) = 0$ and $\lambda \ne 0$, $Z$ is not a scalar multiple of $I$, so $c \mapsto \|Z - cI\|_{\mathrm{op}}$ is continuous, coercive, and strictly positive; pick a minimizer $c \in \mathbb{C}$ and set $s = \|Z - cI\|_{\mathrm{op}} > 0$, $Y = (Z - cI)/s$. Let $E := \ker(I - Y^\dagger Y)$ be the top right singular space of $Y$. The set $W_E := \{v^\dagger Y v : v \in E,\, \|v\|=1\}$ is the numerical range of the compression of $Y$ to $E$, which is compact and convex by the Toeplitz–Hausdorff theorem (as in `pair.md`: for any two unit vectors in $E$, restricting to their $2$-dimensional span maps the Bloch sphere affinely into $\mathbb{C}$, so its image is a filled ellipse). If $0 \notin W_E$, then by hyperplane separation there exists $z \in \mathbb{C}$ with $|z| = 1$ and $\operatorname{Re}(\bar z\, v^\dagger Y v) > \varepsilon > 0$ for all unit $v \in E$, and by continuity on an open neighborhood $U$ of the unit sphere of $E$ in $S^{2n-1}$. On $U$, $\|(Y - h z I)v\|^2 = \|Yv\|^2 - 2h\operatorname{Re}(\bar z\, v^\dagger Y v) + h^2 \le 1 - 2h\varepsilon + h^2 < 1$ for $0 < h < 2\varepsilon$, while on the compact complement $S^{2n-1}\setminus U$, $\sup \|Yv\| < 1$, so $\|Y - h z I\|_{\mathrm{op}} < 1$ for sufficiently small $h > 0$, contradicting minimality of $c$. Thus $0 \in W_E$; choosing unit $v \in E$ with $v^\dagger Y v = 0$ and setting $u := Yv$ yields $\|u\| = \|v\| = 1$, $u \perp v$, $Yv = u$, and $Y^\dagger u = Y^\dagger Y v = v$. $\square$

### Block Coordinates and Adjoint Symmetry
Set $P := \operatorname{span}\{u, v\}$ and $Q := P^\perp$ ($\dim Q = k = n - 2$). Complete $(u, v)$ to an orthonormal basis of $\mathbb{C}^n$ aligned with $P \oplus Q$. Since $Yv = u$, $Y^\dagger u = v$, and $\|Y\|_{\mathrm{op}} = 1$, the first row of $Y$ is $(0, 1, 0)$ and the second column is $(1, 0, 0)^T$. Thus
$$
Y = \begin{pmatrix} 0 & 1 & 0 \\ y & 0 & w_1^\dagger \\ w_2 & 0 & Y_Q \end{pmatrix}, \qquad
\tilde{Y} := \begin{pmatrix} y & w_1^\dagger \\ w_2 & Y_Q \end{pmatrix}, \qquad \|\tilde{Y}\|_{\mathrm{op}} \le 1,
$$
where $y \in \mathbb{C}$, $w_1, w_2 \in Q$, and $Y_Q \in M_k(\mathbb{C})$. Set $r := |y|$, $a_1 := \|w_1\|$, $a_2 := \|w_2\|$, $b_1 := \sqrt{1 - a_1^2}$, $b_2 := \sqrt{1 - a_2^2}$. Since $\|\tilde{Y}\|_{\mathrm{op}} \le 1$, its first row and first column have Euclidean norm at most $1$, so
$$
r^2 + a_1^2 \le 1, \qquad r^2 + a_2^2 \le 1, \qquad r \le \min(b_1, b_2).
$$

For each jump operator $V_j$ ($\operatorname{tr} V_j = 0$), decompose in the basis $(u, v, Q)$ as
$$
V_j = \begin{pmatrix} a_j + d_j & b_j & u^\dagger D_j \\ c_j & a_j - d_j & v^\dagger D_j \\ C_{j,1} & C_{j,2} & -\frac{2}{k} a_j I_k + F_j \end{pmatrix}, \qquad \operatorname{tr}(F_j) = 0,
$$
where $a_j, d_j, b_j, c_j \in \mathbb{C}$, $C_{j,1}, C_{j,2} \in Q$, $D_j : Q \to P$, and $F_j \in M_k(\mathbb{C})$ is traceless. Define the nonnegative quadratic invariants:
$$
A := \sum_j |a_j|^2, \qquad D_0 := \sum_j |d_j|^2, \qquad S := \frac{1}{2}\sum_j (|b_j|^2 + |c_j|^2), \qquad \delta := S - \left|\sum_j \bar c_j b_j\right| \in [0, S],
$$
$$
C_1 := \sum_j \|C_{j,1}\|^2, \qquad C_2 := \sum_j \|C_{j,2}\|^2, \qquad C := \frac{1}{2}(C_1 + C_2),
$$
$$
D := \frac{1}{k}\sum_j \|D_j\|_F^2, \qquad F := \frac{1}{k}\sum_j \|F_j\|_F^2,
$$
and the real cross-inner-product $s_{da} := \operatorname{Re}\sum_j \bar d_j a_j$. Notice that
$$
g_u := u^\dagger G u = A + D_0 + 2 s_{da} + \sum_j |c_j|^2 + C_1, \qquad
g_v := v^\dagger G v = A + D_0 - 2 s_{da} + \sum_j |b_j|^2 + C_2,
$$
so $g := \frac{1}{2}(g_u + g_v) = A + D_0 + S + C$. If $g = 0$, then $V_j u = V_j v = 0$ for all $j$ and $\lambda = \langle u, \mathcal{L}^\dagger(Y) v\rangle = 0$, a contradiction; hence $g > 0$. By homogeneity of $R/\nu$, we normalize
$$
g = A + D_0 + S + C = 1.
$$
Furthermore, because $\mathcal{L}^\dagger(X^\dagger) = \mathcal{L}^\dagger(X)^\dagger$, replacing $(u, v, Y, \lambda, \alpha)$ by $(v, u, Y^\dagger, \bar\lambda, \bar\alpha)$ preserves $\|Y^\dagger\|_{\mathrm{op}} = 1$, $Y^\dagger u = v$, $u \perp v$, $r(\bar\lambda) = r(\lambda)$, and all invariants $A, D_0, S, \delta, C, D, F, g$, while swapping $a_1 \leftrightarrow a_2$, $g_u \leftrightarrow g_v$, $C_1 \leftrightarrow C_2$, and $s_{da} \leftrightarrow -s_{da}$. Hence we may assume **without loss of generality** that
$$
a_1 \ge a_2.
$$

### Lemma 2.2 (Three Escape-Rate Ensembles $E_1(t), E_2(t), E_3(t)$)
*For every $t \in [0, 1]$, letting $f(\psi) := \psi^\dagger G \psi - \sum_j |\psi^\dagger V_j \psi|^2 \le \nu$:*
$$
\begin{aligned}
\nu \ge E_1(t) &:= H t(1-t) A + t\Big(1 - \frac{t}{3}\Big)(D_0 + S) + t\Big(1 - \frac{1-t}{k}\Big) C + (1-t)\Big(1 - \frac{t}{2}\Big) D + (1-t)\Big(1 - \frac{1-t}{k+1}\Big) F, \\
\nu \ge E_2(t) &:= H t(1-t) A + t(D_0 + S) - \frac{t^2}{2}\delta + t\Big(1 - \frac{1-t}{k}\Big) C + (1-t)\Big(1 - \frac{t}{2}\Big) D + (1-t)\Big(1 - \frac{1-t}{k+1}\Big) F, \\
\nu \ge E_3(t) &:= H t(1-t) A + t(1-t) D_0 + t S + t\Big(1 - \frac{1-t}{k}\Big) C + (1-t)\Big(1 - \frac{t}{2}\Big) D + (1-t)\Big(1 - \frac{1-t}{k+1}\Big) F.
\end{aligned}
$$
*In particular, at $t = 1$: $\nu \ge E_1(1) = \frac{2}{3}(D_0 + S) + C$, $\nu \ge E_2(1) = D_0 + S - \frac{1}{2}\delta + C$, and $\nu \ge E_3(1) = S + C$.*

**Proof.** Take $\psi = \sqrt{t}\,x + \sqrt{1-t}\,e^{i\phi} y$ with $y$ uniform (Haar) on the unit sphere of $Q$, $\phi$ uniform on $[0, 2\pi)$ independent of $(x, y)$, and $x$ drawn from three distributions on the unit sphere of $P$, all satisfying $\mathbb{E}[x x^\dagger] = \frac{1}{2} I_2$:
1. $E_1(t)$: $x$ Haar-uniform on $P$ (proved in `pair.md`).
2. $E_2(t)$: $x$ uniform on $\{(u + e^{i\theta}v)/\sqrt{2},\, (u - e^{i\theta}v)/\sqrt{2}\}$ with $\theta$ chosen so $\operatorname{Re}(e^{2i\theta}\sum_j b_j \bar c_j) = -|\sum_j \bar c_j b_j|$ (proved in `refined.md`): then $x^\dagger B_j x = \pm \frac{1}{2}(e^{i\theta} b_j + e^{-i\theta} c_j)$ is independent of $d_j$, and $\sum_j |x^\dagger B_j x|^2 = \frac{1}{2}(S + \operatorname{Re}(e^{2i\theta}\sum_j b_j \bar c_j)) = \frac{1}{2}\delta$, replacing $\frac{t^2}{3}(D_0 + S)$ by $\frac{t^2}{2}\delta$.
3. $E_3(t)$: $x$ uniform on the orthonormal pair $\{u, v\}$. Here $\mathbb{E}[x x^\dagger] = \frac{1}{2} I_2$ still holds, so the expectation of $\psi^\dagger G \psi$ and all terms involving $a_j, C_j, D_j, F_j$ are identical to $E_1(t)$; only the traceless $P$-block term $\mathbb{E}\sum_j |x^\dagger B_j x|^2$ changes. Since $u^\dagger B_j u = d_j$ and $v^\dagger B_j v = -d_j$, we have $\mathbb{E}\sum_j |x^\dagger B_j x|^2 = D_0$, replacing $-\frac{t^2}{3}(D_0 + S)$ by $-t^2 D_0$. $\square$

---

## 3. Four New Structural Lemmas

### Lemma 3.1 (Spectral Decomposition $\lambda = \lambda_1 + \lambda_2$ and Real-Part Coupling $s_{da}^2 \le D_0 \ell$)
*Write $\lambda = -\Gamma + i\omega$ with $\Gamma > 0$ and $\ell := 1 - r(\lambda) \ge 0$, where $r(\lambda) = (\Gamma^2 + \omega^2)/(2\Gamma) \le 1$. Define the $(k+1) \times m$ matrices*
$$
P_{\mathrm{mat}} := \begin{pmatrix} c^T \\ C_{1,\bullet} \end{pmatrix}, \qquad Q_{\mathrm{mat}} := \begin{pmatrix} b^T \\ C_{2,\bullet} \end{pmatrix},
$$
*with columns $(c_j, C_{j,1})^T$ and $(b_j, C_{j,2})^T$ (so $\frac{1}{2}(\|P_{\mathrm{mat}}\|_F^2 + \|Q_{\mathrm{mat}}\|_F^2) = S + C$). Then:*
1. $\lambda = \lambda_1 + \lambda_2$, *where*
$$
\lambda_1 := -2 D_0 - 2i\operatorname{Im}\sum_j \bar a_j d_j, \qquad
\lambda_2 := \langle P_{\mathrm{mat}}, \tilde{Y} Q_{\mathrm{mat}}\rangle_F - (S + C).
$$
2. *Setting $\Gamma_2 := \Gamma - 2 D_0$ and $M_{SC} := |\langle P_{\mathrm{mat}}, \tilde{Y} Q_{\mathrm{mat}}\rangle_F| \le S + C$, we have $\Gamma \in [2 D_0,\, \min(2(1 - A),\, 2(1 - \ell))]$, $|S + C - \Gamma_2| \le M_{SC}$, and*
$$
\sqrt{2\Gamma(1 - \ell) - \Gamma^2} = |\omega| \le 2\sqrt{A D_0 - s_{da}^2} + \sqrt{M_{SC}^2 - (S + C - \Gamma_2)^2}.
$$
3. *(Disk-additivity real-part coupling)*
$$
s_{da}^2 \le D_0\,\ell.
$$
*Consequently, $g_v \ge A + D_0 - 2\sqrt{D_0\ell} = 1 - S - C - 2\sqrt{D_0\ell}$ and $g_u \ge 1 - S - C - 2\sqrt{D_0\ell}$, so $g_v \in [g_{v,\min},\, 2 - g_{v,\min}]$ where $g_{v,\min} := \max(0,\, 1 - S - C - 2\sqrt{D_0\ell})$.*

**Proof.** Because $u \perp v$, the centering term $\alpha I$ vanishes in $\langle u, \mathcal{L}^\dagger(Y) v\rangle = \lambda \langle u, Y v\rangle = \lambda$, giving
$$
\lambda + 1 = \sum_j (V_j u)^\dagger Y (V_j v).
$$
Writing $V_j u = (a_j + d_j)u + c_j v + C_{j,1}$ and $V_j v = b_j u + (a_j - d_j)v + C_{j,2}$ and using $u^\dagger Y = v^\dagger$, $Yv = u$, we find
$$
(V_j u)^\dagger Y (V_j v) = (\bar a_j + \bar d_j)(a_j - d_j) + \begin{pmatrix} \bar c_j & C_{j,1}^\dagger \end{pmatrix} \tilde{Y} \begin{pmatrix} b_j \\ C_{j,2} \end{pmatrix}.
$$
Summing over $j$ and noting $\sum_j (\bar a_j + \bar d_j)(a_j - d_j) = A - D_0 - 2i\operatorname{Im}\sum_j \bar a_j d_j$ and $1 = A + D_0 + S + C$ yields (1).

For (2), by Cauchy–Schwarz and $\|\tilde{Y}\|_{\mathrm{op}} \le 1$, $M_{SC} \le \|P_{\mathrm{mat}}\|_F \|Q_{\mathrm{mat}}\|_F \le \frac{1}{2}(\|P_{\mathrm{mat}}\|_F^2 + \|Q_{\mathrm{mat}}\|_F^2) = S + C$. Thus $\lambda_2 = -\Gamma_2 + i\omega_2$ satisfies $|\lambda_2 + (S + C)| = M_{SC} \le S + C$, giving $\Gamma_2 \in [0, 2(S + C)]$, $\Gamma = 2 D_0 + \Gamma_2 \in [2 D_0, 2(1 - A)]$, and $|\omega_2| = \sqrt{M_{SC}^2 - (S + C - \Gamma_2)^2}$. Meanwhile $\Gamma^2 \le \Gamma^2 + \omega^2 = 2\Gamma(1 - \ell)$ gives $\Gamma \le 2(1 - \ell)$ and $|\omega| = \sqrt{2\Gamma(1 - \ell) - \Gamma^2}$. For $\omega_1 := -2\operatorname{Im}\sum_j \bar a_j d_j$, Cauchy–Schwarz on $\sum_j \bar d_j a_j = s_{da} + \frac{i}{2}\omega_1$ gives $s_{da}^2 + \frac{1}{4}\omega_1^2 = |\sum_j \bar d_j a_j|^2 \le A D_0$, so $|\omega_1| \le 2\sqrt{A D_0 - s_{da}^2}$. Triangle inequality $|\omega| \le |\omega_1| + |\omega_2|$ proves (2).

For (3), if $D_0 = 0$ then $s_{da} = 0$ and the claim is trivial. If $D_0 > 0$ and $\Gamma_2 = 0$, then $|\lambda_2 + (S + C)| \le S + C$ forces $\lambda_2 = 0$, so $1 - \ell = r(\lambda_1) = D_0 + \frac{\omega_1^2}{4 D_0} \le D_0 + A - \frac{s_{da}^2}{D_0} \le 1 - \frac{s_{da}^2}{D_0}$. If $D_0 > 0$ and $\Gamma_2 > 0$, then by the elementary disk-additivity identity (Cauchy–Schwarz in $\mathbb{C}^2$)
$$
\frac{|\lambda_1|^2}{2\Gamma_1} + \frac{|\lambda_2|^2}{2\Gamma_2} - \frac{|\lambda_1 + \lambda_2|^2}{2(\Gamma_1 + \Gamma_2)} = \frac{|\Gamma_2 \lambda_1 - \Gamma_1 \lambda_2|^2}{2\Gamma_1 \Gamma_2 (\Gamma_1 + \Gamma_2)} \ge 0,
$$
with $\Gamma_1 = 2 D_0 > 0$, we obtain
$$
1 - \ell = r(\lambda_1 + \lambda_2) \le r(\lambda_1) + r(\lambda_2) \le \left(A + D_0 - \frac{s_{da}^2}{D_0}\right) + (S + C) = 1 - \frac{s_{da}^2}{D_0},
$$
hence $s_{da}^2 \le D_0 \ell$. Finally, $g_v = A + D_0 - 2 s_{da} + \sum_j |b_j|^2 + C_2 \ge 1 - S - C - 2\sqrt{D_0\ell}$, and identically for $g_u = 2 - g_v$. $\square$

---

### Lemma 3.2 (Sharp Minkowski Contraction Lemma)
*Set $\eta := 1 - |\lambda + 1| = 1 - \sqrt{1 - 2\Gamma\ell} = \frac{2\Gamma\ell}{1 + \sqrt{1 - 2\Gamma\ell}} \ge 0$. Under our WLOG convention $a_1 \ge a_2$,*
$$
\sqrt{(1 + r^2) S - 2 r(S - \delta)} \le \sqrt{\frac{1}{2}(a_1^2 C_2 + a_2^2 C_1)} + \sqrt{2\eta} \le a_1 \sqrt{C} + \sqrt{2\eta}.
$$

**Proof.** Choose $\alpha_0 \in \mathbb{R}$ so that $|\lambda + 1| = \operatorname{Re}(e^{-i\alpha_0}(\lambda + 1))$. By Lemma 3.1(1),
$$
|\lambda + 1| = \operatorname{Re}\!\Big(e^{-i\alpha_0}\big(A - D_0 - 2i\operatorname{Im}\sum_j \bar a_j d_j\big)\Big) + \operatorname{Re}\!\big(e^{-i\alpha_0}\langle P_{\mathrm{mat}}, \tilde{Y} Q_{\mathrm{mat}}\rangle_F\big).
$$
Since $|A - D_0 - 2i\operatorname{Im}\sum_j \bar a_j d_j|^2 \le (A - D_0)^2 + 4 A D_0 = (A + D_0)^2$, the first term is at most $A + D_0 = 1 - (S + C)$. Setting $\tilde\eta := S + C - \operatorname{Re}(e^{-i\alpha_0}\langle P_{\mathrm{mat}}, \tilde{Y} Q_{\mathrm{mat}}\rangle_F)$, we get $\tilde\eta \le 1 - |\lambda + 1| = \eta$. Because $\|\tilde{Y}\|_{\mathrm{op}} \le 1$,
$$
\frac{1}{2}\big\|e^{i\alpha_0} P_{\mathrm{mat}} - \tilde{Y} Q_{\mathrm{mat}}\big\|_F^2 = \frac{1}{2}\|P_{\mathrm{mat}}\|_F^2 + \frac{1}{2}\|\tilde{Y} Q_{\mathrm{mat}}\|_F^2 - \operatorname{Re}\!\big(e^{-i\alpha_0}\langle P_{\mathrm{mat}}, \tilde{Y} Q_{\mathrm{mat}}\rangle_F\big) \le (S + C) - \operatorname{Re}\!\big(e^{-i\alpha_0}\langle P_{\mathrm{mat}}, \tilde{Y} Q_{\mathrm{mat}}\rangle_F\big) = \tilde\eta \le \eta,
$$
and symmetrically $\frac{1}{2}\|e^{-i\alpha_0} Q_{\mathrm{mat}} - \tilde{Y}^\dagger P_{\mathrm{mat}}\|_F^2 \le \eta$. Restricting to the first row of each matrix gives vectors $u_1 = e^{i\alpha_0} c - y b$, $v_1 = (w_1^\dagger C_{2,\bullet})^T$ and $u_2 = e^{-i\alpha_0} b - \bar y c$, $v_2 = (w_2^\dagger C_{1,\bullet})^T$ in $\mathbb{C}^m$ satisfying $\|u_1 - v_1\|^2 \le 2\eta$ and $\|u_2 - v_2\|^2 \le 2\eta$. Setting $U = \frac{1}{\sqrt{2}}(u_1, u_2)$ and $V = \frac{1}{\sqrt{2}}(v_1, v_2)$ in $\mathbb{C}^{2m}$, we have:
- $\|U - V\| = \sqrt{\frac{1}{2}(\|u_1 - v_1\|^2 + \|u_2 - v_2\|^2)} \le \sqrt{2\eta}$;
- $\|V\|^2 = \frac{1}{2}(\|w_1^\dagger C_{2,\bullet}\|^2 + \|w_2^\dagger C_{1,\bullet}\|^2) \le \frac{1}{2}(a_1^2 C_2 + a_2^2 C_1) \le a_1^2 C$;
- $\|U\|^2 = \frac{1}{2}\big((1 + r^2)(\|b\|^2 + \|c\|^2) - 4\operatorname{Re}(e^{-i\alpha_0} y \langle c, b\rangle)\big) \ge (1 + r^2) S - 2 r|\langle c, b\rangle| = (1 + r^2) S - 2 r(S - \delta)$.

The triangle inequality $\|U\| \le \|V\| + \|U - V\|$ concludes the proof. (Notice that when $\eta = 0, \delta = S$, this yields $C \ge (1 + r^2) S / a_1^2 \ge S$, four times sharper than `refined.md`'s $C \ge S/4$.) $\square$

---

### Lemma 3.3 (Traceless Off-Pair Eigenmatrix Identity)
*If $a_1 > 0$, let $q_1 := w_1 / a_1 \in Q$ ($\|q_1\| = 1$), and split $V_j q = -\frac{2}{k} a_j q + \tilde{v}_{j,q}$ for every $q \in Q$ (so $\tilde{v}_{j,q} = D_j q + F_j q$ and $E_{q_1} := \sum_j \|\tilde{v}_{j,q_1}\|^2 \in [0, k(D+F)]$, with $E_{q_1} = D$ when $k = 1$). Set $m_1 := \frac{1}{2}(H - 1) A + \frac{1}{2} g_v + \frac{1}{2} E_{q_1}$. Then:*
1. *(Exact identity)* Writing $\kappa_1 := \sum_j \bar a_j C_{j,1}$ and $\kappa_2 := \sum_j \bar a_j C_{j,2}$,
$$
a_1(\lambda + m_1) = \frac{2}{k} a_1 \sum_j \bar d_j a_j + \frac{2}{k} a_1 \operatorname{Re}\sum_j \bar a_j (q_1^\dagger F_j q_1) - \frac{1}{k}\kappa_2^\dagger (Y_Q q_1) + \frac{1}{k} y (\kappa_1^\dagger q_1) + \sum_j (V_j v)^\dagger Y \tilde{v}_{j,q_1} - \frac{1}{2}\sum_j (V_j v)^\dagger \tilde{v}_{j, Y_Q q_1} - \frac{1}{2} y \sum_j (V_j u)^\dagger \tilde{v}_{j, q_1}.
$$
2. *(Modulus inequality)* Using $|\lambda + m_1|^2 = m_1^2 + 2\Gamma(1 - \ell - m_1)$,
$$
a_1 \sqrt{m_1^2 + 2\Gamma(1 - \ell - m_1)} \le \frac{2}{k} a_1\left(\sqrt{A D_0} + \sqrt{k A F}\right) + \frac{1}{k}\sqrt{2(1 + r^2) A C} + \left(\frac{3}{2}\sqrt{g_v} + \frac{1}{2} r \sqrt{g_u}\right)\sqrt{k(D + F)}.
$$

**Proof.** Since $v \perp q_1$, the centering scalar $\alpha I$ drops out of $\langle v, \mathcal{L}^\dagger(Y) q_1\rangle = \lambda \langle v, Y q_1\rangle = \lambda (w_1^\dagger q_1) = a_1 \lambda$! Expanding $\langle v, \mathcal{L}^\dagger(Y) q_1\rangle$:
$$
a_1 \lambda = \sum_j (V_j v)^\dagger Y (V_j q_1) - \frac{1}{2} v^\dagger G (Y q_1) - \frac{1}{2} (Y^\dagger v)^\dagger G q_1.
$$
Using $Y q_1 = a_1 v + Y_Q q_1$ and $Y^\dagger v = \bar y u + w_1 = \bar y u + a_1 q_1$ (the conjugate of the second row $(y, 0, w_1^\dagger)$ of $Y$):
- $-\frac{1}{2} v^\dagger G (Y q_1) = -\frac{1}{2} a_1 g_v - \frac{1}{2}\sum_j (V_j v)^\dagger (V_j Y_Q q_1)$;
- $-\frac{1}{2}(Y^\dagger v)^\dagger G q_1 = -\frac{1}{2} a_1 q_1^\dagger G q_1 - \frac{1}{2} y \sum_j (V_j u)^\dagger (V_j q_1)$.

Now substitute $V_j q = -\frac{2}{k} a_j q + \tilde{v}_{j,q}$ everywhere (noting that $q_1^\dagger \tilde{v}_{j,q_1} = q_1^\dagger F_j q_1$):
- $q_1^\dagger G q_1 = \sum_j \|-\frac{2}{k} a_j q_1 + \tilde{v}_{j,q_1}\|^2 = \frac{4}{k^2} A + E_{q_1} - \frac{4}{k}\operatorname{Re}\sum_j \bar a_j (q_1^\dagger F_j q_1)$.
- In $\sum_j (V_j v)^\dagger Y (V_j q_1) = -\frac{2}{k}\sum_j a_j (V_j v)^\dagger (a_1 v + Y_Q q_1) + \sum_j (V_j v)^\dagger Y \tilde{v}_{j,q_1}$:
  - $(V_j v)^\dagger v = \bar a_j - \bar d_j$, so $-\frac{2}{k} a_1 \sum_j a_j(\bar a_j - \bar d_j) = -\frac{2}{k} a_1 A + \frac{2}{k} a_1 \sum_j \bar d_j a_j$;
  - $(V_j v)^\dagger (Y_Q q_1) = C_{j,2}^\dagger (Y_Q q_1)$, so $-\frac{2}{k}\sum_j a_j C_{j,2}^\dagger (Y_Q q_1) = -\frac{2}{k} \kappa_2^\dagger (Y_Q q_1)$.
- In $-\frac{1}{2}\sum_j (V_j v)^\dagger (V_j Y_Q q_1) = +\frac{1}{k}\kappa_2^\dagger (Y_Q q_1) - \frac{1}{2}\sum_j (V_j v)^\dagger \tilde{v}_{j, Y_Q q_1}$.
- In $-\frac{1}{2} y \sum_j (V_j u)^\dagger (V_j q_1) = +\frac{1}{k} y (\kappa_1^\dagger q_1) - \frac{1}{2} y \sum_j (V_j u)^\dagger \tilde{v}_{j, q_1}$.

Collecting all $a_1 A$ terms on the left-hand side:
$$
\frac{1}{2} g_v + \frac{2}{k} A + \frac{2}{k^2} A + \frac{1}{2} E_{q_1} = \frac{1}{2}\left(1 + \frac{4}{k} + \frac{4}{k^2}\right) A + \frac{1}{2}(g_v - A) + \frac{1}{2} E_{q_1} = \frac{1}{2}(H - 1) A + \frac{1}{2} g_v + \frac{1}{2} E_{q_1} = m_1,
$$
proving (1)! Notice how the tracelessness factor $-\frac{2}{k} a_j$ **adds** $+\frac{2}{k} A + \frac{2}{k^2} A$ to $\frac{1}{2} g_v$, producing the exact factor $\frac{1}{2} H A$!

For (2), note $|\lambda + m_1|^2 = (m_1 - \Gamma)^2 + \omega^2 = m_1^2 - 2 m_1 \Gamma + (\Gamma^2 + \omega^2) = m_1^2 + 2\Gamma(1 - \ell - m_1)$. On the right-hand side of (1):
- $|\sum_j \bar d_j a_j| \le \sqrt{A D_0}$ and $|\sum_j \bar a_j (q_1^\dagger F_j q_1)| \le \sqrt{A}\sqrt{\sum_j \|F_j\|_F^2} = \sqrt{k A F}$;
- Using $\|Y_Q\|_{\mathrm{op}} \le 1$, $|\kappa_2^\dagger (Y_Q q_1)| + r|\kappa_1^\dagger q_1| \le \|\kappa_2\| + r\|\kappa_1\| \le \sqrt{A}(\sqrt{C_2} + r\sqrt{C_1}) \le \sqrt{A}\sqrt{(1 + r^2)(C_1 + C_2)} = \sqrt{2(1 + r^2) A C}$;
- Since $\sum_j \|\tilde{v}_{j,q}\|^2 \le k(D + F)\|q\|^2$ for every $q \in Q$ and $\|Y\|_{\mathrm{op}} \le 1$, $\|Y_Q q_1\| \le 1$, the last three sums are bounded in modulus by $\sqrt{g_v}\sqrt{k(D+F)} + \frac{1}{2}\sqrt{g_v}\sqrt{k(D+F)} + \frac{1}{2} r \sqrt{g_u}\sqrt{k(D+F)}$. $\square$

---

### Lemma 3.4 (Exact $(D, F)$ Cauchy–Schwarz Merging and $k = 1$ Scalar Contraction)
1. *For any $t \in [1/2, 1)$ and $k = n - 2 \ge 2$, let $c_D := (1 - t)(1 - t/2)$ and $c_F := (1 - t)(1 - (1 - t)/(k + 1))$. Then $c_F > c_D > 0$; setting $\rho := (c_F - c_D)/c_D > 0$ and $X_W := c_D D + c_F F$, we have $D + F = X_W/c_D - \rho F \le X_W/c_D$, and for any $\alpha, \beta_W \ge 0$,*
$$
\alpha\sqrt{F} + \beta_W\sqrt{k(D + F)} \le \sqrt{\left(\frac{\alpha^2}{\rho} + k\beta_W^2\right)\frac{X_W}{c_D}}.
$$
2. *When $n = 3$ ($k = 1$), $F_j \equiv 0$, $E_{q_1} \equiv D$, and $Y_Q \in \mathbb{C}$ is a scalar satisfying $|Y_Q|^2 + |w_1|^2 \le 1$, i.e. $|Y_Q| \le \sqrt{1 - a_1^2} = b_1$. Consequently,*
$$
M_{SC} = |\langle P_{\mathrm{mat}}, \tilde{Y} Q_{\mathrm{mat}}\rangle_F| \le \min\!\Big(S + C,\; r(S - \delta) + 2 a_1 \sqrt{S C} + b_1 C\Big).
$$

**Proof.** (1) Since $t \ge 1/2$ and $k \ge 2$, $\frac{1 - t}{k + 1} < \frac{1 - t}{2} \le \frac{t}{2}$, so $c_F > c_D > 0$. By Cauchy–Schwarz,
$$
\alpha\sqrt{F} + \beta_W\sqrt{k(D + F)} = \frac{\alpha}{\sqrt{\rho}}\sqrt{\rho F} + \beta_W\sqrt{k}\sqrt{\frac{X_W}{c_D} - \rho F} \le \sqrt{\left(\frac{\alpha^2}{\rho} + k\beta_W^2\right)\frac{X_W}{c_D}}.
$$
(2) For $k = 1$, $P_{\mathrm{mat}}^\dagger \tilde{Y} Q_{\mathrm{mat}} = y\langle c, b\rangle + \sum_j (\bar c_j w_1^* C_{j,2} + C_{j,1}^* w_2 b_j) + Y_Q \sum_j C_{j,1}^* C_{j,2}$. Using $|w_2| = a_2 \le a_1$ and Cauchy–Schwarz, $|\sum_j (\bar c_j w_1^* C_{j,2} + C_{j,1}^* w_2 b_j)| \le a_1\sqrt{(\|c\|^2 + \|b\|^2)(C_2 + C_1)} = 2 a_1 \sqrt{S C}$, and $|Y_Q \sum_j C_{j,1}^* C_{j,2}| \le b_1 \sqrt{C_1 C_2} \le b_1 C$. $\square$

---

## 4. Proofs of Theorem 1 ($c_8 = 9/4$) and Theorem 2 ($n \in \{3, 4, 5, 6, 7\}$)

### Step 1: Lower Bound $c_n \ge L_n$ (Diagonal Family)
For $n \ge 3$, $k = n - 2$, $H = (n/k)^2$, and $b > 0$, consider the single traceless diagonal jump $V = \operatorname{diag}(1 + ib,\, 1 - ib,\, -\frac{2}{k},\, \dots,\, -\frac{2}{k})$. On the matrix unit $|0\rangle\langle 1|$, $\mathcal{L}^\dagger(|0\rangle\langle 1|) = \lambda |0\rangle\langle 1|$ with $\lambda = (1 - ib)^2 - (1 + b^2) = -2 b^2 - 2i b$, so $r(\lambda) = 1 + b^2$. For any unit vector $\psi \in \mathbb{C}^n$ with $p = |\psi_0|^2, q = |\psi_1|^2$, $t = p + q \in [0, 1]$,
$$
f(\psi) = H t(1 - t) + b^2\big(t - (p - q)^2\big) \le H t(1 - t) + b^2 t,
$$
attained at $p = q = t/2$, with maximum over $t \in [0, 1]$ at $t_{\mathrm{opt}} = \min(1, (H + b^2)/(2H))$. For $3 \le n \le 6$ ($H > 2$), choosing $b^2 = H - 2$ gives $t_{\mathrm{opt}} = 1 - 1/H$, $\nu = (H - 1)^2/H$, and $r(\lambda)/\nu = H/(H - 1) = L_n$. For $n \ge 7$ ($H < 2$), letting $b \to 0^+$ gives $t_{\mathrm{opt}} \to 1/2$, $\nu \to H/4$, and $r(\lambda)/\nu \to 4/H = L_n$. In particular, $c_8 \ge 9/4$.

### Step 2: Reduction of the Upper Bound to a Compact Contradiction Polytope
Fix $n \in \{3, 4, 5, 6, 7, 8\}$ and a rational parameter $t \in [1/2, 1)$ such that
$$
\beta := H t(1 - t) < t\Big(1 - \frac{1 - t}{k}\Big), \qquad K_\delta := \frac{\beta - t(1 - t)}{2} > K_S := t - \beta > 0.
$$
(For $n = 8$, we take $t = \frac{1}{2}$, giving $\beta = \frac{4}{9}$ and $1/\beta = \frac{9}{4} = L_8$ exactly! For $n = 7, 6, 5, 4, 3$, we take the exact rationals $t = \frac{5}{9}, \frac{311}{500}, \frac{703}{1000}, \frac{401}{500}, \frac{229}{250}$.)

We prove $c_n \le 1/\beta$, i.e. $\nu \ge \beta(1 - \ell)$. Suppose for contradiction that $\nu < \beta(1 - \ell)$ for some normalized generator ($g = A + D_0 + S + C = 1$). Set
$$
c_C := t\Big(1 - \frac{1 - t}{k}\Big) - \beta > 0, \qquad c_D := (1 - t)\Big(1 - \frac{t}{2}\Big), \qquad c_F := (1 - t)\Big(1 - \frac{1 - t}{k + 1}\Big),
$$
$$
X_W := c_D D + c_F F, \qquad X := c_C C + X_W + \beta\ell \ge 0.
$$
By Lemma 2.2, $E_1(t), E_2(t), E_3(t) < \beta(1 - \ell)$ and $E_1(1), E_2(1), E_3(1) < \beta(1 - \ell)$ yield:
1. **Elimination of $D_0$ from $E_2(t)$ and $E_3(t)$:** Adding $(\beta - t(1-t))(E_2(t) - \beta(1-\ell)) + (t - \beta)(E_3(t) - \beta(1-\ell)) < 0$ cancels $D_0$ identically and divides by $t^2 > 0$, giving
$$
K_\delta \delta > K_S S + X.
$$
(At $n = 8, t = \frac{1}{2}, \beta = \frac{4}{9}$, multiplying by $72$ gives $7\delta > 4 S + C + 27 D + \frac{234}{7} F + 32\ell$.) Since $\delta \le S$, we **must have $S > 0$**, and with $M_X := K_\delta - K_S > 0$:
$$
\frac{X}{S} < M_X, \qquad \frac{\delta}{S} > \frac{K_S + X/S}{K_\delta}.
$$
2. **Exact bounds on $D_0/S$:** From $E_3(t) < \beta(1-\ell)$, $E_1(t) < \beta(1-\ell)$ (with $c_{D1}^- := \beta - t(1 - t/3) > 0$), and $E_2(t) < \beta(1-\ell)$ (using $\delta \le S$),
$$
\max\!\left(\frac{K_S + X/S}{2 K_\delta},\; \frac{X/S}{c_{D1}^-} - 1\right) < \frac{D_0}{S} < \frac{\frac{1}{2} t^2 - K_S - X/S}{K_S}.
$$
3. **Bounds from $t = 1$ ensembles:** Using $\delta \le S$ in $E_2(1)$,
$$
S\left(1 + \frac{C}{S}\right) < \beta(1 - \ell), \qquad
S\left(\frac{2}{3}\left(\frac{D_0}{S} + 1\right) + \frac{C}{S}\right) < \beta(1 - \ell), \qquad
S\left(\frac{D_0}{S} + \frac{1}{2} + \frac{C}{S}\right) < \beta(1 - \ell).
$$
(For $n = 3$, we also impose $E_1(t_a), E_2(t_a), E_3(t_a) < \beta(1 - \ell)$ at $t_a \in \{\frac{3}{4}, \frac{7}{8}, \frac{19}{20}\}$.)
4. **Scale-cancelled Minkowski and off-pair eigenmatrix contradiction:** Let $x_r := X/S = c_r + w_r + l_r < M_X$ (where $c_r := c_C C/S$, $w_r := X_W/S$, $l_r := \beta\ell/S$). Since $2\eta/S = \frac{4\Gamma(\ell/S)}{1 + \sqrt{1 - 2\Gamma\ell}}$, Lemma 3.2 gives
$$
a_1 \ge a_{1,\mathrm{lo}} := \max\!\left(0,\; \frac{\sqrt{1 + r^2 - 2r(1 - u_{\mathrm{lo}})} - \sqrt{2\eta/S}}{\sqrt{C/S}}\right), \qquad a_1 \le a_{1,\mathrm{hi}} := \sqrt{1 - r^2},
$$
where $u_{\mathrm{lo}} := (K_S + x_r)/K_\delta$. Combining Lemma 3.3(2) with Lemma 3.4(1) (with $\alpha = \frac{2}{k} a_1 \sqrt{k A}$ and $\beta_W = \frac{3}{2}\sqrt{g_v} + \frac{1}{2} r \sqrt{2 - g_v}$), every feasible point must satisfy
$$
\Phi(a_1) := a_1\left(\frac{2}{k}\sqrt{A D_0} - \sqrt{m_1^2 + 2\Gamma(1 - \ell - m_1)}\right) + \frac{1}{k}\sqrt{2(1 + r^2) A C} + \sqrt{\left(\frac{4}{k\rho} a_1^2 A + k\beta_W^2\right)\frac{X_W}{c_D}} \ge 0
$$
for some $a_1 \in [a_{1,\mathrm{lo}}, a_{1,\mathrm{hi}}]$ and some $m_1 \in [\frac{H-1}{2} A + \frac{1}{2} g_v + \frac{1}{2} E_{q_1,\min},\; \frac{H-1}{2} A + \frac{1}{2} g_v + \frac{k}{2}(X_W/c_D)]$. Crucially:
- $m_1 \mapsto m_1^2 + 2\Gamma(1 - \ell - m_1)$ is convex in $m_1$ and linear in $\Gamma$, so its minimum over any rectangle $[m_{1,\mathrm{lo}}, m_{1,\mathrm{hi}}] \times [\Gamma_{\mathrm{lo}}, \Gamma_{\mathrm{hi}}]$ is attained explicitly at $\Gamma \in \{\Gamma_{\mathrm{lo}}, \Gamma_{\mathrm{hi}}\}$ and $m_1 = \operatorname{clip}(\Gamma, m_{1,\mathrm{lo}}, m_{1,\mathrm{hi}})$;
- $a_1 \mapsto \Phi(a_1)$ is convex in $a_1$ (since $\frac{d^2}{da_1^2}\sqrt{c_1 a_1^2 + c_2} = c_1 c_2 / (c_1 a_1^2 + c_2)^{3/2} \ge 0$), so $\max_{a_1 \in [a_{1,\mathrm{lo}}, a_{1,\mathrm{hi}}]} \Phi(a_1) = \max(\Phi(a_{1,\mathrm{lo}}),\, \Phi(a_{1,\mathrm{hi}}))$.

### Step 3: Analytic Small-$S$ Proof ($0 < S \le S_0$)
When $0 < S \le S_0$ (with $S_0 = \frac{1}{80}$ for $n = 8$, $S_0 = \frac{1}{60}$ for $n = 7$, and $S_0 = \frac{1}{40}$ for $n = 3, 4, 5, 6$), the inequalities above give explicit upper bounds $C \le \frac{M_X}{c_C} S_0$, $D + F \le \frac{M_X}{c_D} S_0$, $\ell \le \frac{M_X}{\beta} S_0$, $D_0 \le \frac{t^2/2 - K_S}{K_S} S_0$, hence a positive lower bound $A \ge A_{\mathrm{lo}} = 1 - D_{0,\mathrm{hi}} - S_0 - C_{\mathrm{hi}} > \frac{1}{2}$. Then $\Gamma \le 2(1 - A_{\mathrm{lo}}) =: \Gamma_{\mathrm{hi}}$, so $2\eta/S \le 4\Gamma_{\mathrm{hi}}(M_X/\beta) = O(S_0)$, whereas $\min_{r \in [0, 1]} (1 + r^2 - 2r(1 - u_0)) = u_0(2 - u_0)$ (with $u_0 := K_S/K_\delta$) is strictly bounded away from $0$! Thus $a_1 \ge a_{1,\mathrm{lo}} = \Omega(1)$ while the right-hand side of Lemma 3.3(2) is $O(\sqrt{S_0})$, producing a strict contradiction $\mathrm{LHS}_1 > \mathrm{RHS}_1$ checked in exact `Fraction` arithmetic in `verify_all.py`:
- **$n = 8$ ($S_0 = \frac{1}{80}$):** $\mathrm{LHS}_1 \ge 0.325184 > 0.305452 \ge \mathrm{RHS}_1$ (exact rational margin $+0.019732$).
- **$n = 7$ ($S_0 = \frac{1}{60}$):** exact rational margin $+0.0487$.
- **$n = 6$ ($S_0 = \frac{1}{40}$, $t = \frac{311}{500}$):** exact rational margin $+0.0034$ (and $+0.1430$ at $t = \frac{5}{8}$).
- **$n = 5, 4, 3$ ($S_0 = \frac{1}{40}$):** exact rational margins $+0.1779$, $+0.6613$, $+2.9073$.

### Step 4: Exact Outward-Rounded Integer-Interval Refutation on $S \in [S_0, \beta]$
On the compact $8$-dimensional domain
$$
(S,\, c_r,\, w_r,\, l_r,\, D_0/S,\, r,\, g_v,\, \Gamma) \in [S_0, \beta] \times [0, M_X]^3 \times [d_{0r,\min}, d_{0r,\max}] \times [0, 1] \times [0, 2] \times [0, 2],
$$
we verify emptiness of the contradiction set using **pure arbitrary-precision integer fixed-point interval arithmetic** at resolution $B = 2^{30}$ (zero floating-point operations anywhere in the certificate):
- Every rational constant is converted outward via $\lfloor f B \rfloor / B \le f \le \lceil f B \rceil / B$;
- Every signed product uses exact floor `(a * b) >> 30` and exact ceiling `-((-a * b) >> 30)`;
- Every division and square root uses exact integer division and `math.isqrt` with outward rounding.

A finite binary branch-and-bound tree partitions the entire $8$-dimensional box into finitely many sub-boxes, each rigorously proven either infeasible (violating the ensemble, $\omega$-feasibility, or Minkowski constraints) or strictly satisfying $\Phi(a_1) < 0$ throughout $[a_{1,\mathrm{lo}}, a_{1,\mathrm{hi}}]$:
- **Theorem 1 ($n = 8$, $t = \frac{1}{2}$, $c_8 \le \frac{9}{4}$):** $18{,}365$ splits ($1{,}767$ infeasible, $16{,}599$ proved, $0$ remaining) in $2.9\text{ s}$. Together with Step 1, this proves **$c_8 = \frac{9}{4}$**.
- **Theorem 2 ($n = 7, 6, 5, 4, 3$):**
  - $n = 7$, $t = \frac{5}{9}$ ($c_7 \le \frac{405}{196}$): $8{,}028$ splits ($1{,}336$ infeasible, $6{,}693$ proved) in $1.2\text{ s}$.
  - $n = 6$, $t = \frac{311}{500}$ ($c_6 \le \frac{1000000}{529011}$): $6{,}295$ splits ($1{,}478$ infeasible, $4{,}818$ proved) in $0.9\text{ s}$. (At $t = \frac{5}{8}$, $c_6 \le \frac{256}{135}$ in $722$ splits / $0.1\text{ s}$.)
  - $n = 5$, $t = \frac{703}{1000}$ ($c_5 \le \frac{40000}{23199}$): $9{,}463$ splits ($3{,}739$ infeasible, $5{,}725$ proved) in $1.5\text{ s}$.
  - $n = 4$, $t = \frac{401}{500}$ ($c_4 \le \frac{62500}{39699}$): $21{,}087$ splits ($12{,}097$ infeasible, $8{,}991$ proved) in $3.4\text{ s}$.
  - $n = 3$, $t = \frac{229}{250}$, $t_a \in \{\frac{3}{4}, \frac{7}{8}, \frac{19}{20}\}$ ($c_3 \le \frac{62500}{43281}$): $3{,}558$ splits ($2{,}847$ infeasible, $712$ proved) in $0.7\text{ s}$.

This completes the proofs of Theorems 1 and 2. $\square$

---

## 5. Proof of Theorem 3 (Single-Entry Contraction Barrier for $n \in \{3, 4, 5, 6, 7\}$)

### Part A: Closed-Form Exact Rational Quadratic Witnesses for $n \in \{4, 5, 6, 7\}$
Fix $n \in \{4, 5, 6, 7\}$ ($k = n - 2 \ge 2$), rational $A, S, C > 0$ with $A + S + C = 1$, and nonzero rational weights $w_1, \dots, w_k \in \mathbb{R}$ with $\sum_{m=1}^k w_m = 0$ and $\sum_{m=1}^k |w_m| = C$; set $w_{\min} := \min_m |w_m| > 0$. For $\varepsilon > 0$, define $k + 2$ traceless jump operators on $\mathbb{C}^n$:
$$
V_0^{(\varepsilon)} := \sqrt{A}\operatorname{diag}\!\Big(1 + i\varepsilon,\, 1 - i\varepsilon,\, -\frac{2}{k},\, \dots,\, -\frac{2}{k}\Big), \qquad
V_b := \sqrt{S}\big(|0\rangle\langle 1| + |1\rangle\langle 0|\big),
$$
$$
V_{c,m} := \sqrt{|w_m|}\big(|2 + m\rangle\langle 0| + \operatorname{sgn}(w_m)\,|2 + m\rangle\langle 1|\big) \qquad (m = 1, \dots, k).
$$
1. **Unitary contraction evaluation:** Take the unitary matrix
$$
Y^{(\varepsilon)} := |0\rangle\langle 1| + e^{-2i\varepsilon}|1\rangle\langle 0| + e^{-2i\varepsilon}\sum_{m=1}^k \operatorname{sgn}(w_m)\,|2 + m\rangle\langle 2 + m|,
$$
which satisfies $\|Y^{(\varepsilon)}\|_{\mathrm{op}} = 1$, $Y^{(\varepsilon)}|1\rangle = |0\rangle$, $(Y^{(\varepsilon)})^\dagger |0\rangle = |1\rangle$, and $|0\rangle \perp |1\rangle$. Because $\sum_m w_m = 0$, the cross terms in $\sum_m V_{c,m}^\dagger V_{c,m}$ vanish identically, so $G^{(\varepsilon)} = \operatorname{diag}(1 + A\varepsilon^2,\, 1 + A\varepsilon^2,\, \frac{4A}{k^2}, \dots, \frac{4A}{k^2})$. Direct evaluation gives
$$
\langle 0, (\mathcal{L}^{(\varepsilon)})^\dagger(Y^{(\varepsilon)}) 1\rangle = A(-2\varepsilon^2 - 2i\varepsilon) + (S + C)(e^{-2i\varepsilon} - 1) = -2\varepsilon^2 - 2i\varepsilon + O(\varepsilon^3),
$$
so $r\!\big(\langle 0, (\mathcal{L}^{(\varepsilon)})^\dagger(Y^{(\varepsilon)}) 1\rangle\big) = 1 + O(\varepsilon^2) \to 1$ as $\varepsilon \to 0^+$.

2. **Exact closed-form upper bound on $\nu(\mathcal{L}^{(0)})$:** Let $\psi = (\alpha_0, \alpha_1, \gamma_1, \dots, \gamma_k)^T \in \mathbb{C}^n$ be any unit vector, and set $t := |\alpha_0|^2 + |\alpha_1|^2 \in [0, 1]$, $x := 2\operatorname{Re}(\bar\alpha_0\alpha_1) \in [-t, t]$, and $p_m := |\gamma_m|^2$ ($\sum_m p_m = 1 - t$). At $\varepsilon = 0$:
$$
f_0(\psi) = H t(1 - t) A + t(S + C) - S x^2 - \sum_{m=1}^k |w_m| p_m \big(t + \operatorname{sgn}(w_m)\, x\big).
$$
Since $t + \operatorname{sgn}(w_m)\, x \ge t - |x| \ge 0$ and $|w_m| \ge w_{\min}$, the sum is at least $w_{\min}(1 - t)(t - |x|)$. Completing the square in $|x|$ gives $-S x^2 + w_{\min}(1 - t)|x| \le \frac{w_{\min}^2}{4 S}(1 - t)^2$, hence for **every** unit vector $\psi \in \mathbb{C}^n$,
$$
f_0(\psi) \le Q(t) := (H A - w_{\min})\, t(1 - t) + (S + C) t + \frac{w_{\min}^2}{4 S}(1 - t)^2.
$$
By continuity of $\nu(\mathcal{L}^{(\varepsilon)})$ at $\varepsilon = 0$, $c_n^{\mathrm{pair}} \ge 1 / \max_{t \in [0, 1]} Q(t)$. Plugging in the explicit rational choices (each with concave quadratic $Q(t)$ and interior vertex $t_{\mathrm{opt}} \in (0, 1)$):
- $n = 4$: $(A, S, C) = (\frac{1}{2}, \frac{1}{10}, \frac{2}{5})$, $w = (\frac{1}{5}, -\frac{1}{5})$ ($w_{\min} = \frac{1}{5}$) $\implies \max Q = \frac{509}{680} < \frac{3}{4} \implies c_4^{\mathrm{pair}} \ge \frac{680}{509} > \frac{4}{3}$.
- $n = 5$: $(A, S, C) = (\frac{7}{10}, \frac{1}{20}, \frac{1}{4})$, $w = (\frac{1}{16}, \frac{1}{16}, -\frac{1}{8})$ ($w_{\min} = \frac{1}{16}$) $\implies \max Q = \frac{2455891}{3861900} < \frac{16}{25} \implies c_5^{\mathrm{pair}} \ge \frac{3861900}{2455891} > \frac{25}{16}$.
- $n = 6$: $(A, S, C) = (\frac{22}{25}, \frac{1}{50}, \frac{1}{10})$, $w = (\frac{1}{40}, \frac{1}{40}, -\frac{1}{40}, -\frac{1}{40})$ ($w_{\min} = \frac{1}{40}$) $\implies \max Q = \frac{6883}{12462} < \frac{5}{9} \implies c_6^{\mathrm{pair}} \ge \frac{12462}{6883} > \frac{9}{5}$.
- $n = 7$: $(A, S, C) = (\frac{19}{20}, \frac{1}{100}, \frac{1}{25})$, $w = (\frac{1}{100}, \frac{1}{100}, -\frac{1}{150}, -\frac{1}{150}, -\frac{1}{150})$ ($w_{\min} = \frac{1}{150}$) $\implies \max Q = \frac{510479}{1043000} < \frac{49}{100} \implies c_7^{\mathrm{pair}} \ge \frac{1043000}{510479} > \frac{100}{49}$.

### Part B: Exact Integer-Coefficient Witness for $n = 3$
Take the three traceless $3 \times 3$ jump operators
$$
V_1 = \operatorname{diag}(1, -1, 0), \qquad
V_2 = \sqrt{2}\big(|0\rangle\langle 1| + |2\rangle\langle 0|\big), \qquad
V_3 = \sqrt{2}\big(|1\rangle\langle 0| + |2\rangle\langle 1|\big),
$$
and the unitary contraction $Y = |0\rangle\langle 1| - |2\rangle\langle 0| - |1\rangle\langle 2|$ ($Y|1\rangle = |0\rangle$, $Y^\dagger|0\rangle = |1\rangle$, $|0\rangle \perp |1\rangle$). Then $G = \operatorname{diag}(5, 5, 0)$ and
$$
\langle 0, \mathcal{L}^\dagger(Y) 1\rangle = (-1) + 2(-1) + 2(-1) - 5 = -10, \qquad r(-10) = \frac{10^2}{20} = 5.
$$
For any unit vector $\psi = (\alpha_0, \alpha_1, \alpha_2)^T \in \mathbb{C}^3$ with $x = |\alpha_0|, y = |\alpha_1|, z = |\alpha_2|$ ($x^2 + y^2 + z^2 = 1$), the reverse triangle inequality gives $|\bar\alpha_0\alpha_1 + \bar\alpha_2\alpha_0| \ge x|y - z|$ and $|\bar\alpha_1\alpha_0 + \bar\alpha_2\alpha_1| \ge y|x - z|$, so
$$
f(\psi) \le P(x, y, z) := 5(x^2 + y^2) - (x^2 - y^2)^2 - 2 x^2(y - z)^2 - 2 y^2(x - z)^2.
$$
By exact integer-interval verification on the symmetry-reduced simplex $\{(p_0, p_1) : 0 \le p_1 \le p_0,\ p_0 + p_1 \le 1\}$ ($p_2 = 1 - p_0 - p_1$), $P(\sqrt{p_0}, \sqrt{p_1}, \sqrt{p_2}) \le \frac{22}{5}$ everywhere ($451$ integer splits in `verify_all.py`). Hence $\nu \le \frac{22}{5}$ and
$$
c_3^{\mathrm{pair}} \ge \frac{5}{22/5} = \frac{25}{22} \approx 1.136364 > \frac{9}{8} = L_3. \qquad \square
$$

---

## 6. Verification Summary and Remaining Open Questions

All symbolic identities, exact rational small-$S$ steps, outward-rounded integer-interval certificates for Theorems 1 and 2, exact rational witnesses for Theorem 3, and adversarial random stress tests on non-normal multi-jump GKLS generators are independently verified by `verify_all.py` (clean exit code `0` under `python3 -I`, full transcript in `verification_output.txt`).

**Open status of `PC-90183`:** The exact value $c_n = L_n$ is now unconditionally established for **all $n \ge 8$** (combining Theorem 1 with the proposer's $n \ge 9$ theorem) and $c_2 = 1$. Determining whether $c_n = L_n$ holds for $n \in \{3, 4, 5, 6, 7\}$ remains open; our extensive numerical searches found zero genuine GKLS generators exceeding $L_n$ in any dimension, while Theorem 3 explains why single-entry contraction methods must be supplemented by full eigenmatrix constraints (such as the $Q$-block identity $\mathcal{L}^\dagger(Y)_{QQ} = \lambda(Y_Q + \alpha I_k)$ and off-pair identities) to close the remaining gap for $n \in \{3, 4, 5, 6, 7\}$.
