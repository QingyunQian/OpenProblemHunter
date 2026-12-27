# PC-011362: Shifted-Base Formula for Positive Equivariant Symplectic Homology of Prequantizations

**Answer:** **YES.** For every closed connected positive monotone symplectic manifold $(B,\omega)$ of real dimension $2n$ with integral $[\omega]$ and $c_1(TB)=\lambda[\omega]$ ($\lambda>0$), and its prequantization circle bundle $\pi:M\to B$, the shifted-base isomorphism
$$
HC_k(M) \cong \bigoplus_{m\ge 1} H_{k - m\Delta' + n}(B;\Lambda)
$$
holds for every integer $k\in\mathbb{Z}$ — including bases with nonzero odd rational homology $H_{\mathrm{odd}}(B;\mathbb{Q})\neq 0$ and $\Delta'\le n$, and including **all** free homotopy classes (in $W$ in the filling version, and in $M$ in the symplectization version).

---

## 1. Setup, Conventions, and Main Theorem

### 1.1 Hypotheses
Let $(B,\omega)$ be a closed connected symplectic manifold of real dimension $2n$ ($n\ge 1$) such that $[\omega]\in H^2(B;\mathbb{Z})/\mathrm{Tors}$ is integral (fixing an integral lift $[\omega]\in H^2(B;\mathbb{Z})$) and
$$
c_1(TB) = \lambda[\omega] \quad \text{in } H^2(B;\mathbb{R}), \qquad \lambda > 0.
$$
Let $\pi:M\to B$ be the prequantization principal $S^1$-bundle with Euler class $e(M)=-[\omega]\in H^2(B;\mathbb{Z})$ (so $M=S(L)$ for the Hermitian line bundle $L\to B$ with $c_1(L)=-[\omega]$), endowed with connection contact $1$-form $\beta$ satisfying $d\beta=\pi^*\omega$, contact structure $\xi=\ker\beta$, and periodic Reeb flow $\phi^t_{R_\beta}$ of minimal period $1$ rotating the circle fibers.

Let $\Lambda = \left\{\sum_{i=1}^{\infty} c_i T^{a_i} : c_i\in\mathbb{Q},\ a_i\in\mathbb{R},\ a_i\to+\infty\right\}$ be the rational universal Novikov field with valuation $\mathrm{val}\!\left(\sum c_i T^{a_i}\right)=\min\{a_i : c_i\neq 0\}$, $\mathrm{val}(0)=+\infty$, and valuation ring $\Lambda_0 = \{x\in\Lambda : \mathrm{val}(x)\ge 0\}$.

We consider the two standard settings for the full positive $S^1$-equivariant symplectic homology $HC_*(M) := SH^{+,S^1}_*(M;\Lambda)$ (including all free homotopy classes):

- **(F) Filling version:** $(M,\xi)$ admits a strong symplectic filling $(W,\Omega)$ with $c_1(TW)=0\in H^2(W;\mathbb{Z})$ and zero map $H_1(M;\mathbb{Q})\to H_1(W;\mathbb{Q})$. The $\mathbb{Z}$-grading is induced by a global trivialization of $\Lambda^{n+1}_\mathbb{C}TW$. Here $HC_*(M) = SH^{+,S^1}_*(W;\Lambda)$ includes all free homotopy classes of loops in $W$, defined via the McLean–Ritter radial filtration on non-exact convex fillings [MR23, Appendix D].
- **(NF) Symplectization version:** $(M,\xi)$ satisfies $c_1(\xi)=0\in H^2(M;\mathbb{Z})$, $H_1(M;\mathbb{Q})=0$, admits a nondegenerate supporting contact form whose contractible closed Reeb orbits all have Conley–Zehnder index strictly greater than $3-n$, and the minimal Chern number
  $$
  N_B := \inf\{\langle c_1(TB), A\rangle : A\in\pi_2(B),\ \langle c_1(TB), A\rangle > 0\} \in \mathbb{Z}_{\ge 1}\cup\{\infty\}
  $$
  satisfies $N_B > 1$. The $\mathbb{Z}$-grading is induced by a global trivialization of $\Lambda^n_\mathbb{C}\xi$. Here $HC_*(M) = SH^{+,S^1}_*(M,\xi;\Lambda)$ is the Bourgeois–Oancea symplectization invariant [BO17, §4.1.2], including all free homotopy classes of loops in $M$.

Let $\Delta'$ be the Robbin–Salamon index of a simple fiber orbit (a single turn around a fiber of $\pi:M\to B$) in the stated grading.

### 1.2 Main Theorem

> **Theorem 1 (Unconditional Shifted-Base Isomorphism).** Under either (F) or (NF), without any assumption on the vanishing of $H_{\mathrm{odd}}(B;\mathbb{Q})$ or on the size of $\Delta'$ relative to $n$, there is an isomorphism of $\Lambda$-vector spaces
> $$
> HC_k(M) \cong \bigoplus_{m\ge 1} H_{k - m\Delta' + n}(B;\Lambda)
> $$
> for every integer $k\in\mathbb{Z}$, including all free homotopy classes in $W$ under (F) and in $M$ under (NF).

In particular, this settles the open question posed in Abreu–Macarini [AM26, §5, Case (PM), Eq. (16)] and removes both the lacunarity ($H_{\mathrm{odd}}(B;\mathbb{Q})=0$) and large-index ($\Delta'>n$ / $b_j b_{j+\Delta'-1}=0$) restrictions of [GGM18, Prop. 3.1], [AM26], and [Xie26, Thm. 1.1].

---

## 2. Topological Preliminaries, Grading, and Exact Sign Conventions

### Lemma 1 (Integrality of $\lambda$, Exact Value $\Delta'=2\lambda$, Goodness, and Semipositivity)
Under either (F) or (NF):
1. $c_1(TB) = \lambda[\omega]$ holds in $H^2(B;\mathbb{Z})$ with $\lambda\in\mathbb{Z}_{\ge 1}$.
2. The fiber class $[F]\in H_1(M;\mathbb{Z})$ vanishes in $H_1(M;\mathbb{Q})$. Consequently, the Robbin–Salamon index of a simple fiber orbit is independent of the choice of trivialization of $\Lambda^{n+1}_\mathbb{C}TW$ (resp. $\Lambda^n_\mathbb{C}\xi$) and equals
   $$
   \Delta' = 2\lambda \in 2\mathbb{Z}_{\ge 1}.
   $$
   For every $m\ge 1$, the $m$-fold cover of a fiber orbit has Robbin–Salamon index $\mu_{\mathrm{RS}}(\gamma^m) = m\Delta' = 2m\lambda$, and every orbit of a $C^2$-small Morse perturbation $\beta_{\delta_1}$ of $\beta$ is good.
3. Every non-constant $J_B$-holomorphic sphere $v:\mathbb{CP}^1\to B$ (for any $\omega$-compatible $J_B$) satisfies $\langle[\omega],[v]\rangle\in\mathbb{Z}_{\ge 1}$ and $\langle c_1(TB),[v]\rangle = \lambda\langle[\omega],[v]\rangle \ge \lambda \ge 1$.
4. Under (F), the filling $(W,\Omega)$ has $c_1(TW)=0$ and is therefore semipositive (weakly monotone in the sense of Hofer–Salamon [HS95]); every $J_W$-holomorphic sphere $S\subset W$ satisfies $c_1(TW)[S]=0$.

**Proof.**
(1) Under (F), $TW|_M \cong \xi\oplus\underline{\mathbb{C}}$ as complex vector bundles, so $c_1(TW)=0$ implies $c_1(\xi)=0\in H^2(M;\mathbb{Z})$. Under (NF), $c_1(\xi)=0\in H^2(M;\mathbb{Z})$ by assumption. Since $\xi\cong \pi^*TB$, the integral Gysin exact sequence of $S^1\to M\xrightarrow{\pi} B$,
$$
H^0(B;\mathbb{Z}) \xrightarrow{\ \cup(-[\omega])\ } H^2(B;\mathbb{Z}) \xrightarrow{\ \pi^*\ } H^2(M;\mathbb{Z}),
$$
gives $c_1(TB) = k[\omega]$ in $H^2(B;\mathbb{Z})$ for some $k\in\mathbb{Z}$. Comparing images in $H^2(B;\mathbb{R})$ (where $[\omega]\neq 0$ because $\int_B\omega^n > 0$) yields $k=\lambda\in\mathbb{Z}_{\ge 1}$.

(2) In the rational homology Gysin sequence
$$
H_2(B;\mathbb{Q}) \xrightarrow{\ \cap[\omega]\ } H_0(B;\mathbb{Q}) \xrightarrow{\ i_*\ } H_1(M;\mathbb{Q}) \longrightarrow H_1(B;\mathbb{Q}) \longrightarrow 0,
$$
the cap product $\cap[\omega]$ is surjective onto $H_0(B;\mathbb{Q})=\mathbb{Q}$ because $\langle [\omega]^n, [B]\rangle = \int_B \omega^n > 0$ implies $([\omega]^{n-1}\cap[B])\cap[\omega] = (\int_B\omega^n)[\mathrm{pt}]\neq 0$. By exactness, $[F]=i_*([\mathrm{pt}])=0\in H_1(M;\mathbb{Q})$. Hence any two trivializations of $\Lambda^n_\mathbb{C}\xi$ (which differ by a map $g:M\to S^1$ representing a class in $H^1(M;\mathbb{Z})=\mathrm{Hom}(H_1(M;\mathbb{Z}),\mathbb{Z})$) induce the same winding number on $F$. Using the isomorphism $\Lambda^n_\mathbb{C}TB \cong L^{-\lambda}$ (where $M=S(L)$), the tautological nowhere-vanishing section $s_{\mathrm{taut}}(v)=v$ of $\pi^*L|_M$ satisfies $(\phi^t_{R_\beta})^* s_{\mathrm{taut}} = e^{2\pi i t} s_{\mathrm{taut}}$, so $\sigma = s_{\mathrm{taut}}^{-\lambda}$ satisfies $(\phi^t_{R_\beta})^*\sigma = e^{-2\pi i \lambda t}\sigma$. Relative to $\sigma$, the linearized Reeb flow on $\xi=\pi^*TB$ has complex determinant $e^{+2\pi i\lambda t}$, winding number $+\lambda$, and Robbin–Salamon index $\Delta'=2\lambda\in 2\mathbb{Z}_{\ge 1}$. Because a global trivialization of $\Lambda^{n+1}_\mathbb{C}TW$ (resp. $\Lambda^n_\mathbb{C}\xi$) is closed under iteration, $\mu_{\mathrm{RS}}(\gamma^m)=m\Delta'=2m\lambda$. After a $C^2$-small Morse perturbation on $B$, the Conley–Zehnder index of the $m$-fold fiber orbit over $p\in\mathrm{Crit}(g)$ is
$$
\mu_{\mathrm{CZ}}(\gamma_p^m) = m\Delta' - n + \mathrm{ind}_g(p) \equiv -n + \mathrm{ind}_g(p) \pmod{2},
$$
whose parity is independent of $m$; hence every $\gamma_p^m$ is good.

(3) Since $[\omega]$ is integral and $J_B$ is $\omega$-compatible, any non-constant $J_B$-holomorphic sphere has $\int_{\mathbb{CP}^1} v^*\omega \in \mathbb{Z}_{\ge 1}$, hence $\langle c_1(TB),[v]\rangle = \lambda\langle[\omega],[v]\rangle \ge \lambda \ge 1$.

(4) A symplectic manifold $(W^{2n+2},\Omega)$ is semipositive if no spherical class $S\in\pi_2(W)$ with $\Omega(S)>0$ satisfies $3-(n+1)\le c_1(TW)(S)<0$; this holds automatically when $c_1(TW)=0$. $\square$

### 2.1 Symplectic and Floer Sign Conventions
To ensure zero ambiguity in every index, action, and gradient-flow sign, we fix the following mutually consistent conventions:
- On the cylindrical end $[0,\infty)_r\times M$ with symplectic form $d(e^r\beta)$ (or $(0,\infty)_R\times M$ with $d(R\beta)$, $R=e^r$), the Hamiltonian vector field $X_H$ is defined by $\iota_{X_H}\widehat{\Omega} = -dH$. Thus for a convex radial Hamiltonian $H_0=h(R)$ ($h'(R)>0$, $h''(R)>0$), $X_{H_0} = h'(R) R_\beta$ runs positively along the Reeb flow, and the $1$-periodic orbits on $M_m = \{R=R_m\}\times M$ (where $h'(R_m)=m\in\mathbb{Z}_{\ge 1}$) are the $m$-fold forward fiber orbits.
- For an $\widehat{\Omega}$-compatible almost complex structure $J$ (with metric $g_J(\cdot,\cdot)=\widehat{\Omega}(\cdot,J\cdot)$) and a smooth Morse function $g:B\to\mathbb{R}$, perturbing $H_0$ by $-\delta_1\chi(R)g(\pi(y))$ ($\chi\equiv 1$ near each $R_m$, $\chi\equiv 0$ on $W$ and in the neck) gives $X_{-\delta_1 g} = -\delta_1 J_B \nabla_{g_B} g$ on $B$, so the Floer equation $\partial_s u + J(\partial_t u - X_H(u)) = 0$ projects on $B$ (for $t$-independent trajectories) to
  $$
  \dot{v}(s) = +\delta_1 \nabla_{g_B} g(v(s)).
  $$
- Along any Floer trajectory $u$ solving $\partial_s u + J(\partial_t u - X_H(u)) = 0$, the exact action $\mathcal{A}_H(x)=\int x^*\lambda - \int H(x)\,dt$ satisfies $\frac{d}{ds}\mathcal{A}_H(u) = \int_{S^1}\|\partial_s u\|^2\,dt \ge 0$. Hence $\mathcal{A}_H$ **increases** from $s=-\infty$ to $s=+\infty$: the homological Floer differential $\partial$ maps the $s=+\infty$ asymptote (higher action, input $p$ of multiplicity $m_+$) to the $s=-\infty$ asymptote (lower action, output $q$ of multiplicity $m_-$). Reversing $s\mapsto -s$, projected $t$-independent trajectories from $p$ to $q$ flow along $-\nabla_{g_B} g$, i.e. from $W^u_g(p)$ (dimension $M(p):=\mathrm{ind}_g(p)$) to $W^s_g(q)$ (codimension $M(q):=\mathrm{ind}_g(q)$).
- At $p\in\mathrm{Crit}(g)$, the linearized Hamiltonian flow of $-\delta_1 g$ has Conley–Zehnder index $-n + M(p)$ (at a minimum $M(p)=0$ of $g$, $-\delta_1 g$ has a maximum, rotating negatively to index $-n$; at a maximum $M(p)=2n$, index $+n$).
- Further perturbing each Morse–Bott circle $S^1_{p,m}$ by a $C^2$-small perfect circle Morse function of scale $\delta_2\ll\delta_1$ splits $S^1_{p,m}$ into two nondegenerate $1$-periodic orbits $\widecheck{p}_m$ and $\widehat{p}_m$ of homological degrees
  $$
  |\widecheck{p}_m| = m\Delta' - n + M(p), \qquad |\widehat{p}_m| = m\Delta' - n + M(p) + 1,
  $$
  written uniformly as $|\widetilde{p}_m| = i(\widetilde{p}) + m\Delta' - n + M(p)$ with $i(\widecheck{p})=0$ and $i(\widehat{p})=1$.

---

## 3. Stabilization in Fixed Degree and the Borel $S^1$-Equivariant Multicomplex

### Lemma 2 (Index-Admissibility under (NF) and Degree Stabilization under (F) and (NF))
1. **Index-admissibility of perturbed connection forms under (NF):** Assume (NF) (so $N_B > 1$). For every sufficiently small $\delta_1>0$, a $C^2$-small nondegenerate perturbation $\beta_{\delta_1}$ of $\beta$ has all contractible closed Reeb orbits satisfying $\mu_{\mathrm{CZ}}(\gamma) > 3-n$. By [BO17, §4.1.2], $HC_*(M) = SH^{+,S^1}_*(M,\xi;\Lambda)$ is independent of the choice of index-admissible contact form, so it may be computed directly on the symplectization $((0,\infty)_R\times M, d(R\beta))$ using radial Hamiltonians $H_0(R)$ with $H_0'(R)\to 0$ as $R\to 0$.
2. **Stabilization in any fixed degree $k_0\in\mathbb{Z}$:** Fix any integer $k_0\in\mathbb{Z}$. Choose
   $$
   M_0 > \frac{k_0 + 1 + n}{\Delta'}, \qquad K_0 := (2n+1)M_0, \qquad N > \frac{k_0 + 1 + n - \Delta'}{2} + K_0.
   $$
   Let $T = M_0 + \frac{1}{2}$ be a non-period slope, and let $SC^{+,S^1,N}_*(H_{T,N}, J_{T,N}; \Lambda)$ be the $N$-th Borel approximation [BO13b, BO17, Gutt17, KvK16, MR23] to the positive $S^1$-equivariant symplectic chain complex over $\Lambda$. Then for every $k\le k_0$, the direct-limit map induces an isomorphism
   $$
   HF^{+,S^1,N}_k(H_{T,N}, J_{T,N}; \Lambda) \xrightarrow{\ \sim\ } HC_k(M).
   $$

**Proof.**
(1) Since every finite segment of a Reeb orbit of $\beta$ of length $L$ has mean index $\Delta' L = 2\lambda L$ relative to the global trivialization of $\Lambda^n_\mathbb{C}\xi$, the quasimorphism property of the mean index (as in [GGM18, Lemma 3.4]) yields constants $C>0$ and $T_0>0$ (independent of small $\delta_1$) such that every closed Reeb orbit $\gamma$ of a sufficiently $C^2$-small perturbation $\beta_{\delta_1}$ satisfies $\widehat{\mu}(\gamma)\ge \lambda T(\gamma) - C$, hence $\mu_{\mathrm{CZ}}(\gamma)\ge \widehat{\mu}(\gamma)-n > 3-n$ whenever $T(\gamma)>T_0$. For $T(\gamma)\le T_0$, $\gamma$ is close to an $m$-fold fiber orbit $\gamma_p^m$ of $\beta$; if $\gamma$ is contractible in $M$, then either $\omega|_{\pi_2(B)}=0$ (in which case no fiber iterate is contractible, so no such orbit exists at all, $N_B=\infty$) or $m\in h\mathbb{Z}_{\ge 1}$ where $h=\min\{\langle[\omega],A\rangle>0: A\in\pi_2(B)\}$, so $m\Delta' = 2m\lambda \ge 2h\lambda = 2N_B \ge 4$ (as $N_B\ge 2$), giving $\mu_{\mathrm{CZ}}(\gamma_p^m) = m\Delta' - n + M(p) \ge 4-n > 3-n$.

(2) In the Borel approximation $SC^{+,S^1,N}_*(H_{T,N}, J_{T,N};\Lambda)$ built using the standard $S^1$-invariant perfect Morse function $\tilde{f}_N$ on $S^{2N+1}$ (with critical circles $S^1_{Z_l}$ of Morse indices $2l$, $0\le l\le N$), every generator is of the form $u^l\otimes\widetilde{p}_m$ ($0\le l\le N$, $1\le m\le M_0$, $\widetilde{p}\in\{\widecheck{p},\widehat{p}\}$, $p\in\mathrm{Crit}(g)$) with homological degree
$$
|u^l\otimes\widetilde{p}_m| = 2l + i(\widetilde{p}) + m\Delta' - n + M(p) \ge 2l + m\Delta' - n.
$$
Increasing $T\to T'$ introduces only orbits of multiplicity $m\ge M_0+1$, whose degrees are at least $(M_0+1)\Delta'-n > k_0+1$. Increasing $N\to N'$ introduces only generators with $l\ge N+1$, whose degrees are at least $2(N+1)+\Delta'-n > k_0+1$. Hence the continuation and inclusion maps in the direct limit $\varinjlim_N\varinjlim_T$ are identities on the chain groups in all degrees $\le k_0+1$, stabilizing the homology in every degree $k\le k_0$. $\square$

### 3.1 The Coupled Borel Floer Equation and Exact Non-Negative Energy Weights
Fix $(M_0, K_0, N)$ for a given $k_0\in\mathbb{Z}$ as in Lemma 2. Using the coupled $S^1$-equivariant Borel construction [BO13b, BO17, KvK16 §B.5] with $S^1$-equivariant Hamiltonian $H_{N}: S^1\times\widehat{W}\times S^{2N+1}\to\mathbb{R}$ and $S^1$-equivariant almost complex structure $J_N$, the parametrized Floer equations for $(u,z):\mathbb{R}\times S^1\to \widehat{W}\times S^{2N+1}$ are
$$
\partial_s u + J_{N, z(s), t}(u)\big(\partial_t u - X_{H_{N, z(s), t}}(u)\big) = 0, \qquad
\dot{z}(s) = \nabla \tilde{f}_N(z(s)) - \int_{S^1}\nabla_z H_{N, z(s), t}(u(s,t))\,dt.
$$
This is the exact positive $L^2$-gradient flow of the $S^1$-invariant functional $\mathcal{A}^N(\gamma,z) = \int \gamma^*\lambda - \int H_N(\gamma,z)\,dt + \tilde{f}_N(z)$ on the cylindrical end; for a general (possibly non-exact) strong filling $(W,\Omega)$, every trajectory $(u,z)$ from $(\widetilde{p}_{m_+}, Z_{k_+})$ at $s=+\infty$ to $(\widetilde{q}_{m_-}, Z_{k_-})$ at $s=-\infty$ has geometric energy
$$
0 \le E_{\mathrm{geom}}(u,z) := \int_{\mathbb{R}\times S^1}\|\partial_s u\|^2_{J_N}\,ds\,dt + \int_{\mathbb{R}}\|\dot{z}\|^2\,ds
= \int_{\mathbb{R}\times S^1} u^*\widehat{\Omega} - \Big(\int H_N(\widetilde{p}_{m_+}, Z_{k_+}) - \tilde{f}_N(Z_{k_+})\Big) + \Big(\int H_N(\widetilde{q}_{m_-}, Z_{k_-}) - \tilde{f}_N(Z_{k_-})\Big).
$$
Rescaling each basis generator $S_{(\widetilde{p}_m, Z_k)}$ by $T^{-\int H_N(\widetilde{p}_m, Z_k) + \tilde{f}_N(Z_k)}$ defines a free finite-rank chain complex $C_* := SC^{+,S^1,N}_*(H_N, J_N; \Lambda_0)$ over the valuation ring $\Lambda_0$ in which every trajectory $(u,z)$ contributes with strictly non-negative Novikov weight $T^{E_{\mathrm{geom}}(u,z)}\in\Lambda_0$, and $C_*\otimes_{\Lambda_0}\Lambda$ computes $HF^{+,S^1,N}_*(H_N, J_N;\Lambda)$.

With the standard join/shift-invariant choice of $H_N, J_N$ [BO17, §2.5; Gutt17, §3.1], the differential decomposes in powers of $u^{-1}$ as
$$
\partial^{S^1}(u^l\otimes\widetilde{p}_{m_+}) = \sum_{j=0}^{l} u^{l-j}\otimes \varphi_j(\widetilde{p}_{m_+}),
$$
where $\varphi_j$ has homological degree $2j-1$ and counts rigid ($0$-dimensional modulo $\mathbb{R}\times S^1$) parametrized trajectories $(u,z)$ with $k_+ - k_- = j \ge 0$, hence satisfying the degree condition
$$
|\widetilde{p}_{m_+}| - |\widetilde{q}_{m_-}| = 1 - 2j.
\tag{1}
$$
Moreover, by the McLean–Ritter radial filtration [MR23, Thm. D.1 & Cor. D.2] (applied to $H_N$ independent of $z$ outside small neighborhoods of the critical circles), every trajectory contributing to $\varphi_j(\widetilde{p}_{m_+}, \widetilde{q}_{m_-})$ satisfies $m_+ \ge m_-$ and stays inside $R\le R_{m_+}$.

---

## 4. Universal Pearl-Chain Index Bound on $(B,\omega)$

Fix a Morse–Smale pair $(g, g_B)$ on $B$ and a generic $\omega$-compatible almost complex structure $J_B$ on $B$. Consider any connected limit configuration $\Gamma$ in $B$ formed by finitely many non-constant $J_B$-holomorphic spheres (possibly multiply covered or arranged in bubble trees) and finitely many (possibly broken or zero-length) negative gradient trajectories of $g$ connecting $W^u_g(p)$ to $W^s_g(q)$, with total spherical homology class $A\in H_2(B;\mathbb{Z})$.

### Lemma 3 (Universal Pearl-Chain Lower Bound)
For a residual set of $\omega$-compatible almost complex structures $J_B$ on $B$ (relative to the fixed Morse–Smale pair $(g, g_B)$), every such nonempty configuration $\Gamma$ from $W^u_g(p)$ to $W^s_g(q)$ of total spherical class $A\in H_2(B;\mathbb{Z})$ satisfies
$$
D(A, p, q) := 2\langle c_1(TB), A\rangle + M(p) - M(q) \ge \begin{cases} 0 & \text{if } A = 0, \\ 2 & \text{if } A \neq 0. \end{cases}
\tag{2}
$$

**Proof.**
If $A = 0$, there are no non-constant $J_B$-holomorphic spheres, so $\Gamma$ is a (possibly broken) negative gradient trajectory of $g$ from $p$ to $q$. By the Morse–Smale condition on $(g, g_B)$, $M(p) - M(q) \ge 0$.

Now assume $A\neq 0$. Choose a shortest alternating path inside $\Gamma$ from $x_{\mathrm{start}}\in W^u_g(p)$ to $x_{\mathrm{end}}\in W^s_g(q)$:
$$
x_{\mathrm{start}} = y_0 \xrightarrow{\ v_1\ } z_1 \xrightarrow{\ \gamma_1\ } y_1 \xrightarrow{\ v_2\ } z_2 \xrightarrow{\ \gamma_2\ } \cdots \xrightarrow{\ v_s\ } z_s = x_{\mathrm{end}},
$$
where each $v_i:\mathbb{CP}^1\to B$ is a non-constant $J_B$-holomorphic sphere containing $y_{i-1}$ and $z_i$, and each $\gamma_i$ is either a direct incidence $z_i=y_i$ (node), an unbroken negative gradient flow segment $y_i=\phi_{t_i}(z_i)$ ($t_i>0$), or a broken negative gradient trajectory of $g$ from $z_i$ to $y_i$. Perform the following finite reduction procedure:
1. **Simple underlying curves:** Replace each $v_i$ by its underlying simple (somewhere injective) $J_B$-holomorphic sphere $\bar{v}_i:\mathbb{CP}^1\to B$ ($v_i=\bar{v}_i\circ\psi_i$, $\deg\psi_i\ge 1$). Since $\bar{v}_i(\mathbb{CP}^1)=v_i(\mathbb{CP}^1)$, we still have $y_{i-1},z_i\in\bar{v}_i(\mathbb{CP}^1)$.
2. **Eliminate repeated simple spheres:** If $\bar{v}_i$ and $\bar{v}_j$ ($i<j$) have the same image, delete $\gamma_i,\bar{v}_{i+1},\dots,\gamma_{j-1},\bar{v}_j$ and keep $\bar{v}_i$ with entry point $y_{i-1}$ and exit point $z_j\in\bar{v}_i(\mathbb{CP}^1)$.
3. **Eliminate trivial-incidence spheres:** If $y_{i-1}=z_i$ on some $\bar{v}_i$, delete $\bar{v}_i$ and concatenate $\gamma_{i-1}$ with $\gamma_i$. If $i=1$ and $\gamma_1$ breaks through critical points $w_1,\dots,w_b$, then $y_0\in W^u_g(p)\cap W^s_g(w_1)$ gives $M(p)\ge M(w_1)>\dots>M(w_b)$ and $y_1\in W^u_g(w_b)$, so replacing $p$ by $p':=w_b$ strictly lowers $M(p)$. Symmetrically, if $i=s$ and $\gamma_{s-1}$ breaks through $w'_1,\dots,w'_c$, replacing $q$ by $q':=w'_1$ strictly raises $M(q)$.

Because every deleted or multiply covered sphere $v$ has $\langle c_1(TB),[v]\rangle\ge 1$ by Lemma 1(3), this reduction terminates with endpoints $(p',q')$ satisfying $M(p')\le M(p)$ and $M(q')\ge M(q)$, and $t\ge 0$ pairwise distinct simple $J_B$-holomorphic spheres $w_1,\dots,w_t$ of classes $B_1,\dots,B_t$ satisfying $\sum_{i=1}^t\langle c_1(TB),B_i\rangle \le \langle c_1(TB), A\rangle$ and $y_{i-1}\neq z_i$ on every $w_i$.

- **Case (a): $t=0$.** Then there is a (possibly broken) negative gradient trajectory from $p'$ to $q'$, so $M(p)-M(q)\ge M(p')-M(q')\ge 0$. Since $A\neq 0$, Lemma 1(3) gives $2\langle c_1(TB), A\rangle \ge 2$, hence $D(A,p,q)\ge 2$.
- **Case (b): $t\ge 1$ with a broken intermediate gradient trajectory.** Suppose $\gamma_r$ ($1\le r\le t-1$) breaks through critical points $a_1,\dots,a_b$ ($M(a_1)\ge M(a_b)$). Splitting into two strictly shorter chains $(w_1,\dots,w_r)$ from $p'$ to $a_1$ and $(w_{r+1},\dots,w_t)$ from $a_b$ to $q'$ and applying induction on $t$ yields
  $$
  2\sum_{i=1}^t\langle c_1(TB),B_i\rangle + M(p') - M(q') \ge 2 + 2 + (M(a_1)-M(a_b)) \ge 4 > 2.
  $$
- **Case (c): $t\ge 1$ unbroken simple pearl chain.** Every $\gamma_i$ ($1\le i\le t-1$) is either a direct incidence ($t_i=0$, or $z_i\in\mathrm{Crit}(g)$ so $y_i=z_i$; let $r_{\mathrm{node}}$ be the number of such indices) or a positive-length flow segment $y_i=\phi_{t_i}(z_i)$ with $z_i\notin\mathrm{Crit}(g)$ and $t_i>0$ (let $r_{\mathrm{grad}}=t-1-r_{\mathrm{node}}$ be the number of such indices). For a residual set of $\omega$-compatible $J_B$, by standard evaluation transversality for pairwise distinct simple $J_B$-holomorphic spheres [MS12, Thm. 6.2.6 & Prop. 6.2.7; DL18a, Prop. 5.21], the product moduli space $\prod_{i=1}^t \mathcal{M}^*_{0,2}(B, B_i; J_B)$ (restricted to pairwise distinct simple curves with two distinct marked points, modulo $\mathbb{C}^*$) is a smooth manifold of dimension $\sum_{i=1}^t (2n + 2\langle c_1(TB), B_i\rangle - 2)$, and its total evaluation map to $B\times (B\times B)^{t-1}\times B$ is transverse to
  $$
  W^u_g(p') \times \prod_{i\text{ node}} \Delta_B \times \prod_{i\text{ grad}} \Gamma_\phi \times W^s_g(q'),
  $$
  where $\mathrm{codim}(\Delta_B)=2n$ and $\mathrm{codim}(\Gamma_\phi)=2n-1$. Non-emptiness therefore forces non-negative expected dimension:
  $$
  \sum_{i=1}^t\big(2n + 2\langle c_1(TB),B_i\rangle - 2\big) - (2n - M(p')) - M(q') - 2n\,r_{\mathrm{node}} - (2n-1)\,r_{\mathrm{grad}} \ge 0.
  $$
  Since $r_{\mathrm{node}}+r_{\mathrm{grad}}=t-1$, all $2n$ terms cancel identically, leaving
  $$
  2\sum_{i=1}^t\langle c_1(TB),B_i\rangle + M(p') - M(q') \ge 2t - r_{\mathrm{grad}} \ge t + 1 \ge 2.
  $$
  Since $\sum_{i=1}^t\langle c_1(TB),B_i\rangle \le \langle c_1(TB),A\rangle$ and $M(p')-M(q')\le M(p)-M(q)$, we conclude $D(A,p,q)\ge 2$. $\square$

---

## 5. SFT Neck-Stretching, Master Index Inequality, and Vanishing of Bad Differentials

Let $J_B$ be a residual $\omega$-compatible almost complex structure on $B$ satisfying Lemma 3, and lift $J_B$ to the $S^1$-invariant cylindrical almost complex structure $J_0$ on $\mathbb{R}\times M$. Fix a radial convex Hamiltonian $H_0(R)$ of slope $T=M_0+\frac{1}{2}$ (supported on $[0,\infty)_r\times M$, $H_0\equiv 0$ on $W$ under (F)).

In the filling version (F), fix a collar $[-\delta_0,0]_a\times M\subset W$ on which $\Omega=d(e^a\beta)$, and stretch the neck along $\{-\delta_0/2\}\times M$ by a family of $\widehat{\Omega}$-compatible almost complex structures $J^{(R)}$ ($R\ge 1$) agreeing with $J_0$ on $[0,\infty)\times M$, agreeing with a fixed $\Omega$-compatible $J_W$ on $W\setminus([-\delta_0,0]\times M)$, and satisfying $J^{(R)}|_\xi = J_B$, $J^{(R)}(\partial_a)=\psi_R(a)R_\beta$ on $[-\delta_0,0]\times M$ with $\int_{-\delta_0}^0 \psi_R(a)^{-1}da = 2R\to\infty$. Crucially, $\widehat{\Omega}$ and $H_0$ are **completely fixed** along this neck-stretching family.

Construct a sequence of regular $S^1$-equivariant Borel Floer data $(H_\nu, J_\nu, g_\nu)$ ($\nu=1,2,\dots$) with:
- $H_\nu(t,x,z) = H_0(R) - \delta_{1,\nu}\chi(R)g(\pi(y)) + \delta_{2,\nu} h_\nu(t,x,z)$, where $h_\nu$ is supported in small neighborhoods of the circles $S^1_{p,m}$, and $\tilde{f}_N$ is scaled by $\delta'_{3,\nu}$;
- $0 < \delta_{3,\nu} \ll \delta'_{3,\nu} \ll \delta_{2,\nu} \ll \delta_{1,\nu} \to 0$, and (under (F)) $R_\nu\to\infty$;
- $J_\nu$ is a $\delta_{3,\nu}$-small $S^1$-equivariant perturbation of $J^{(R_\nu)}$ (under (F)) or of $J_0$ (under (NF)), chosen generically so that $(H_\nu, J_\nu, g_\nu)$ is regular for the Borel Floer equations [BO10, Thm. A; BO17].

Denote the resulting free $\Lambda_0$-chain complexes by $C^{(\nu)}_* := SC^{+,S^1,N}_*(H_\nu, J_\nu, g_\nu; \Lambda_0)$, with differential $d^{(\nu)} = \sum_{j=0}^N u^{-j}\varphi_j^{(\nu)}$.

### Theorem 4 (Master Index Inequality and Structure of $d^{(\nu)}$ Below Energy $E$)
Fix any real energy threshold $E > 0$. For all sufficiently large $\nu\ge \nu_0(E)$, every rigid parametrized Floer trajectory $(u,z)$ for $(H_\nu, J_\nu, g_\nu)$ with $E_{\mathrm{geom}}(u,z) < E$ connecting $(\widetilde{p}_{m_+}, Z_{k_+})$ to $(\widetilde{q}_{m_-}, Z_{k_-})$ ($j = k_+ - k_- \ge 0$, $m_+ \ge m_-$) satisfies the following structural constraints:
1. **Vanishing of all higher equivariant operations ($j\ge 2$):** $\varphi_j^{(\nu)} \equiv 0 \pmod{T^E}$ for all $j\ge 2$.
2. **Purely diagonal local BV operator ($j=1$):** $\varphi_1^{(\nu)}(\widehat{p}_m)\equiv 0 \pmod{T^E}$, and
   $$
   \varphi_1^{(\nu)}(\widecheck{p}_m) \equiv \epsilon_{p,m}\, m\, T^{\alpha_{p,m}}\, \widehat{p}_m \pmod{T^E}
   $$
   with $\epsilon_{p,m}\in\{\pm 1\}$ and $0 \le \alpha_{p,m} = O(\delta_{2,\nu}+\delta'_{3,\nu}) \ll \delta_{1,\nu}$.
3. **Lower-triangular $j=0$ differential:** Writing $\widecheck{C}$ and $\widehat{C}$ for the spans of $\widecheck{p}_m$ and $\widehat{p}_m$ ($1\le m\le M_0$, $p\in\mathrm{Crit}(g)$), modulo $T^E$ we have
   $$
   \varphi_0^{(\nu)}(\widecheck{p}_m) \equiv \widecheck{d_{\widecheck{}}(p_m)} + \widehat{\Delta(p_m)}, \qquad
   \varphi_0^{(\nu)}(\widehat{p}_m) \equiv \widehat{d_{\widehat{}}(p_m)} \pmod{T^E},
   $$
   where:
   - $d_{\widecheck{}}$ and $d_{\widehat{}}$ preserve the multiplicity $m$, lower $M(p)$ by $1$, have all valuations $\le C_g\delta_{1,\nu}$ (with $C_g := \max g - \min g + 1$), and $(C_{\widecheck{},m}\otimes_{\Lambda_0}\Lambda, d_{\widecheck{}})$ computes the shifted Morse homology $H_{*-m\Delta'+n}(B;\Lambda)$;
   - $\Delta:\widecheck{C}\to\widehat{C}$ strictly lowers the lexicographic pair $(m, M(p))$ (preserving $m$ only when $M(p)-M(q)=2$, with valuation $\ge c_g\delta_{1,\nu} \gg \alpha_{\max}:=\max\alpha_{p,m}$, and lowering $m$ by $m_+-m_-\ge 1$ with valuation bounded below by a positive constant $c_0>0$ independent of $\nu$);
   - in particular, under (NF), no augmentation terms occur; under (F), augmentation terms occur only when $\Delta'=2$ and $m_+-m_-=1, p=q$, landing strictly in $\widehat{C}$.

**Proof.**
Suppose to the contrary that for arbitrarily large $\nu$ there exists a rigid parametrized trajectory $(u_\nu, z_\nu)$ with $E_{\mathrm{geom}}(u_\nu, z_\nu) < E$ connecting $(\widetilde{p}_{m_+}, Z_{k_+})$ to $(\widetilde{q}_{m_-}, Z_{k_-})$ that violates one of (1)–(3) (with $m_+ > m_-$, or $m_+=m_-$ and $j\ge 2$, or $m_+=m_-, j=1$ and $(\widetilde{p},p)\neq(\widecheck{q},q)$). Passing to a subsequence with fixed $(m_+,m_-,p,q,\widetilde{p},\widetilde{q},j)$, apply SFT compactness [BEHWZ03] combined with Morse–Bott Floer compactness [Bou02, BO09, DL18a].

Because $u_\nu$ stays in $R\le R_{m_+}$ (maximum principle / McLean–Ritter [MR23, Cor. D.2]), has uniformly bounded energy $E_{\mathrm{geom}}(u_\nu, z_\nu) < E$, and $\widehat{\Omega}=d(e^a\beta)$ on the stretched neck (while $\Omega$-energy in $W_{\mathrm{int}}$ is non-negative and bounded by $E$), a subsequence converges to a genus-$0$ multilevel Morse–Bott SFT building consisting of:
- Upper levels in $\mathbb{R}\times M$ solving either the unperturbed radial Floer equation $\partial_s u + J_0(\partial_t u - X_{H_0}(u))=0$ or the cylindrical holomorphic curve equation $\partial_s u + J_0\partial_t u = 0$, connected at the Morse–Bott levels $R=R_m$ by (possibly broken or zero-length) negative gradient trajectories of $g$ on $B$;
- Possibly $k\ge 0$ negative punctures $P_1,\dots,P_k$ on the upper levels entering either:
  - under (F), lower subtrees rooted at negative ends of multiplicities $m_1,\dots,m_k\in\mathbb{Z}_{\ge 1}$ capped by $J_W$-holomorphic components in $W_{\mathrm{int}}$ (possibly with $J_W$-holomorphic sphere bubbles of $c_1(TW)=0$), or
  - under (NF), negative punctures going to $R\to 0$ asymptotic to contractible Reeb orbits of $\beta$ of multiplicities $m_1,\dots,m_k\in\mathbb{Z}_{\ge 1}$ (necessarily contractible because a small loop around an interior puncture bounds a disk in $\mathbb{R}\times S^1$, while pinching along an essential loop separating $\pm\infty$ is impossible since a lower level in $(0,\infty)\times M$ with zero positive ends and two negative ends would violate Stokes' theorem $E\ge 0$).

In the upper levels, since $d\pi(X_{H_0})=0$ and $d\pi\circ J_0 = J_B\circ d\pi$, **every** upper-level component projects via $\pi:\mathbb{R}\times M\to B$ to a $J_B$-holomorphic sphere in $B$ (for the single fixed residual $J_B$ independent of $z$!). Let $A\in H_2(B;\mathbb{Z})$ be the sum of homology classes of all $J_B$-holomorphic spheres in the upper levels outside the $k$ lower subtrees.

**Step 1 (Stokes' theorem on the upper levels).** Since $d\beta=\pi^*\omega$, integrating $u^*d\beta = (\pi\circ u)^*\omega$ over all upper-level components outside the $k$ subtrees and cancelling interior matching orbits gives
$$
m_+ - m_- = \langle[\omega], A\rangle + \sum_{r=1}^k m_r.
\tag{3}
$$
In particular, if $m_+ = m_-$, then $0 = \langle[\omega], A\rangle + \sum_{r=1}^k m_r$ forces $A = 0$ and $k = 0$ (no non-constant spheres in $B$ and no punctures entering $W$ or $R\to 0$).

**Step 2 (Master Index Equation).** Substituting $|\widetilde{p}_{m_+}| = i(\widetilde{p}) + m_+\Delta' - n + M(p)$, $|\widetilde{q}_{m_-}| = i(\widetilde{q}) + m_-\Delta' - n + M(q)$, equation (3), and $\Delta'\langle[\omega],A\rangle = 2\lambda\langle[\omega],A\rangle = 2\langle c_1(TB), A\rangle$ into the degree condition (1) gives the **Master Index Equation**:
$$
1 - 2j = \big(i(\widetilde{p}) - i(\widetilde{q})\big) + D(A, p, q) + \sum_{r=1}^k m_r\Delta',
\tag{4}
$$
where $D(A,p,q) = 2\langle c_1(TB),A\rangle + M(p) - M(q)$. Notice that under (F), every $m_r\ge 1$ and $\Delta'\ge 2$, so $m_r\Delta'\ge 2$ (and every subtree rooted at $P_r$ has at least one positive end in $W_{\mathrm{int}}$, since the dual graph is a tree and no symplectization subtree can have zero positive ends by the maximum principle; note that $c_1(TW)=0$ sphere bubbles in $W_{\mathrm{int}}$ do not alter (4) at all). Under (NF), every puncture $P_r$ at $R\to 0$ is contractible in $M$, so $m_r\Delta' \ge 2N_B \ge 4$.

**Step 3 (Exhaustive case analysis of (4) using Lemma 3).** Recall $i(\widetilde{p})-i(\widetilde{q})\in\{-1,0,+1\}$ and Lemma 3 gives $D(A,p,q)\ge 2$ if $A\neq 0$ and $D(0,p,q)\ge 0$ if $A=0$.

- **Case I ($m_+ > m_-$, $A\neq 0$):** Equation (4) gives
  $$
  1 - 2j \ge (-1) + 2 + 2k = 1 + 2k.
  $$
  Since $j\ge 0$ and $k\ge 0$, this forces $j=0$, $k=0$, $i(\widetilde{p})-i(\widetilde{q})=-1$ (i.e. $\widetilde{p}=\widecheck{p}$, $\widetilde{q}=\widehat{q}$), and $D(A,p,q)=2$.
- **Case II ($m_+ > m_-$, $A=0$):** Then $k\ge 1$ by (3), and (4) gives
  $$
  1 - 2j \ge (-1) + 0 + \sum_{r=1}^k m_r\Delta' \ge 2k - 1 \ge 1.
  $$
  - Under (NF), $m_r\Delta'\ge 4$ yields $1-2j \ge 4k-1 \ge 3$, a contradiction! So **Case II is impossible under (NF)**.
  - Under (F), $1-2j\ge 2k-1$ forces $j=0$, $k=1$, $i(\widetilde{p})-i(\widetilde{q})=-1$ ($\widetilde{p}=\widecheck{p}$, $\widetilde{q}=\widehat{q}$), $m_1\Delta'=2$ (so $\Delta'=2$, $m_1=1$), and $D(0,p,q)=M(p)-M(q)=0$, hence $p=q$ by Morse–Smale.
- **Case III ($m_+ = m_-$):** By Step 1, $A=0$ and $k=0$, so every trajectory stays in an arbitrarily small neighborhood $\nu(M_m)$ of $M_m$ (where $\widehat{\Omega}=d(e^a\beta)$ is exact!), and (4) simplifies to
  $$
  1 - 2j = \big(i(\widetilde{p}) - i(\widetilde{q})\big) + \big(M(p) - M(q)\big) \ge -1.
  $$
  - If $j\ge 2$, the LHS is $\le -3 < -1$: **impossible**, proving (1).
  - If $j=1$, equality forces $i(\widetilde{p})-i(\widetilde{q})=-1$ ($\widetilde{p}=\widecheck{p}$, $\widetilde{q}=\widehat{q}$) and $M(p)-M(q)=0$, hence $p=q$ by Morse–Smale. The local calculation inside $\nu(S^1_{p,m})$ for a good $m$-fold orbit [BO17, Lemma 3.3; Gutt17, §3.2; Zhao19, Prop. 6.2] then gives $\varphi_1^{(\nu)}(\widecheck{p}_m) = \epsilon_{p,m}\, m\, T^{\alpha_{p,m}}\widehat{p}_m$ with $\epsilon_{p,m}\in\{\pm 1\}$ and $\alpha_{p,m}=O(\delta_{2,\nu}+\delta'_{3,\nu})$, proving (2).
  - If $j=0$, the three possibilities for $i(\widetilde{p})-i(\widetilde{q})\in\{-1,0,+1\}$ give:
    - $i(\widetilde{p})=i(\widetilde{q})$ and $M(p)-M(q)=1$: the local Morse differentials $d_{\widecheck{}}$ and $d_{\widehat{}}$ on $B$ (with trivial local coefficient system by [KvK16, Lemma B.9] because the linearized Reeb flow on $\xi$ is complex linear);
    - $i(\widetilde{p})-i(\widetilde{q})=-1$ and $M(p)-M(q)=2$: the classical cap product part of $\Delta$ (valuation $\delta_{1,\nu}(g(p)-g(q))+O(\delta_{2,\nu}) \ge c_g\delta_{1,\nu}$);
    - $i(\widetilde{p})-i(\widetilde{q})=+1$ and $M(p)=M(q)$ (hence $p=q$): the two local trajectories on $S^1_{p,m}$ from $\widehat{p}_m$ to $\widecheck{p}_m$ cancel in homology because every $\gamma_p^m$ is good [BO09, Lemma 4.28; Gutt17, §3.2].

Finally, the lower bound $\mathrm{val}(\Delta) \ge c_g\delta_{1,\nu}$ for $m_+=m_-$ and $\mathrm{val}(\Delta) \ge c_0>0$ for $m_+>m_-$ (from crossing the radial annulus $[R_{m_-}, R_{m_+}]$) together with $\alpha_{\max}=O(\delta_{2,\nu}+\delta'_{3,\nu})\ll \delta_{1,\nu}$ completes the proof of (3). $\square$

---

## 6. Explicit Chain Homotopy Equivalence and Valuation-Ring Proof of Theorem 1

### Lemma 5 (Uniform Interleaving Bound Along Neck-Stretching and Degeneration)
Fix $(M_0, K_0, N)$ as in Lemma 2. There exists a constant $\varepsilon_0 > 0$ independent of $\nu$ such that for every $\nu \ge 1$, the complexes $C^{(1)}_*$ and $C^{(\nu)}_*$ over $\Lambda_0$ are $\varepsilon_0$-interleaved: there exist $\Lambda_0$-chain maps $\Phi_\nu: C^{(1)}_* \to C^{(\nu)}_*$, $\Psi_\nu: C^{(\nu)}_* \to C^{(1)}_*$, and $\Lambda_0$-chain homotopies $K_\nu, K'_\nu$ satisfying
$$
\Psi_\nu\circ\Phi_\nu - T^{2\varepsilon_0}\mathrm{id}_{C^{(1)}} = d^{(1)}K_\nu + K_\nu d^{(1)}, \qquad
\Phi_\nu\circ\Psi_\nu - T^{2\varepsilon_0}\mathrm{id}_{C^{(\nu)}} = d^{(\nu)}K'_\nu + K'_\nu d^{(\nu)}.
$$
Consequently, letting $L_1 < \infty$ be the maximum finite invariant valuation of all differential matrices of the fixed finite-rank $\Lambda_0$-complex $C^{(1)}_*$, every torsion element of $H_*(C^{(\nu)}_*)$ is annihilated by $T^{L_1 + 2\varepsilon_0}$, i.e., every finite bar of $C^{(\nu)}_*$ has length at most $L_1 + 2\varepsilon_0$.

**Proof.**
Factor the continuation between $(H_1, J_1)$ and $(H_\nu, J_\nu)$ into two steps: (i) a pure $J$-homotopy from $J^{(R_1)}$ to $J^{(R_\nu)}$ keeping $H$ and $\widehat{\Omega}$ fixed (which has $\partial_s H\equiv 0$ on both continuation maps and $1$-parameter homotopies, hence **zero** energy loss, $E_{\mathrm{top}} = E_{\mathrm{geom}} \ge 0$), and (ii) a Hamiltonian homotopy between $H_1$ and $H_\nu$ together with small $J$-perturbation. Since $\|H_\nu - H_1\|_{C^0} \le \varepsilon_0$ uniformly in $\nu$ (as $\delta_{1,\nu}\le\delta_{1,1}$, $\delta_{2,\nu}\le\delta_{2,1}$, $\delta'_{3,\nu}\le\delta'_{3,1}$), the standard continuation and homotopy energy estimates yield $\varepsilon_0$-interleaving over $\Lambda_0$ uniformly in $\nu$.

Because $\Lambda_0$ is a valuation ring, every finite matrix over $\Lambda_0$ admits a Smith Normal Form $\mathrm{diag}(T^{\ell_1},\dots,T^{\ell_s},0,\dots,0)$ ($\ell_i\ge 0$), so $C^{(1)}_*$ decomposes over $\Lambda_0$ as a direct sum of $1$-term complexes $(\Lambda_0)$ and $2$-term complexes $(\Lambda_0\xrightarrow{\cdot T^{\ell}}\Lambda_0)$ with $\ell\le L_1$. Thus $T^{L_1}\cdot \mathrm{Tors}_{\Lambda_0} H_*(C^{(1)}_*)=0$. For any $[x]\in \mathrm{Tors}_{\Lambda_0} H_*(C^{(\nu)}_*)$, we have $\Psi_\nu([x])\in\mathrm{Tors}_{\Lambda_0} H_*(C^{(1)}_*)$, whence
$$
T^{L_1 + 2\varepsilon_0}[x] = \Phi_\nu\big(T^{L_1}\Psi_\nu([x])\big) = 0.
$$
Thus every finite invariant valuation of every differential matrix of $C^{(\nu)}_*$ is at most $L_1 + 2\varepsilon_0$. $\square$

### Proof of Theorem 1 (Completion)
Fix any integer $k_0\in\mathbb{Z}$, and choose $(M_0, K_0, N)$ as in Lemma 2. Set
$$
\eta := L_1 + 2\varepsilon_0 + C_g\delta_{1,1} + 1, \qquad E := 2\eta,
$$
and choose $\nu\ge \nu_0(E)$ large enough that Theorem 4 holds for $E$ and $\alpha_{\max} < c_g\delta_{1,\nu} \le C_g\delta_{1,\nu} < \eta$. Let $R_E := \Lambda_0 / (T^E\Lambda_0)$, and denote the truncated complex over $R_E$ by
$$
X_* := C^{(\nu)}_* / T^E C^{(\nu)}_*, \qquad d_X := d^{(\nu)} \bmod T^E.
$$
Let $A_* := (\widecheck{C}_*\otimes_{\Lambda_0} R_E, d_{\widecheck{}})$ be the shifted base Morse complex over $R_E$ (for multiplicities $1\le m\le M_0$).

**Step 1 (Automatic commutation from $d_X^2 = 0$).**
By Theorem 4, on $X_*$ we have $d_X = \varphi_0 + u^{-1}\varphi_1$ with $\varphi_0 = \begin{pmatrix} d_{\widecheck{}} & 0 \\ \Delta & d_{\widehat{}} \end{pmatrix}$ and $\varphi_1 = \begin{pmatrix} 0 & 0 \\ M & 0 \end{pmatrix}$, where $M(\widecheck{p}_m) = \epsilon_{p,m}\, m\, T^{\alpha_{p,m}} \widehat{p}_m$. Since $d_X^2 = 0$ identically in $R_E$, extracting the $u^l$- and $u^{l-1}$-coefficients of $d_X^2(u^l\otimes\widecheck{p}_m)=0$ yields
$$
d_{\widecheck{}}^2 = 0, \qquad d_{\widehat{}}^2 = 0, \qquad
\Delta d_{\widecheck{}} + d_{\widehat{}}\Delta = 0, \qquad
M d_{\widecheck{}} + d_{\widehat{}} M = 0 \qquad \text{in } R_E.
$$
Note that because $\mathrm{val}(\Delta) \ge c_g\delta_{1,\nu} > \alpha_{\max} = \max_{p,m}\alpha_{p,m}$ and $m\in\mathbb{Q}^\times$ is a unit in $\Lambda_0$, the operator $Q := M^{-1}\Delta : \widecheck{C}_*\to \widecheck{C}_*$ is well-defined over $\Lambda_0$ (hence over $R_E$) with strictly positive valuation $\ge c_g\delta_{1,\nu}-\alpha_{\max} > 0$, strictly decreases the lexicographic pair $(m, M(p))$, and satisfies $Q^{K_0+1}=0$ (since $(m,M(p))$ takes at most $(2n+1)M_0 = K_0$ values!). Moreover, the two anticommutation identities immediately give
$$
Q\, d_{\widecheck{}} = M^{-1}\Delta\, d_{\widecheck{}} = -M^{-1}d_{\widehat{}}\Delta = -(-d_{\widecheck{}} M^{-1})\Delta = d_{\widecheck{}} Q \qquad \text{in } R_E,
$$
completely independent of orientation signs $\epsilon_{p,m}\in\{\pm 1\}$! (Here the inverse $M^{-1}$ is applied only to images of $\Delta$ or scaled by $T^{\alpha_{\max}}$, so no negative powers of $T$ ever occur; precisely, $T^{\alpha_{\max}}M^{-1}$ is defined over $\Lambda_0$ and satisfies $(T^{\alpha_{\max}}M^{-1})d_{\widehat{}} = -d_{\widecheck{}}(T^{\alpha_{\max}}M^{-1})$ modulo $T^E$ after choosing $E > 2\eta + \alpha_{\max}$ — simply replace $E$ by $E + \alpha_{\max} + 1$ in Theorem 4!)

**Step 2 (Explicit chain maps $\Phi,\Pi$ and integral homotopy $h'$ over $R_E$).**
Define $R_E$-linear maps $\Phi: A_*\to X_*$ and $\Pi: X_*\to A_*$ in all degrees $\le k_0+1$ by
$$
\Phi(x) := \sum_{s=0}^{K_0} (-1)^s u^s \otimes \widecheck{Q^s x},
\qquad
\Pi(u^l\otimes\widecheck{x}) := \delta_{l,0}\, x, \qquad \Pi(u^l\otimes\widehat{x}) := 0.
$$
Note that for $|x|\le k_0+1$, every term $u^s\otimes\widecheck{Q^s x}$ has $s\le K_0 < N$, so $\Phi$ lands inside $X_*$. Direct calculation verifies:
- $\Pi\circ\Phi = \mathrm{id}_{A_*}$;
- $\Pi\circ d_X = d_{\widecheck{}}\circ\Pi$;
- $d_X(\Phi(x)) = \sum_{s=0}^{K_0} (-1)^s u^s\otimes \widecheck{d_{\widecheck{}}Q^s x} + \sum_{s=0}^{K_0}(-1)^s u^s\otimes\widehat{\Delta Q^s x} + \sum_{s=1}^{K_0}(-1)^s u^{s-1}\otimes\widehat{MQ^s x} = \Phi(d_{\widecheck{}}x)$, because $M Q^{s+1} = \Delta Q^s$ telescopes the $\widehat{\phantom{x}}$-sums identically to zero (as $Q^{K_0+1}=0$)!

Now define the $R_E$-linear degree-$+1$ operator $h': X_*\to X_{*+1}$ (in degrees $\le k_0$, where $l+1+K_0\le N$ by Lemma 2!) by
$$
h'(u^l\otimes\widehat{x}) := \sum_{s=0}^{K_0} (-1)^s u^{l+1+s} \otimes \widecheck{Q^s (T^{\alpha_{\max}} M^{-1} x)},
\qquad
h'(u^l\otimes\widecheck{x}) := 0.
$$
Because $T^{\alpha_{\max}}M^{-1}$ and $Q$ are both defined over $\Lambda_0$, $h'$ is an exact $R_E$-linear map. Direct telescoping computation gives:
- On $u^l\otimes\widehat{x}$:
  $$
  (d_X h' + h' d_X)(u^l\otimes\widehat{x})
  = \sum_{s=0}^{K_0}(-1)^s u^{l+1+s}\otimes\widecheck{\big(d_{\widecheck{}} Q^s (T^{\alpha_{\max}}M^{-1}) + Q^s (T^{\alpha_{\max}}M^{-1}) d_{\widehat{}}\big)x} + T^{\alpha_{\max}}(u^l\otimes\widehat{x})
  = T^{\alpha_{\max}}(u^l\otimes\widehat{x}),
  $$
  since $d_{\widecheck{}}Q^s(T^{\alpha_{\max}}M^{-1}) = Q^s d_{\widecheck{}}(T^{\alpha_{\max}}M^{-1}) = -Q^s(T^{\alpha_{\max}}M^{-1})d_{\widehat{}}$;
- On $u^0\otimes\widecheck{x}$:
  $$
  (d_X h' + h' d_X)(u^0\otimes\widecheck{x}) = h'(u^0\otimes\widehat{\Delta x})
  = T^{\alpha_{\max}}\sum_{s=0}^{K_0}(-1)^s u^{s+1}\otimes\widecheck{Q^{s+1}x}
  = T^{\alpha_{\max}}\big(u^0\otimes\widecheck{x} - \Phi(\Pi(u^0\otimes\widecheck{x}))\big);
  $$
- On $u^l\otimes\widecheck{x}$ ($l\ge 1$):
  $$
  (d_X h' + h' d_X)(u^l\otimes\widecheck{x}) = h'(u^l\otimes\widehat{\Delta x} + u^{l-1}\otimes\widehat{M x})
  = T^{\alpha_{\max}}\left(\sum_{s=0}^{K_0}(-1)^s u^{l+1+s}\otimes\widecheck{Q^{s+1}x} + \sum_{s=0}^{K_0}(-1)^s u^{l+s}\otimes\widecheck{Q^s x}\right)
  = T^{\alpha_{\max}}(u^l\otimes\widecheck{x}).
  $$
Hence for every $y\in X_k$ ($k\le k_0$),
$$
(d_X h' + h' d_X)(y) = T^{\alpha_{\max}}\big(y - (\Phi\circ\Pi)(y)\big).
\tag{5}
$$

**Step 3 (Exact homology rank via $T^\eta$-image over $R_E$).**
Passing to homology at degree $k=k_0$ over $R_E$, the identity $\Pi_*\circ\Phi_* = \mathrm{id}_{H_{k_0}(A_*)}$ gives a direct-sum decomposition of $R_E$-modules
$$
H_{k_0}(X_*) \cong H_{k_0}(A_*) \oplus \ker(\Pi_*),
$$
and equation (5) implies $T^{\alpha_{\max}}\cdot\ker(\Pi_*)=0$. Since $\eta > \alpha_{\max}$, multiplying by $T^\eta$ kills $\ker(\Pi_*)$ completely:
$$
T^\eta\cdot H_{k_0}(X_*) \cong T^\eta\cdot H_{k_0}(A_*).
$$
We now evaluate both sides via Smith Normal Form over the valuation ring $\Lambda_0$:
- On the right-hand side, $A_* = (\widecheck{C}_*\otimes_{\Lambda_0} R_E, d_{\widecheck{}})$ is the reduction modulo $T^E$ of a $\Lambda_0$-complex whose differential matrices all have valuations $\le C_g\delta_{1,\nu} < \eta < E$, and whose homology over $\Lambda$ has dimension $B_{k_0} := \sum_{m=1}^{M_0} \dim_\mathbb{Q} H_{k_0 - m\Delta' + n}(B;\mathbb{Q}) = \sum_{m\ge 1} \dim_\mathbb{Q} H_{k_0 - m\Delta' + n}(B;\mathbb{Q})$ (the sum over $m>M_0$ vanishes since $k_0 - m\Delta' + n < 0$). Therefore,
  $$
  H_{k_0}(A_*) \cong R_E^{\oplus B_{k_0}} \oplus (\text{torsion killed by } T^{C_g\delta_{1,\nu}})
  \implies T^\eta\cdot H_{k_0}(A_*) \cong \big(\Lambda_0 / (T^{E-\eta})\big)^{\oplus B_{k_0}}.
  $$
- On the left-hand side, $X_* = C^{(\nu)}_*/T^E C^{(\nu)}_*$, where by Lemma 5 every finite invariant valuation of $C^{(\nu)}_*$ is $\le L_1 + 2\varepsilon_0 < \eta < E$, and the number of infinite bars at degree $k_0$ equals $\dim_\Lambda H_{k_0}(C^{(\nu)}_*\otimes_{\Lambda_0}\Lambda) = \dim_\Lambda H_{k_0}(C^{(1)}_*\otimes_{\Lambda_0}\Lambda) = \dim_\Lambda HC_{k_0}(M)$ (by Lemma 2). Therefore,
  $$
  H_{k_0}(X_*) \cong R_E^{\oplus \dim_\Lambda HC_{k_0}(M)} \oplus (\text{torsion killed by } T^{L_1+2\varepsilon_0})
  \implies T^\eta\cdot H_{k_0}(X_*) \cong \big(\Lambda_0 / (T^{E-\eta})\big)^{\oplus \dim_\Lambda HC_{k_0}(M)}.
  $$

Since $E-\eta = \eta > 0$, tensoring the isomorphism $\big(\Lambda_0/(T^{E-\eta})\big)^{\oplus \dim_\Lambda HC_{k_0}(M)} \cong \big(\Lambda_0/(T^{E-\eta})\big)^{\oplus B_{k_0}}$ with the residue field $\mathbb{Q} = \Lambda_0 / \mathfrak{m}$ yields
$$
\dim_\Lambda HC_{k_0}(M) = B_{k_0} = \sum_{m\ge 1} \dim_\mathbb{Q} H_{k_0 - m\Delta' + n}(B;\mathbb{Q}).
$$
Since $k_0\in\mathbb{Z}$ was arbitrary and $\Lambda$ is a field,
$$
HC_k(M) \cong \bigoplus_{m\ge 1} H_{k - m\Delta' + n}(B;\Lambda) \qquad \forall k\in\mathbb{Z}.
$$
(Note: under (NF) or for an exact filling under (F), the exact symplectic form already bounds $E_{\mathrm{geom}}(u,z) \le M_0 + 1$ uniformly, so Step 2 directly provides an exact chain homotopy equivalence over $\Lambda$ without needing truncation.) $\square$

---

## 7. Independent Geometric Cross-Checks (Bases with $H_{\mathrm{odd}}(B;\mathbb{Q})\neq 0$ and $\Delta'\le n$)

To independently verify Theorem 1 across multiple geometric constructions, we check three families of positive monotone prequantizations with $H_{\mathrm{odd}}(B;\mathbb{Q})\neq 0$ and $\Delta'\le n$ by completely independent methods:

1. **Family 1 — Canonical line bundle fillings $W = D(K_B)$ ($\lambda=1$, $\Delta'=2\le n$):**
   For any smooth Fano manifold $B$ of complex dimension $n\ge 3$ with $c_1(TB)=[\omega]$, $H_1(B;\mathbb{Q})=0$, and $H_{\mathrm{odd}}(B;\mathbb{Q})\neq 0$ (e.g., the smooth quartic $3$-fold $X_4\subset\mathbb{CP}^4$ with $n=3, b_3=60$; complete intersections $X_{2,3}\subset\mathbb{CP}^5$ with $b_3=40$ and $X_{2,2,2}\subset\mathbb{CP}^6$ with $b_3=28$; the sextic $5$-fold $X_6\subset\mathbb{CP}^6$ with $n=5, b_5=13020$), the disk bundle $W=D(K_B)$ is a strong filling of $M=S(K_B)$ with $c_1(TW)=0$ and $H_1(W;\mathbb{Q})=0$. By Ritter [Rit14, Thm. 1.12 (`c_1=0 => SH=0`)], $SH^*(W;\Lambda)=0$, hence by Bourgeois–Oancea [BO17, Thm. 4.1; AM26, Case (VSH)],
   $$
   HC_k(M; W) \cong \bigoplus_{j\ge 1} H^{n-k+2j}(W;\Lambda) \cong \bigoplus_{j\ge 1} H^{n-k+2j}(B;\Lambda) \cong \bigoplus_{j\ge 1} H_{k - 2j + n}(B;\Lambda),
   $$
   matching Theorem 1 identically for all $k\in\mathbb{Z}$.

2. **Family 2 — Negative rank-$r$ vector bundle fillings $W = D(E)\to Z$ ($B=\mathbb{P}(E)$, $\lambda=r\ge 2$, $\Delta'=2r\le n$):**
   Let $Z$ be a smooth projective manifold of complex dimension $d$ with $H_1(Z;\mathbb{Q})=0$ and $H_{\mathrm{odd}}(Z;\mathbb{Q})\neq 0$, and let $E\to Z$ be a negative rank-$r$ complex vector bundle with $c_1(E)=-c_1(TZ)$ and $d\ge r+1$. Then $W=D(E)$ is a strong filling of $M=S(E)=S(\mathcal{O}_{\mathbb{P}(E)}(-1))$ with $c_1(TW)=0$ and $H_1(W;\mathbb{Q})=0$. By the Euler sequence for $B=\mathbb{P}(E)\to Z$, $c_1(TB) = \pi_Z^*(c_1(TZ)+c_1(E)) + r[\omega_B] = r[\omega_B]$, so $\lambda=r$, $n=d+r-1$, and $\Delta'=2r\le n$. Examples include $Z=X_3\subset\mathbb{CP}^4$ ($d=3, b_3=10$) with $E=\mathcal{O}(-1)^{\oplus 2}$ giving $B=X_3\times\mathbb{CP}^1$ ($n=4, \Delta'=4\le 4, N_B=2>1, b_3=b_5=10$), and $Z=X_3\subset\mathbb{CP}^6$ ($d=5, b_5=42$) with $E=\mathcal{O}(-1)^{\oplus 2}\oplus\mathcal{O}(-2)$ ($n=7, \Delta'=6\le 7$). By Ritter [Rit14, §1.9], $SH^*(D(E);\Lambda)=0$, so [BO17] gives $HC_k(M; D(E)) \cong \bigoplus_{j\ge 1} H^{n-k+2j}(Z;\Lambda)$. By Leray–Hirsch ($H_i(B)\cong\bigoplus_{a=0}^{r-1} H_{i-2a}(Z)$) and Poincaré duality on $Z$, the bijection $(m,a)\mapsto j=r(m-1)+a+1$ ($\mathbb{Z}_{\ge 1}\times\{0,\dots,r-1\}\xrightarrow{\sim}\mathbb{Z}_{\ge 1}$) identifies this identically with $\bigoplus_{m\ge 1} H_{k-2rm+n}(B;\Lambda)$.

3. **Family 3 — Smooth divisor complement $W = \mathbb{CP}^8\setminus X_3$ ($B=X_3\subset\mathbb{CP}^8$, $n=7$, $\lambda=2$, $\Delta'=4\le 7$, $N_B=6>1$, $b_7=170$):**
   Here $W=\mathbb{CP}^8\setminus\nu(X_3)$ is an exact Weinstein filling of $M=S(\mathcal{O}_{X_3}(-3))$ with $c_1(TW)=0$ ($9H|_{W}\equiv 0\pmod 3$) and $H_1(W;\mathbb{Q})=H_1(M;\mathbb{Q})=0$. Because $b_4(B)b_7(B)=170\neq 0$ and $b_7(B)b_{10}(B)=170\neq 0$, previous criteria ($H_{\mathrm{odd}}=0$, $\Delta'>n$, and $b_j b_{j+\Delta'-1}=0$) all fail. Independently, Diogo–Lisi [DL18b, Thm. 7.1 & Rem. 7.6] computes $SH^+_*(W)$ as the cone of $[\Delta]$ (which vanishes on $H_7(B)$), and substituting $HC_{4m+2}(M)=0$ into the Bourgeois–Oancea Gysin sequence forces the potential spectral sequence differentials $d^1:H_4\to H_7$ and $d^1:H_7\to H_{10}$ to have ranks $r_1=r_2=0$, independently confirming Theorem 1.

### Immediate Corollary for Multiplicity Bounds ([AM26])
By Theorem 1, the periodicity $\HC_k(M)\cong\HC_{k+\Delta'}(M)$ (for $k\ge n+\Delta'$), the mean Euler characteristic $\chi_+(M)=(-1)^n\chi(B)/\Delta'$, and the general multiplicity formula (17) of Abreu–Macarini [AM26, §5, Case (PM)] hold unconditionally for all closed positive monotone prequantization bundles under (F) or (NF), without assuming $H_{\mathrm{odd}}(B;\mathbb{Q})=0$ or $\Delta'>n$.

---

## 8. References

- **[AM26]** M. Abreu and L. Macarini, *Multiplicity of closed Reeb orbits on contact manifolds with periodic equivariant symplectic homology*, arXiv:2607.01219 (2026).
- **[BEHWZ03]** F. Bourgeois, Y. Eliashberg, H. Hofer, K. Wysocki, and E. Zehnder, *Compactness results in symplectic field theory*, Geom. Topol. 7 (2003), 799–888.
- **[Bou02]** F. Bourgeois, *A Morse–Bott approach to contact homology*, Ph.D. thesis, Stanford University (2002).
- **[BO09]** F. Bourgeois and A. Oancea, *Symplectic homology, autonomous Hamiltonians, and Morse–Bott moduli spaces*, Duke Math. J. 146 (2009), 71–174.
- **[BO10]** F. Bourgeois and A. Oancea, *Fredholm theory and transversality for the parametrized and for the $S^1$-invariant symplectic action*, J. Eur. Math. Soc. 12 (2010), 1181–1229.
- **[BO13b]** F. Bourgeois and A. Oancea, *The Gysin exact sequence for $S^1$-equivariant symplectic homology*, J. Topol. Anal. 5 (2013), 361–407 (arXiv:0909.4526).
- **[BO17]** F. Bourgeois and A. Oancea, *$S^1$-equivariant symplectic homology and linearized contact homology*, Int. Math. Res. Not. IMRN 2017, no. 13, 3849–3937 (arXiv:1212.3731).
- **[DL18a]** L. Diogo and S. T. Lisi, *Morse–Bott split symplectic homology*, arXiv:1804.08013 (2018).
- **[DL18b]** L. Diogo and S. T. Lisi, *Symplectic homology of complements of smooth divisors*, J. Topol. 12 (2019), 967–1037 (arXiv:1804.08014).
- **[GGM18]** V. L. Ginzburg, B. Z. Gürel, and L. Macarini, *Multiplicity of closed Reeb orbits on prequantization bundles*, Israel J. Math. 228 (2018), 407–453 (arXiv:1703.04054).
- **[Gutt17]** J. Gutt, *The positive equivariant symplectic homology as an invariant for some contact manifolds*, J. Symplectic Geom. 15 (2017), 1019–1069 (arXiv:1503.01443).
- **[HS95]** H. Hofer and D. Salamon, *Floer homology and Novikov rings*, in *The Floer Memorial Volume*, Progr. Math. 133, Birkhäuser (1995), 483–524.
- **[KvK16]** M. Kwon and O. van Koert, *Brieskorn manifolds in contact topology*, Bull. Lond. Math. Soc. 48 (2016), 173–241 (arXiv:1310.0343).
- **[MR23]** M. McLean and A. F. Ritter, *The McKay correspondence for isolated singularities via Floer theory*, J. Differential Geom. 124 (2023), 113–168 (arXiv:1802.01534).
- **[MS12]** D. McDuff and D. Salamon, *$J$-holomorphic Curves and Symplectic Topology*, 2nd ed., AMS Colloquium Publications 52 (2012).
- **[Rit14]** A. F. Ritter, *Floer theory for negative line bundles via Gromov–Witten invariants*, Adv. Math. 262 (2014), 1035–1106 (arXiv:1106.3975).
- **[Xie26]** D. Xie, *Linearized contact homology and closed Reeb orbits on prequantization bundles*, arXiv:2611.13119 (2026).
- **[Zhao19]** J. Zhao, *Periodic symplectic cohomologies*, J. Topol. Anal. 11 (2019), 1–50.
