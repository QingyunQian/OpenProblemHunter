# Closed-form low-dimensional thresholds and computability of optimal basis designs (partial result)

This **partial result** establishes: (1) closed-form optimum step functions $m(d,\varepsilon)$ and explicit optimal basis families in dimensions $d=2$ and $d=3$, and (2) a proof that $m(d,\varepsilon)$ is computable in principle for every dimension $d \ge 2$ via a finite quantifier-elimination (cylindrical algebraic decomposition, CAD) procedure bounded by an explicit accuracy-independent cap $B_d = 3^{d-1} d!$ ($B_2 = 3$). Because the CAD procedure over up to $3^{d-1}d!$ bases has **not** been executed for any $d \ge 4$, this work does not determine explicit closed-form values of $m(d,\varepsilon)$ or explicit optimal basis families for $d \ge 4$.

## A uniform search cap with no repeated rays

For $d\ge3$ put $B_d=3^{d-1}d!$. Let $G_d$ be the group of $d\times d$ monomial matrices $P_\pi \mathrm{diag}(\omega^{a_1},\dots,\omega^{a_d})$ ($\pi\in S_d$, $a_k\in\{0,1,2\}$, $\omega = e^{2\pi i/3}$) modulo global scalar phase, which has order $B_d$. We give a complete elementary proof that for **every** $d \ge 3$ (and in particular every $d \ge 4$) there exists a unitary $U \in U(d)$ satisfying
$$
F(U)=\sum_{i,j=1}^d |U_{ij}|^4=\frac{2d}{d+1}
$$
whose columns $u_1,\dots,u_d$ generate $d B_d$ pairwise distinct rays $\{g u_j : g\in G_d,\, 1\le j\le d\}$.

### Complete proof of existence for all $d \ge 3$

**Step 1 (An explicit nowhere-vanishing unitary $U_0 \in U(d)$ with $F(U_0) = \frac{2d}{d+1}$ and distinct row-1 moduli).**
Write $n = d - 1 \ge 2$, $\eta = e^{2\pi i/n}$, and $\alpha = \frac{\pi}{2n}$. Let $F_n \in U(n)$ be the unitary Fourier matrix $(F_n)_{a,b} = \frac{1}{\sqrt{n}}\eta^{ab}$ ($0 \le a,b \le n-1$), and put $V_0 = 1 \oplus F_n \in U(d)$. For $\theta \in \mathbb{R}$, set
$$
V(\theta) = V_0\bigl(R_2(\theta)\oplus I_{d-2}\bigr), \qquad R_2(\theta)=\begin{pmatrix}\cos\theta & -\sin\theta\\ \sin\theta & \cos\theta\end{pmatrix}.
$$
Directly evaluating the rows of $V(\theta)$: row $1$ has $(\cos\theta, -\sin\theta, 0, \dots, 0)$; rows $2,\dots,d$ have $\frac{1}{\sqrt{n}}(\sin\theta, \cos\theta, \eta^{a}, \dots, \eta^{(n-1)a})$ for $a = 0,\dots,n-1$. Hence
$$
F(V(\theta)) = \cos^4\theta + \sin^4\theta + n\cdot\frac{1}{n^2}\bigl(\sin^4\theta + \cos^4\theta + (n-1)\bigr) = \left(1+\frac{1}{n}\right)\!\left(1-\tfrac12\sin^2(2\theta)\right) + \frac{n-1}{n} = 2 - \frac{d}{2(d-1)}\sin^2(2\theta).
$$
Choose $0 < \theta_1 < \theta_2 < \frac{\pi}{4}$ such that
$$
\sin^2(2\theta_1) = \frac{2(d-1)}{d(d+1)} \in (0,1), \qquad
\sin^2(2\theta_2) = \begin{cases} 5/6 & (d=3), \\[4pt] \dfrac{6(d-1)}{d(d+1)} & (d\ge 4). \end{cases}
$$
Note that for $d \ge 4$, $\frac{6(d-1)}{d(d+1)} \le \frac{9}{10} < 1$ and $\sin^2(2\theta_2) > \sin^2(2\theta_1)$. Evaluating $F(V(\theta))$ gives
$$
F(V(\theta_1)) = \frac{2d+1}{d+1} > \frac{2d}{d+1}, \qquad
F(V(\theta_2)) = \begin{cases} 11/8 < 3/2 = \frac{2d}{d+1} & (d=3), \\[4pt] \dfrac{2d-1}{d+1} < \dfrac{2d}{d+1} & (d\ge 4). \end{cases}
$$
On the compact interval $[\theta_1, \theta_2] \subset (0, \pi/4)$, every entry of the first two columns of $V(\theta)$ is strictly nonzero, with $|V(\theta)_{1,1}| = \cos\theta \ge \cos\theta_2 > \frac{1}{\sqrt{2}} > \sin\theta_2 \ge \sin\theta = |V(\theta)_{1,2}| \ge \sin\theta_1 > 0$.

To remove the zeros in rows $1$ and columns $3,\dots,d$ while breaking ties among row-1 moduli, define for $\varepsilon \in (0, \pi/4)$ the unitary left-multiplier
$$
W(\varepsilon) = G_{1,2}(\varepsilon)\,\widetilde{G}_{1,3}(\varepsilon) \in U(d),
$$
where $G_{1,2}(\varepsilon)$ acts on $\operatorname{span}(e_1,e_2)$ as $\begin{pmatrix}\cos\varepsilon & \sin\varepsilon\\ -\sin\varepsilon & \cos\varepsilon\end{pmatrix}$ and $\widetilde{G}_{1,3}(\varepsilon)$ acts on $\operatorname{span}(e_1,e_3)$ as $\begin{pmatrix}\cos\varepsilon & e^{i\alpha}\sin\varepsilon\\ -e^{-i\alpha}\sin\varepsilon & \cos\varepsilon\end{pmatrix}$ (both acting as the identity on all other coordinates), and set $U_0(\theta, \varepsilon) := W(\varepsilon) V(\theta) \in U(d)$. Explicitly, the first three rows of $W(\varepsilon)$ are
$$
W(\varepsilon)_{1,\cdot} = (\cos^2\varepsilon,\; \sin\varepsilon,\; e^{i\alpha}\cos\varepsilon\sin\varepsilon,\; 0,\dots,0),
$$
$$
W(\varepsilon)_{2,\cdot} = (-\cos\varepsilon\sin\varepsilon,\; \cos\varepsilon,\; -e^{i\alpha}\sin^2\varepsilon,\; 0,\dots,0),
$$
$$
W(\varepsilon)_{3,\cdot} = (-e^{-i\alpha}\sin\varepsilon,\; 0,\; \cos\varepsilon,\; 0,\dots,0),
$$
and rows $k \ge 4$ satisfy $W(\varepsilon)_{k,\cdot} = e_k^*$. Let us examine columns $j = 3,\dots,d$, writing $r = j - 2 \in \{1,\dots,n-1\}$ and $\phi_r = \frac{2\pi r}{n} + \alpha = \frac{(4r+1)\pi}{2n}$ (these columns do not depend on $\theta$):
- **Row $1$:** $U_0(\theta,\varepsilon)_{1,j} = \frac{\sin\varepsilon}{\sqrt{n}}\bigl(1 + \cos\varepsilon\, e^{i\phi_r}\bigr)$. Since $0 < \cos\varepsilon < 1$, we have $|U_0(\theta,\varepsilon)_{1,j}| \ge \frac{\sin\varepsilon(1-\cos\varepsilon)}{\sqrt{n}} > 0$ and $|U_0(\theta,\varepsilon)_{1,j}| \le \frac{2\sin\varepsilon}{\sqrt{n}}$. Moreover,
  $$
  |U_0(\theta,\varepsilon)_{1,j}|^2 = \frac{\sin^2\varepsilon}{n}\bigl(1 + \cos^2\varepsilon + 2\cos\varepsilon\cos\phi_r\bigr).
  $$
  For $1 \le r < r' \le n-1$, if $\cos\phi_r = \cos\phi_{r'}$, then either $\phi_{r'} - \phi_r = \frac{2\pi(r'-r)}{n} \in 2\pi\mathbb{Z}$ (impossible since $0 < r'-r < n$) or $\phi_r + \phi_{r'} = \frac{2r+2r'+1}{n}\pi \in 2\pi\mathbb{Z}$, i.e., $2(r+r') + 1 = 2mn$ for some integer $m$ (impossible by parity, odd $\ne$ even). Thus the $n-1$ moduli $|U_0(\theta,\varepsilon)_{1,j}|$ ($3 \le j \le d$) are strictly nonzero and **pairwise distinct** for every $\varepsilon \in (0, \pi/4)$.
- **Row $2$:** $U_0(\theta,\varepsilon)_{2,j} = \frac{1}{\sqrt{n}}\bigl(\cos\varepsilon - \sin^2\varepsilon\, e^{i\phi_r}\bigr)$, which is nonzero for all $\varepsilon \in (0, \pi/4)$ since $\cos\varepsilon > \frac{1}{\sqrt{2}} > \frac{1}{2} > \sin^2\varepsilon$.
- **Row $3$:** $|U_0(\theta,\varepsilon)_{3,j}| = \frac{1}{\sqrt{n}}|\cos\varepsilon\,\eta^{2r} - e^{-i\alpha}\sin\varepsilon\cdot 0| = \frac{\cos\varepsilon}{\sqrt{n}} > 0$.
- **Rows $k \ge 4$:** $|U_0(\theta,\varepsilon)_{k,j}| = |V(\theta)_{k,j}| = \frac{1}{\sqrt{n}} > 0$.

Now consider columns $1,2$ of $U_0(\theta,\varepsilon) = W(\varepsilon)V(\theta)$ on the compact interval $[\theta_1, \theta_2]$. At $\varepsilon = 0$, every entry of columns $1,2$ is bounded away from $0$ uniformly on $[\theta_1,\theta_2]$, and $|V(\theta)_{1,1}| > \frac{1}{\sqrt{2}} > |V(\theta)_{1,2}| \ge \sin\theta_1 > 0$. Since $W(\varepsilon) \to I_d$ continuously as $\varepsilon \to 0^+$, there exists $\varepsilon_* \in (0, \pi/4)$ small enough that for all $\theta \in [\theta_1, \theta_2]$:
1. every entry in columns $1,2$ of $U_0(\theta, \varepsilon_*)$ is strictly nonzero;
2. $|U_0(\theta, \varepsilon_*)_{1,1}| > \frac{1}{\sqrt{2}} > |U_0(\theta, \varepsilon_*)_{1,2}| > \frac{2\sin\varepsilon_*}{\sqrt{n}} \ge \max_{3 \le j \le d} |U_0(\theta, \varepsilon_*)_{1,j}|$;
3. $F(U_0(\theta_2, \varepsilon_*)) < \frac{2d}{d+1} < F(U_0(\theta_1, \varepsilon_*))$.

By the Intermediate Value Theorem applied to the continuous function $\theta \mapsto F(U_0(\theta, \varepsilon_*))$ on $[\theta_1, \theta_2]$, there exists $\theta_* \in (\theta_1, \theta_2)$ such that $U_0 := U_0(\theta_*, \varepsilon_*) \in U(d)$ satisfies $F(U_0) = \frac{2d}{d+1}$, has every entry strictly nonzero ($|(U_0)_{k,j}| > 0$ for all $k,j$), and has all $d$ row-1 entry moduli $|(U_0)_{1,1}|, \dots, |(U_0)_{1,d}|$ pairwise distinct.

**Step 2 (Diagonal phase twist eliminating all $G_d$-orbit ray collisions).**
For $\varphi = (\varphi_1,\dots,\varphi_d) \in [0, 2\pi)^d$, define the unitary
$$
U(\varphi) := \mathrm{diag}\bigl(e^{i\varphi_1},\dots,e^{i\varphi_d}\bigr)\, U_0 \in U(d).
$$
Notice $F(U(\varphi)) = F(U_0) = \frac{2d}{d+1}$ identically for every $\varphi$. Suppose two rays in the $G_d$-orbit collide: $g_1 u_i(\varphi) \sim g_2 u_j(\varphi)$ for some $(g_1, i) \ne (g_2, j)$, where $u_j(\varphi)$ is the $j$-th column of $U(\varphi)$. Putting $g = g_2^{-1} g_1 \in G_d$ with representative $M = P_\pi \mathrm{diag}(\omega^{a_1},\dots,\omega^{a_d})$ ($\pi \in S_d$, $a_r \in \{0,1,2\}$), there exists a unit-modulus scalar $\lambda$ such that
$$
\omega^{a_{\pi^{-1}(k)}} e^{i\varphi_{\pi^{-1}(k)}} (U_0)_{\pi^{-1}(k), i} = \lambda\, e^{i\varphi_k} (U_0)_{k, j} \qquad (k = 1,\dots,d).
$$
We analyze two cases:
- **Case $\pi = \mathrm{id}$:** Taking moduli at $k = 1$ gives $|(U_0)_{1,i}| = |(U_0)_{1,j}|$, which forces $i = j$ because the row-1 moduli of $U_0$ are pairwise distinct. Substituting $\pi = \mathrm{id}$ and $i = j$ back gives $\omega^{a_k}(U_0)_{k,i} = \lambda(U_0)_{k,i}$ for every $k$; dividing by the nonzero entry $(U_0)_{k,i}$ yields $\omega^{a_k} = \lambda$ for all $k = 1,\dots,d$, so $M = \lambda I_d$, i.e., $g_1 = g_2$ and $i = j$, a contradiction.
- **Case $\pi \ne \mathrm{id}$:** Choose $k \in \{1,\dots,d\}$ such that $\pi^{-1}(k) \ne k$. Since $d \ge 3$, we can pick a third index $m \in \{1,\dots,d\} \setminus \{k, \pi^{-1}(k)\}$. Because every entry of $U_0$ is nonzero, we may divide the $k$-th and $m$-th equations to eliminate $\lambda$, obtaining
  $$
  \exp\!\Bigl(i\bigl(\varphi_{\pi^{-1}(k)} - \varphi_k - \varphi_{\pi^{-1}(m)} + \varphi_m\bigr)\Bigr)
  = \omega^{a_{\pi^{-1}(m)} - a_{\pi^{-1}(k)}} \frac{(U_0)_{k,j}\,(U_0)_{\pi^{-1}(m), i}}{(U_0)_{\pi^{-1}(k), i}\,(U_0)_{m, j}},
  $$
  where the right-hand side is a fixed nonzero constant $c \in \mathbb{C}$ independent of $\varphi$ (and $|c| \ne 1$ even makes the solution set empty). In the real linear form $L(\varphi) := \varphi_{\pi^{-1}(k)} - \varphi_k - \varphi_{\pi^{-1}(m)} + \varphi_m$, because $\pi^{-1}(k) \ne k$ and $m \ne k$, the coefficient of $\varphi_k$ is either $-1$ (when $\pi^{-1}(m) \ne k$) or $-2$ (when $\pi^{-1}(m) = k$), and in both cases is nonzero. Therefore, for every fixed choice of $(\varphi_r)_{r \ne k}$, at most $2$ values of $\varphi_k \in [0, 2\pi)$ satisfy the equation. By Fubini's theorem, for each fixed $(g, i, j)$ with $\pi \ne \mathrm{id}$, the bad set of $\varphi \in [0, 2\pi)^d$ has Lebesgue measure $0$. The union over all finitely many (at most $d^2 B_d$) colliding tuples $(g, i, j)$ therefore has Lebesgue measure $0 < (2\pi)^d$. Hence almost every $\varphi \in [0, 2\pi)^d$ yields a unitary $U = U(\varphi) \in U(d)$ with $F(U) = \frac{2d}{d+1}$ whose $G_d$-orbit produces $d B_d$ pairwise distinct rays.

(Remark: because $U^* U = I_d$, $F(U) = \frac{2d}{d+1}$, and $|\langle g_1 u_i, g_2 u_j\rangle|^2 < 1$ define a nonempty real semi-algebraic set over $\mathbb{Q}(\sqrt{3})$, Tarski–Seidenberg quantifier elimination also yields an algebraic representative $U$; moreover, termination of the CAD procedure below only requires the existence of $B_d$.)

Average its basis moment over the group. In the normalized symmetric tensor basis the diagonal phases erase all off-diagonal entries, since distinct unordered pairs have distinct multiplicity vectors modulo three, even after dropping the first coordinate. Permutations equalize the entries within the two types. The repeated-index values are $F/d^2$ and the mixed-index values $2(d-F)/(d^2(d-1))$. Both equal $2/[d(d+1)]$. Thus this is an exact unweighted union, providing a finite cap independent of the requested accuracy. For $d=2$ set $B_2=3$ by the Pauli bases.

## Lower search endpoint

Write $r=d(d+1)/2$. Necessarily $md\ge r$ by rank. The frame operator of the vectors $P_v-I/d$ in the real Hilbert space of traceless Hermitian matrices, averaged over the **distinct** rays, has trace $1-1/d$ and rank at most $m(d-1)$ since each basis sums to zero after centering. The exact first moment kills the cross terms. Squaring the uncentered operator and taking trace gives the same pair sum of fourth powers as $\operatorname{Tr}M_D^2$. Hence
$$
\epsilon^2\ge r\operatorname{Tr}M_D^2-1
\ge\frac{(d-1)(d+1-m)}{2dm}.
$$
The first step is the mean squared deviation of the $r$ eigenvalues of $rM_D$ from one on the symmetric subspace. This argument allows shared rays.

## Formula and construction for arbitrary dimension

Here are finite instructions using real closed field operations (for instance cylindrical algebraic decomposition, CAD). They can be run with $d$ alone, before the tolerance is specified.

1. For $m=\lceil r/d\rceil,\ldots,B_d$ enumerate restricted-growth strings of length $md$ with no repeated symbol in a block of $d$. Start with symbol 1 and allow each next value from 1 to one plus the largest seen. Discard strings with duplicate unordered blocks as redundant for a minimum.
2. For a string with $N$ symbols use $N$ complex vectors with real and imaginary coordinates as variables. Impose unit norms, orthogonality in each block and $|\langle v_i,v_j\rangle|^2<1$ for different symbols. Impose $d\sum P_i=N I$. Form $S=\sum P_i\otimes P_i$. Include all principal minors of the Hermitian matrices
$$
d(d+1)S-N(1-t)(I+\mathrm{Swap}),\qquad
N(1+t)(I+\mathrm{Swap})-d(d+1)S
$$
as nonnegative polynomials. Use $0<t<1$.
3. Use sign-invariant CAD with $t$ the base variable, eliminating coordinates in reverse order of their appearance. Mark a base cell if a lift satisfies every test. Union the marked cells for this $m$, obtaining $E_m$. Record its left endpoint $a_m$ and a bit $b_m$ for whether that endpoint is included. For the empty set use $(1,0)$. Monotonicity makes this interval description exact.
4. Let $h_m(t)={\bf1}_{t>a_m}+b_m{\bf1}_{t=a_m}$. The answer, with $L=\lceil r/d\rceil$, is
$$
m(d,\epsilon)=L+\sum_{k=L}^{B_d-1}\prod_{j=L}^k(1-h_j(\epsilon)).
$$
For the winning index take the lexicographically first working string and first satisfying CAD stack over the cell containing $\epsilon$, ordering children from bottom to top. For a section take its indicated ordered real root, for a bounded sector the midpoint, for a singly unbounded one the finite endpoint shifted by one inwards, and for the entire line zero. Read out the vectors in block order. This specifies explicit basis families by arithmetic and ordered polynomial roots over the tolerance, including at isolated point cells.

The strings encode precisely equality of rays, independent of their vector phases. The minors implement the two required Loewner bounds on the full tensor square. Every feasible collection of minimum size has a retained string and conversely. The cap ensures termination. In particular there is no unresolved feasibility oracle in the formula. Evaluating at an arbitrary real tolerance is by comparison with the algebraic endpoints, with ordinary exact algorithms for rational or algebraic input. No equality test on an arbitrary approximation-only oracle for reals is assumed.

## Small dimensions in closed form

* $d=2$. The optimum is 2 for $\epsilon\ge1/2$ and 3 otherwise. Two different bases have disjoint rays. Each doubled basis spans a plane in the three-dimensional symmetric space. Their projectors sum to an operator with eigenvalue two, giving a relative upper deviation $1/2$. The $Z,X$ bases achieve this since their entrywise squared overlap matrix has singular values 1 and 0. Add $Y$ for exactness.
* $d=3$. The optimum is 2 for $\epsilon\ge1/\sqrt3$, 3 for $1/3\le\epsilon<1/\sqrt3$, and 4 otherwise. At two bases rank forces six rays. The Gram matrix of doubled vectors has identity diagonal blocks and cross block equal to the entrywise square of a unitary. Its largest singular value for the cross block is at least $1/\sqrt3$ by the Frobenius norm. This is exactly the worst relative deviation by the block Gram spectrum. The Fourier choice against the standard basis attains it since doubling permutes frequencies. At three bases the variance bound gives $1/3$. Use the standard basis and the three chirp bases $3^{-1/2}(\omega^{a x^2+jx})_{x=0}^2$ for $a=0,1,2$, $\omega=e^{2\pi i/3}$. They are mutually unbiased by direct root summation. Their four centered frames fill orthogonal traceless planes, yielding equality zero in the variance expression for four bases. Removing any one doubled basis projector from the sum $2I_{\rm sym}$ leaves eigenvalues one and two, giving relative deviation $1/3$ after normalization.

The associated checks verify exact weights, phase sums, the variance expression, and the explicit collision-free $U(\varphi)$ construction ($d=3..6$, with full $G_d$ orbit and 2-design verification at $d=3,4$). As a **partial result**, the general-dimension construction proves computability in principle of $m(d,\varepsilon)$ for every $d$, and is not a claim that CAD over up to $3^{d-1} d!$ bases is practical or has been executed for $d \ge 4$.
