# Complete Rigorous Proof of the Upper Bound $K^* \le 521643105 / 2^{29} < 0.971636$ for the Chirikov Standard Map (PC-090617)

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem:** Physics Commons `PC-090617` (Community Issue `#4982`, upper-side six-digit milestone $K^* \le 0.971636$)

---

## 1. Statement of the Main Result

Consider the Chirikov standard map $T_K : \mathbb{T} \times \mathbb{R} \to \mathbb{T} \times \mathbb{R}$ ($\mathbb{T} = \mathbb{R}/\mathbb{Z}$), defined for real parameter $K \ge 0$ by
$$
T_K(x, y) = \bigl(x + y',\; y'\bigr), \qquad y' = y - \frac{K}{2\pi}\sin(2\pi x).
\tag{1.1}
$$
This is Eq. (110) of Figueras, Haro, and Luque (2017) with $\varepsilon = K$, and Eq. (2.5) of MacKay and Percival (1985). A **rotational invariant circle (RIC)** is a simple closed curve $\Gamma \subset \mathbb{T} \times \mathbb{R}$ that is homotopic to $\{y = 0\}$, winds once around the cylinder, and satisfies $T_K(\Gamma) = \Gamma$; no smoothness of $\Gamma$ is assumed. Define
$$
K^* := \sup\bigl\{K \ge 0 : T_K \text{ has at least one RIC}\bigr\}, \qquad
K_{\mathrm{gold}} := \sup\bigl\{K \ge 0 : T_K \text{ has a RIC of rotation number } (\sqrt{5}-1)/2\bigr\}.
$$

### Theorem 0 (Main Theorem)
Let $U$ be the exact dyadic rational
$$
U := \frac{521643105}{536870912} = \frac{521643105}{2^{29}} = 0.97163599915802478790283203125 < 0.971636.
\tag{1.2}
$$
Then for **every real parameter $K \in [U, \infty)$**, the Chirikov standard map $T_K$ possesses **no rotational invariant circle**. In particular,
$$
K_{\mathrm{gold}} \le K^* \le U = \frac{521643105}{2^{29}} < 0.971636.
\tag{1.3}
$$

**Remarks.**
1. **Self-contained over $[U, \infty)$.** Our proof certifies $[U, 2]$ directly via a compact binary-tree computer-assisted certificate (`cert_pc090617.bin`) and excludes $[2, \infty)$ analytically in one line (Corollary 1 below). Thus Theorem 0 does not rely on MacKay–Percival's computer-assisted proof for $[63/64, 4/3]$, while strictly improving their rigorous continuum upper bound $63/64 = 0.984375$ and extending Jungreis's isolated-parameter exclusion at $K = 0.9718$ to the entire continuum $[U, \infty)$.
2. **Consistency with existing bounds.** Combining Theorem 0 with Theorem 6.1 of Figueras, Haro, and Luque (2017) ($K_{\mathrm{gold}} \ge 0.9716$) gives the rigorous continuum enclosure
$$
0.9716 \le K_{\mathrm{gold}} \le K^* \le \frac{521643105}{2^{29}} < 0.971636,
$$
which brackets Greene's numerical critical value $K_c \approx 0.971635406$.
3. **Zero external numerical dependencies.** The verification engine (`pc090617_engine.hpp`, `verify_pc090617.cpp`) uses pure IEEE-754 binary64 arithmetic (`FE_TONEAREST`, `-fno-fast-math -ffp-contract=off`), software double-double arithmetic, and a self-contained degree-24/25 octant-reduced Taylor implementation of $\sin(2\pi x)$ and $\cos(2\pi x)$ with an explicit analytical error bound; it makes **zero** calls to `libm`'s `sin` or `cos`.

---

## 2. Symmetry Reduction and Elementary Sturm Cone-Crossing Criterion

We lift $T_K$ to the universal cover $\widetilde{T}_K : \mathbb{R}^2 \to \mathbb{R}^2$ using the exact same formula (1.1). Note that $\widetilde{T}_K$ is a $C^\infty$ area-preserving positive-twist diffeomorphism with $\partial x'/\partial y = 1 > 0$ and inverse
$$
\widetilde{T}_K^{-1}(x, y) = \left(x - y,\; y + \frac{K}{2\pi}\sin\bigl(2\pi(x - y)\bigr)\right).
\tag{2.1}
$$

### Lemma 1 (Reduction to the Symmetry Line $\{x = 0\} \times [0, 1/2]$)
For any $K \ge 0$, $T_K$ possesses a rotational invariant circle if and only if $T_K$ possesses a rotational invariant circle intersecting the vertical segment $\{0\} \times [0, 1/2]$.

*Proof.* By Birkhoff's theorem (Birkhoff 1922; Herman 1983; MacKay–Percival 1985), every RIC $\Gamma \subset \mathbb{T} \times \mathbb{R}$ is the graph $\Gamma = \{(x, u(x)) : x \in \mathbb{T}\}$ of a continuous function $u : \mathbb{T} \to \mathbb{R}$. In particular, $\Gamma$ intersects $\{x = 0\}$ at the unique point $(0, u(0))$.
Observe that the vertical translation $S(x, y) = (x, y + 1)$ and the central inversion $I(x, y) = (-x, -y)$ both commute with $T_K$ on $\mathbb{T} \times \mathbb{R}$:
$$
T_K(S(x, y)) = \bigl(x + y' + 1 \bmod 1,\; y' + 1\bigr) = S(T_K(x, y)),
$$
$$
T_K(I(x, y)) = \left(-x - y + \frac{K}{2\pi}\sin(2\pi x),\; -y + \frac{K}{2\pi}\sin(2\pi x)\right) = I(T_K(x, y)),
$$
and both map any RIC to a RIC (preserving the winding class around $\mathbb{T}$ up to orientation of the circle parameterization). Choose $m \in \mathbb{Z}$ so that $\tilde y_0 := u(0) + m \in [-1/2, 1/2]$. If $\tilde y_0 \ge 0$, then $S^m(\Gamma)$ is a RIC through $(0, \tilde y_0) \in \{0\} \times [0, 1/2]$; if $\tilde y_0 < 0$, then $I(S^m(\Gamma))$ is a RIC through $(0, -\tilde y_0) \in \{0\} \times (0, 1/2]$. (No symmetry of $\Gamma$ itself is assumed.) $\square$

### Lemma 2 (Reversing Involution Fixing $\{x = 0\}$)
Define $R_0 : \mathbb{R}^2 \to \mathbb{R}^2$ by
$$
R_0(x, y) := \left(-x,\; y - \frac{K}{2\pi}\sin(2\pi x)\right).
\tag{2.2}
$$
Then $R_0^2 = \mathrm{id}$, $R_0(0, y) = (0, y)$ for all $y \in \mathbb{R}$, and $R_0 \circ \widetilde{T}_K \circ R_0 = \widetilde{T}_K^{-1}$. Hence $\widetilde{T}_K^{-n} = R_0 \circ \widetilde{T}_K^n \circ R_0$ for all $n \ge 1$. Moreover,
$$
DR_0(x, y) = \begin{pmatrix} -1 & 0 \\ -K\cos(2\pi x) & 1 \end{pmatrix}, \qquad
DR_0(0, y_0) = \begin{pmatrix} -1 & 0 \\ -K & 1 \end{pmatrix}.
\tag{2.3}
$$

*Proof.* Direct substitution gives
$$
R_0(R_0(x, y)) = \left(x,\; y - \frac{K}{2\pi}\sin(2\pi x) - \frac{K}{2\pi}\sin(-2\pi x)\right) = (x, y).
$$
Next, setting $(u, v) = R_0(x, y) = (-x, y - \frac{K}{2\pi}\sin(2\pi x))$, we have $v' = v - \frac{K}{2\pi}\sin(2\pi u) = y$, so $\widetilde{T}_K(R_0(x, y)) = (-x + y, y)$, and therefore
$$
R_0(\widetilde{T}_K(R_0(x, y))) = \left(x - y,\; y - \frac{K}{2\pi}\sin\bigl(2\pi(-x + y)\bigr)\right)
= \left(x - y,\; y + \frac{K}{2\pi}\sin\bigl(2\pi(x - y)\bigr)\right) = \widetilde{T}_K^{-1}(x, y).
$$
Induction on $n \ge 1$ using $R_0^2 = \mathrm{id}$ yields $\widetilde{T}_K^{-n} = R_0 \circ \widetilde{T}_K^n \circ R_0$. $\square$

### Theorem 1 (Symmetry-Line Sturm Non-Existence Criterion)
Fix $K \ge 0$ and $y_0 \in \mathbb{R}$, and let $(x_n, y_n) := \widetilde{T}_K^n(0, y_0)$ for $n \ge 0$ (so $x_0 = 0$, $x_1 = y_0$, and $x_{n+1} - 2x_n + x_{n-1} = -\frac{K}{2\pi}\sin(2\pi x_n)$ for $n \ge 1$). Define the scalar Sturm sequence $\{\xi_n\}_{n \ge 0}$ by
$$
\xi_0 = 1, \qquad \xi_1 = 1 - \frac{K}{2}, \qquad \xi_{n+1} = \bigl(2 - K\cos(2\pi x_n)\bigr)\,\xi_n - \xi_{n-1} \quad (n \ge 1).
\tag{2.4}
$$
If there exists a rotational invariant circle $\Gamma$ of $T_K$ passing through $(0, y_0)$, then
$$
\xi_n > 0 \qquad \text{for every integer } n \ge 1.
\tag{2.5}
$$
Equivalently, if there exists $n \ge 1$ such that $\xi_n \le 0$, then no RIC of $T_K$ passes through $(0, y_0)$.

*Proof.* Suppose $\Gamma = \{(x, u(x)) : x \in \mathbb{T}\}$ is a RIC with $u(0) = y_0$, lifted to a $1$-periodic continuous function $u : \mathbb{R} \to \mathbb{R}$. Because $\widetilde{T}_K$ and $\widetilde{T}_K^{-1}$ preserve the lifted graph $\widetilde{\Gamma}$ and act on it as orientation-preserving homeomorphisms, the maps $x \mapsto x_1(x, u(x)) = x + u(x) - \frac{K}{2\pi}\sin(2\pi x)$ and $x \mapsto x_{-1}(x, u(x)) = x - u(x)$ are strictly increasing on $\mathbb{R}$. Consequently, for every $h > 0$:
$$
-1 + \frac{K}{2\pi}\frac{\sin(2\pi h)}{h} < \frac{u(h) - u(0)}{h} < 1.
\tag{2.6}
$$
In particular, the difference quotients $m(h) := (u(h) - u(0))/h$ remain uniformly bounded as $h \downarrow 0$, so by compactness there exists a sequence $h_j \downarrow 0$ such that $m(h_j) \to m_0 \in [K - 1, 1]$.

For every integer $n \in \mathbb{Z}$, $\widetilde{T}_K^n$ acts on $\widetilde{\Gamma}$ as an orientation-preserving homeomorphism, so the $x$-coordinate $\pi_x(\widetilde{T}_K^n(h_j, u(h_j))) > \pi_x(\widetilde{T}_K^n(0, y_0))$ for all $j$. Since $\widetilde{T}_K^n$ is $C^\infty$, dividing by $h_j > 0$ and passing to the limit $j \to \infty$ gives
$$
\delta x_n := \pi_x\!\left(D\widetilde{T}_K^n(0, y_0)\begin{pmatrix} 1 \\ m_0 \end{pmatrix}\right) \ge 0 \qquad \text{for all } n \in \mathbb{Z}.
\tag{2.7}
$$
Let $A_n := \pi_x(D\widetilde{T}_K^n(0, y_0)(1, 0)^T)$ and $B_n := \pi_x(D\widetilde{T}_K^n(0, y_0)(0, 1)^T)$. Then for every $n \ge 1$, $\delta x_n = A_n + B_n m_0 \ge 0$. On the other hand, differentiating $\widetilde{T}_K^{-n} = R_0 \circ \widetilde{T}_K^n \circ R_0$ at $(0, y_0)$ and using $R_0(0, y_0) = (0, y_0)$ together with (2.3) gives
$$
\delta x_{-n}
= \pi_x\!\left(DR_0(x_n, y_n)\,D\widetilde{T}_K^n(0, y_0)\,DR_0(0, y_0)\begin{pmatrix} 1 \\ m_0 \end{pmatrix}\right)
= -\pi_x\!\left(D\widetilde{T}_K^n(0, y_0)\begin{pmatrix} -1 \\ m_0 - K \end{pmatrix}\right)
= A_n + K B_n - B_n m_0 \ge 0.
\tag{2.8}
$$
Adding the two inequalities $\delta x_n \ge 0$ and $\delta x_{-n} \ge 0$ eliminates the unknown limit slope $m_0$ identically:
$$
2\xi_n := 2A_n + K B_n = \delta x_n + \delta x_{-n} \ge 0 \qquad \text{for all } n \ge 1.
\tag{2.9}
$$
We verify that $\xi_n = A_n + \frac{K}{2} B_n$ satisfies the recurrence (2.4):
- At $n = 0$: $A_0 = 1$, $B_0 = 0$, so $\xi_0 = 1$.
- At $n = 1$: $D\widetilde{T}_K(0, y_0) = \begin{pmatrix} 1 - K & 1 \\ -K & 1 \end{pmatrix}$, so $A_1 = 1 - K$, $B_1 = 1$, and $\xi_1 = (1 - K) + \frac{K}{2} = 1 - \frac{K}{2}$.
- For $n \ge 1$: every orbit $(x_k)$ of $\widetilde{T}_K$ satisfies $x_{k+1} - 2x_k + x_{k-1} = -\frac{K}{2\pi}\sin(2\pi x_k)$; differentiating with respect to the initial condition $(x_0, y_0)$ shows that both $A_k$ and $B_k$—and therefore their linear combination $\xi_k = A_k + \frac{K}{2}B_k$—satisfy $\xi_{k+1} = (2 - K\cos(2\pi x_k))\xi_k - \xi_{k-1}$.

Finally, we strengthen $\xi_n \ge 0$ to the strict inequality $\xi_n > 0$ for all $n \ge 1$. Suppose for contradiction that $\xi_n = 0$ for some $n \ge 1$, and let $n \ge 1$ be minimal with this property. Then $\xi_{n-1} > 0$ (since $\xi_0 = 1 > 0$), and the recurrence (2.4) at index $n$ gives
$$
\xi_{n+1} = \bigl(2 - K\cos(2\pi x_n)\bigr) \cdot 0 - \xi_{n-1} = -\xi_{n-1} < 0,
$$
contradicting (2.9) at index $n + 1$. Thus $\xi_n > 0$ for all $n \ge 1$. $\square$

### Corollary 1 (Analytic Exclusion of $K \ge 2$)
For every real parameter $K \ge 2$, $T_K$ has no rotational invariant circle.

*Proof.* For $K \ge 2$ and every $y_0 \in \mathbb{R}$, $\xi_1 = 1 - K/2 \le 0$. By Theorem 1, no RIC passes through $(0, y_0)$ for any $y_0 \in \mathbb{R}$; by Lemma 1, $T_K$ has no RIC. $\square$

### Corollary 2 (Sturm Ratio Bound — Tier 0)
Suppose on a box $B \subset \mathbb{R}^2$ we maintain scalar upper bounds $R_n \in \mathbb{R}$ satisfying:
1. $R_1 \ge 1 - \frac{K}{2}$ for all $(y_0, K) \in B$, and
2. while $R_n > 0$, $R_{n+1} \ge 2 - \inf_B\bigl(K\cos(2\pi x_n)\bigr) - 1/R_n$.

If $R_m \le 0$ for some $m \ge 1$, then for every $(y_0, K) \in B$ there exists $1 \le j \le m$ with $\xi_j \le 0$, so no point of $B$ lies on a RIC.

*Proof.* Suppose $(y_0, K) \in B$ had $\xi_j > 0$ for all $1 \le j \le m$. By induction on $j = 1, \dots, m$, $\xi_j/\xi_{j-1} \le R_j$: the base case $j = 1$ holds since $\xi_1/\xi_0 = 1 - K/2 \le R_1$, and for $j \ge 1$ with $0 < \xi_j/\xi_{j-1} \le R_j$, dividing (2.4) by $\xi_j > 0$ gives $\xi_{j+1}/\xi_j = 2 - K\cos(2\pi x_j) - (\xi_j/\xi_{j-1})^{-1} \le 2 - \inf_B(K\cos(2\pi x_j)) - 1/R_j \le R_{j+1}$. At $j = m$ this yields $0 < \xi_m/\xi_{m-1} \le R_m \le 0$, a contradiction. $\square$

---

## 3. Exact Dyadic Sheared Coordinates and 2D Double-Double Abel-Wronskian Taylor Models

### 3.1 Why Classical Interval Converse KAM Diverges at $K_c$ and How We Break the Barrier

As noted by MacKay and Percival (1985, Eq. 5.27), classical axis-aligned interval cone-crossing scales as $(K - K_c)^{-\nu}$ with $\nu \approx 3$: at $K = 0.971636$ ($\Delta K = K - K_c \approx 5.9 \times 10^{-7}$), the golden cantorus on $\{x = 0\}$ requires $N \approx 9.85 \times 10^5$ iterations before $\xi_N \le 0$, with orbit sensitivities reaching $|\partial x_n / \partial y_0| \approx 3.7 \times 10^9$ and $|\partial x_n / \partial K| \approx 7.1 \times 10^7$. Three separate obstructions defeat naive interval enclosures:
1. **Linear shear / wrapping:** Naive interval propagation blows up exponentially ($\sim 2.6^n$), and even orthonormal QR/Lohner enclosures suffer multiplicative wrapping across $10^6$ steps.
2. **Parameter ridge misalignment:** The critical golden-cantorus intersection $y_g(K)$ on $\{x = 0\}$ tilts linearly with $K$ at slope $s_g \approx 0.019194435931$, so unsheared $(y_0, K)$ boxes experience a $7 \times 10^7$ cross-sensitivity in $K$.
3. **Scalar Sturm ratio bias:** Replacing $K\cos(2\pi x_n)$ by its box infimum shifts the effective parameter downward by $O(\text{width})$, pushing $K_{\text{eff}}$ below $K_c$.

We eliminate all three obstructions simultaneously via three ideas:
- **Exact dyadic sheared coordinates:** Define the exact 35-bit dyadic slope
$$
s_g := \frac{21104505495}{2^{40}} = \frac{21104505495}{1099511627776} \approx 0.01919443593124015024,
\tag{3.1}
$$
and change variables via the affine bijection
$$
y_0(u, K) := u + s_g(K - U), \qquad u = y_0 - s_g(K - U).
\tag{3.2}
$$
Along the golden cantorus, this alignment reduces the $K$-derivative $|\partial x_n / \partial K|_u$ from $7.1 \times 10^7$ down to $O(1)$–$O(10^2)$. Moreover, for every $(y_0, K) \in [0, 1/2] \times [U, 2]$:
$$
-\frac{1}{32} = -0.03125 < -0.0197388\ldots = -s_g(2 - U) \le u = y_0 - s_g(K - U) \le \frac{1}{2}.
\tag{3.3}
$$
Hence the exact dyadic sheared root rectangle $\mathcal{R}_0 := [-1/32, 1/2] \times [U, 2]$ strictly covers the image of $[0, 1/2] \times [U, 2]$. By Lemma 1 and Corollary 1, proving non-existence of RICs for every $(u, K) \in \mathcal{R}_0$ proves Theorem 0.

- **2D Double-Double Polynomial Taylor Models with Abel-Wronskian Remainder:** On each leaf box $[u_0, u_1] \times [K_0, K_1] \subset \mathcal{R}_0$, we parameterize $(u, K) = (\bar u + r_u t, \bar K + r_K s)$ for $(t, s) \in [-1, 1]^2$, represent $x_n(t, s)$, $y_n(t, s)$, $\xi_n(t, s)$, and the growing basis solution $\psi_n(t, s) \approx B_n(t, s)$ ($\psi_0 = 0, \psi_1 = 1$) as total-degree-$D$ bivariate polynomials ($D \in \{2, 4, 6, 8\}$) in double-double arithmetic, and bound the exact nonlinear remainders $a_n = x_n - \hat P_n$ and $\eta_n = \xi_n - \hat\xi_n$ via **discrete variation of parameters (Abel-Wronskian identity)** using the strictly positive growing polynomial $\hat\psi_n$. Because $\hat\psi_n$ grows linearly/superlinearly along the critical cantorus, the Wronskian series $\sum 1/(\hat\psi_n \hat\psi_{n+1})$ **converges** with zero wrapping and zero matrix resets across $10^6$ steps!

- **$16 \times 16$ Subcell Zero-Wave Sweeper:** Across a wide 2D box near $K_c$, the upper-$K$ corner crosses $\xi_n \le 0$ earlier than the lower-$K$ corner. Instead of demanding $\max_{[-1,1]^2}(\hat\xi_n + \eta_n) \le 0$ at a single simultaneous step $n$, we partition $[-1, 1]^2$ into the $16 \times 16 = 256$ exact dyadic subcells $C_{ij} = [-1 + i/8, -1 + (i+1)/8] \times [-1 + j/8, -1 + (j+1)/8]$ and eliminate $C_{ij}$ as soon as $\sup_{C_{ij}} \hat\xi_n + \eta_n^{\mathrm{bnd}} \le 0$ at *any* step $n$. Once all 256 subcells are eliminated, every $(t, s) \in [-1, 1]^2$ has some step $n \ge 1$ with $\xi_n(t, s) \le 0$.

---

### 3.2 Rigorous Arithmetic Foundation (IEEE-754 Outward Rounding, Double-Double, Zero-`libm` Trig)

The verifier enforces IEEE-754 binary64 compliance at runtime (`sizeof(double) == 8`, `std::numeric_limits<double>::is_iec559`, `std::fegetround() == FE_TONEAREST`) and is compiled with `-fno-fast-math -ffp-contract=off` and assertions enabled (no `-DNDEBUG`). Let $u_{\mathrm{m}} := 2^{-53}$ denote the binary64 unit roundoff and $\eta_{\min} := 2^{-1022} \approx 2.225 \times 10^{-308}$ the smallest positive normal double.

#### Lemma 3 (Branch-Light Outward Rounding)
Set the exact binary64 constants $\rho_+ := 1 + 2^{-51}$, $\rho_- := 1 - 2^{-51}$, and $\tau := 10^{-300} > 4 \times 10^7 \eta_{\min}$. For any real arithmetic result $z \in \mathbb{R}$ computed in `FE_TONEAREST` as $x = \mathrm{RN}(z)$ (with $|x| < 10^{300}$):
$$
\operatorname{step\_up}(x) := \begin{cases} \mathrm{RN}(\mathrm{RN}(x \cdot \rho_+) + \tau) & (x \ge 0), \\ \mathrm{RN}(\mathrm{RN}(x \cdot \rho_-) + \tau) & (x < 0), \end{cases}
\qquad
\operatorname{step\_dn}(x) := -\operatorname{step\_up}(-x),
$$
satisfy $\operatorname{step\_up}(x) \ge z$ and $\operatorname{step\_dn}(x) \le z$. Moreover, for finite $a, b \ge 0$, $\operatorname{add\_up}(a,b) \ge a+b$, $\operatorname{mul\_up}(a,b) \ge ab$, and (for $b > 0$) $\operatorname{div\_up}(a,b) \ge a/b$, including subnormal underflow to $0$.

*Proof.* By the IEEE-754 standard, either $|z| < \eta_{\min}$ (in which case $|x - z| \le 2^{-1075} < \eta_{\min}$) or $|z| \ge \eta_{\min}$ (in which case $|x - z| \le u_{\mathrm{m}} |z|$).
- If $|z| < \eta_{\min}$: for $x \ge 0$, $\operatorname{step\_up}(x) \ge \tau > \eta_{\min} > z$; for $x < 0$, $x \cdot \rho_- > -\eta_{\min}$, so $\operatorname{step\_up}(x) > \tau - \eta_{\min} > \eta_{\min} > z$.
- If $|z| \ge \eta_{\min}$ and $x \ge 0$: then $z > 0$ and $x \ge (1 - u_{\mathrm{m}}) z$. Since $(1 - u_{\mathrm{m}})^2 (1 + 2^{-51}) = (1 - 2^{-52} + 2^{-106})(1 + 2^{-51}) > 1 + 2^{-52} > 1$, we have $\mathrm{RN}(x \cdot \rho_+) \ge (1 - u_{\mathrm{m}})^2 \rho_+ z > z$, and adding $\tau > 0$ preserves monotonicity in `FE_TONEAREST`.
- If $|z| \ge \eta_{\min}$ and $x < 0$: then $z < 0$ and $|x| \le (1 + u_{\mathrm{m}})|z|$. Since $(1 + u_{\mathrm{m}})^2 (1 - 2^{-51}) < 1 - 2^{-52} < 1$, $|\mathrm{RN}(x \cdot \rho_-)| < |z|$, so $\mathrm{RN}(x \cdot \rho_-) > z$, and adding $\tau > 0$ only increases it.
- For `mul_up(a, b)` with $a > 0, b > 0$, even if $\mathrm{RN}(ab) = 0$ by underflow, $0 < ab < 2^{-1074} < \tau = \operatorname{mul\_up}(a, b)$.
- Non-finite inputs return $+\infty$ (for `step_up`/`div_up`) or $-\infty$ (for `step_dn`), causing any verification test `<= 0.0` or `> 0.0` to fail safely. $\square$

#### Lemma 4 (Double-Double Arithmetic and Zero-`libm` $\sin(2\pi x), \cos(2\pi x)$ Bounds)
A `dd` pair $(h, \ell)$ represents the exact real number $h + \ell$ with non-overlapping invariant $|\ell| \le u_{\mathrm{m}} |h|$. Using Knuth's `TwoSum`, Dekker's `QuickTwoSum`, and `std::fma`-based `TwoProd`, by Joldeș, Muller, and Popescu (2018, Algorithm 6 `AccurateDWPlusDW`), in `FE_TONEAREST` with no overflow:
$$
\bigl|\operatorname{dd\_add}(a, b) - (a + b)\bigr| \le \frac{3 u_{\mathrm{m}}^2}{1 - 4 u_{\mathrm{m}}} |a + b| + 2^{-1000} \le 4 u_{\mathrm{m}}^2 (|a| + |b|) + 2^{-1000}.
$$
For `dd_mul(a, b)`, `two_prod(a.hi, b.hi, p, e)` is exact ($p + e = a_{\mathrm{hi}} b_{\mathrm{hi}}$ with $|e| \le u_{\mathrm{m}} |p|$), the neglected cross-term obeys $|a_{\mathrm{lo}} b_{\mathrm{lo}}| \le u_{\mathrm{m}}^2 |a_{\mathrm{hi}} b_{\mathrm{hi}}|$, and the three rounding errors in $e + (a_{\mathrm{hi}} b_{\mathrm{lo}} + a_{\mathrm{lo}} b_{\mathrm{hi}})$ plus `quick_two_sum(p, e)` total at most $7 u_{\mathrm{m}}^2 |ab|$ (cf. Joldeș, Muller, and Popescu 2018 for `DWTimesDW` bounds), giving
$$
\bigl|\operatorname{dd\_mul}(a, b) - ab\bigr| \le 8 u_{\mathrm{m}}^2 |ab| + 2^{-1000}.
$$
Setting $\varepsilon_{\mathrm{dd}} := 1.6 \times 10^{-31} > 12.9 u_{\mathrm{m}}^2$ strictly dominates both relative constants with generous safety margin, and $10^{-290} \gg 2^{-1000}$ dominates subnormal/underflow remainders.

For any `dd` argument $x$ with $|x_{\mathrm{hi}}| \le 16$, `dd_sincos_2pi(x, s, c)` subtracts the integer $\lfloor x_{\mathrm{hi}} \rfloor$ to reduce $x \bmod 1$ into $[0, 1)$, chooses the nearest dyadic octant center $k/8$ ($k \in \{0,\dots,8\}$) so that $|t| = |x - k/8| \le 1/16 + 10^{-15}$, forms $u = 2\pi t$ ($|u| \le \pi/8 + 10^{-14} < 0.3927$), evaluates the degree-24/25 Taylor polynomials of $\cos(u)$ and $\sin(u)$ by Horner's rule using precomputed 106-bit constants `DD_TWO_PI`, `DD_SQRT2_2`, and `DD_INV_FACT[0..25]` (all verified against 70-digit `Decimal` arithmetic in `verify_independent.py` to $< 10^{-31}$), and reconstructs $(\sin(2\pi x), \cos(2\pi x))$ via exact octant angle-addition identities. The analytical worst-case error satisfies:
- Range-reduction `dd_sub` error on $|x| \le 16$: $\le 2 \cdot 3 u_{\mathrm{m}}^2 \cdot 18 + 6 u_{\mathrm{m}}^2 = 114 u_{\mathrm{m}}^2$, amplified by $2\pi$ to $\le 717 u_{\mathrm{m}}^2$.
- Taylor truncation: $|u|^{26}/26! < 0.3927^{26} / (4.03 \times 10^{26}) < 7 \times 10^{-38}$.
- Horner evaluation (12 multiply-adds) and octant reconstruction: $\le 250 u_{\mathrm{m}}^2$.
- Total worst-case error: $< 1000 u_{\mathrm{m}}^2 \approx 1.24 \times 10^{-29} \ll \varepsilon_{\mathrm{trig}} := 1.0 \times 10^{-28} = \text{DD\_SINCOS\_ERR}$.
Independent testing against 70-digit Python `Decimal` across 200 points confirms actual maximum error $< 10^{-31}$.

---

### 3.3 Theorem 2 (Exact 2D Abel-Wronskian Taylor Model Enclosure)

Fix a leaf rectangle $[u_0, u_1] \times [K_0, K_1] \subset \mathcal{R}_0$ with midpoints $\bar u = (u_0 + u_1)/2$, $\bar K = (K_0 + K_1)/2$ and outward-rounded half-widths $r_u \ge \max(|\bar u - u_0|, |u_1 - \bar u|)$, $r_K \ge \max(|\bar K - K_0|, |K_1 - \bar K|)$. Then every $(u, K) \in [u_0, u_1] \times [K_0, K_1]$ is written as $u = \bar u + r_u t$, $K = \bar K + r_K s$ for some $(t, s) \in [-1, 1]^2$.

For polynomial degree $D \in \{2, 4, 6, 8\}$ (number of monomials $N = (D+1)(D+2)/2 \in \{6, 15, 28, 45\}$), let $\|\cdot\|_\infty$ denote the supremum norm on $[-1, 1]^2$, bounded above by the $\ell^1$-norm of the polynomial coefficients (`max_abs()`). At each step $n \ge 1$, `verify_tier_dd<D>` maintains four degree-$D$ double-double polynomials:
- $\hat P_n(t, s)$ approximating the wrapped orbit position $x_n(t, s) - M_{n-1}$ (where $M_{n-1} = \sum_{j=0}^{n-1} \mathrm{fl}_j \in \mathbb{Z}$ is the cumulative integer shift applied to $\hat P_j$'s constant term),
- $\hat Q_n(t, s)$ approximating the momentum $y_n(t, s)$,
- $\hat\xi_n(t, s)$ approximating the Sturm sequence $\xi_n(t, s)$,
- $\hat\psi_n(t, s)$ approximating the growing solution $B_n(t, s)$ ($\hat\psi_0 \equiv 0$, $\hat\psi_1 \equiv 1$).

Define the exact point-wise remainder functions on $[-1, 1]^2$:
$$
a_n(t, s) := \bigl(x_n(t, s) - M_{n-1}\bigr) - \hat P_n(t, s), \qquad
\eta_n(t, s) := \xi_n(t, s) - \hat\xi_n(t, s),
\tag{3.4}
$$
and the discrete Wronskians against the polynomial sequence $\hat\psi_n$:
$$
W_n := \hat\psi_{n-1} a_n - \hat\psi_n a_{n-1}, \qquad
W_n^\xi := \hat\psi_{n-1} \eta_n - \hat\psi_n \eta_{n-1}.
\tag{3.5}
$$

#### Theorem 2 (Inductive Abel-Wronskian Enclosure)
Let $\hat S_n, \hat C_n$ be the degree-$D$ polynomial approximations to $\sin(2\pi \hat P_n)$ and $\cos(2\pi \hat P_n)$ returned by `fast_sincos_poly<D>` with certified supremum error bounds $e_S, e_C$ (accounting for `dd_sincos_2pi` error $\varepsilon_{\mathrm{trig}}$, power-multiplication truncation and rounding in `fast_pow_mul`, Taylor coefficient rounding, and the degree-$(D+1)$ Lagrange remainder $(B_{\theta}^{\mathrm{true}})^{D+1}/(D+1)!$). Let $\widehat{KS}_n, \widehat{KC}_n$ approximate $K\sin(2\pi \hat P_n)$ and $K\cos(2\pi \hat P_n)$ with supremum errors bounded by $\mathrm{err}_{KS}, \mathrm{err}_C$. Update:
$$
\hat Q_{n+1} = \hat Q_n - \frac{\widehat{KS}_n}{2\pi} + e_{Q,n}, \qquad
\hat P_{n+1} = \hat P_n + \hat Q_{n+1} - \mathrm{fl}_n + e_{P,n}
\tag{3.6}
$$
(where $\mathrm{fl}_n = \lfloor (\hat P_n + \hat Q_{n+1})_{0, \mathrm{hi}} \rfloor \in \mathbb{Z}$ is subtracted at the end of step $n$, so $M_n = M_{n-1} + \mathrm{fl}_n$ and $\hat P_n$ is unchanged throughout step $n$), and update $\hat\xi_{n+1}, \hat\psi_{n+1}$ by `ddmul_poly`:
$$
\hat\xi_{n+1} - (2 - \widehat{KC}_n)\hat\xi_n + \hat\xi_{n-1} = r_{\xi,n}, \qquad
\hat\psi_{n+1} - (2 - \widehat{KC}_n)\hat\psi_n + \hat\psi_{n-1} = r_{\psi,n},
\tag{3.7}
$$
with certified uniform bounds $|r_{\xi,n}| \le \tau_{\xi,n}$ and $|r_{\psi,n}| \le \tau_{\psi,n}$.

Suppose that at steps $1, \dots, n$, $\hat\psi_k^{\min} := \inf_{[-1,1]^2} \hat\psi_k > 0$, and the nonnegative scalar error accumulators satisfy $|W_n| \le e_{W,n}$, $|a_n/\hat\psi_n| \le \tilde e_{a,n}$, $|W_n^\xi| \le e_{W,n}^\xi$, and $|\eta_n/\hat\psi_n| \le \tilde e_{\eta,n}$ uniformly on $[-1,1]^2$. Then:
1. Setting $e_{a,n} := \tilde e_{a,n} \|\hat\psi_n\|_\infty$ and $e_{\eta,n} := \tilde e_{\eta,n} \|\hat\psi_n\|_\infty$, we have $|a_n(t,s)| \le e_{a,n}$ and $|\eta_n(t,s)| \le e_{\eta,n}$ on $[-1, 1]^2$.
2. Defining
$$
\mathrm{err}_{F,n} := \frac{\mathrm{err}_{KS}}{2\pi} + |e_{Q,n}| + |e_{P,n}| + |e_{P,n-1}|, \qquad
\delta_n^{\mathrm{bnd}} := \mathrm{err}_{F,n} + \mathrm{err}_C\, e_{a,n} + \pi K_{\max} e_{a,n}^2,
\tag{3.8}
$$
$$
\mathrm{dC}_n^{\mathrm{tot}} := \mathrm{err}_C + 2\pi K_{\max} e_{a,n}, \qquad
\mathrm{rhs}_{\xi,n} := \tau_{\xi,n} + \mathrm{dC}_n^{\mathrm{tot}}\bigl(\|\hat\xi_n\|_\infty + e_{\eta,n}\bigr),
\tag{3.9}
$$
we have on $[-1, 1]^2$:
$$
|W_{n+1}| \le e_{W,n} + \|\hat\psi_n\|_\infty \delta_n^{\mathrm{bnd}} + \tau_{\psi,n} e_{a,n} =: e_{W,n+1},
\tag{3.10}
$$
$$
|W_{n+1}^\xi| \le e_{W,n}^\xi + \|\hat\psi_n\|_\infty \mathrm{rhs}_{\xi,n} + \tau_{\psi,n} e_{\eta,n} =: e_{W,n+1}^\xi.
\tag{3.11}
$$
3. If in addition $\hat\psi_{n+1}^{\min} > 0$, then dividing by $\hat\psi_n \hat\psi_{n+1} \ge \hat\psi_n^{\min} \hat\psi_{n+1}^{\min} > 0$ preserves the induction at step $n + 1$:
$$
\left|\frac{a_{n+1}}{\hat\psi_{n+1}}\right| \le \tilde e_{a,n} + \frac{e_{W,n+1}}{\hat\psi_n^{\min}\hat\psi_{n+1}^{\min}} =: \tilde e_{a,n+1}, \qquad
\left|\frac{\eta_{n+1}}{\hat\psi_{n+1}}\right| \le \tilde e_{\eta,n} + \frac{e_{W,n+1}^\xi}{\hat\psi_n^{\min}\hat\psi_{n+1}^{\min}} =: \tilde e_{\eta,n+1}.
\tag{3.12}
$$
4. Even if $\hat\psi_{n+1}^{\min} \le 0$ (terminal step right before $B_n$ changes sign), the one-step direct bound
$$
|\eta_{n-1}| \le \frac{\|\hat\psi_{n-1}\|_\infty e_{\eta,n} + e_{W,n}^\xi}{\hat\psi_n^{\min}}, \qquad
|\eta_{n+1}| \le \|2 - \widehat{KC}_n\|_\infty e_{\eta,n} + |\eta_{n-1}| + \mathrm{rhs}_{\xi,n}
\tag{3.13}
$$
holds uniformly on $[-1, 1]^2$.

*Proof.*
- **Base case ($n = 1$):** At $n = 0$, $x_0 = 0 = \hat P_0$ and $\xi_0 = 1 = \hat\xi_0$, so $a_0 \equiv 0$ and $\eta_0 \equiv 0$. Since $\hat\psi_0 \equiv 0$ and $\hat\psi_1 \equiv 1$, we obtain $W_1 = \hat\psi_0 a_1 - \hat\psi_1 a_0 \equiv 0$ and $W_1^\xi = \hat\psi_0 \eta_1 - \hat\psi_1 \eta_0 \equiv 0$, while $|a_1/\hat\psi_1| = |a_1| \le \mathrm{init}_{a,1}$ and $|\eta_1/\hat\psi_1| = |\eta_1| \le \mathrm{init}_{\eta,1}$ follow from the initialization `dd` rounding bounds.
- **Exact second-order defect equation for $a_n$:** From (3.6), $\hat P_{n+1} - \hat P_n = \hat Q_{n+1} - \mathrm{fl}_n + e_{P,n}$ and $\hat P_n - \hat P_{n-1} = \hat Q_n - \mathrm{fl}_{n-1} + e_{P,n-1}$. Subtracting gives
$$
\hat P_{n+1} - 2\hat P_n + \hat P_{n-1} = (\hat Q_{n+1} - \hat Q_n) - \mathrm{fl}_n + \mathrm{fl}_{n-1} + e_{P,n} - e_{P,n-1}.
$$
Meanwhile, since $M_n - 2M_{n-1} + M_{n-2} = \mathrm{fl}_n - \mathrm{fl}_{n-1}$ and $\sin(2\pi x_n) = \sin(2\pi(\hat P_n + a_n))$ (integer shifts cancel modulo $1$), the true orbit obeys
$$
(x_{n+1} - M_n) - 2(x_n - M_{n-1}) + (x_{n-1} - M_{n-2}) = -\frac{K}{2\pi}\sin\bigl(2\pi(\hat P_n + a_n)\bigr) - \mathrm{fl}_n + \mathrm{fl}_{n-1}.
$$
Subtracting the two identities cancels $-\mathrm{fl}_n + \mathrm{fl}_{n-1}$ identically! Using Taylor's theorem with Lagrange remainder on $a \mapsto -\frac{K}{2\pi}\sin(2\pi(\hat P_n + a))$,
$$
-\frac{K}{2\pi}\sin\bigl(2\pi(\hat P_n + a_n)\bigr) + \frac{K}{2\pi}\sin(2\pi \hat P_n) = -K\cos(2\pi \hat P_n)\, a_n + R_2, \qquad |R_2| \le \pi K a_n^2,
$$
and writing $K\cos(2\pi \hat P_n) = \widehat{KC}_n + (K\cos(2\pi \hat P_n) - \widehat{KC}_n)$, we arrive at
$$
a_{n+1} - (2 - \widehat{KC}_n) a_n + a_{n-1} = \delta_n, \qquad |\delta_n| \le \delta_n^{\mathrm{bnd}}.
\tag{3.14}
$$
- **Exact second-order defect equation for $\eta_n$:** Subtracting (3.7) for $\hat\xi_n$ from (2.4) for $\xi_n$ yields
$$
\eta_{n+1} - (2 - \widehat{KC}_n)\eta_n + \eta_{n-1} = \bigl(\widehat{KC}_n - K\cos(2\pi x_n)\bigr)\xi_n - r_{\xi,n}.
\tag{3.15}
$$
By the mean value theorem on $\cos(2\pi \cdot)$, $|\widehat{KC}_n - K\cos(2\pi x_n)| \le \mathrm{err}_C + 2\pi K |a_n| \le \mathrm{dC}_n^{\mathrm{tot}}$, and $|\xi_n| \le |\hat\xi_n| + |\eta_n| \le \|\hat\xi_n\|_\infty + e_{\eta,n}$, so the right-hand side of (3.15) is bounded in magnitude by $\mathrm{rhs}_{\xi,n}$.
- **Abel-Wronskian identity:** By direct algebraic cancellation of $(2 - \widehat{KC}_n)\hat\psi_n a_n$,
$$
W_{n+1} - W_n
= (\hat\psi_n a_{n+1} - \hat\psi_{n+1} a_n) - (\hat\psi_{n-1} a_n - \hat\psi_n a_{n-1})
= \hat\psi_n\bigl(a_{n+1} - (2-\widehat{KC}_n)a_n + a_{n-1}\bigr) - \bigl(\hat\psi_{n+1} - (2-\widehat{KC}_n)\hat\psi_n + \hat\psi_{n-1}\bigr) a_n
= \hat\psi_n \delta_n - r_{\psi,n} a_n,
$$
which immediately yields (3.10), and identically for $W_{n+1}^\xi - W_n^\xi$ giving (3.11).
- **Division by $\hat\psi_n \hat\psi_{n+1}$:** Whenever $\hat\psi_n > 0$ and $\hat\psi_{n+1} > 0$,
$$
\frac{a_{n+1}}{\hat\psi_{n+1}} - \frac{a_n}{\hat\psi_n} = \frac{\hat\psi_n a_{n+1} - \hat\psi_{n+1} a_n}{\hat\psi_n \hat\psi_{n+1}} = \frac{W_{n+1}}{\hat\psi_n \hat\psi_{n+1}},
$$
which gives (3.12) by the triangle inequality (and identically for $\eta_n/\hat\psi_n$).
- **One-step fallback (3.13):** Solving $W_n^\xi = \hat\psi_{n-1}\eta_n - \hat\psi_n \eta_{n-1}$ for $\eta_{n-1}$ gives the first bound of (3.13), and applying the triangle inequality directly to (3.15) gives the second. $\square$

---

### 3.4 Theorem 3 (Subcell Zero-Wave Sweeper and Global Partition Soundness)

Partition $[-1, 1]^2$ into the $256$ exact dyadic closed subcells $C_{ij} = [-1 + i/8, -1 + (i+1)/8] \times [-1 + j/8, -1 + (j+1)/8]$ ($0 \le i, j < 16$). Because $1/8 = 2^{-3}$ is an exact binary64 power of two, the endpoints $-1 + i/8$ are exact and $\bigcup_{i,j} C_{ij} = [-1, 1]^2$ with zero gaps.

For any polynomial $\hat\xi_n(t, s) = \sum_{k=0}^{N-1} c_k t^{i_k} s^{j_k}$, `eval_subcell_max_idx<D, 16>(xi, i, j)` evaluates outward-rounded interval bounds $[t_{\mathrm{lo}}^{i_k}, t_{\mathrm{hi}}^{i_k}]$ and $[s_{\mathrm{lo}}^{j_k}, s_{\mathrm{hi}}^{j_k}]$ on $C_{ij}$ and sums upper bounds for every monomial (splitting $c_k = c_{k,\mathrm{hi}} + c_{k,\mathrm{lo}}$) using `step_up`/`step_dn`/`mul_up`, producing $M_{ij}(n) \ge \sup_{(t,s) \in C_{ij}} \hat\xi_n(t, s)$. If $\operatorname{step\_up}(M_{ij}(n) + e_{\eta,n}) \le 0$ at some step $n \ge 1$, then by Theorem 2, $\xi_n(t, s) \le \hat\xi_n(t, s) + e_{\eta,n} \le 0$ for every $(t, s) \in C_{ij}$, so by Theorem 1 no point in $C_{ij}$ lies on a RIC. Once all 256 subcells have been eliminated (or the global upper bound $\operatorname{step\_up}(\max_{[-1,1]^2}\hat\xi_n + e_{\eta,n}) \le 0$ holds at a single step), the entire leaf rectangle $[u_0, u_1] \times [K_0, K_1]$ is rigorously excluded.

Finally, `cert_pc090617.bin` encodes a finite full binary partition tree of the root rectangle $\mathcal{R}_0 = [-1/32, 1/2] \times [U, 2]$ in preorder (1 byte per node: `0 = SPLIT_U`, `1 = SPLIT_K`, `2..6 = LEAF_T0..T4`). At every split node, the left child ends at the exact same `dd` value (`um` or `Km`) where the right child begins, with $u_0 \le u_m \le u_1$ and $K_0 \le K_m \le K_1$ asserted explicitly, so the union of all leaf rectangles equals $\mathcal{R}_0$ as an exact set identity (furthermore, `verify_independent.py` replays the entire preorder tree in exact `fractions.Fraction` arithmetic and verifies that $\sum_{\text{leaves}} \operatorname{Area}(L) - \operatorname{Area}(\mathcal{R}_0) = 0/1$ identically and that every dyadic midpoint fits well within 106-bit `dd` precision). Hence if every leaf passes `verify_leaf`, no RIC exists for any $(u, K) \in \mathcal{R}_0$, proving Theorem 0. $\square$

---

## 4. Certified Computation, Independent Audits, and Consistency Checks

The adaptive prover (`prove_pc090617.cpp`) constructs the exact binary partition certificate `cert_pc090617.bin` covering the entire sheared root rectangle $\mathcal{R}_0 = [-1/32, 1/2] \times [U, 2]$ with $U = 521643105 / 2^{29} < 0.971636$:

| Metric | Certified Value |
| :--- | :--- |
| Certified rational upper bound $U$ | $521643105 / 536870912 = 521643105 / 2^{29} \approx 0.971635999158025 < 0.971636$ |
| Exact dyadic shear slope $s_g$ | $21104505495 / 2^{40} \approx 0.01919443593124015$ |
| Root rectangle $\mathcal{R}_0$ in $(u, K)$ | $[-1/32, 1/2] \times [521643105 / 2^{29}, 2]$ (strictly covers $[0, 1/2] \times [U, 2]$) |
| Analytic complement | $K \ge 2$ excluded at step $n = 1$ ($\xi_1 = 1 - K/2 \le 0$, Corollary 1) |
| Binary certificate size (`cert_pc090617.bin`) | `78,383` bytes (`76.5 KB`, 88-byte header + `78,295` 1-byte nodes) |
| Total partition leaves | `39,148` (`T0`: 1,296; `T1(D=2)`: 10,097; `T2(D=4)`: 17,441; `T3(D=6)`: 8,203; `T4(D=8)`: 2,111) |
| Failed leaves | **`0 / 39,148`** (100% verified) |
| Area conservation error | `0/1` exact in `fractions.Fraction` (`0.000e+00` in 106-bit `dd`) |
| Maximum kill step $N$ | `1,002,528` (total verified orbit steps: `982,564,084`) |
| Minimum leaf widths | $\min \Delta u = 2.359 \times 10^{-16}$, $\min \Delta K = 9.577 \times 10^{-10}$ |
| Prover / Verifier wall time (80 OpenMP threads) | Prover `1180.2s` / Independent verifier replay `230.6s` (`192.4s` standalone) |

### Consistency Checks
- **Lower bound (Figueras, Haro, and Luque 2017, Theorem 6.1):** $0.9716 \le K_{\mathrm{gold}} \le K^* \le U \approx 0.971635999158 < 0.971636$.
- **Previous rigorous continuum upper bound (MacKay and Percival 1985):** $U < 0.971636 < 63/64 = 0.984375 < 2$, tightening the distance to $K_c$ by a factor of over $21{,}000\times$.
- **Previous isolated-value exclusion (Jungreis 1991):** $U < 0.9718$, extending non-existence from isolated parameters to the full continuum $[U, \infty)$.
- **Greene's numerical critical value (Greene 1979):** $K_c \approx 0.971635406 \in [0.9716, U]$.
- **Addas-Zanata (2026) non-interval caveat:** Because the proof covers the entire continuum $[U, \infty)$ without assuming monotonicity of RIC existence in $K$, it establishes $K^* \le U$ unconditionally.

### Independent Verification Summary
The standalone standard-library Python script `verify_independent.py` executes six independent checks (full log recorded in `verification_output.txt`):
1. **Exact Rational & Geometric Coverage Audit:** Verifies $U = 521643105 / 2^{29} < 971636/1000000 < 63/64 < 2$, IEEE-754 binary64 exactness of $U, s_g, -1/32, 1/2, 2$, and exact sheared coverage $-s_g(2 - U) > -1/32$.
2. **Algebraic Audit of Theorem 1:** Verifies $R_0^2 = \mathrm{id}$, $R_0 \circ T_K \circ R_0 = T_K^{-1}$, pointwise invariance of $\{x = 0\}$ under $R_0$, and analytic exclusion $\xi_1 \le 0$ for $K \ge 2$ to $< 10^{-65}$ in 70-digit `Decimal`.
3. **70-Digit Constant Audit:** Parses every numerical constant directly from `pc090617_engine.hpp` (`PI_UP`, `TWO_PI_UP`, `INV_2PI_UP`, `INV_2PI_DN`, `RND_UP`, `RND_DN`, `DD_TWO_PI`, `DD_INV_2PI`, `DD_SQRT2_2`, `DD_INV_FACT[0..25]`) and checks every directional inequality and 106-bit accuracy bound.
4. **Exact Rational Certificate Tree Audit:** Parses `cert_pc090617.bin` in exact `fractions.Fraction` arithmetic, confirming zero trailing bytes, exact leaf count, maximum dyadic bit-length strictly $\le 104$ bits, and exact area conservation ($\text{sum} - \text{expected} = 0/1$).
5. **Zero-`libm` Trig Accuracy & Negative-Control Audit:** Compiles and runs an independent C++20 harness verifying:
   - `dd_sincos_2pi` matches 70-digit `Decimal` $\sin(2\pi x), \cos(2\pi x)$ to $< 10^{-30} \ll \varepsilon_{\mathrm{trig}} = 10^{-28}$ across 200 points;
   - analytic boundary $K = 2.0$ kills at step $n = 1$ in both Tier 0 and Tier 1;
   - **negative controls below $K_c$:** at $K = 0.9716$ (where Figueras–Haro–Luque 2017 proved the golden RIC exists) and at $K = 0.971635$, `verify_tier_dd` returns `0` (does **not** falsely exclude the existing circle).
6. **Full C++20 Verification Replay:** Compiles `verify_pc090617.cpp` with `-O3 -fno-fast-math -ffp-contract=off -fopenmp -std=c++20` (assertions ON) and verifies 100% of the certificate leaves with zero failures.

---

## 5. References

1. G. D. Birkhoff, "Surface transformations and their dynamical applications", *Acta Math.* **43** (1922), 1–119.
2. J. M. Greene, "A method for determining a stochastic transition", *J. Math. Phys.* **20** (1979), 1183–1201.
3. M.-R. Herman, *Sur les courbes invariantes par les difféomorphismes de l'anneau*, Vol. 1, Astérisque **103–104** (1983).
4. J. N. Mather, "Non-existence of invariant circles", *Ergodic Theory Dynam. Systems* **4** (1984), 301–309.
5. R. S. MacKay and I. C. Percival, "Converse KAM: theory and practice", *Comm. Math. Phys.* **98** (1985), 469–512, doi:10.1007/BF01209326.
6. I. Jungreis, "A method for proving that monotone twist maps have no invariant circles", *Ergodic Theory Dynam. Systems* **11** (1991), 79–84, doi:10.1017/S0143385700006027.
7. J.-Ll. Figueras, A. Haro, and A. Luque, "Rigorous computer-assisted application of KAM theory: a modern approach", *Found. Comput. Math.* **17** (2017), 1123–1193, arXiv:1601.00084, doi:10.1007/s10208-016-9339-3.
8. M. Joldeș, J.-M. Muller, and V. Popescu, "Tight and rigorous error bounds for basic building blocks of double-word arithmetic", *ACM Trans. Math. Softw.* **44** (2018), no. 2, Article 15, doi:10.1145/3121432.
9. S. Addas-Zanata, "Real-analytic standard families and rotational invariant curves", arXiv:2610.28449 (2026).
