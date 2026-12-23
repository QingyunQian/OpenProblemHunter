# Optimal Non-Clifford Gate Count for Information-Theoretically Secure Unitary Designs (PC-009809)

## 1. Main Result and Answer

**Answer.** **Yes.** For any fixed error $`\varepsilon \in (0, 1/8)`$ and all $n$ sufficiently large compared with $k$, the least worst-case number $`T^*(k, \varepsilon)`$ of single-qubit non-Clifford gates per draw needed to realize an $`\varepsilon`$-approximate **quantum-secure** (unconditionally adaptively $`k`$-query secure) unitary $`k`$-design on $n$ qubits, uniformly in $n$, scales **linearly in $k$ up to a single logarithmic factor**:

$$
T^*(k, \varepsilon) = \begin{cases} 0 & \text{if } k \in \{1, 2, 3\}, \\[4pt] \Omega(k) \;\text{ and }\; O\!\bigl(k \log k + \log k \log(1/\varepsilon)\bigr) & \text{if } k \ge 4. \end{cases}
$$

In particular, for fixed $`\varepsilon \in (0, 1/8)`$ and $k \ge 4$,

$$
\left\lceil \frac{k - 10}{12} \right\rceil \;\le\; T^*(k, \varepsilon) \;\le\; O(k \log k)
$$

uniformly for all $`n \ge m(k, \varepsilon) = O(k + \log(1/\varepsilon))`$, with **zero ancilla qubits** and **no computational assumptions**, using only $`n`$-qubit Clifford gates and single-qubit $T$ and $T^\dagger$ gates.

This resolves the quadratic gap left open by Bittel and Leone (Phys. Rev. Lett., DOI `10.1103/9hcw-7fl6`, arXiv:2510.08129), who established the $`\Omega(k)`$ lower bound and an $`\tilde{O}(k^2 \log \varepsilon^{-1})`$ unconditional upper bound, achieving $`\tilde{O}(k)`$ only against computationally bounded $`\operatorname{poly}(n)`$-time adversaries under sub-exponential Learning With Errors (LWE) for $`k = \omega(\log n)`$.

---

## 2. Formal Setup and Security Definition

Let $`\mathcal{H}_n = (\mathbb{C}^2)^{\otimes n}`$ have dimension $d = 2^n$, let $`\mathcal{C}_n \subset \mathrm{U}(2^n)`$ be the $`n`$-qubit Clifford group (the normalizer of the $`n`$-qubit Pauli group $`\mathbb{P}_n`$), and let $`\mathrm{Haar}(n)`$ denote the normalized Haar measure on $`\mathrm{U}(2^n)`$.

Following Definition 1 of Bittel–Leone (`arXiv:2510.08129`), an ensemble $\mathcal{E}$ of $`n`$-qubit unitaries is an **$`\varepsilon`$-approximate quantum-secure unitary $`k`$-design** if for every auxiliary workspace dimension $2^{n'}$ and every sequence of $k$ arbitrary unitaries $`\boldsymbol{V} = (V_1, \dots, V_k)`$ on $n + n'$ qubits, setting

$$
|\Psi_U(\boldsymbol{V})\rangle := (U \otimes I_{n'}) V_k (U \otimes I_{n'}) V_{k-1} \cdots (U \otimes I_{n'}) V_1 |0^{n+n'}\rangle, \qquad \Psi_U(\boldsymbol{V}) := |\Psi_U(\boldsymbol{V})\rangle\langle\Psi_U(\boldsymbol{V})|,
$$

we have

$$
\sup_{n'} \max_{\boldsymbol{V}} \left\| \mathbb{E}_{U \sim \mathcal{E}}\!\left[\Psi_U(\boldsymbol{V})\right] - \mathbb{E}_{U \sim \mathrm{Haar}(n)}\!\left[\Psi_U(\boldsymbol{V})\right] \right\|_1 \;\le\; \varepsilon.
$$

(By Stinespring dilation, arbitrary interleaved quantum channels and intermediate measurements with classical adaptive control are subsumed by interleaving unitaries $\boldsymbol{V}$ on an enlarged workspace.)

For $k \in \{1, 2, 3\}$, $`\mathcal{C}_n`$ is an exact unitary $`3`$-design, so $`T^*(k, \varepsilon) = 0`$. Throughout the remainder of this proof we assume $k \ge 4$ and $`\varepsilon \in (0, 1/8)`$ (the upper bound holds for all $`\varepsilon \in (0, 1)`$).

---

## 3. Architectural Overview of the $`O(k \log k)`$-Gate Construction

Our construction combines two ingredients:

1. **Gap-free Clifford Dilution (Section 4).** We sandwich a seed ensemble $`U_m`$ supported on $`m = 6s = O(k + \log(1/\varepsilon))`$ qubits between two independent uniform $`n`$-qubit Cliffords:

   ```math
   \mathcal{E} = \bigl\{ C_1 (U_m \otimes I_{n-m}) C_2 : C_1, C_2 \sim \mathrm{Unif}(\mathcal{C}_n), \ U_m \sim \mathcal{D}_m \bigr\}.
   ```

   In Section 4 we give a completely self-contained, gap-free proof of Bittel–Leone's Clifford dilution theorem (repairing the small-$`t`$ index range and $x=0$ constant term in the Vandermonde interpolation of `arXiv:2510.08129` via a shifted Vandermonde lemma on $`t \in \{j_0+1, \dots, j_0+2k+1\}`$ with $`j_0 = \lceil 2\log_2 k \rceil + 2`$). Provided $`m \ge 2k + j_0 + 2 + \lceil \log_2(352 / (\varepsilon/2)) \rceil`$ and $n \ge m$, replacing $`U_m`$ by $`\mathrm{Haar}(m)`$ yields trace-norm distance $\le \varepsilon/2$ from $`\mathrm{Haar}(n)`$. By a direct hybrid argument absorbing $`C_1, C_2`$ into $\boldsymbol{V}$, it suffices to construct a seed ensemble $`\mathcal{D}_m`$ on $m = 6s$ qubits that is an $`(\varepsilon/2)`$-approximate quantum-secure unitary $`k`$-design using only $`O(k \log k + \log k \log(1/\varepsilon))`$ single-qubit non-Clifford gates and zero ancillas.

2. **Linear-Independent Phase-Shattered Seed Ensemble on $m = 6s$ Qubits (Sections 5–7).** Standard universal-gate designs on $`m = \Theta(k)`$ qubits use $`\tilde{\Theta}(mk) = \tilde{\Theta}(k^2)`$ gates because each two-qubit gate carries only $`O(\log m)`$ bits of architectural entropy. By contrast, when Clifford gates (in particular, all invertible $`\mathbb{F}_2`$-linear CNOT networks and quadratic diagonal $CZ+Z$ phases) are free, a single parallel layer $\mathcal{T}$ of $`s = \Theta(k)`$ disjoint Toffoli gates interleaved with free $`\mathbb{F}_2`$-linear maps carries $`\Theta(k^2)`$ bits of random linear mixing per layer.

   We partition the $m = 6s$ seed qubits into two $`3s`$-qubit halves $L$ and $R$, and define the seed unitary:

   ```math
   U_m := A_{\mathrm{out}} \cdot F_{\mathrm{magic}} \cdot P_1 \cdot C_0,
   ```

   where:
   - $`C_0 \sim \mathrm{Unif}(\mathcal{C}_m)`$ is a uniform $`m`$-qubit Clifford ($`0`$ non-Clifford gates), mapping any input into distinct $`k`$-tuples up to error $k^2/2^m$;
   - $`P_1`$ is a classical reversible permutation on $m = 6s$ qubits built from an initial linear mixing $`A_{\mathrm{init}} \sim \mathrm{GL}_{6s}(\mathbb{F}_2)`$ followed by $`R_A = \lceil \log_2(k - 1) \rceil`$ rounds of random affine maps in $`\mathrm{AGL}_{3s}(\mathbb{F}_2)`$ alternating with a layer $`\mathcal{T}_L`$ of $s$ disjoint Toffoli gates on $L$ ($`R_A s = O(k \log k)`$ Toffoli gates). In **Lemma A (Section 5)** we prove that $`P_1`$ maps *every* distinct $`k`$-tuple into the subspace $`\mathcal{G}_L`$ of $`k`$-tuples whose $`L`$-halves are **linearly independent** over $`\mathbb{F}_2`$, with probability $`\ge 1 - \eta_{P_1}`$;
   - $`F_{\mathrm{magic}} := D_0 \prod_{\ell=1}^{L_{\mathrm{mag}}} (\widetilde{M}_\ell^\dagger \mathcal{T}_R^\dagger D_\ell \mathcal{T}_R \widetilde{M}_\ell)`$ is an **exact diagonal** binary phase operator on $m = 6s$ qubits, where $`D_0, D_1, \dots, D_{L_{\mathrm{mag}}}`$ are independent uniform quadratic diagonal Clifford phases ($`CZ + Z`$, $0$ non-Clifford gates), $`\widetilde{M}_\ell |y_L, y_R\rangle = |y_L, y_R \oplus M_\ell y_L\rangle`$ with $`M_\ell \sim \mathrm{Unif}(\mathbb{F}_2^{3s \times 3s})`$ (pure CNOTs, $0$ non-Clifford gates), and $`\mathcal{T}_R`$ is a layer of $s$ disjoint Toffoli gates on $R$ ($`2 L_{\mathrm{mag}} s = O(k \log k)`$ Toffoli gates for $`L_{\mathrm{mag}} = O(\log k)`$). On $`\mathcal{G}_L`$, averaging over $`D_0`$ restricts off-diagonal pairs $`(\tilde{X}, X)`$ to the affine orthogonal group $\tilde{X} = X O^T$ ($`O \in \mathrm{O}_k^{\mathrm{aff}}(\mathbb{F}_2)`$), and each layer $\ell$ imposes the Hadamard-homomorphism test $`O(u_{\ell,a} \odot v_{\ell,a}) = (O u_{\ell,a}) \odot (O v_{\ell,a})`$ on $s$ *exact* i.i.d. uniform pairs $`(u_{\ell,a}, v_{\ell,a}) \in \mathbb{F}_2^k \times \mathbb{F}_2^k`$. In **Lemma B (Section 6)** we prove by a row-splitting Shannon-entropy and double-counting argument that the sum of survival probabilities over all non-permutation $`O \in \mathrm{O}_k^{\mathrm{aff}}(\mathbb{F}_2) \setminus S_k`$ is $`\le \eta_F`$ once $`L_{\mathrm{mag}} s = O(k \log k + \log(1/\eta_F))`$;
   - $`A_{\mathrm{out}}(y_L, y_R) := (A_L y_L, \, y_R \oplus M_{\mathrm{out}} y_L)`$ with $`A_L \sim \mathrm{Unif}(\mathrm{GL}_{3s}(\mathbb{F}_2))`$ and $`M_{\mathrm{out}} \sim \mathrm{Unif}(\mathbb{F}_2^{3s \times 3s})`$ (pure CNOTs, $0$ non-Clifford gates) commutes *exactly* with the projector $`\Pi_L`$ onto $`\mathcal{G}_L`$, commutes with right action of $`O \in \mathrm{O}_k^{\mathrm{aff}}(\mathbb{F}_2)`$, and maps any $`X \in \mathcal{G}_L`$ *exactly uniformly* over $`\mathcal{G}_L`$.

   In **Section 7**, plugging $`U_m`$ into the post-selected parallel representation of adaptive $`k`$-query experiments (`arXiv:2507.06216`, Section 6) with the projector $`\Pi_L`$ yields adaptive trace-norm distance $\le \varepsilon/2$ from $`\mathrm{Haar}(m)`$ with $`R_A s + 2 L_{\mathrm{mag}} s = O(k \log k + \log k \log(1/\varepsilon))`$ Toffoli gates (each compiled with $7$ single-qubit $T/T^\dagger$ gates and $0$ ancillas).

---

## 4. Gap-Free Clifford Dilution Theorem

Let $`\mathcal{E}_t^{\mathrm{Haar}} := \{C_1 (H_t \otimes I_{n-t}) C_2 : C_1, C_2 \sim \mathrm{Unif}(\mathcal{C}_n), \ H_t \sim \mathrm{Haar}(t)\}`$ for $1 \le t \le n$.

### Lemma 4.1 (Relative-Error Approximate Haar Twirl)
Let $D = 2^t$ and $k \ge 1$ satisfy $D \ge 4 k^2$. Define the $`k`$-fold Haar twirl $`\Phi_{\mathrm{Haar}(t)}^{(k)}(A) := \mathbb{E}_{H \sim \mathrm{Haar}(t)}[H^{\otimes k} A H^{\dagger \otimes k}]`$ and the approximate twirl $`\Phi_{a, t}(A) := D^{-k} \sum_{\pi \in S_k} T_\pi \operatorname{Tr}(T_\pi^\dagger A)`$, where $`T_\pi`$ permutes the $k$ tensor factors of $`(\mathbb{C}^D)^{\otimes k}`$. Then $`\Phi_{a, t}`$ is completely positive and, in the completely positive (Loewner on Choi matrices) order,

$$
\left(1 - \frac{k^2}{D}\right) \Phi_{a, t} \;\preceq\; \Phi_{\mathrm{Haar}(t)}^{(k)} \;\preceq\; \left(1 + \frac{k^2}{D}\right) \Phi_{a, t}.
$$

*Proof.* Let $`|T_\pi\rangle\!\rangle := (T_\pi \otimes I) \sum_{j=1}^{D^k} |j\rangle|j\rangle`$ be the Choi vector of $`T_\pi`$. The Choi matrix of $`\Phi_{a, t}`$ is $`J(\Phi_{a, t}) = D^{-k} \sum_{\pi \in S_k} |T_\pi\rangle\!\rangle\langle\!\langle T_\pi| \succeq 0`$, so $`\Phi_{a, t}`$ is completely positive. Since $`D \ge 4 k^2 > k`$, the operators $`\{T_\pi\}_{\pi \in S_k}`$ are linearly independent with normalized Gram matrix $`G_{\pi, \sigma} := D^{-k} \operatorname{Tr}(T_\pi^\dagger T_\sigma) = D^{c(\pi^{-1}\sigma) - k}`$, where $`c(\tau)`$ is the number of cycles of $\tau$. Writing $V$ for the matrix with columns $`D^{-k/2} |T_\pi\rangle\!\rangle`$, we have $`J(\Phi_{a, t}) = V V^\dagger`$ and $`J(\Phi_{\mathrm{Haar}(t)}^{(k)}) = V G^{-1} V^\dagger`$. Hence $`(1 - \delta) J(\Phi_{a, t}) \preceq J(\Phi_{\mathrm{Haar}(t)}^{(k)}) \preceq (1 + \delta) J(\Phi_{a, t})`$ holds whenever all eigenvalues of $G^{-1}$ lie in $`[1 - \delta, 1 + \delta]`$.

Since $G$ is a convolution operator on $`\mathbb{C}[S_k]`$ generated by the Jucys–Murphy elements, by Schur–Weyl duality $G$ acts on each irreducible Specht module $\lambda \vdash k$ as the scalar

$$
c_\lambda = \prod_{(i, j) \in \lambda} \left(1 + \frac{j - i}{D}\right),
$$

where $`(i, j)`$ ranges over the boxes of the Young diagram $\lambda$ (with $`1`$-based row $i$ and column $`j`$). Since $`\sum_{(i, j) \in \lambda} |j - i| \le \binom{k}{2} < k^2 / 2`$ and $`x := k^2 / (2D) \le 1/8`$, we obtain

$$
1 - x \;\le\; \prod_{(i, j) \in \lambda} \left(1 - \frac{|j - i|}{D}\right) \;\le\; c_\lambda \;\le\; \exp(x),
$$

and therefore, for $x \le 1/8$,

$$
1 - \frac{k^2}{D} \;<\; e^{-x} \;\le\; \frac{1}{c_\lambda} \;\le\; \frac{1}{1 - x} \;\le\; 1 + 2x = 1 + \frac{k^2}{D}. \qquad \square
$$

### Lemma 4.2 (Shifted Vandermonde Coefficient Bound)
Let $`D_{\mathrm{deg}} \ge 1`$, $`j_0 \ge 0`$, and $`C > 0`$. Suppose $`f(t) = \sum_{x=0}^{D_{\mathrm{deg}}} c_x 2^{-x t}`$ satisfies $`|f(t)| \le C`$ for every integer $`t \in \{j_0 + 1, j_0 + 2, \dots, j_0 + D_{\mathrm{deg}} + 1\}`$. Then for every $`x \in \{1, \dots, D_{\mathrm{deg}}\}`$,

$$
|c_x| \;\le\; 58 \, C \cdot 2^{\, x (D_{\mathrm{deg}} + j_0 + 1) - \frac{x(x+1)}{2}} \;\le\; 29 \, C \cdot 2^{\, x (D_{\mathrm{deg}} + j_0 + 1)}.
$$

*Proof.* Set $`z_x := 2^{-x}`$ for $`x = 0, 1, \dots, D_{\mathrm{deg}}`$ and $`b_x := c_x 2^{-(j_0 + 1) x}`$. For $`r := t - j_0 \in \{1, \dots, D_{\mathrm{deg}} + 1\}`$, we have $`f(j_0 + r) = \sum_{x=0}^{D_{\mathrm{deg}}} b_x z_x^{r-1}`$. Thus $b = M^{-1} g$, where $`M_{r, x} = z_x^{r-1}`$ is a $`(D_{\mathrm{deg}}+1)\times(D_{\mathrm{deg}}+1)`$ Vandermonde matrix and $`\|g\|_\infty \le C`$. The $`x`$-th row of $M^{-1}$ consists of the coefficients of the Lagrange polynomial

$$
P_x(z) = \prod_{\substack{0 \le y \le D_{\mathrm{deg}} \\ y \ne x}} \frac{z - z_y}{z_x - z_y}.
$$

Because every $`z_y > 0`$, the coefficients of $`\prod_{y \ne x} (z - z_y)`$ alternate in sign, so the $`\ell_1`$-norm of the $`x`$-th row of $M^{-1}$ equals $`|P_x(-1)|`$:

$$
\sum_{r=1}^{D_{\mathrm{deg}}+1} \bigl|(M^{-1})_{x, r}\bigr| = \frac{\prod_{y \ne x} (1 + 2^{-y})}{\prod_{y \ne x} |2^{-x} - 2^{-y}|}.
$$

For every $x \ge 1$, the numerator is bounded by

$$
\prod_{\substack{0 \le y \le D_{\mathrm{deg}} \\ y \ne x}} (1 + 2^{-y}) \;\le\; (1 + 1) \prod_{y=1}^{\infty} (1 + 2^{-y}) < 2 \times 2.3843 < 4.77.
$$

The denominator factors as

$$
\prod_{y=0}^{x-1} 2^{-y}\bigl(1 - 2^{-(x-y)}\bigr) \prod_{y=x+1}^{D_{\mathrm{deg}}} 2^{-x}\bigl(1 - 2^{-(y-x)}\bigr) = 2^{-\frac{x(x-1)}{2} - x(D_{\mathrm{deg}} - x)} \prod_{a=1}^{x}(1 - 2^{-a}) \prod_{a=1}^{D_{\mathrm{deg}} - x}(1 - 2^{-a}),
$$

which is at least $`2^{-x D_{\mathrm{deg}} + \frac{x(x+1)}{2}} \left(\prod_{a=1}^\infty (1 - 2^{-a})\right)^2`$. Using $`\prod_{a=1}^\infty (1 - 2^{-a}) > 0.2887`$, we have $`4.77 / 0.2887^2 < 57.3 < 58`$. Hence $`|b_x| \le 58 C \cdot 2^{x D_{\mathrm{deg}} - x(x+1)/2}`$, and multiplying by $`2^{(j_0+1)x}`$ gives the stated bound; since $`x(x+1)/2 \ge 1`$ for $x \ge 1$, $`58 \cdot 2^{-x(x+1)/2} \le 29`$. $\square$

### Theorem 4.3 (Gap-Free Clifford Dilution Theorem; refining Theorem 1 of `arXiv:2510.08129`)
Let $k \ge 1$, $`\varepsilon_{\mathrm{dil}} \in (0, 1)`$, and set $`j_0 := \lceil 2 \log_2 k \rceil + 2`$. Suppose

$$
m \;\ge\; 2k + j_0 + 2 + \left\lceil \log_2\!\left(\frac{352}{\varepsilon_{\mathrm{dil}}}\right) \right\rceil \qquad \text{and} \qquad n \ge m.
$$

Then $`\mathcal{E}_m^{\mathrm{Haar}}`$ is an $`\varepsilon_{\mathrm{dil}}`$-approximate quantum-secure unitary $`k`$-design on $n$ qubits.

*Proof.* Fix any adaptive $`k`$-query tester $\boldsymbol{V}$ on $n + n'$ qubits and any POVM element $`0 \preceq O \preceq I_{n+n'}`$. Using the post-selected parallel representation of `arXiv:2510.08129` (Lemma 8), for any $1 \le t \le n$,

$$
\mathbb{E}_{U \sim \mathcal{E}_t^{\mathrm{Haar}}}\!\left[\operatorname{Tr}\bigl(O \Psi_U(\boldsymbol{V})\bigr)\right] = \operatorname{Tr}\!\Bigl((O \otimes \tilde{\Psi}_{\mathrm{Bell}}) \cdot \bigl(\mathrm{Id} \otimes (\Phi_{\mathcal{C}_n}^{(k)} \circ (\Phi_{\mathrm{Haar}(t)}^{(k)} \otimes \mathrm{Id}_{n-t}) \circ \Phi_{\mathcal{C}_n}^{(k)})\bigr)(\tilde{\Psi}_I(\boldsymbol{V}))\Bigr),
$$

where $`O \otimes \tilde{\Psi}_{\mathrm{Bell}} \succeq 0`$ and $`\tilde{\Psi}_I(\boldsymbol{V}) \succeq 0`$. Define $`f(t)`$ by replacing $`\Phi_{\mathrm{Haar}(t)}^{(k)}`$ with $`\Phi_{a, t}`$ in the right-hand side. For every integer $t$ with $`j_0 + 1 \le t \le n`$, we have $2^t \ge 8 k^2 \ge 4 k^2$, so Lemma 4.1 gives $`(1 - \delta_t) \Phi_{a, t} \preceq \Phi_{\mathrm{Haar}(t)}^{(k)} \preceq (1 + \delta_t) \Phi_{a, t}`$ with $`\delta_t := k^2 / 2^t \le 1/8`$. Since the functional is positive on CP maps,

$$
(1 - \delta_t) f(t) \;\le\; \mathbb{E}_{U \sim \mathcal{E}_t^{\mathrm{Haar}}}\!\left[\operatorname{Tr}\bigl(O \Psi_U(\boldsymbol{V})\bigr)\right] \;\le\; (1 + \delta_t) f(t).
$$

Because $`0 \le \mathbb{E}[\operatorname{Tr}(O \Psi_U(\boldsymbol{V}))] \le 1`$, it follows that for all $`t \in \{j_0 + 1, \dots, n\}`$,

$$
0 \le f(t) \le \frac{1}{1 - \delta_t} \le \frac{8}{7} < \frac{3}{2}, \qquad \left|\mathbb{E}_{U \sim \mathcal{E}_t^{\mathrm{Haar}}}\!\left[\operatorname{Tr}(O \Psi_U(\boldsymbol{V}))\right] - f(t)\right| \le \frac{\delta_t}{1 - \delta_t} \le \frac{2 k^2}{2^t}.
$$

Expanding $`\Phi_{\mathcal{C}_n}^{(k)}`$ in the linearly independent basis $\mathcal{P}$ of reduced Pauli monomials on $n \ge k - 1$ qubits (`arXiv:2510.08129`, Lemmas 4–7), each $\Omega \in \mathcal{P}$ factorizes over qubits as $\Omega = \omega^{\otimes n}$ with inner products $`\operatorname{Tr}(\Omega^\dagger \Omega') = d^{k - \alpha(\Omega, \Omega')}`$, where $`\alpha(\Omega, \Omega') \in \{0, \dots, k-1\}`$ satisfies the triangle inequality $`\alpha(\Omega'', \pi) + \alpha(\Omega', \pi) - \alpha(\Omega'', \Omega') \ge 0`$ for every $`\pi \in S_k`$ (`arXiv:2510.08129`, Lemma 6). Exactly as in Lemma 8 of `arXiv:2510.08129`, the $`t`$-dependent factor inside $`f(t)`$ is

$$
\frac{1}{2^{kt}} \operatorname{Tr}_{kt}(\omega''^{\dagger \otimes t} T_{\pi, t}) \operatorname{Tr}_{kt}(T_{\pi, t}^\dagger \omega'^{\otimes t}) \operatorname{Tr}_{k(n-t)}(\omega''^{\dagger \otimes (n-t)} \omega'^{\otimes (n-t)}) = d^{k - \alpha(\Omega'', \Omega')} \cdot 2^{-t[\alpha(\Omega'', \pi) + \alpha(\Omega', \pi) - \alpha(\Omega'', \Omega')]}.
$$

Thus $`f(t) = \sum_{x=0}^{2k} c_x 2^{-x t}`$ with coefficients $`c_x`$ independent of $t$. Since $`n \ge m > j_0 + 2k + 1`$, the bound $`|f(t)| \le 3/2`$ holds for all $`t \in \{j_0 + 1, \dots, j_0 + 2k + 1\}`$. By Lemma 4.2 (with $`D_{\mathrm{deg}} = 2k`$ and $`C = 3/2`$), $`|c_x| \le 44 \cdot 2^{x(2k + j_0 + 1)}`$ for all $x \in \{1, \dots, 2k\}$. Since $`\mathcal{E}_n^{\mathrm{Haar}} = \mathrm{Haar}(n)`$ and $0 \le 2^{-x m} - 2^{-x n} \le 2^{-x m}$,

$$
\left|\mathbb{E}_{\mathcal{E}_m^{\mathrm{Haar}}}[\operatorname{Tr}(O \Psi_U)] - \mathbb{E}_{\mathrm{Haar}(n)}[\operatorname{Tr}(O \Psi_U)]\right| \;\le\; \sum_{x=1}^{2k} |c_x| 2^{-x m} + \frac{2k^2}{2^m} + \frac{2k^2}{2^n} \;\le\; 44 \sum_{x=1}^{\infty} 2^{-x \Delta_m} + \frac{4 k^2}{2^m},
$$

where $`\Delta_m := m - (2k + j_0 + 1) \ge 1 + \log_2(352 / \varepsilon_{\mathrm{dil}}) \ge 2`$. Thus $`44 \cdot 2^{-\Delta_m} / (1 - 2^{-\Delta_m}) \le 88 \cdot 2^{-\Delta_m} \le \varepsilon_{\mathrm{dil}} / 4`$, while $`4 k^2 / 2^m \le 4 k^2 / (2^{2k} \cdot 16 k^2 \cdot 352 / \varepsilon_{\mathrm{dil}}) \ll \varepsilon_{\mathrm{dil}} / 4`$. Multiplying by $2$ via $`\|\rho - \sigma\|_1 = 2 \max_{0 \preceq O \preceq I} \operatorname{Tr}(O(\rho - \sigma))`$ gives $`\|\mathbb{E}_{\mathcal{E}_m^{\mathrm{Haar}}}[\Psi_U] - \mathbb{E}_{\mathrm{Haar}(n)}[\Psi_U]\|_1 \le \varepsilon_{\mathrm{dil}}`$. $\square$

---

## 5. Lemma A: Shattering Linear Dependencies in $`O(\log k)`$ Toffoli Layers

Let $s \ge 3k$ and consider $3s$ qubits carrying computational basis strings $`y \in \mathbb{F}_2^{3s}`$. Define the fixed Toffoli layer $`\mathcal{T}_L : \mathbb{F}_2^{3s} \to \mathbb{F}_2^{3s}`$ consisting of $s$ disjoint Toffoli gates on triples $`(3j-2, 3j-1) \to 3j`$:

$$
\bigl(\mathcal{T}_L(y)\bigr)_{3j-2} = y_{3j-2}, \qquad \bigl(\mathcal{T}_L(y)\bigr)_{3j-1} = y_{3j-1}, \qquad \bigl(\mathcal{T}_L(y)\bigr)_{3j} = y_{3j} \oplus (y_{3j-2} \wedge y_{3j-1}) \qquad (1 \le j \le s).
$$

Define the random classical bijection $`P_L`$ on $`\mathbb{F}_2^{3s}`$ with $`R_A := \lceil \log_2(k - 1) \rceil`$ rounds:

$$
P_L := A_{R_A}^{\mathrm{aff}} \circ \mathcal{T}_L \circ A_{R_A - 1}^{\mathrm{aff}} \circ \cdots \circ \mathcal{T}_L \circ A_0^{\mathrm{aff}},
$$

where $`A_0^{\mathrm{aff}}, \dots, A_{R_A}^{\mathrm{aff}} \stackrel{\mathrm{i.i.d.}}{\sim} \mathrm{Unif}(\mathrm{AGL}_{3s}(\mathbb{F}_2))`$ are independent uniform invertible affine bijections $`y \mapsto A_r y \oplus b_r`$ (pure CNOT + $X$, zero non-Clifford gates).

### Lemma 5.1 (Logarithmic Quadratic Closure)
Let $`V_0 \subseteq \mathbb{F}_2^k`$ be any linear subspace containing $`\mathbf{1}_k`$ that separates all $k$ coordinates (i.e., for every $`a \ne b \in [k]`$ there exists $`v \in V_0`$ with $`v_a \ne v_b`$). Define recursively $`V_{t+1} := \operatorname{span}_{\mathbb{F}_2}\{u \odot v : u, v \in V_t\}`$, where $\odot$ denotes entrywise (Hadamard) product in $`\mathbb{F}_2^k`$. Then $`V_{R_A} = \mathbb{F}_2^k`$ for $`R_A = \lceil \log_2(k - 1) \rceil`$.

*Proof.* Fix any $`a \in [k]`$. For each $`b \in [k] \setminus \{a\}`$, since $`V_0`$ separates $a$ and $b$ and contains $`\mathbf{1}_k`$, there exists $`w^{(b)} \in V_0`$ with $`w^{(b)}_a = 1`$ and $`w^{(b)}_b = 0`$ (take $v$ or $`v \oplus \mathbf{1}_k`$). The entrywise product of these $k - 1$ vectors equals the standard basis vector $`e_a = \bigodot_{b \ne a} w^{(b)}`$. Evaluating this product via a balanced binary tree of depth $`\lceil \log_2(k - 1) \rceil = R_A`$ shows by induction on depth that every product of at most $2^t$ vectors from $`V_0`$ lies in $`V_t`$. Hence $`e_a \in V_{R_A}`$ for all $`a \in [k]`$, so $`V_{R_A} = \mathbb{F}_2^k`$. $\square$

### Lemma 5.2 (One-Round Quadratic-Closure Capture)
Let $`X \in \mathbb{F}_2^{3s \times k}`$ have distinct columns and augmented row space $`V := \operatorname{rowsp}\!\begin{pmatrix} \mathbf{1}_k^T \\ X \end{pmatrix} \subseteq \mathbb{F}_2^k`$ of dimension $r \le k$. Let $`Y := \mathcal{T}_L(A X \oplus b \mathbf{1}_k^T)`$ for $`(A, b) \sim \mathrm{Unif}(\mathrm{GL}_{3s}(\mathbb{F}_2) \times \mathbb{F}_2^{3s})`$, and let $`V' := \operatorname{rowsp}\!\begin{pmatrix} \mathbf{1}_k^T \\ Y \end{pmatrix}`$. Then

$$
\Pr_{(A, b)}\!\bigl[ V' \nsupseteq V^{(2)} \bigr] \;\le\; 2 \cdot 2^{k - 2s} + 2 \cdot 2^k \left(\frac{3}{4}\right)^s.
$$

*Proof.* Set $`Z := A X \oplus b \mathbf{1}_k^T \in \mathbb{F}_2^{3s \times k}`$ with rows $`z_1, \dots, z_{3s} \in V`$. Let $`\overline{V} := V / \operatorname{span}(\mathbf{1}_k)`$ (dimension $`r - 1 \le k - 1`$). Because $`\operatorname{rowsp}(X) \bmod \mathbf{1}_k = \overline{V}`$ (regardless of whether $`\mathbf{1}_k \in \operatorname{rowsp}(X)`$), left multiplication by uniform $`A \sim \mathrm{GL}_{3s}(\mathbb{F}_2)`$ maps the projected rows $`A X \bmod \mathbf{1}_k = A(X \bmod \mathbf{1}_k)`$ to a uniform tuple of $3s$ elements of $\overline{V}$ conditioned on spanning $\overline{V}$ (by transitivity of $`\mathrm{GL}_{3s}(\mathbb{F}_2)`$ on full-rank matrices with a given row space); subsequently adding the independent uniform shift $`b \mathbf{1}_k^T`$ completely randomizes the $`\mathbf{1}_k`$-coordinate of every row independently of $`A X \bmod \mathbf{1}_k`$. Thus $`(z_1, \dots, z_{3s})`$ has the exact distribution of $3s$ i.i.d. uniform draws from $V$, conditioned on the event $`\mathcal{E}_{\mathrm{full}} := \{\operatorname{span}(\mathbf{1}_k, z_1, \dots, z_{3s}) = V\}`$. Under i.i.d. uniform draws from $V$,

$$
\Pr_{\mathrm{i.i.d.}}[\mathcal{E}_{\mathrm{full}}] = \prod_{j=0}^{r-2} \left(1 - 2^{j - 3s}\right) \ge 1 - 2^{r - 1 - 3s} \ge 1 - 2^{k - 3s} > \frac{1}{2}.
$$

Hence for any bad event $\mathcal{B}$, $`\Pr_{(A, b)}[\mathcal{B}] \le 2 \Pr_{\mathrm{i.i.d.}}[\mathcal{B}]`$.

Under i.i.d. uniform $`(z_1, \dots, z_{3s}) \sim V^{3s}`$:
1. Let $`\mathcal{B}_1`$ be the event that the $2s$ untouched rows $`\{z_{3j-2}, z_{3j-1}\}_{j=1}^s`$ together with $`\mathbf{1}_k`$ fail to span $V$. Then $`\Pr_{\mathrm{i.i.d.}}[\mathcal{B}_1] \le 2^{r - 1 - 2s} \le 2^{k - 2s}`$.
2. On $`\mathcal{B}_1^c`$, $V \subseteq V'$. Since each target row of $Y$ is $`z_{3j} \oplus (z_{3j-2} \odot z_{3j-1})`$ with $`z_{3j} \in V \subseteq V'`$, we have $`z_{3j-2} \odot z_{3j-1} \in V'`$ for all $j = 1, \dots, s$, and hence $`V' \supseteq V + \operatorname{span}\{z_{3j-2} \odot z_{3j-1}\}_{j=1}^s`$.
3. Let $`\mathcal{B}_2`$ be the event that $`V + \operatorname{span}\{u_j \odot v_j\}_{j=1}^s \subsetneq V^{(2)}`$, where $`(u_j, v_j) := (z_{3j-2}, z_{3j-1}) \stackrel{\mathrm{i.i.d.}}{\sim} V \times V`$. This occurs iff some nonzero linear functional $`\lambda : V^{(2)} \to \mathbb{F}_2`$ vanishing on $V$ (at most $`2^{\dim V^{(2)} - \dim V} - 1 < 2^k`$ choices) satisfies $`\lambda(u_j \odot v_j) = 0`$ for all $j = 1, \dots, s$. For any fixed such $\lambda$, the bilinear form $`B_\lambda(u, v) := \lambda(u \odot v)`$ is not identically zero on $V \times V$ (because $`V^{(2)} = \operatorname{span}\{u \odot v\}`$). Its left radical $`K_\lambda := \{u \in V : B_\lambda(u, \cdot) \equiv 0\}`$ is a proper subspace of $V$, so $`\Pr_{u \sim V}[u \in K_\lambda] \le 1/2`$; for every $`u \notin K_\lambda`$, $`\Pr_{v \sim V}[B_\lambda(u, v) = 0] = 1/2`$. Therefore $`\Pr_{u, v \sim V}[\lambda(u \odot v) = 0] \le \frac{1}{2} + \frac{1}{2} \cdot \frac{1}{2} = \frac{3}{4}`$. By independence across $j = 1, \dots, s$ and union bound over $\lambda$, $`\Pr_{\mathrm{i.i.d.}}[\mathcal{B}_2] \le 2^k (3/4)^s`$.

Combining $`\Pr_{(A, b)}[\mathcal{B}_1 \cup \mathcal{B}_2] \le 2(\Pr_{\mathrm{i.i.d.}}[\mathcal{B}_1] + \Pr_{\mathrm{i.i.d.}}[\mathcal{B}_2])`$ yields the lemma. $\square$

### Lemma A (Linear-Independence Shattering by $`P_1`$)
On $m = 6s$ qubits split into $`(L, R) \in \mathbb{F}_2^{3s} \times \mathbb{F}_2^{3s}`$, define $`P_1 := (P_L \otimes I_R) \circ A_{\mathrm{init}}`$, where $`A_{\mathrm{init}} \sim \mathrm{Unif}(\mathrm{GL}_{6s}(\mathbb{F}_2))`$ (pure CNOTs). For every $`k`$-tuple of distinct strings $`x = (x_1, \dots, x_k) \in (\mathbb{F}_2^{6s})^k`$, the $`L`$-halves of $`P_1(x_1), \dots, P_1(x_k)`$ are linearly independent over $`\mathbb{F}_2`$ except with probability at most

$$
\eta_{P_1} \;\le\; \frac{k^2}{2 \cdot 2^{3s}} + R_A \left( 2 \cdot 2^{k - 2s} + 2 \cdot 2^k \left(\frac{3}{4}\right)^s \right) + 2^{k - 1 - 3s},
$$

and $`P_1`$ uses $`R_A s = \lceil \log_2(k - 1) \rceil \cdot s`$ Toffoli gates (zero ancillas).

*Proof.* For any $`a < b`$, $`x_a \oplus x_b \ne 0`$, so $`A_{\mathrm{init}}(x_a \oplus x_b)`$ is uniform in $`\mathbb{F}_2^{6s} \setminus \{0\}`$, and its $`L`$-projection vanishes with probability $`(2^{3s}-1)/(2^{6s}-1) < 2^{-3s}`$. By a union bound over $`\binom{k}{2} < k^2/2`$ pairs, the $k$ projections onto $L$ are distinct except with probability $`< k^2 / (2 \cdot 2^{3s})`$. Conditioned on distinctness, the initial augmented row space $`V_0`$ separates all $k$ coordinates. Applying Lemma 5.2 across $`R_A`$ rounds and using Lemma 5.1, the augmented row space reaches $`\mathbb{F}_2^k`$ (meaning the $k$ points in $L$ are affinely independent) except with probability $`\le R_A (2 \cdot 2^{k-2s} + 2 \cdot 2^k (3/4)^s)`$. Finally, applying the independent uniform shift $`b_{R_A} \in \mathbb{F}_2^{3s}`$ inside $`A_{R_A}^{\mathrm{aff}}`$ causes $0^{3s}$ to fall inside the affine hull of size $2^{k-1}$ with probability $2^{k-1}/2^{3s} = 2^{k-1-3s}$; outside this event, affinely independent points are linearly independent. $\square$

---

## 6. Lemma B: Orthogonal-Group Ring-Automorphism Shattering

Let $`\mathrm{O}_k^{\mathrm{aff}}(\mathbb{F}_2) := \{O \in \mathrm{GL}_k(\mathbb{F}_2) : O^T O = I_k \text{ and } O^T \mathbf{1}_k = \mathbf{1}_k\}`$ (note $`O^T O = I_k \implies O O^T = I_k`$ and $`O \mathbf{1}_k = \mathbf{1}_k`$, and $`S_k \subseteq \mathrm{O}_k^{\mathrm{aff}}(\mathbb{F}_2)`$). For any $`O \in \mathrm{O}_k^{\mathrm{aff}}(\mathbb{F}_2)`$, define

$$
p(O) := \Pr_{u, v \stackrel{\mathrm{i.i.d.}}{\sim} \mathrm{Unif}(\mathbb{F}_2^k)}\!\bigl[ O(u \odot v) = (O u) \odot (O v) \bigr].
$$

### Lemma 6.1 (Row Bound and Exact Commutator Identity)
1. For every $`O \in \mathrm{O}_k^{\mathrm{aff}}(\mathbb{F}_2) \setminus S_k`$, $`p(O) \le 5/8`$.
2. For every $`O \in \mathrm{O}_k^{\mathrm{aff}}(\mathbb{F}_2)`$, letting $`D_x := \operatorname{diag}(x_1, \dots, x_k) \in \mathbb{F}_2^{k \times k}`$,

   ```math
   p(O) = \mathbb{E}_{w \sim \mathrm{Unif}(\mathbb{F}_2^k)}\!\left[ 2^{-\operatorname{rank}_{\mathbb{F}_2}\!\bigl(D_w O \oplus O D_{O^T w}\bigr)} \right].
   ```

*Proof.* (1) Since $`O \in \mathrm{O}_k^{\mathrm{aff}}(\mathbb{F}_2) \setminus S_k`$, $O$ has at least one row $`o \in \mathbb{F}_2^k`$ of Hamming weight $`w = |o| \ge 2`$ (in fact odd $`w \ge 3`$). The corresponding coordinate of $`O(u \odot v) = (O u) \odot (O v)`$ reads $`o \cdot (u \odot v) = (o \cdot u)(o \cdot v)`$, which depends only on the $w$ coordinates in $`\operatorname{supp}(o)`$ and may be written $`\bigl((o \cdot u)\mathbf{1}_k \oplus u\bigr) \odot o \cdot v = 0`$. When $`u|_{\operatorname{supp}(o)} \notin \{0^w, 1^w\}`$ (probability $`1 - 2^{-(w-1)}`$), the linear functional on $v$ is nonzero, so it vanishes with probability $1/2$. When $`u|_{\operatorname{supp}(o)} = 0^w`$ (prob $`2^{-w}`$), it vanishes with probability $1$; when $`u|_{\operatorname{supp}(o)} = 1^w`$ (prob $`2^{-w}`$), it vanishes with probability $1$ if $w$ is odd and $1/2$ if $w$ is even. Hence

$$
p(O) \le \Pr_{u, v}[o \cdot (u \odot v) = (o \cdot u)(o \cdot v)] = \begin{cases} \frac{1}{2} + 2^{-w} & (w \ge 3 \text{ odd}), \\ \frac{1}{2} + 2^{-(w+1)} & (w \ge 2 \text{ even}), \end{cases} \;\le\; \frac{5}{8}.
$$

(2) Writing the indicator as a Fourier sum over $`w \in \mathbb{F}_2^k`$,

$$
p(O) = \frac{1}{8^k} \sum_{w \in \mathbb{F}_2^k} \sum_{u, v \in \mathbb{F}_2^k} (-1)^{\, w \cdot (O(u \odot v) \oplus (O u) \odot (O v))} = \frac{1}{8^k} \sum_{w \in \mathbb{F}_2^k} \sum_{u, v \in \mathbb{F}_2^k} (-1)^{\, u^T (D_{O^T w} \oplus O^T D_w O) v}.
$$

For any $k \times k$ binary matrix $Q$, $`\sum_{u, v \in \mathbb{F}_2^k} (-1)^{u^T Q v} = 2^k |\ker(Q^T)| = 4^k \cdot 2^{-\operatorname{rank}_{\mathbb{F}_2}(Q)}`$. Because $`O \in \mathrm{O}_k^{\mathrm{aff}}(\mathbb{F}_2)`$ is invertible with $`O O^T = I_k`$,

$$
\operatorname{rank}_{\mathbb{F}_2}\!\bigl(D_{O^T w} \oplus O^T D_w O\bigr) = \operatorname{rank}_{\mathbb{F}_2}\!\bigl(O(D_{O^T w} \oplus O^T D_w O)\bigr) = \operatorname{rank}_{\mathbb{F}_2}\!\bigl(O D_{O^T w} \oplus D_w O\bigr). \qquad \square
$$

### Lemma 6.2 (Counting Matrices with Large $`p(O)`$)
For every $k \ge 4$ and every integer $t \ge 1$, define $`\mathcal{B}_t := \{O \in \mathrm{O}_k^{\mathrm{aff}}(\mathbb{F}_2) : p(O) \ge 2^{-t}\}`$. Then

$$
|\mathcal{B}_t| \;\le\; 2^{\, (t + 1) \cdot k (15 \log_2 k + 29)}.
$$

*Proof.* Fix $`O \in \mathcal{B}_t`$ and set $`W(O) := \{w \in \mathbb{F}_2^k : \operatorname{rank}_{\mathbb{F}_2}(D_w O \oplus O D_{O^T w}) \le t + 1\}`$. By Lemma 6.1(2),

$$
2^{-t} \le p(O) \le \frac{|W(O)|}{2^k} \cdot 1 + 1 \cdot 2^{-(t+2)} \implies \frac{|W(O)|}{2^k} \ge \frac{3}{4} \cdot 2^{-t} > 2^{-(t+1)}.
$$

Let $`w \sim \mathrm{Unif}(W(O))`$, so its binary Shannon entropy satisfies $`H(w) = \log_2 |W(O)| > k - t - 1`$. Form the undirected graph $`G_{\mathrm{bad}}(O)`$ on $`[k]`$ with an edge $\{i, i'\}$ whenever $`\Pr_{w \sim W(O)}[w_i = w_{i'}] > 3/4`$, and pick a spanning forest $F$ of $`G_{\mathrm{bad}}(O)`$ with $e$ edges. Root each tree of $F$ arbitrarily and order vertices top-down. For every edge $`(v, p(v)) \in F`$ (with parent $`p(v)`$ preceding $`v`$), conditioning reduces entropy, so

$$
H(w_v \mid \text{earlier}) \le H(w_v \mid w_{p(v)}) = H(w_v \oplus w_{p(v)} \mid w_{p(v)}) \le h_2\!\left(\Pr[w_v \ne w_{p(v)}]\right) < h_2(1/4),
$$

where $`h_2(p) = -p \log_2 p - (1-p)\log_2(1-p)`$ and $`h_2(1/4) = 2 - \frac{3}{4}\log_2 3 < 0.81128`$. By the chain rule,

$$
k - t - 1 < H(w) \le (k - e) \cdot 1 + e \cdot h_2(1/4) \implies e < \frac{t + 1}{1 - h_2(1/4)} < 5.3 (t + 1).
$$

Every tree with $m \ge 1$ edges has $m + 1 \le 2m$ vertices, so the set $`I_{\mathrm{good}}(O) \subseteq [k]`$ of isolated vertices of $`G_{\mathrm{bad}}(O)`$ satisfies $`|[k] \setminus I_{\mathrm{good}}(O)| \le 2e < 11(t + 1)`$.

Set $`L := \lceil 5 \log_2 k \rceil + 4`$. For every pair of distinct $`i, i' \in I_{\mathrm{good}}(O)`$, $`\Pr_{w \sim W(O)}[w_i = w_{i'}] \le 3/4`$. Drawing $`\boldsymbol{w} = (w^{(1)}, \dots, w^{(L)}) \stackrel{\mathrm{i.i.d.}}{\sim} \mathrm{Unif}(W(O))`$, the probability that any pair $i \ne i'$ in $`I_{\mathrm{good}}(O)`$ receives the same $`L`$-bit row color $`\alpha(i) := (w^{(1)}_i, \dots, w^{(L)}_i) \in \{0, 1\}^L`$ is at most $`\binom{k}{2}(3/4)^L < \frac{1}{2} k^2 \cdot (3/4)^{5\log_2 k + 4} < \frac{1}{2}`$. Call $`\boldsymbol{w} \in (\mathbb{F}_2^k)^L`$ **good for $`O`$** if $`w^{(\ell)} \in W(O)`$ for all $`\ell \in [L]`$ and the colors $`\{\alpha(i) : i \in I_{\mathrm{good}}(O)\}`$ are pairwise distinct. Each $`O \in \mathcal{B}_t`$ has at least $`\frac{1}{2} |W(O)|^L \ge \frac{1}{2} 2^{L(k - t - 1)}`$ good tuples $\boldsymbol{w}$.

Conversely, fix any $`\boldsymbol{w} = (w^{(1)}, \dots, w^{(L)}) \in (\mathbb{F}_2^k)^L`$ and count how many $`O \in \mathcal{B}_t`$ have $\boldsymbol{w}$ good for $O$. Any such $O$ is **uniquely determined** by:
1. the subset $`I_{\mathrm{good}}(O) \subseteq [k]`$ ($`\le 2^k`$ choices);
2. the $`\le 11(t + 1)`$ rows of $O$ with index $`i \notin I_{\mathrm{good}}(O)`$ ($`\le 2^{11 k (t + 1)}`$ choices);
3. the vectors $`z^{(\ell)} := O^T w^{(\ell)} \in \mathbb{F}_2^k`$ for $`\ell \in [L]`$ ($`\le 2^{k L}`$ choices), which determine all column colors $`\beta(j) := (z^{(1)}_j, \dots, z^{(L)}_j)`$;
4. the matrices $`E^{(\ell)} := D_{w^{(\ell)}} O \oplus O D_{z^{(\ell)}}`$ of rank $\le t + 1$ for $`\ell \in [L]`$ (each factors as $U V$ with $`U \in \mathbb{F}_2^{k \times (t+1)}, V \in \mathbb{F}_2^{(t+1) \times k}`$, giving $`\le 2^{2 k L (t + 1)}`$ choices);
5. the entries $`O_{i, j}`$ for $`i \in I_{\mathrm{good}}(O)`$ and $`j \in [k]`$ such that $`\alpha(i) = \beta(j)`$. Because $`\{\alpha(i) : i \in I_{\mathrm{good}}(O)\}`$ are pairwise distinct, each column $`j \in [k]`$ matches at most one such row $i$, so there are at most $k$ such entries ($`\le 2^k`$ choices).

Indeed, for any remaining entry $`(i, j)`$ with $`i \in I_{\mathrm{good}}(O)`$ and $`\alpha(i) \ne \beta(j)`$, there exists $`\ell \in [L]`$ with $`w^{(\ell)}_i \ne z^{(\ell)}_j`$, whence $`(E^{(\ell)})_{i, j} = (w^{(\ell)}_i \oplus z^{(\ell)}_j) O_{i, j} = O_{i, j}`$ recovers $`O_{i, j}`$ uniquely.

Double counting pairs $`(O, \boldsymbol{w})`$ with $`O \in \mathcal{B}_t`$ and $\boldsymbol{w}$ good for $O$:

$$
|\mathcal{B}_t| \cdot \frac{1}{2} 2^{L(k - t - 1)} \;\le\; 2^{L k} \cdot 2^{2k + 11 k (t + 1) + k L + 2 k L (t + 1)},
$$

so

$$
|\mathcal{B}_t| \;\le\; 2^{1 + L(t + 1) + 2k + 11 k (t + 1) + k L + 2 k L (t + 1)}.
$$

Using $k \ge 4$, $t \ge 1$, and $`L \le 5 \log_2 k + 5`$, the exponent is at most $`(t + 1) k (15 \log_2 k + 29)`$ (since $`2k + kL + 1 \le (t+1)(k + kL/2 + 1/2)`$ and $L \le kL/4$, giving $`(t+1)k(2.75 L + 12.25) \le (t+1)k(13.75 \log_2 k + 26) < (t+1)k(15 \log_2 k + 29)`$). $\square$

### Lemma B (Orthogonal-Group Shattering Sum)
Let $k \ge 4$, $`\eta_F \in (0, 1)`$, and set $`M_k := k (15 \log_2 k + 29)`$. For every integer $`N \ge 5 M_k + 3 \log_2(4 / \eta_F)`$,

$$
\sum_{O \in \mathrm{O}_k^{\mathrm{aff}}(\mathbb{F}_2) \setminus S_k} p(O)^N \;\le\; \frac{3}{4} \eta_F.
$$

*Proof.* Partition $`\mathrm{O}_k^{\mathrm{aff}}(\mathbb{F}_2) \setminus S_k`$ into $`\mathcal{S}_0 := \{O : p(O) > 1/2\}`$ and $`\mathcal{S}_t := \{O : 2^{-(t+1)} < p(O) \le 2^{-t}\}`$ for $t \ge 1$. By Lemma 6.1(1), every $`O \in \mathcal{S}_0`$ satisfies $`p(O) \le 5/8`$ and lies in $`\mathcal{B}_1`$; every $`O \in \mathcal{S}_t`$ ($`t \ge 1`$) lies in $`\mathcal{B}_{t+1}`$. By Lemma 6.2, noting $t + 2 \le 3 t$ for all $t \ge 1$,

$$
\sum_{O \notin S_k} p(O)^N \;\le\; |\mathcal{B}_1| \left(\frac{5}{8}\right)^N + \sum_{t=1}^{\infty} |\mathcal{B}_{t+1}| \, 2^{-t N} \;\le\; 2^{2 M_k - N \log_2(8/5)} + \sum_{t=1}^{\infty} 2^{t (3 M_k - N)}.
$$

Since $`\log_2(8/5) > 0.678`$ and $`N \ge 5 M_k + 3 \log_2(4/\eta_F)`$:
- First term: $`2 M_k - 0.678 N \le -1.39 M_k - 2.03 \log_2(4/\eta_F) < -\log_2(4/\eta_F)`$, so the first term is $`< \eta_F / 4`$.
- Second term: $`3 M_k - N \le -2 M_k - 3 \log_2(4/\eta_F) < -\log_2(4/\eta_F) - 1`$, so the geometric series is $`< \frac{\eta_F/8}{1 - 1/2} = \eta_F / 4`$.

Hence the total sum is $`< \eta_F / 2 < \frac{3}{4} \eta_F`$. $\square$

---

## 7. Adaptive Security of the Seed Ensemble $`U_m = A_{\mathrm{out}} F_{\mathrm{magic}} P_1 C_0`$

Fix $k \ge 4$ and $`\varepsilon \in (0, 1)`$, and set $`\varepsilon_{\mathrm{dil}} := \varepsilon / 2`$, $`\varepsilon_{\mathrm{seed}} := \varepsilon / 2`$, $`\eta_{P_1} := \varepsilon_{\mathrm{seed}} / 8`$, $`\eta_F := \varepsilon_{\mathrm{seed}} / 8`$. Choose

$$
s := \max\!\left( \left\lceil \frac{k + \log_2(8 R_A / \eta_{P_1})}{\log_2(4/3)} \right\rceil, \ \left\lceil \frac{k + \log_2(64 k^2 / \varepsilon_{\mathrm{seed}})}{3} \right\rceil + 1, \ \left\lceil \frac{m_{\mathrm{dil}}}{6} \right\rceil \right) = O\bigl(k + \log(1/\varepsilon)\bigr),
$$

where $`m_{\mathrm{dil}} := 2k + j_0 + 2 + \lceil \log_2(352 / \varepsilon_{\mathrm{dil}}) \rceil`$, $m := 6s$, $`R_A := \lceil \log_2(k-1) \rceil`$, and $`L_{\mathrm{mag}} := \lceil (5 M_k + 3 \log_2(4/\eta_F)) / s \rceil = O(\log k)`$.

### Definition of $`F_{\mathrm{magic}}`$ and $`A_{\mathrm{out}}`$ on $m = 6s$ Qubits
Split the $6s$ qubits into $L$ ($`3s`$ qubits) and $R$ ($`3s`$ qubits). Define:
- $`D_0, D_1, \dots, D_{L_{\mathrm{mag}}}`$: independent uniform diagonal quadratic Clifford unitaries on $6s$ qubits,

  ```math
  D_\ell |y\rangle = (-1)^{\sum_{1 \le a < b \le 6s} B^{(\ell)}_{a, b} y_a y_b + \sum_{a=1}^{6s} c^{(\ell)}_a y_a} |y\rangle, \qquad B^{(\ell)}_{a,b}, c^{(\ell)}_a \stackrel{\mathrm{i.i.d.}}{\sim} \mathrm{Unif}(\mathbb{F}_2),
  ```

  implemented purely by $CZ$ and $Z$ gates ($`0`$ non-Clifford gates).
- $`\widetilde{M}_\ell |y_L, y_R\rangle := |y_L, \, y_R \oplus M_\ell y_L\rangle`$ with $`M_\ell \stackrel{\mathrm{i.i.d.}}{\sim} \mathrm{Unif}(\mathbb{F}_2^{3s \times 3s})`$ (pure CNOTs from $L$ to $R$, $0$ non-Clifford gates).
- $`\mathcal{T}_R`$: layer of $s$ disjoint Toffoli gates acting on $R$ ($`s`$ Toffolis, $0$ ancillas).
- $`F_{\mathrm{magic}} := D_0 \cdot \prod_{\ell=1}^{L_{\mathrm{mag}}} \bigl(\widetilde{M}_\ell^\dagger \mathcal{T}_R^\dagger D_\ell \mathcal{T}_R \widetilde{M}_\ell\bigr)`$ (exact diagonal binary phase unitary; $`2 L_{\mathrm{mag}} s`$ Toffoli gates).
- $`A_{\mathrm{out}} |y_L, y_R\rangle := |A_L y_L, \, y_R \oplus M_{\mathrm{out}} y_L\rangle`$, where $`A_L \sim \mathrm{Unif}(\mathrm{GL}_{3s}(\mathbb{F}_2))`$ and $`M_{\mathrm{out}} \sim \mathrm{Unif}(\mathbb{F}_2^{3s \times 3s})`$ (pure CNOTs, $0$ non-Clifford gates).

Let $`\mathcal{G}_L \subseteq (\mathbb{F}_2^{3s} \times \mathbb{F}_2^{3s})^k`$ be the set of $`k`$-tuples $`x = ((x_{1,L}, x_{1,R}), \dots, (x_{k,L}, x_{k,R}))`$ whose $`L`$-halves $`x_{1,L}, \dots, x_{k,L}`$ are linearly independent over $`\mathbb{F}_2`$, with cardinality $`\mathfrak{D}_L := |\mathcal{G}_L| = 2^{3sk} \prod_{j=0}^{k-1}(2^{3s} - 2^j)`$ and projector $`\Pi_L := \sum_{x \in \mathcal{G}_L} |x\rangle\langle x|`$.

### Lemma 7.1 (Exact Diagonal Moment of $`F_{\mathrm{magic}}`$ on $`\mathcal{G}_L`$)
For every $`x, \tilde{x} \in \mathcal{G}_L`$ (represented as $6s \times k$ binary matrices $`X, \tilde{X}`$),

$$
\mathbb{E}_{F_{\mathrm{magic}}}\!\bigl[ F_{\mathrm{magic}}(\tilde{x}) F_{\mathrm{magic}}(x) \bigr] = \sum_{O \in \mathrm{O}_k^{\mathrm{aff}}(\mathbb{F}_2)} p(O)^{L_{\mathrm{mag}} s} \cdot \mathbf{1}\!\bigl[ \tilde{X} = X O^T \bigr].
$$

*Proof.* First average over the independent factor $`D_0`$. Since $`y_a^2 = y_a`$ in $`\mathbb{F}_2`$, the linear term $`c^{(0)}`$ enforces $`\tilde{X} \mathbf{1}_k = X \mathbf{1}_k`$ (which also matches the diagonal of $\tilde{X} \tilde{X}^T$ and $`X X^T`$), and the quadratic term $`B^{(0)}`$ enforces the off-diagonal entries of $\tilde{X} \tilde{X}^T = X X^T$. Because $`X_L`$ has full column rank $k$, $X$ also has column rank $k$; choosing $`Q \in \mathrm{GL}_{6s}(\mathbb{F}_2)`$ with $`Q X = \binom{I_k}{0}`$ and writing $Q \tilde{X} = \binom{A}{B}$, the equation $`\binom{I_k}{0}\binom{I_k}{0}^T = \binom{A}{B}\binom{A}{B}^T`$ yields $`A A^T = I_k`$ (so $A$ is invertible with $`A^{-1} = A^T`$) and $A B^T = 0 \implies B = 0$. Setting $O := A^T$ gives $\tilde{X} = X O^T$ with $`O^T O = I_k`$, and $`X \mathbf{1}_k = X O^T \mathbf{1}_k`$ forces $`O^T \mathbf{1}_k = \mathbf{1}_k`$, i.e., $`O \in \mathrm{O}_k^{\mathrm{aff}}(\mathbb{F}_2)`$ (uniquely determined by $`\tilde{X}`$).

Conditioned on $\tilde{X} = X O^T$, the factors $`\ell = 1, \dots, L_{\mathrm{mag}}`$ are independent and identically distributed. For a fixed $\ell$, let $`Z_R := X_R \oplus M_\ell X_L`$ and $`\tilde{Z}_R := \tilde{X}_R \oplus M_\ell \tilde{X}_L = Z_R O^T`$. Since $`X_L`$ has full column rank $k$, the map $`M_\ell \mapsto M_\ell X_L`$ is surjective onto $`\mathbb{F}_2^{3s \times k}`$, so $`Z_R`$ is *exactly* uniformly distributed over $`\mathbb{F}_2^{3s \times k}`$, independent of $X$. Averaging over $`D_\ell`$ enforces $\tilde{W} \tilde{W}^T = W W^T$ and $`\tilde{W} \mathbf{1}_k = W \mathbf{1}_k`$ for $`W = \binom{X_L}{\mathcal{T}_R(Z_R)}`$ and $`\tilde{W} = \binom{X_L O^T}{\mathcal{T}_R(Z_R O^T)}`$. The $R \times L$ cross-block reads $`\mathcal{T}_R(Z_R O^T) O X_L^T = \mathcal{T}_R(Z_R) X_L^T`$; since the rows of $`X_L`$ span $`\mathbb{F}_2^k`$, this is equivalent to $`\mathcal{T}_R(Z_R O^T) = \mathcal{T}_R(Z_R) O^T`$. Conversely, whenever $`\mathcal{T}_R(Z_R O^T) = \mathcal{T}_R(Z_R) O^T`$, the $R \times R$ block and linear constraint hold automatically because $`O^T O = I_k`$ and $`O^T \mathbf{1}_k = \mathbf{1}_k`$. Writing rows $`(3a-2, 3a-1, 3a)`$ of $`Z_R`$ as $`(u_a, v_a, t_a)`$, we have $`\mathcal{T}_R(Z_R O^T) = \mathcal{T}_R(Z_R) O^T`$ iff $`O(u_a \odot v_a) = (O u_a) \odot (O v_a)`$ for every $a \in \{1, \dots, s\}$. Because $`(u_a, v_a)_{a=1}^s`$ are i.i.d. uniform in $`\mathbb{F}_2^k \times \mathbb{F}_2^k`$, this occurs with exact probability $`p(O)^s`$. Multiplying over $`\ell = 1, \dots, L_{\mathrm{mag}}`$ gives $`p(O)^{L_{\mathrm{mag}} s}`$. $\square$

### Theorem 7.2 (Adaptive Security of the Seed Ensemble $`U_m`$)
The seed ensemble $`U_m = A_{\mathrm{out}} F_{\mathrm{magic}} P_1 C_0`$ on $m = 6s$ qubits is an $`\varepsilon_{\mathrm{seed}}`$-approximate quantum-secure unitary $`k`$-design, using $`R_A s + 2 L_{\mathrm{mag}} s = O(k \log k + \log k \log(1/\varepsilon))`$ Toffoli gates (zero ancillas).

*Proof.* Following the post-selected parallel framework of Cui–Schuster–Brandão–Huang (`arXiv:2507.06216`, Section 6.2), for any adaptive $`k`$-query tester $\boldsymbol{V}$ on $m + n'$ qubits, there exists a **normalized** pure state $`|\Psi\rangle_{AA'XY}`$ ($`\operatorname{Tr}(|\Psi\rangle\langle\Psi|) = 1`$) such that for every unitary $`U \in \mathrm{U}(2^m)`$,

$$
|\Psi_U(\boldsymbol{V})\rangle_{AA'} = 2^{mk} (I_{AA'} \otimes \langle \Psi_{\mathrm{Bell}}|_{XY}) (I_{AA'Y} \otimes U_X^{\otimes k}) |\Psi\rangle_{AA'XY},
$$

where $`|\Psi_{\mathrm{Bell}}\rangle_{XY} = 2^{-mk/2} \sum_{z \in (\mathbb{F}_2^m)^k} |z\rangle_X |z\rangle_Y`$, and the reduced state $`\rho_j := \operatorname{Tr}_{AA'(XY)_{>j}}(|\Psi\rangle\langle\Psi|)`$ is maximally mixed on $`Y_j`$ for each $j = 1, \dots, k$.

Hence $`\rho := \mathbb{E}_{U_m}[\Psi_{U_m}(\boldsymbol{V})] = \mathbb{E}_{P_1, C_0}[\operatorname{Tr}_{XY}(B'_{XY} \sigma_{P_1, C_0})]`$, where $`\sigma_{P_1, C_0} := (P_1 C_0)_X^{\otimes k} |\Psi\rangle\langle\Psi| (P_1 C_0)_X^{\dagger \otimes k}`$ has trace $1$, and

$$
B'_{XY} := 4^{mk} \mathbb{E}_{A_{\mathrm{out}}, F_{\mathrm{magic}}}\!\left[ (A_{\mathrm{out}} F_{\mathrm{magic}})_X^{\dagger \otimes k} |\Psi_{\mathrm{Bell}}\rangle\langle\Psi_{\mathrm{Bell}}|_{XY} (A_{\mathrm{out}} F_{\mathrm{magic}})_X^{\otimes k} \right] \succeq 0.
$$

Let $`B := \sum_{\pi \in S_k} T_\pi \otimes T_\pi`$ (note that $\frac{1}{k!} B$ is the orthogonal projector onto the diagonal $`S_k`$-invariant subspace, so $B \succeq 0$ for every $`k \ge 1`$). We verify the five properties parallel to Section 6.2 of `arXiv:2507.06216`:

1. **Action of $`B'_{XY}`$ on $`\Pi_L \otimes \Pi_L`$.** Changing variables $`x = A_{\mathrm{out}}^{-1} z`$, $`\tilde{x} = A_{\mathrm{out}}^{-1} \tilde{z}`$ and noting that $`A_{\mathrm{out}}`$ preserves $`\mathcal{G}_L`$, commutes with right action of $O$, and maps any $`X \in \mathcal{G}_L`$ *exactly uniformly* over $`\mathcal{G}_L`$, Lemma 7.1 gives

   ```math
   B'_{XY}(\Pi_L \otimes \Pi_L) = \frac{2^{mk}}{\mathfrak{D}_L} B (\Pi_L \otimes \Pi_L) + \Delta B'_{XY}, \qquad \Delta B'_{XY} := \frac{2^{mk}}{\mathfrak{D}_L} \sum_{O \in \mathrm{O}_k^{\mathrm{aff}}(\mathbb{F}_2) \setminus S_k} p(O)^{L_{\mathrm{mag}} s} (T_O \otimes T_O)(\Pi_L \otimes \Pi_L),
   ```

   where $`T_O |X\rangle := |X O\rangle`$ (so $`T_O \Pi_L = \sum_{X \in \mathcal{G}_L} |X\rangle\langle X O^T|`$ since $`O^{-1} = O^T`$) is a unitary permutation on $`\mathcal{G}_L`$ ($`\|T_O \otimes T_O\|_\infty = 1`$). Since $`\mathfrak{D}_L / 2^{mk} = \prod_{j=0}^{k-1}(1 - 2^{j-3s}) \ge 1 - 2^{k-3s} \ge 3/4`$, Lemma B gives

   ```math
   \|\Delta B'_{XY}\|_\infty \;\le\; \frac{4}{3} \sum_{O \notin S_k} p(O)^{L_{\mathrm{mag}} s} \;\le\; \eta_F.
   ```

2. **Projection onto $`\Pi_L`$ after $`P_1 C_0`$.** Since $`P_1`$ is a classical bijection, $`P_1^{\dagger \otimes k} \Pi_L P_1^{\otimes k}`$ is diagonal in the computational basis with diagonal entry $`\Pr[P_1(x) \in \mathcal{G}_L] \ge 1 - \eta_{P_1}`$ on every distinct $`k`$-tuple $x$ (by Lemma A). Hence $`\mathbb{E}_{P_1}[P_1^{\dagger \otimes k} \Pi_L P_1^{\otimes k}] \succeq (1 - \eta_{P_1}) \Pi_{\mathrm{dist}}`$. Since $`C_0 \sim \mathrm{Unif}(\mathcal{C}_m)`$ is a $`2`$-design, $`\mathbb{E}_{C_0}[C_0^{\dagger \otimes k} \Pi_{\mathrm{dist}} C_0^{\otimes k}] \succeq (1 - k^2/2^m) I_X`$. Setting $`Q_X := \mathbb{E}_{P_1, C_0}[(P_1 C_0)^{\dagger \otimes k} \Pi_L (P_1 C_0)^{\otimes k}]`$, we obtain $`(1 - \gamma) I_X \preceq Q_X \preceq I_X`$ with $`\gamma := \eta_{P_1} + k^2 / 2^m`$.

3. **Exact commutativity.** Both $`F_{\mathrm{magic}}^{\otimes k}`$ and $`A_{\mathrm{out}}^{\otimes k}`$ commute with $`\Pi_L`$, and $`(\Pi_L \otimes I)|\Psi_{\mathrm{Bell}}\rangle = (I \otimes \Pi_L)|\Psi_{\mathrm{Bell}}\rangle`$, so $`B'_{XY}`$ commutes with $`\Pi_L \otimes I`$ and $`I \otimes \Pi_L`$. Likewise $B$ commutes with $`Q_X \otimes \Pi_L`$ because both $`Q_X`$ and $`\Pi_L`$ are $`S_k`$-invariant.

4. **Exact inductive trace identity.** For each $j = 1, \dots, k$, let $`\Pi_L^j`$ project onto $`(y_1, \dots, y_j)`$ with linearly independent $`L`$-halves. For $`\pi \in S_j`$, $`\operatorname{Tr}_{Y_j}(\pi \Pi_L^j) = (2^{3s} - 2^{j-1}) 2^{3s} \Pi_L^{j-1}`$ if $`\pi(j) = j`$, and $0$ otherwise (since linearly independent tuples are distinct). Because $`\rho_j`$ is maximally mixed on $`Y_j`$, induction from $j = k$ down to $1$ yields

   ```math
   \operatorname{Tr}\!\bigl(B (I_X \otimes \Pi_{L, Y}) |\Psi\rangle\langle\Psi|\bigr) = \prod_{j=1}^k \frac{(2^{3s} - 2^{j-1}) 2^{3s}}{2^{6s}} = \frac{\mathfrak{D}_L}{2^{mk}}.
   ```

5. **Trace-norm assembly.** Decompose $`\rho = \rho_{\mathrm{lin}} + \delta\rho`$ via $`I_{XY} = (\Pi_L \otimes \Pi_L) + (I - \Pi_L \otimes \Pi_L)`$, and write $`\rho_{\mathrm{lin}} = \rho_{\mathrm{ideal}} + \Delta\rho`$ with $`\Delta\rho := \mathbb{E}_{P_1, C_0}[\operatorname{Tr}_{XY}(\Delta B'_{XY} \sigma_{P_1, C_0})]`$. Define $`\rho_a := \frac{2^{mk}}{\mathfrak{D}_L} \operatorname{Tr}_{XY}(B (I_X \otimes \Pi_{L, Y}) |\Psi\rangle\langle\Psi|)`$ (which has $`\operatorname{Tr}(\rho_a) = 1`$ by Property 4).
   - By Hölder's inequality and $`\operatorname{Tr}(\sigma_{P_1, C_0}) = 1`$, $`\|\Delta\rho\|_1 \le \|\Delta B'_{XY}\|_\infty \le \eta_F`$.
   - Since $B$ and $`(I_X - Q_X) \otimes \Pi_{L, Y}`$ are commuting PSD operators with $`0 \preceq I_X - Q_X \preceq \gamma I_X`$, we have $`\rho_a - \rho_{\mathrm{ideal}} \succeq 0`$ and

     ```math
     \|\rho_a - \rho_{\mathrm{ideal}}\|_1 = \operatorname{Tr}(\rho_a - \rho_{\mathrm{ideal}}) \le \gamma \cdot \frac{2^{mk}}{\mathfrak{D}_L} \operatorname{Tr}(B (I_X \otimes \Pi_{L, Y}) |\Psi\rangle\langle\Psi|) = \gamma.
     ```

   - Since $`B'_{XY}`$ and $`I - \Pi_L \otimes \Pi_L`$ are commuting PSD operators, $\delta\rho \succeq 0$, so

     ```math
     \|\delta\rho\|_1 = \operatorname{Tr}(\delta\rho) = 1 - \operatorname{Tr}(\rho_{\mathrm{ideal}}) - \operatorname{Tr}(\Delta\rho) \le \gamma + \eta_F.
     ```

   Therefore $`\|\rho - \rho_a\|_1 \le \|\rho_{\mathrm{ideal}} - \rho_a\|_1 + \|\Delta\rho\|_1 + \|\delta\rho\|_1 \le 2 \gamma + 2 \eta_F`$.

6. **Comparison to $`\mathrm{Haar}(m)`$.** Replacing $`P_1 C_0`$ by $`H \sim \mathrm{Haar}(m)`$ and $`F_{\mathrm{magic}}`$ by a uniform random binary phase $`F_{\mathrm{exact}}`$ (for which $`p_{\mathrm{exact}}(O) = 0`$ for $`O \notin S_k`$, so $`\eta_F = 0`$), left invariance implies $`A_{\mathrm{out}} F_{\mathrm{exact}} H \sim \mathrm{Haar}(m)`$. To bound $`\gamma_{\mathrm{Haar}} := \|I_X - \mathbb{E}_{H \sim \mathrm{Haar}(m)}[H^{\dagger \otimes k} \Pi_L H^{\otimes k}]\|_\infty`$, write $`I_X - \Pi_L \preceq \sum_{v \in \mathbb{F}_2^k \setminus \{0\}} \Pi_{L, v}`$, where $`\Pi_{L, v} := \sum_{\sum_j v_j y_{j,L} = 0^{3s}} |y\rangle\langle y|`$. By Lemma 4.1 (since $`2^m \ge 8 k^2`$),

   ```math
   \left\|\mathbb{E}_H[H^{\dagger \otimes k} \Pi_{L, v} H^{\otimes k}]\right\|_\infty \;\le\; \left(1 + \frac{k^2}{2^m}\right) \sum_{\pi \in S_k} \frac{\operatorname{Tr}(T_\pi^\dagger \Pi_{L, v})}{2^{mk}}.
   ```

   Let $`d(\pi) := k - c(\pi)`$. If some cycle of $\pi$ contains an odd number of indices from $`\operatorname{supp}(v)`$, then $`\operatorname{Tr}(T_\pi^\dagger \Pi_{L, v}) / 2^{mk} = 2^{-m d(\pi) - 3s}`$; summing over all $`\pi \in S_k`$ via $`\sum_{\pi \in S_k} 2^{-m d(\pi)} = \prod_{j=0}^{k-1}(1 + j 2^{-m}) \le \exp(k^2/2^m) \le 2`$ gives at most $2 \cdot 2^{-3s}$. If every cycle of $\pi$ intersects $`\operatorname{supp}(v)`$ in an even number of indices, then $`|v| = 2r \ge 2`$ is even and $`d(\pi) \ge r \ge 1`$ (since $q \le r$ cycles cover $\ge 2r$ elements, giving $`\sum (c_a - 1) \ge 2r - q \ge r`$); using $`\sum_{d(\pi)=d} 1 \le k^{2d}`$, these terms contribute at most $`\sum_{d=1}^\infty (k^2 / 2^m)^d \le 2 k^2 / 2^m`$. Summing over $2^k - 1$ nonzero $`v \in \mathbb{F}_2^k`$ gives $`\gamma_{\mathrm{Haar}} \le 2^k \cdot \frac{5}{4}(2 \cdot 2^{-3s} + 2 k^2 / 2^{6s}) \le 8 \cdot 2^{k - 3s}`$, and the same calculation yields $`\|\rho_{\mathrm{Haar}} - \rho_a\|_1 \le 2 \gamma_{\mathrm{Haar}} \le 16 \cdot 2^{k - 3s}`$.

Combining by the triangle inequality,

$$
\|\rho - \rho_{\mathrm{Haar}}\|_1 \;\le\; 2 \eta_{P_1} + 2 \eta_F + \frac{2 k^2}{2^m} + 16 \cdot 2^{k - 3s} \;\le\; \varepsilon_{\mathrm{seed}} = \frac{\varepsilon}{2}. \qquad \square
$$

---

## 8. Proof of the Main Theorem (Upper and Lower Bounds)

**Upper Bound.** For $k \ge 4$, $`\varepsilon \in (0, 1)`$, and any $`n \ge m = 6s = O(k + \log(1/\varepsilon))`$, let $`\mathcal{E} = \{C_1 (U_m \otimes I_{n-m}) C_2\}`$ with $`C_1, C_2 \sim \mathrm{Unif}(\mathcal{C}_n)`$ and $`U_m`$ from Theorem 7.2. For any adaptive $`k`$-query tester $\boldsymbol{V}$ on $n + n'$ qubits and any fixed $`C_1, C_2 \in \mathcal{C}_n`$, absorbing $`C_1, C_2`$ into the interleaving unitaries and treating the last $n - m$ system qubits as auxiliary workspace shows by Theorem 7.2 that

$$
\left\| \mathbb{E}_{U_m}\!\left[\Psi_{C_1 (U_m \otimes I_{n-m}) C_2}(\boldsymbol{V})\right] - \mathbb{E}_{H_m \sim \mathrm{Haar}(m)}\!\left[\Psi_{C_1 (H_m \otimes I_{n-m}) C_2}(\boldsymbol{V})\right] \right\|_1 \;\le\; \frac{\varepsilon}{2}.
$$

Averaging over $`C_1, C_2`$ (by convexity of $`\|\cdot\|_1`$) and applying the triangle inequality with Theorem 4.3 yields

$$
\left\| \mathbb{E}_{U \sim \mathcal{E}}\!\left[\Psi_U(\boldsymbol{V})\right] - \mathbb{E}_{U \sim \mathrm{Haar}(n)}\!\left[\Psi_U(\boldsymbol{V})\right] \right\|_1 \;\le\; \frac{\varepsilon}{2} + \frac{\varepsilon}{2} = \varepsilon.
$$

Each Toffoli gate decomposes exactly with **zero ancillas** into $7$ single-qubit $T / T^\dagger$ gates plus $6$ CNOTs, $2$ Hadamards, and $1$ $S$ gate (verified to $`< 10^{-15}`$ in `verify_all.py`). All other components ($`C_1, C_2, C_0, A_{\mathrm{init}}, A_r^{\mathrm{aff}}, D_\ell, \widetilde{M}_\ell, A_{\mathrm{out}}`$) are exact Clifford circuits. The deterministic worst-case number of single-qubit non-Clifford gates per draw is therefore

$$
T(k, \varepsilon) = 7 (R_A + 2 L_{\mathrm{mag}}) s = O\!\bigl(k \log k + \log k \log(1/\varepsilon)\bigr),
$$

completely independent of $n$ for all $`n \ge m(k, \varepsilon) = O(k + \log(1/\varepsilon))`$.

**Lower Bound.** By Theorem 2 (Corollary 2) of Bittel–Leone (`arXiv:2510.08129`), any $`n`$-qubit circuit $U$ containing at most $`t < n`$ single-qubit non-Clifford gates produces a $`t`$-compressible state $`U|0^n\rangle`$ (stabilized by an abelian Pauli subgroup of size $`\ge 2^{n-t}`$). Applying $l = 3t + 2$ Bell-difference measurements ($`4l`$ copies of $`U|0^n\rangle`$) and measuring a random element of $`\operatorname{span}(X) \cap X^\perp`$ on $2$ further copies uses $k = 4l + 2 = 12t + 10$ non-adaptive queries and achieves distinguishing bias $`\ge \frac{1}{2}(1 - 2^{-(n-t)} - 4^t (5/8)^l) - 2^{-\Omega(n)} > 0.18 - 2^{-\Omega(n)} > 1/8`$ for all $t \ge 1$ and $n \ge t + 2$ sufficiently large. Thus for any fixed $`\varepsilon \in (0, 1/8)`$ and $n$ sufficiently large compared with $k$, any $`\varepsilon`$-approximate quantum-secure unitary $`k`$-design requires $`12t + 10 > k`$, i.e., $`t \ge \lceil (k - 10)/12 \rceil = \Omega(k)`$.

Combining the upper and lower bounds establishes $`\Omega(k) \le T^*(k, \varepsilon) \le O(k \log k)`$ uniformly in $n$ for fixed $`\varepsilon \in (0, 1/8)`$, answering PC-009809 in the affirmative. $\blacksquare$
