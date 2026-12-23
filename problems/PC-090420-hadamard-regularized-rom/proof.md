# Rigorous Asymptotic Bounds, Exact Subpolytope Limits, and Exact Finite-$`n`$ Certificates for the Regularized Robustness of Magic of the Hadamard Magic State (`PC-90420`)

## Executive Summary

For the single-qubit Hadamard magic state $`H = |h\rangle\langle h| = \frac{1}{2}\!\left(I + \frac{1}{\sqrt{2}}(X + Z)\right)`$, let $`\mathcal{R}(H^{\otimes n})`$ denote the robustness of magic over the full $`n`$-qubit pure stabilizer set $`\mathcal{S}_n`$ ($`|\mathcal{S}_n| = 2^n \prod_{k=1}^n (2^k + 1)`$), and let

$$
\mathcal{R}_{\mathrm{reg}}(H) := \lim_{n \to \infty} \mathcal{R}(H^{\otimes n})^{1/n} = \inf_{n \ge 1} \mathcal{R}(H^{\otimes n})^{1/n}
$$

be its regularized robustness of magic (`PC-90420`, `OpenRSI-Foundation/physics-commons#3509`). Since Howard and Campbell (2017) and Heinrich and Gross (2019), the rigorous bracket on $`\mathcal{R}_{\mathrm{reg}}(H)`$ stood at

$$
\frac{1 + \sqrt{2}}{2} \approx 1.2071067812 \;\le\; \mathcal{R}_{\mathrm{reg}}(H) \;\le\; (r_{24}^H)^{1/24} \approx 1.2860855834
$$

(gap width $`0.078979`$), alongside Heinrich–Gross's empirical fit $`1.2829 \pm 0.0017`$ for the Bell-product subpolytope $`Q_n^H`$.

We prove four main results that shrink the rigorous gap by a factor of **$`10.53\times`$ ($`90.51\%`$ reduction)** to width **$`0.007498`$**, settle the exact closed-form asymptotic limit of Heinrich–Gross's $`Q_n^H`$ (and all $`k`$-body entangled stabilizer block-product subpolytopes for $`k \le 8`$), and give the first exact closed-form $`\mathbb{Q}(\sqrt{2})`$ evaluations of $`\mathcal{R}(H^{\otimes 5})`$ and $`\mathcal{R}(H^{\otimes 6})`$:

1. **Theorem 1 (Universal Stabilizer-Code Second-Moment Bound & New Asymptotic Lower Bound — Pure Analytic Proof):** For every real $`u \ge 0`$, every integer $`n \ge 1`$, and every $`[[n, k]]`$ stabilizer code $`\mathcal{C}`$ ($`0 \le k \le n`$) with orthogonal projector $`\Pi_{\mathcal{C}}`$ ($`\operatorname{rank}\Pi_{\mathcal{C}} = 2^k`$), the operator $`M_u := I + u X + u Z = I + \sqrt{2}\,u\,U_H`$ satisfies

   ```math
   \Phi_u(\mathcal{C}) := \frac{1}{2^k} \operatorname{Tr}\!\left(\big(\Pi_{\mathcal{C}} M_u^{\otimes n} \Pi_{\mathcal{C}}\big)^2\right) \;\le\; \max\!\big((1 + u)^2,\; 1 + 2u^2\big)^n.
   ```

   Taking $`k = 0`$ (all pure stabilizer states $`\sigma \in \mathcal{S}_n`$) at the unique equilibrium $`u = 2`$ where $`(1+u)^2 = 1 + 2u^2 = 9`$ proves that $`W_n := 3^{-n}(I + 2X + 2Z)^{\otimes n}`$ is a valid dual witness for every $`n \ge 1`$, yielding the first universal asymptotic lower bound strictly surpassing Howard–Campbell (2017):

   ```math
   \mathcal{R}(H^{\otimes n}) \;\ge\; \left(\frac{1 + 2\sqrt{2}}{3}\right)^n \quad (\forall n \ge 1) \qquad \Longrightarrow \qquad \mathcal{R}_{\mathrm{reg}}(H) \;\ge\; \frac{1 + 2\sqrt{2}}{3} \;\approx\; 1.2761423749153967.
   ```

2. **Theorem 2 (Exact Closed-Form Asymptotic Limit of $`Q_n^H`$ via Gelfand Spectral Radius Theory & Exact Two-Square SOS Proof — Pure Analytic Proof):** Via a graded quotient commutative Banach algebra $`\mathcal{B} = \ell_1(\mathbb{Z}_{\ge 0}^4)/I`$ and Gelfand's spectral radius theorem, the exact asymptotic limit of Heinrich–Gross's Bell-product subpolytope bounds $`r_n^H`$ is

   ```math
   \lim_{n \to \infty} (r_n^H)^{1/n} \;=\; \max_{z \in \mathbb{C}} \frac{|1 + z|}{\max\!\left(\left|1 + \frac{z}{\sqrt{2}}\right|,\; \left|1 - \frac{z}{\sqrt{2}}\right|,\; \sqrt{|1 + z^2|},\; \sqrt{|1 - z^2|}\right)} \;=\; \alpha^*,
   ```

   where $`a^* \approx 1.90348751082097361057`$ is the unique positive root of $`3 a^3 - 2\sqrt{2}\,a^2 - 4 a - 2\sqrt{2} = 0`$ (equivalently, $`9 a^6 - 32 a^4 - 8 = 0`$, with exact Cardano radical $`(a^*)^2 = \frac{1}{27}\!\left(32 + \sqrt[3]{41516 + 756\sqrt{1137}} + \sqrt[3]{41516 - 756\sqrt{1137}}\right)`$), and

   ```math
   \alpha^* := \sqrt{\frac{1 + 2 a^* + 2(a^*)^2}{1 + \sqrt{2}\,a^* + (a^*)^2}} \;=\; \frac{\sqrt{(1 + a^*)^2 + (a^*)^2}}{\big(1 + 4(a^*)^4\big)^{1/4}} \;=\; 1.283640726946197978102576\dots
   ```

   whose square $`u = (\alpha^*)^2`$ has exact minimal polynomial $`3u^3 - 5u^2 + (85 - 60\sqrt{2})u - (51 - 36\sqrt{2}) = 0`$ over $`\mathbb{Q}(\sqrt{2})`$ and palindromic degree-6 minimal polynomial $`9u^6 - 30u^5 + 535u^4 - 1156u^3 + 535u^2 - 30u + 9 = 0`$ over $`\mathbb{Q}`$. Global optimality over all $`z = x + i y \in \mathbb{C}`$ is proved algebraically by a **zero-residual two-square sum-of-squares identity** in $`\mathbb{Q}(a^*)[x, y]`$. Consequently,

   ```math
   \mathcal{R}_{\mathrm{reg}}(H) \;\le\; \alpha^* \;\approx\; 1.2836407269461980,
   ```

   strictly improving $`(r_{24}^H)^{1/24} \approx 1.28608558`$ (and corroborated by independent exact $`\mathbb{Q}(\sqrt{2})`$ finite-$`n`$ certificates through $`n = 46`$, where $`(r_{46}^H)^{1/46} \approx 1.28426567`$).

3. **Theorem 3 (Block limits through eight sites).** For every $`2\le k\le8`$, the exact asymptotic cost using all stabilizer blocks of at most $`k`$ qubits is $`\alpha^*`$. The proof uses integer graph enumeration and rational enclosures. For arbitrary families the general formula is for the projected cost and includes the projective direction at infinity.

4. **Theorem 4 (Exact Closed-Form $`\mathbb{Q}(\sqrt{2})`$ Values for $`\mathcal{R}(H^{\otimes 5})`$ and $`\mathcal{R}(H^{\otimes 6})`$):** Extending Heinrich–Gross's exact closed forms ($`n \le 4`$) to $`n = 5`$ and $`n = 6`$ with explicit Pauli-generator primal realizations and exact $`\mathbb{Q}(\sqrt{2})`$ dual feasibility over all $`441`$ ($`n = 5`$) and $`2{,}766`$ ($`n = 6`$) stabilizer orbits:

   ```math
   \mathcal{R}(H^{\otimes 5}) = \frac{1075 + 1701\sqrt{2}}{944} \approx 3.687052192369316, \qquad \mathcal{R}(H^{\otimes 6}) = \frac{21804 + 26107\sqrt{2}}{12392} \approx 4.738934269922079.
   ```

Combining Theorems 1 and 2 gives the new rigorous asymptotic bracket:

$$
\mathbf{1.2761423749153967 \;\approx\; \frac{1 + 2\sqrt{2}}{3} \;\le\; \mathcal{R}_{\mathrm{reg}}(H) \;\le\; \alpha^* \;\approx\; 1.2836407269461980.}
$$

---

## 1. Preliminaries and Polynomial Formulation of the $`H`$-Projected Stabilizer Polytope

Let $`\mathcal{P}_n = \{I, X, Y, Z\}^{\otimes n}`$ be the unsigned $`n`$-qubit Pauli basis and $`\mathcal{P}_n^\pm = \{\pm P : P \in \mathcal{P}_n\}`$ the Hermitian signed Paulis. The Hadamard gate $`U_H = (X + Z)/\sqrt{2}`$ satisfies $`U_H^\dagger = U_H`$, $`U_H^2 = I`$, $`U_H X U_H = Z`$, $`U_H Z U_H = X`$, and $`U_H Y U_H = -Y`$, with $`+1`$ eigenstate $`|h\rangle = \cos(\pi/8)|0\rangle + \sin(\pi/8)|1\rangle`$ and density matrix $`H = |h\rangle\langle h| = \frac{1}{2}(I + U_H)`$.

The symmetry group $`G_H := \langle U_H \rangle^n \rtimes S_n`$ consists of all local Hadamard gates and qubit permutations; it fixes $`H^{\otimes n}`$ and preserves $`\mathcal{S}_n`$ (Heinrich–Gross 2019, Section 3.2). Averaging any Hermitian operator over $`G_H`$ annihilates every Pauli string containing at least one $`Y`$ and symmetrizes all $`Y`$-free Pauli strings of fixed Hamming weight $`r \in \{0, \dots, n\}`$. Consequently, the $`G_H`$-twirl $`\mathcal{T}_{G_H}(\rho)`$ lies in the $`(n+1)`$-dimensional subspace spanned by

$$
S_r := \sum_{\substack{A \subseteq \{1,\dots,n\} \\ |A| = r}} \bigotimes_{j \in A} U_H^{(j)} \otimes \bigotimes_{j \notin A} I^{(j)} \;=\; 2^{-r/2} \sum_{\substack{P \in \{I, X, Z\}^{\otimes n} \\ \mathrm{wt}(P) = r}} P \qquad (r = 0, 1, \dots, n).
$$

For any $`n`$-qubit operator $`\rho`$ (in particular any $`\sigma \in \mathcal{S}_n`$), define its **scaled partial signed weight-enumerator polynomial**

$$
P_\sigma(t) := \sum_{r=0}^n \operatorname{Tr}(S_r \sigma)\, t^r \;=\; \sum_{r=0}^n \frac{B_r^\pm(\sigma)}{2^{r/2}}\, t^r, \qquad B_r^\pm(\sigma) := \sum_{\substack{P \in \{I, X, Z\}^{\otimes n} \\ \mathrm{wt}(P) = r}} \operatorname{Tr}(P \sigma).
$$

**Proposition 1.1 (Operator Evaluation and Multiplicativity).**
1. For every $`z \in \mathbb{C}`$ and every $`n`$-qubit state $`\sigma`$,

   ```math
   P_\sigma(z) \;=\; \operatorname{Tr}\!\left((I + z U_H)^{\otimes n}\,\sigma\right) \;=\; \sum_{P \in \{I, X, Z\}^{\otimes n}} \left(\frac{z}{\sqrt{2}}\right)^{\mathrm{wt}(P)} \operatorname{Tr}(P \sigma).
   ```

2. For any states $`\sigma_1`$ on $`n_1`$ qubits and $`\sigma_2`$ on $`n_2`$ qubits, $`P_{\sigma_1 \otimes \sigma_2}(t) = P_{\sigma_1}(t)\, P_{\sigma_2}(t)`$.
3. For the Hadamard magic state, $`P_H(t) = 1 + t`$ and $`P_{H^{\otimes n}}(t) = (1 + t)^n`$.
4. The robustness of magic of $`H^{\otimes n}`$ equals the exact polynomial $`\ell_1`$-representation norm

   ```math
   \mathcal{R}(H^{\otimes n}) \;=\; \min \left\{ \sum_{\sigma \in \mathcal{S}_n} |c_\sigma| \;:\; \sum_{\sigma \in \mathcal{S}_n} c_\sigma P_\sigma(t) = (1 + t)^n \right\},
   ```

   and by convex duality, for every $`z \in \mathbb{C}`$,

   ```math
   \mathcal{R}(H^{\otimes n}) \;\ge\; \frac{|1 + z|^n}{\max_{\sigma \in \mathcal{S}_n} |P_\sigma(z)|}.
   ```

*Proof.* Expanding $`(I + z U_H)^{\otimes n} = \sum_{r=0}^n z^r S_r`$ gives (1); tensor product of traces gives (2); $`\operatorname{Tr}(U_H H) = 1`$ gives (3). Since $`\mathcal{T}_{G_H}`$ is linear, fixes $`H^{\otimes n}`$, maps $`\operatorname{conv}(\pm\mathcal{S}_n)`$ into itself, and $`\operatorname{Tr}(S_r \rho) = \operatorname{Tr}(S_r \mathcal{T}_{G_H}(\rho))`$, the $`G_H`$-symmetrization principle (Heinrich–Gross 2019, Section 3.2) yields the equality in (4). Finally, if $`\sum_\sigma c_\sigma P_\sigma(t) = (1+t)^n`$ with $`c_\sigma \in \mathbb{R}`$, evaluating at any $`z \in \mathbb{C}`$ and applying the triangle inequality yields $`|1 + z|^n = |\sum_\sigma c_\sigma P_\sigma(z)| \le (\sum_\sigma |c_\sigma|) \max_{\sigma \in \mathcal{S}_n} |P_\sigma(z)|`$ (equivalently, choosing $`\theta = -n\arg(1+z)`$, the real Hermitian witness $`W_n = M^{-1}\operatorname{Re}(e^{i\theta}(I + z U_H)^{\otimes n})`$ with $`M = \max_{\sigma \in \mathcal{S}_n}|P_\sigma(z)|`$ satisfies $`|\operatorname{Tr}(W_n \sigma)| \le 1`$ and $`\operatorname{Tr}(W_n H^{\otimes n}) = |1+z|^n / M`$). $`\square`$

For single-qubit and two-qubit stabilizer states, direct evaluation yields:
- $`|0\rangle, |+\rangle`$: $`P(t) = p_+(t) := 1 + \frac{t}{\sqrt{2}}`$;
- $`|1\rangle, |-\rangle`$: $`P(t) = p_-(t) := 1 - \frac{t}{\sqrt{2}}`$;
- $`|{\pm i}\rangle`$: $`P(t) = 1`$;
- $`|\Phi^+\rangle, (I \otimes U_H)|\Phi^+\rangle`$: $`P(t) = b_+(t) := 1 + t^2`$;
- $`|\Psi^-\rangle, (I \otimes U_H)|\Psi^-\rangle`$: $`P(t) = b_-(t) := 1 - t^2`$.

---

## 2. Theorem 1: Universal Stabilizer-Code Second-Moment Bound and New Asymptotic Lower Bound

Recall that an $`[[n, k]]`$ stabilizer code $`\mathcal{C} \subseteq (\mathbb{C}^2)^{\otimes n}`$ ($`0 \le k \le n`$) is the $`+1`$ joint eigenspace of an abelian subgroup $`S \subset \mathcal{P}_n^\pm`$ of order $`|S| = 2^{n-k}`$ not containing $`-I`$, with orthogonal projector $`\Pi_{\mathcal{C}} = 2^{-(n-k)} \sum_{g \in S} g`$ of rank $`2^k`$. When $`k = 0`$, $`\Pi_{\mathcal{C}} = \sigma \in \mathcal{S}_n`$ is a pure $`n`$-qubit stabilizer state; when $`k = n`$, $`S = \{I^{\otimes n}\}`$ and $`\Pi_{\mathcal{C}} = I_{2^n}`$.

**Theorem 1 (Universal Stabilizer-Code Second-Moment Bound).**
*For every real $`u \ge 0`$, let $`M_u := I + u X + u Z = I + \sqrt{2}\,u\,U_H`$, and set*

$$
C(u) := \max\!\big((1 + u)^2,\; 1 + 2u^2\big) \;=\; \begin{cases} (1 + u)^2 & \text{if } 0 \le u \le 2, \\ 1 + 2u^2 & \text{if } u \ge 2. \end{cases}
$$

*Then for every integer $`n \ge 0`$, every $`0 \le k \le n`$, and every $`[[n, k]]`$ stabilizer code $`\mathcal{C}`$,*

$$
\Phi_u(\mathcal{C}) := \frac{1}{2^k} \operatorname{Tr}\!\left(\big(\Pi_{\mathcal{C}}\, M_u^{\otimes n}\, \Pi_{\mathcal{C}}\big)^2\right) \;\le\; C(u)^n.
$$

*Proof.* We proceed by induction on $`n`$. For $`n = 0`$, $`k = 0`$ and $`\Phi_u(\mathbb{C}) = 1 = C(u)^0`$.

Assume $`n \ge 1`$ and that $`\Phi_u(\mathcal{C}') \le L := C(u)^{n-1}`$ holds for every $`[[n-1, k']]`$ stabilizer code $`\mathcal{C}'`$ ($`0 \le k' \le n - 1`$). Let $`\mathcal{C}`$ be any $`[[n, k]]`$ stabilizer code with stabilizer group $`S \subset \mathcal{P}_n^\pm`$ ($`|S| = 2^{n-k}`$, $`-I \notin S`$), and write $`A := M_u^{\otimes (n-1)}`$ (note $`A = A^\dagger`$).

Consider the group homomorphism $`\pi_1 : S \to \mathcal{P}_1 \cong \mathbb{F}_2^2`$ sending each $`s_P P_1 \otimes P_{2\dots n} \in S`$ to the unsigned first-qubit Pauli $`P_1 \in \{I, X, Y, Z\}`$. Since $`\pi_1(S)`$ is a subgroup of $`\mathbb{F}_2^2`$, its order is $`|\pi_1(S)| \in \{1, 2, 4\}`$. Let $`S_I := \{Q \in \mathcal{P}_{n-1}^\pm : I \otimes Q \in S\}`$ so that $`\ker(\pi_1) = I \otimes S_I`$ and $`|S_I| = |S| / |\pi_1(S)|`$.

**Case 1: $`|\pi_1(S)| = 1`$ ($`\pi_1(S) = \{I\}`$).**
Then $`|S_I| = 2^{n-k} = 2^{(n-1)-(k-1)}`$, so $`k \ge 1`$ and $`S_I`$ defines an $`[[n-1, k-1]]`$ stabilizer code $`\mathcal{C}_I`$ with $`\Pi_{\mathcal{C}} = I_2 \otimes \Pi_{\mathcal{C}_I}`$. Since $`\frac{1}{2}\operatorname{Tr}(M_u^2) = \frac{1}{2}\operatorname{Tr}((1+2u^2)I + 2u(X+Z)) = 1 + 2u^2`$,

$$
\Phi_u(\mathcal{C}) = \frac{1}{2^k} \operatorname{Tr}(M_u^2)\,\operatorname{Tr}\!\left((\Pi_{\mathcal{C}_I} A \Pi_{\mathcal{C}_I})^2\right) = (1 + 2u^2)\,\Phi_u(\mathcal{C}_I) \le (1 + 2u^2) L \le C(u)\, L = C(u)^n.
$$

**Case 2: $`|\pi_1(S)| = 2`$ ($`\pi_1(S) = \{I, P_1\}`$ for a unique $`P_1 \in \{X, Y, Z\}`$).**
Then $`|S_I| = 2^{n-k-1} = 2^{(n-1)-k}`$, so $`S_I`$ defines an $`[[n-1, k]]`$ stabilizer code $`\mathcal{C}_I`$. Choose an element $`P_1 \otimes g_1 \in S`$ (absorbing its $`\pm 1`$ sign into $`g_1 \in \mathcal{P}_{n-1}^\pm`$). Because $`S`$ is abelian with $`-I \notin S`$, $`g_1`$ commutes with $`S_I`$, $`g_1^2 = +I`$, and $`S = (I \otimes S_I) \sqcup (P_1 \otimes g_1 S_I)`$.

- **Subcase 2a ($`g_1 \in \pm S_I`$):** Then $`s P_1 \otimes I^{\otimes(n-1)} \in S`$ for some $`s \in \{\pm 1\}`$, so $`\Pi_{\mathcal{C}} = |\phi_1\rangle\langle \phi_1| \otimes \Pi_{\mathcal{C}_I}`$ where $`|\phi_1\rangle\langle \phi_1| = \frac{1}{2}(I + s P_1) \in \mathcal{S}_1`$. Because $`\langle \phi_1 | M_u | \phi_1 \rangle \in \{1 + u, 1 - u, 1\}`$ and $`(1 - u)^2, 1 \le (1 + u)^2`$ for all $`u \ge 0`$,

  ```math
  \Phi_u(\mathcal{C}) = \langle \phi_1 | M_u | \phi_1 \rangle^2 \, \Phi_u(\mathcal{C}_I) \le (1 + u)^2 L \le C(u)\,L = C(u)^n.
  ```

- **Subcase 2b ($`g_1 \notin \pm S_I`$):** Then $`S_+ := S_I \cup g_1 S_I`$ and $`S_- := S_I \cup (-g_1) S_I`$ are abelian stabilizer subgroups of $`\mathcal{P}_{n-1}^\pm`$ of size $`2^{n-k} = 2^{(n-1)-(k-1)}`$ not containing $`-I`$ (in particular $`k \ge 1`$). Let $`\mathcal{C}_+, \mathcal{C}_-`$ be the corresponding $`[[n-1, k-1]]`$ codes, with projectors $`\Pi_{\mathcal{C}_\pm} = \frac{I \pm g_1}{2}\Pi_{\mathcal{C}_I}`$ satisfying $`\Pi_{\mathcal{C}_+}\Pi_{\mathcal{C}_-} = 0`$ and $`\Pi_{\mathcal{C}_+} + \Pi_{\mathcal{C}_-} = \Pi_{\mathcal{C}_I}`$. Then

  ```math
  \Pi_{\mathcal{C}} = \frac{I + P_1 \otimes g_1}{2}(I_2 \otimes \Pi_{\mathcal{C}_I}) = |e_+\rangle\langle e_+| \otimes \Pi_{\mathcal{C}_+} + |e_-\rangle\langle e_-| \otimes \Pi_{\mathcal{C}_-},
  ```

  where $`|e_\pm\rangle`$ are the $`\pm 1`$ eigenstates of $`P_1`$. Writing $`\alpha_\pm := \langle e_\pm | M_u | e_\pm \rangle \in \mathbb{R}`$ and $`\beta := \langle e_+ | M_u | e_- \rangle \in \mathbb{C}`$, expanding the $`2 \times 2`$ block matrix $`\Pi_{\mathcal{C}}(M_u \otimes A)\Pi_{\mathcal{C}}`$ yields

  ```math
  \Phi_u(\mathcal{C}) = \frac{\alpha_+^2}{2} X_+ + \frac{\alpha_-^2}{2} X_- + |\beta|^2 X_{\mathrm{off}},
  ```

  where $`X_\pm := \Phi_u(\mathcal{C}_\pm) \in [0, L]`$ by induction and $`X_{\mathrm{off}} := 2^{-(k-1)}\operatorname{Tr}(\Pi_{\mathcal{C}_+} A \Pi_{\mathcal{C}_-} A) = 2^{-(k-1)}\|\Pi_{\mathcal{C}_+} A \Pi_{\mathcal{C}_-}\|_F^2 \ge 0`$ (using $`A = A^\dagger`$). On the other hand, expanding $`\Pi_{\mathcal{C}_I} = \Pi_{\mathcal{C}_+} + \Pi_{\mathcal{C}_-}`$ in $`\Phi_u(\mathcal{C}_I) \le L`$ gives the exact identity

  ```math
  \Phi_u(\mathcal{C}_I) = \frac{1}{2} X_+ + \frac{1}{2} X_- + X_{\mathrm{off}} \le L \quad \Longrightarrow \quad X_{\mathrm{off}} \le L - \frac{1}{2} X_+ - \frac{1}{2} X_-.
  ```

  Substituting this bound into $`\Phi_u(\mathcal{C})`$ gives

  ```math
  \Phi_u(\mathcal{C}) \;\le\; \frac{\alpha_+^2 - |\beta|^2}{2} X_+ + \frac{\alpha_-^2 - |\beta|^2}{2} X_- + |\beta|^2 L.
  ```

  We verify both choices of $`P_1`$:
  - *If $`P_1 \in \{X, Z\}`$:* $`\alpha_+ = 1 + u`$, $`\alpha_- = 1 - u`$, $`|\beta|^2 = u^2`$, so $`\frac{\alpha_+^2 - |\beta|^2}{2} = \frac{1 + 2u}{2} > 0`$ and $`\frac{\alpha_-^2 - |\beta|^2}{2} = \frac{1 - 2u}{2}`$.
    - For $`0 \le u \le \frac{1}{2}`$: $`\frac{1 - 2u}{2} \ge 0`$, so using $`X_+, X_- \le L`$ gives $`\Phi_u(\mathcal{C}) \le (1 + u^2) L \le (1 + u)^2 L \le C(u) L`$.
    - For $`u > \frac{1}{2}`$: $`\frac{1 - 2u}{2} < 0`$, so using $`X_+ \le L`$ and $`X_- \ge 0`$ gives $`\Phi_u(\mathcal{C}) \le \left(\frac{1}{2} + u + u^2\right) L`$. Since $`(1+u)^2 - (\frac{1}{2}+u+u^2) = \frac{1}{2} + u > 0`$ and $`(1+2u^2) - (\frac{1}{2}+u+u^2) = (u - \frac{1}{2})^2 + \frac{1}{4} > 0`$, we have $`\frac{1}{2} + u + u^2 < C(u)`$ for every $`u \ge 0`$.
  - *If $`P_1 = Y`$:* $`\alpha_+ = \alpha_- = 1`$ and $`|\beta|^2 = 2u^2`$, so $`\frac{\alpha_\pm^2 - |\beta|^2}{2} = \frac{1 - 2u^2}{2}`$.
    - For $`0 \le u \le \frac{1}{\sqrt{2}}`$: $`\frac{1 - 2u^2}{2} \ge 0`$, so using $`X_+, X_- \le L`$ gives $`\Phi_u(\mathcal{C}) \le ((1 - 2u^2) + 2u^2) L = L \le C(u) L`$.
    - For $`u > \frac{1}{\sqrt{2}}`$: $`\frac{1 - 2u^2}{2} < 0`$, so using $`X_+, X_- \ge 0`$ gives $`\Phi_u(\mathcal{C}) \le 2u^2 L < (1 + 2u^2) L \le C(u) L`$.

**Case 3: $`|\pi_1(S)| = 4`$ ($`\pi_1(S) = \{I, X, Y, Z\}`$).**
Then $`|S_I| = 2^{n-k-2} = 2^{(n-1)-(k+1)}`$, so $`S_I`$ defines an $`[[n-1, k+1]]`$ stabilizer code $`\mathcal{C}_I`$ of dimension $`2^{k+1}`$ (necessarily $`k + 1 \le n - 1`$). Pick $`X \otimes g_X \in S`$ and $`Z \otimes g_Z \in S`$ (with signs absorbed into $`g_X, g_Z \in \mathcal{P}_{n-1}^\pm`$). Since $`X \otimes g_X`$ and $`Z \otimes g_Z`$ commute while $`X Z = -Z X`$, the operators $`g_X, g_Z`$ commute with $`S_I`$, square to $`+I`$, and anticommute: $`g_X g_Z = -g_Z g_X`$. Setting $`g_Y := -i g_X g_Z \in \mathcal{P}_{n-1}^\pm`$, we have $`Y \otimes g_Y = (X \otimes g_X)(Z \otimes g_Z) \in S`$, and the triple $`(\bar{X}, \bar{Y}, \bar{Z}) := (g_X, -g_Y, g_Z)`$ satisfies the standard single-qubit Pauli algebra on $`\mathcal{C}_I`$, inducing an isometric tensor decomposition $`\mathcal{C}_I \cong \mathbb{C}^2_{\mathrm{anc}} \otimes \mathbb{C}^{2^k}_{\mathrm{log}}`$ in which

$$
\Pi_{\mathcal{C}} = \frac{I \otimes I + X \otimes \bar{X} - Y \otimes \bar{Y} + Z \otimes \bar{Z}}{4}\,(I_2 \otimes \Pi_{\mathcal{C}_I}) = |\Phi^+\rangle\langle \Phi^+|_{1,\mathrm{anc}} \otimes I_{\mathrm{log}}.
$$

Decompose the Hermitian operator $`\Pi_{\mathcal{C}_I} A \Pi_{\mathcal{C}_I}`$ in this tensor product as

$$
\Pi_{\mathcal{C}_I} A \Pi_{\mathcal{C}_I} = \bar{I}_{\mathrm{anc}} \otimes A_I + \bar{X}_{\mathrm{anc}} \otimes A_X + \bar{Y}_{\mathrm{anc}} \otimes A_Y + \bar{Z}_{\mathrm{anc}} \otimes A_Z,
$$

where $`A_I, A_X, A_Y, A_Z`$ are $`2^k \times 2^k`$ Hermitian matrices. By orthogonality of the Pauli basis ($`\operatorname{Tr}(\bar{P}\bar{Q}) = 2\delta_{P,Q}`$) and the induction hypothesis on the $`[[n-1, k+1]]`$ code $`\mathcal{C}_I`$,

$$
\Phi_u(\mathcal{C}_I) = \frac{1}{2^{k+1}} \operatorname{Tr}\!\left((\Pi_{\mathcal{C}_I} A \Pi_{\mathcal{C}_I})^2\right) = \frac{1}{2^k} \Big(\|A_I\|_F^2 + \|A_X\|_F^2 + \|A_Y\|_F^2 + \|A_Z\|_F^2\Big) \le L.
$$

Because $`\langle \Phi^+ | (I \otimes \bar{P}) | \Phi^+ \rangle = \delta_{P,I}`$, $`\langle \Phi^+ | (X \otimes \bar{P}) | \Phi^+ \rangle = \delta_{P,X}`$, and $`\langle \Phi^+ | (Z \otimes \bar{P}) | \Phi^+ \rangle = \delta_{P,Z}`$, projecting $`M_u \otimes A = (I + u X + u Z) \otimes A`$ onto $`\mathcal{C}`$ gives

$$
\Pi_{\mathcal{C}} (M_u \otimes A) \Pi_{\mathcal{C}} = |\Phi^+\rangle\langle \Phi^+|_{1,\mathrm{anc}} \otimes (A_I + u A_X + u A_Z).
$$

Applying the triangle inequality and Cauchy–Schwarz to the Frobenius norm yields
\begin{align*}
\Phi_u(\mathcal{C}) &= \frac{1}{2^k} \|A_I + u A_X + u A_Z\|_F^2 \;\le\; \frac{1}{2^k} \big(\|A_I\|_F + u \|A_X\|_F + u \|A_Z\|_F\big)^2 \\
&\le (1 + u^2 + u^2)\,\frac{1}{2^k}\big(\|A_I\|_F^2 + \|A_X\|_F^2 + \|A_Z\|_F^2\big) \\
&\le (1 + 2u^2)\,\Phi_u(\mathcal{C}_I) \;\le\; (1 + 2u^2)\,L \;\le\; C(u)\,L = C(u)^n.
\end{align*}
This completes the induction in all cases. $`\square`$

**Corollary 1.1 (Exact Real-Axis Stabilizer Envelope and Universal RoM Lower Bound).**
1. Taking $`k = 0`$ ($`\Pi_{\mathcal{C}} = \sigma \in \mathcal{S}_n`$) in Theorem 1 and noting that $`P_\sigma(-x) = P_{(Y^{\otimes n}\sigma Y^{\otimes n})}(x)`$ (since $`Y X Y = -X`$ and $`Y Z Y = -Z`$ is a Clifford unitary preserving $`\mathcal{S}_n`$), every $`x \in \mathbb{R}`$, $`n \ge 1`$, and $`\sigma \in \mathcal{S}_n`$ satisfy

   ```math
   \left|P_\sigma(x)\right| \;=\; \left|\operatorname{Tr}\!\left((I + x U_H)^{\otimes n} \sigma\right)\right| \;\le\; \begin{cases} \left(1 + \frac{|x|}{\sqrt{2}}\right)^n & \text{if } |x| \le 2\sqrt{2}, \\[4pt] (1 + x^2)^{n/2} & \text{if } |x| \ge 2\sqrt{2}. \end{cases}
   ```

   This bound is exact for every real $`x`$: attained on $`|0\rangle^{\otimes n}`$ for $`|x| \le 2\sqrt{2}`$ and on $`|\Phi^+\rangle^{\otimes n/2}`$ (for even $`n`$) for $`|x| \ge 2\sqrt{2}`$.
2. Setting $`u = 2`$ ($`x = 2\sqrt{2}`$, where $`C(2) = 9`$), the Hermitian witness $`W_n := 3^{-n}(I + 2X + 2Z)^{\otimes n}`$ satisfies $`|\operatorname{Tr}(W_n \sigma)| \le 1`$ for every $`\sigma \in \mathcal{S}_n`$ and $`\operatorname{Tr}(W_n H^{\otimes n}) = \left(\frac{1 + 2\sqrt{2}}{3}\right)^n`$. Consequently,

   ```math
   \mathcal{R}(H^{\otimes n}) \;\ge\; \left(\frac{1 + 2\sqrt{2}}{3}\right)^n \quad (\forall n \ge 1), \qquad \mathcal{R}_{\mathrm{reg}}(H) \;\ge\; \frac{1 + 2\sqrt{2}}{3} \;\approx\; 1.2761423749153967.
   ```

*Remark 1.2 (Sharpness Within the Real Axis and Code Second-Moment Hierarchy).* On the real axis, $`\frac{1 + |x|}{\max(1 + |x|/\sqrt{2}, \sqrt{1+x^2})}`$ is strictly increasing on $`[0, 2\sqrt{2}]`$ and strictly decreasing on $`[2\sqrt{2}, \infty)`$, so $`x = 2\sqrt{2}`$ is its unique global maximum. Furthermore, numerical optimization over all $`H`$-symmetric 2-qubit and 3-qubit Hermitian operators $`W_b`$ (including $`Y`$-even terms) subject to $`\Phi_{W_b}(\mathcal{C}) \le \Lambda`$ across all $`[[b, k]]`$ stabilizer codes confirms that $`M_2^{\otimes b}`$ is the unique global optimum of the Hermitian code-second-moment hierarchy, achieving exact simultaneous equilibrium $`\Phi(C) = 9^b`$ across all $`k = 0, \dots, b`$.

*Remark 1.3 (Imaginary-Axis Unitarity Bound).* For any $`y \in \mathbb{R}`$, $`(I + i y U_H)^\dagger(I + i y U_H) = (1 + y^2)I`$, so $`(1 + y^2)^{-1/2}(I + i y U_H)`$ is unitary and therefore $`|P_\sigma(i y)| \le (1 + y^2)^{n/2}`$ holds for every quantum state $`\sigma`$ (attained on $`|\Psi^-\rangle^{\otimes n/2}`$). Although this gives exact boundary bounds on the entire boundary $`\partial Q_1`$ of the first quadrant $`Q_1 = \{\operatorname{Re} z \ge 0, \operatorname{Im} z \ge 0\}`$, the harmonic extension of $`\log d_Q|_{\partial Q_1}`$ bends upward at the convex corner $`z = 2\sqrt{2}`$ and cannot surpass $`\frac{1 + 2\sqrt{2}}{3}`$ in the interior of $`Q_1`$.

---

## 3. Theorem 2: Exact Closed-Form Asymptotic Limit of $`Q_n^H`$ via Gelfand Theory and Exact Two-Square SOS Proof

Recall Heinrich–Gross's (2019, Section 4.2) Bell-product subpolytope $`Q_n^H \subset \operatorname{conv}(\mathcal{S}_n)`$, whose $`H`$-projected vertices are the degree-$`n`$ polynomials

$$
b_+(t)^i b_-(t)^j p_\pm(t)^{n - 2i - 2j} = (1 + t^2)^i (1 - t^2)^j \left(1 \pm \frac{t}{\sqrt{2}}\right)^{n - 2i - 2j}, \qquad i, j \ge 0,\; 2i + 2j \le n,
$$

with optimal $`\ell_1`$-norm $`r_n^H := \min\left\{\sum_{v} |c_v| : \sum_{v \in W_n^H} c_v P_v(t) = (1 + t)^n\right\} \ge \mathcal{R}(H^{\otimes n})`$.

**Lemma 2.1 (Convex Closure Under Mixed Single-Qubit Products).**
Allowing mixed single-qubit products $`b_+^i b_-^j p_+^k p_-^\ell`$ ($`2i + 2j + k + \ell = n`$) does not change $`r_n^H`$.

*Proof.* Observe the exact convex identity

$$
p_+(t)\, p_-(t) = 1 - \frac{1}{2} t^2 = \frac{1}{4}(1 + t^2) + \frac{3}{4}(1 - t^2) = \frac{1}{4} b_+(t) + \frac{3}{4} b_-(t),
$$

with positive weights summing to $`1`$. Inducting on $`\min(k, \ell)`$, every polynomial $`b_+^i b_-^j p_+^k p_-^\ell`$ is a convex combination of vertices in $`W_n^H`$, so $`\operatorname{conv}(\pm\{b_+^i b_-^j p_+^k p_-^\ell : 2i+2j+k+\ell = n\}) = \operatorname{conv}(\pm W_n^H)`$. $`\square`$

**Theorem 2.2 (Gelfand Banach-Algebra Formula for $`\lim_{n \to \infty} (r_n^H)^{1/n}`$).**

$$
\lim_{n \to \infty} (r_n^H)^{1/n} \;=\; \max_{z \in \mathbb{C}} \alpha_Q(z), \qquad \alpha_Q(z) := \frac{|1 + z|}{d_Q(z)},
$$

where $`d_Q(z) := \max\!\left(\left|1 + \frac{z}{\sqrt{2}}\right|,\; \left|1 - \frac{z}{\sqrt{2}}\right|,\; \sqrt{|1 + z^2|},\; \sqrt{|1 - z^2|}\right)`$.

*Proof.* Let $`A_0 := \ell_1(\mathbb{Z}_{\ge 0}^4)`$ be the complex commutative unital Banach algebra of absolutely summable formal power series $`f = \sum_{\alpha \in \mathbb{Z}_{\ge 0}^4} f_\alpha x_1^{\alpha_1} x_2^{\alpha_2} y_1^{\alpha_3} y_2^{\alpha_4}`$ with $`\|f\|_1 := \sum_\alpha |f_\alpha| < \infty`$ and convolution multiplication. Assign the homogeneous grading $`\deg(x_1) = \deg(x_2) = 1`$, $`\deg(y_1) = \deg(y_2) = 2`$, and let $`\Pi_n : A_0 \to A_{0,n}`$ be the projection onto the finite-dimensional subspace $`A_{0,n}`$ of homogeneous polynomials of weighted degree $`n`$; clearly $`\|\Pi_n(f)\|_1 \le \|f\|_1`$.

Consider the degree-preserving algebra homomorphism $`\phi : \mathbb{C}[x_1, x_2, y_1, y_2] \to \mathbb{C}[w, u]`$ defined by

$$
\phi(x_1) = w + \frac{u}{\sqrt{2}}, \qquad \phi(x_2) = w - \frac{u}{\sqrt{2}}, \qquad \phi(y_1) = w^2 + u^2, \qquad \phi(y_2) = w^2 - u^2.
$$

Because $`w = \frac{x_1 + x_2}{2}`$ and $`u = \frac{x_1 - x_2}{\sqrt{2}}`$, the restriction of $`\phi`$ to $`\mathbb{C}[x_1, x_2]`$ is an isomorphism onto $`\mathbb{C}[w, u]`$, and eliminating $`y_1, y_2`$ shows that $`I_{\mathrm{alg}} := \ker(\phi)`$ is the homogeneous ideal generated by the two degree-$`2`$ relations

$$
r_1 := y_1 - \left(\frac{3}{4} x_1^2 - \frac{1}{2} x_1 x_2 + \frac{3}{4} x_2^2\right), \qquad r_2 := y_2 - \left(-\frac{1}{4} x_1^2 + \frac{3}{2} x_1 x_2 - \frac{1}{4} x_2^2\right).
$$

Let $`I := \overline{I_{\mathrm{alg}}} \subset A_0`$ be the norm-closure of $`I_{\mathrm{alg}}`$. Since the contractive character $`(x_1, x_2, y_1, y_2) \mapsto (0,0,0,0)`$ vanishes on $`I_{\mathrm{alg}}`$ and maps $`1 \mapsto 1`$, $`I`$ is a proper closed ideal, so $`\mathcal{B} := A_0 / I`$ is a commutative unital Banach algebra under the quotient norm $`\|[f]\|_{\mathcal{B}} = \inf_{g \in I} \|f + g\|_1`$.

Set $`h := \frac{1 + \sqrt{2}}{2} x_1 + \frac{1 - \sqrt{2}}{2} x_2 \in A_{0,1}`$, so that $`\phi(h) = w + u`$ and $`\phi(h^n) = (w + u)^n`$. We claim that $`\|[h]^n\|_{\mathcal{B}} = r_n^H`$ for every $`n \ge 1`$:
- Because $`I_{\mathrm{alg}}`$ is generated by homogeneous elements, $`\Pi_n(I_{\mathrm{alg}}) = I_{\mathrm{alg}} \cap A_{0,n}`$, which is a finite-dimensional (hence closed) subspace of $`A_{0,n}`$. By continuity of $`\Pi_n`$, $`\Pi_n(I) = \Pi_n(\overline{I_{\mathrm{alg}}}) \subseteq \overline{\Pi_n(I_{\mathrm{alg}})} = I_{\mathrm{alg}} \cap A_{0,n}`$.
- Therefore, for every $`g \in I`$, $`\|h^n + g\|_1 \ge \|\Pi_n(h^n + g)\|_1 = \|h^n + \Pi_n(g)\|_1 \ge \inf_{q \in I_{\mathrm{alg}} \cap A_{0,n}} \|h^n + q\|_1`$. Since $`I_{\mathrm{alg}} \cap A_{0,n} \subseteq I`$, equality holds:

  ```math
  \|[h]^n\|_{\mathcal{B}} = \inf \left\{ \sum_{2i+2j+k+\ell = n} |c_{i,j,k,\ell}| \;:\; c_{i,j,k,\ell} \in \mathbb{C},\;\; \sum c_{i,j,k,\ell}\, b_+^i b_-^j p_+^k p_-^\ell = (1 + t)^n \right\}.
  ```

- Because $`(1+t)^n`$ and all $`b_\pm, p_\pm`$ have real coefficients, replacing $`c_{i,j,k,\ell}`$ by $`\operatorname{Re}(c_{i,j,k,\ell})`$ preserves the polynomial identity and cannot increase $`\sum |c_{i,j,k,\ell}|`$. Combined with Lemma 2.1, this yields $`\|[h]^n\|_{\mathcal{B}} = r_n^H`$ identically.

By Gelfand's spectral radius formula for commutative unital Banach algebras,

$$
\lim_{n \to \infty} (r_n^H)^{1/n} \;=\; \lim_{n \to \infty} \|[h]^n\|_{\mathcal{B}}^{1/n} \;=\; \max_{\chi \in \Delta(\mathcal{B})} |\chi([h])|,
$$

where $`\Delta(\mathcal{B})`$ is the Gelfand spectrum (space of nonzero complex algebra homomorphisms $`\chi : \mathcal{B} \to \mathbb{C}`$). Pullback along $`A_0 \to \mathcal{B}`$ identifies $`\Delta(\mathcal{B})`$ with the set of characters $`\tilde{\chi} \in \Delta(A_0)`$ vanishing on $`I = \overline{I_{\mathrm{alg}}}`$ (equivalently, vanishing on $`r_1`$ and $`r_2`$). Since $`\Delta(\ell_1(\mathbb{Z}_{\ge 0}^4)) = \overline{\mathbb{D}}^4`$ via $`\tilde{\chi} \mapsto (\tilde{\chi}(x_1), \tilde{\chi}(x_2), \tilde{\chi}(y_1), \tilde{\chi}(y_2))`$, setting $`w = \frac{\tilde{\chi}(x_1) + \tilde{\chi}(x_2)}{2}`$ and $`u = \frac{\tilde{\chi}(x_1) - \tilde{\chi}(x_2)}{\sqrt{2}}`$ identifies $`\Delta(\mathcal{B})`$ with

$$
\left\{ (w, u) \in \mathbb{C}^2 \;:\; \left|w + \frac{u}{\sqrt{2}}\right| \le 1,\;\; \left|w - \frac{u}{\sqrt{2}}\right| \le 1,\;\; |w^2 + u^2| \le 1,\;\; |w^2 - u^2| \le 1 \right\},
$$

and $`\chi([h]) = w + u`$. When $`w = 0`$, the constraints force $`|u| \le 1`$, giving $`|w + u| \le 1 = \alpha_Q(0) < \alpha_Q(2\sqrt{2})`$ (indeed $`\alpha_Q(2\sqrt{2}) = \frac{1+2\sqrt{2}}{3} > 1`$). When $`w \neq 0`$, setting $`z := u/w \in \mathbb{C}`$ scales the constraints to $`|w|\, d_Q(z) \le 1`$, so the maximum over $`w`$ for fixed $`z`$ is $`|1 + z|/d_Q(z) = \alpha_Q(z)`$ (and $`\lim_{|z|\to\infty} \alpha_Q(z) = 1`$, so the supremum is attained on $`\mathbb{C}`$). $`\square`$

**Theorem 2.3 (Exact Algebraic Evaluation and Two-Square SOS Global Optimality).**
Let $`a^* \approx 1.90348751082097361057`$ be the unique positive real root of

$$
3 a^3 - 2\sqrt{2}\,a^2 - 4 a - 2\sqrt{2} = 0,
$$

and set $`z^* := a^*(1 + i)`$, $`d^* := |1 + z^*/\sqrt{2}| = (1 + 4(a^*)^4)^{1/4}`$, and $`\alpha^* := |1 + z^*|/d^*`$. Then:
1. *(Minimal polynomials and Cardano closed form)* The minimal polynomial of $`a^*`$ over $`\mathbb{Q}`$ is $`9 a^6 - 32 a^4 - 8 = 0`$, with exact radical solution

   ```math
   (a^*)^2 = \frac{1}{27}\left(32 + \sqrt[3]{41516 + 756\sqrt{1137}} + \sqrt[3]{41516 - 756\sqrt{1137}}\right).
   ```

   Moreover, $`\sqrt{2} = \frac{3(a^*)^3 - 4a^*}{2((a^*)^2 + 1)} = -\frac{9}{14}(a^*)^5 + \frac{41}{14}(a^*)^3 - \frac{10}{7} a^* \in \mathbb{Q}(a^*)`$. Setting $`u := (\alpha^*)^2 = \frac{1 + 2a^* + 2(a^*)^2}{1 + \sqrt{2}\,a^* + (a^*)^2}`$, the minimal polynomial of $`u`$ over $`\mathbb{Q}(\sqrt{2})`$ is

   ```math
   3 u^3 - 5 u^2 + (85 - 60\sqrt{2})\,u - (51 - 36\sqrt{2}) = 0,
   ```

   and its minimal polynomial over $`\mathbb{Q}`$ is the palindromic sextic

   ```math
   9 u^6 - 30 u^5 + 535 u^4 - 1156 u^3 + 535 u^2 - 30 u + 9 = 0.
   ```

2. *(Exact two-square SOS proof of global optimality)* There exist explicit positive algebraic constants $`\lambda_1, \lambda_+, \lambda_-, A, q_0 \in \mathbb{Q}(a^*)`$ with $`\lambda_1 + \lambda_+ + \lambda_- = 1`$ and $`\beta_1, \beta_0 \in \mathbb{Q}(a^*)`$ such that for every $`z = x + i y \in \mathbb{C}`$,

   ```math
   H(x, y) := (\alpha^*)^4\!\left(\lambda_1 \left|1 + \frac{z}{\sqrt{2}}\right|^4 + \lambda_+ |1 + z^2|^2 + \lambda_- |1 - z^2|^2\right) - |1 + z|^4 \;=\; A\!\left(x^2 + y^2 + \beta_1 x + \beta_0\right)^2 + q_0 (x - a^*)^2 \;\ge\; 0.
   ```

   Consequently, $`\max_{z \in \mathbb{C}} \alpha_Q(z) = \alpha^* = 1.283640726946197978102576\dots`$, attained uniquely at $`z = a^*(1 \pm i)`$.

*Proof.*
*(1)* Isolating $`\sqrt{2}`$ in $`3a^3 - 4a = 2\sqrt{2}(a^2 + 1)`$ and squaring gives $`(3a^3 - 4a)^2 - 8(a^2+1)^2 = 9a^6 - 32a^4 - 8 = 0`$ (the $`a^2`$ terms cancel identically). Letting $`s = (a^*)^2`$ and $`t = 27 s - 32`$ gives the depressed cubic $`t^3 - 3072 t - 83032 = 0`$, whose Cardano discriminant is $`(83032/2)^2 - (3072/3)^3 = 41516^2 - 1024^3 = 649836432 = 756^2 \cdot 1137 > 0`$, proving uniqueness of the positive real root and yielding the stated radical formula. Since $`9s^3 - 32s^2 - 8`$ has $`f(3) = -53 < 0 < 56 = f(4)`$ and $`f'(s) = s(27s - 64) > 0`$ for $`s > 64/27`$, $`a^* \in (\sqrt{3}, 2)`$ is unique. At $`z^* = a^*(1+i)`$, $`(z^*)^2 = 2i(a^*)^2`$ is purely imaginary, so $`|1 + (z^*)^2|^2 = |1 - (z^*)^2|^2 = 1 + 4(a^*)^4`$, while $`|1 + z^*/\sqrt{2}|^4 = (1 + \sqrt{2}\,a^* + (a^*)^2)^2 = 1 + 4(a^*)^4 - a^*(3(a^*)^3 - 2\sqrt{2}(a^*)^2 - 4a^* - 2\sqrt{2}) = 1 + 4(a^*)^4`$; thus all three denominators tie at $`d^*`$. Computing the resultant of $`3a^3 - 2\sqrt{2}a^2 - 4a - 2\sqrt{2}`$ and $`u(1+\sqrt{2}a+a^2) - (1+2a+2a^2)`$ with respect to $`a`$ yields the exact minimal polynomials of $`u = (\alpha^*)^2`$ over $`\mathbb{Q}(\sqrt{2})`$ and $`\mathbb{Q}`$ (verified identically in $`\mathbb{Q}(a^*)`$ by `verify_all.py`).

*(2)* Let $`F_1(x, y) := |1 + z/\sqrt{2}|^4 = \big((1 + x/\sqrt{2})^2 + y^2/2\big)^2`$, $`F_+(x, y) := |1 + z^2|^2`$, $`F_-(x, y) := |1 - z^2|^2`$, and $`G(x, y) := |1 + z|^4`$. Requiring the KKT stationarity conditions $`\lambda_1 + \lambda_+ + \lambda_- = 1`$ and $`\nabla H(a^*, a^*) = (0, 0)`$ yields a nonsingular $`3 \times 3`$ linear system over $`\mathbb{Q}(a^*)`$ with exact solution:
\begin{align*}
\lambda_1 &= \frac{1845}{2653}(a^*)^5 - \frac{14101}{5306}(a^*)^3 + \frac{2350}{2653} a^* \approx 0.735722770260 > 0, \\
\lambda_+ &= -\frac{675}{21224}(a^*)^5 + \frac{3453}{21224}(a^*)^3 - \frac{156}{2653} a^* \approx 0.215398053035 > 0, \\
\lambda_- &= 1 - \lambda_1 - \lambda_+ = -\frac{14085}{21224}(a^*)^5 + \frac{52951}{21224}(a^*)^3 - \frac{2194}{2653} a^* + 1 \approx 0.048879176705 > 0.
\end{align*}
Since $`F_1, F_+, F_-, G`$ are even in $`y`$ of total degree $`4`$ with purely radial leading quartic part $`\left(\frac{1}{4}\lambda_1 + \lambda_+ + \lambda_-\right)(\alpha^*)^4(x^2+y^2)^2 - (x^2+y^2)^2 = A(x^2+y^2)^2`$, expanding $`H(x, y) = A y^4 + B(x) y^2 + C(x)`$ in $`\mathbb{Q}(a^*)[x, y]`$ yields

$$
A = -\frac{6115}{10612}(a^*)^5 + \frac{14103}{5306}(a^*)^4 + \frac{930775}{191016}(a^*)^3 - \frac{20738}{2653}(a^*)^2 - \frac{473765}{47754} a^* - \frac{159424}{23877} \approx 0.216896045633 > 0,
$$

with $`B(x)/(2A) = x^2 + \beta_1 x + \beta_0`$ ($`\beta_2 = 1`$ identically!). Remarkably, completing the square in $`y^2`$ eliminates not only the $`x^4`$ term but also the $`x^3`$ term identically in $`\mathbb{Q}(a^*)`$, leaving

$$
H(x, y) - A\big(y^2 + x^2 + \beta_1 x + \beta_0\big)^2 \;\equiv\; q_0 (x - a^*)^2
$$

with zero polynomial residual over $`\mathbb{Q}(a^*)`$, where $`q_0 \approx 0.211810840434 > 0`$ (all exact rational coefficients in $`\mathbb{Q}(a^*)`$ and certified outward-rounded positivity intervals are verified automatically by `verify_all.py`).

Because $`\lambda_1, \lambda_+, \lambda_- > 0`$ sum to $`1`$, for every $`z = x + i y \in \mathbb{C}`$,

$$
|1 + z|^4 = G(x, y) \le (\alpha^*)^4 \big(\lambda_1 F_1 + \lambda_+ F_+ + \lambda_- F_-\big) \le (\alpha^*)^4 \max(F_1, F_+, F_-) \le (\alpha^*)^4 d_Q(z)^4,
$$

so $`\alpha_Q(z) \le \alpha^*`$. Equality requires both squares to vanish, i.e., $`x = a^*`$ and $`y^2 = -(a^*)^2 - \beta_1 a^* - \beta_0 = (a^*)^2`$ (verified identically in $`\mathbb{Q}(a^*)`$), giving the unique maximizers $`z = a^*(1 \pm i)`$. $`\square`$

**Corollary 2.4 (Improved Rigorous Upper Bound on $`\mathcal{R}_{\mathrm{reg}}(H)`$).**
Since $`\mathcal{R}(H^{\otimes n}) \le r_n^H`$ for every $`n \ge 1`$, Theorems 2.2 and 2.3 yield

$$
\mathcal{R}_{\mathrm{reg}}(H) \;\le\; \lim_{n \to \infty} (r_n^H)^{1/n} \;=\; \alpha^* \;=\; 1.283640726946197978102576\dots
$$

Independently of Gelfand's theorem, exact zero-residual $`\mathbb{Q}(\sqrt{2})`$ finite-$`n`$ primal decompositions in $`Q_n^H`$ verified in `verify_all.py` directly certify:
- $`(r_{32}^H)^{1/32} \le 1.285141963630`$ ($`r_{32}^H / (\alpha^*)^{32} \approx 1.038111`$),
- $`(r_{40}^H)^{1/40} \le 1.284468132304`$ ($`r_{40}^H / (\alpha^*)^{40} \approx 1.026110`$),
- $`(r_{46}^H)^{1/46} \le 1.284265669447`$ ($`r_{46}^H / (\alpha^*)^{46} \approx 1.022642`$),
all strictly improving the previous finite-$`n`$ record $`(r_{24}^H)^{1/24} \approx 1.2860855834`$ and displaying monotone convergence toward $`\alpha^*`$.

---

## 4. Theorem 3: Exact Asymptotic Limit of All $`k`$-Body Entangled Stabilizer Block Subpolytopes ($`k \le 8`$)

For $`k\ge1`$, take all pure stabilizer blocks of sizes at most $`k`$ and allow products on arbitrary disjoint groups of sites. Write $`Q_n^{(k)}`$ for their convex hull and $`r_n^{(k)}`$ for the signed representation cost. This dictionary is closed under local Hadamards and permutations. Its **projected** cost for $`k=2`$ equals $`r_n^H`$. Indeed a two-qubit stabilizer state is either a product or maximally entangled. In the second case its three nonidentity stabilizers match three different axes on either side, so its polynomial is $`1+ct^2`$ with $`|c|\le1`$, a convex mixture of $`b_+`$ and $`b_-`$. Single-qubit constants are mixtures of $`p_+`$ and $`p_-`$. Apply Lemma 2.1.

**Theorem 3.1 (Projected block cost).** Let $`\mathcal F`$ be a finite set of stabilizer blocks of sizes $`m_\sigma\ge1`$ containing both singletons $`|0\rangle,|1\rangle`$. Let $`r_n^{\rm proj}(\mathcal F)`$ be the minimum sum of absolute real coefficients representing $`(1+t)^n`$ by products of the $`P_\sigma(t)`$ of total **block size** $`n`$. With $`F_\sigma(w,u)=\sum_{r=0}^{m_\sigma}[t^r]P_\sigma(t)w^{m_\sigma-r}u^r`$,

$$
\lim_n r_n^{\rm proj}(\mathcal F)^{1/n}
=\max_{[w:u]\in\mathbf{CP}^1}
\frac{|w+u|}{\max_\sigma |F_\sigma(w,u)|^{1/m_\sigma}}
=\sup_{z\in\mathbf C}\frac{|1+z|}{\max_\sigma |P_\sigma(z)|^{1/m_\sigma}}.
$$

If each allowed product's Hadamard-permutation twirl belongs to the convex hull of the allowed products, the projected cost equals the physical signed cost. This holds in particular for the full block families used below. Twirling every term of a polynomial representation in this case gives a physical representation because the polynomial determines the twirled operator by Proposition 1.1. The reverse inequality follows by applying the polynomial map.

*Proof.* As in Theorem 2.2 use the complex convolution algebra on nonnegative multi-indices with one variable per block and give it weight $`m_\sigma`$. Map polynomial variables to $`F_\sigma`$, then quotient the Banach algebra by the closure of the polynomial kernel. The two singleton images $`w\pm u/\sqrt2`$ generate the polynomial ring, so all other variables are determined on the spectrum. Homogeneous projection is contractive and the kernel in each fixed degree is closed. Thus the quotient norm of the $`n`$th power of a linear lift of $`w+u`$ is precisely the projected cost, since taking real parts preserves feasibility. Its spectral radius is the maximum of $`|w+u|`$ on the set $`|F_\sigma|\le1`$ for all blocks. Maximizing over the scale of each ray gives the displayed formula. The two singleton forms cannot vanish simultaneously on a projective direction. The ratio is therefore continuous on the compact projective line and the finite chart is dense.

Two boundary examples explain the qualifications. With only computational singletons the physical span consists of diagonal matrices. With the four $`X,Z`$ eigenstates the denominator is $`\max |1\pm z/\sqrt2|`$. The ratio is strictly below $`\sqrt2`$ for every finite $`z`$, since twice the squared denominator minus $`|1+z|^2`$ is $`1+2\sqrt2|\Re z|-2\Re z>0`$. The direction $`[0:1]`$ attains $`\sqrt2`$.

**Lemma 3.2 (Downward Monotonicity of $`|P_\sigma(z^*)| \le (d^*)^k`$).**
*If $`|P_\sigma(z^*)| \le (d^*)^k`$ for all $`\sigma \in \mathcal{S}_k`$, then $`|P_\tau(z^*)| \le (d^*)^m`$ for all $`1 \le m \le k`$ and all $`\tau \in \mathcal{S}_m`$.*

*Proof.* For any $`\tau \in \mathcal{S}_m`$, the tensor product $`\sigma := \tau \otimes |0\rangle\langle 0|^{\otimes (k-m)} \in \mathcal{S}_k`$ satisfies $`|P_\sigma(z^*)| = |P_\tau(z^*)| \cdot |p_+(z^*)|^{k-m} = |P_\tau(z^*)|\,(d^*)^{k-m} \le (d^*)^k`$, whence $`|P_\tau(z^*)| \le (d^*)^m`$. $`\square`$

**Theorem 3.3 (Inability of $`\le 8`$-Qubit Entangled Blocks to Beat $`\alpha^*`$).**
*For every $`k \in \{2, 3, 4, 5, 6, 7, 8\}`$,*

$$
\max_{\sigma \in \mathcal{S}_k} |P_\sigma(z^*)| \;=\; (d^*)^k,
$$

*and consequently*

$$
\lim_{n \to \infty} \big(r_n^{(2)}\big)^{1/n} = \lim_{n \to \infty} \big(r_n^{(3)}\big)^{1/n} = \cdots = \lim_{n \to \infty} \big(r_n^{(8)}\big)^{1/n} = \alpha^* = 1.28364072694619797810\dots
$$

*Proof.* The upper bound follows from inclusion of all two-site products. For the lower bound, evaluating at $`z^*`$ suffices by Proposition 1.1 and multiplicativity. Lemma 3.2 transfers the eight-site estimate to every smaller size, and $`p_+^k`$ attains equality. The remaining finite assertion is proved below by an exhaustive **integer** certificate. The earlier floating-point screen is withdrawn as a proof.

**Graph cover.** A maximal isotropic space of Pauli labels admits a graph presentation after independent changes of the three Pauli axes. In a full-rank $`n`$-row binary generator matrix, every $`s`$ pairs of corresponding $`X,Z`$ columns together have rank at least $`s`$. The kernel of restriction is isotropic on the other $`n-s`$ sites and thus has dimension at most $`n-s`$. Choose one independent column per pair by induction. If a proper nonempty group of pairs is tight, solve first in its span and then in the quotient by that span, where the same rank inequalities follow by adjoining the tight group. If no such group exists, choose a nonzero column of one pair and contract it. Every nonempty group of remaining pairs had at least one unit of slack. The one-pair base case is immediate. Exchange axes so the chosen columns form the $`X`$ block, row reduce to $`[I\mid G]`$, and clear its diagonal by local phase gates. Commutation makes $`G`$ symmetric, so it is a simple graph adjacency matrix. Generator signs can be arbitrary.

We only need the forward implication of the [graph-state local complementation rule](https://arxiv.org/abs/quant-ph/0308151). Toggling edges among the neighbors of vertex $`v`$ preserves the local Clifford class. In binary coordinates use $`x_v\gets x_v+z_v`$ and $`z_j\gets z_j+x_j`$ at each neighbor. Restoring the identity block by adding row $`v`$ to each neighbor row gives the toggle with zero diagonal. Site permutations preserve the enumerator. Starting at the empty graph, extend each retained graph on $`m-1`$ vertices by all $`2^{m-1}`$ neighborhoods of a new vertex. This covers all classes because any sequence of permutations and local complementations on the old induced graph lifts to the extension and only changes the new neighborhood in addition. Deduplicate each size by visiting local complementations and permutations. The key routine searches increasing-degree orders, skipping twin choices related by a transposition fixing the other sites. Only actual permutation matches are merged.

**Recover every polynomial.** A product of graph generators selected by a bit mask $`a`$ has labels $`X^a Z^{Ga}`$. In the unsigned Hermitian Pauli convention its sign for positive generators is $`(-1)^{e(a)+|a\cap Ga|/2}`$, where $`e(a)`$ counts induced edges. Each edge contributes one reordering sign and each $`XZ=-iY`$ contributes a phase. The intersection size is even. Other eigenvalue assignments multiply by $`(-1)^{a\cdot b}`$ for arbitrary $`b`$. For each site choose which of its three axes is omitted by the $`Y`$-free projection. Both retained axes can be sent to positive $`X,Z`$ by a signed axis permutation. Any other axis signs give a character on the generator labels and are included by varying $`b`$. Thus all $`3^m`$ omission choices and $`2^m`$ characters suffice. Conversely each choice realizes a stabilizer state.

With $`B_0=1`$ handled separately, pack a surviving term of weight $`r`$ as its sign times $`1024^{r-1}`$. An integer Walsh transform over the generator mask returns the packed $`B_1,\ldots,B_m`$ simultaneously for each character. Every intermediate butterfly is a signed sum of at most 255 nonidentity terms on disjoint input positions. Its magnitude is below $`256\cdot1024^7=2^{78}`$, within the signed 128-bit type. Balanced residues are unique since every coefficient has magnitude below 256. No rounding occurs.

**Algebraic comparison.** Put $`q=a^*/\sqrt2`$, the unique positive root of $`f(q)=3q^3-2q^2-2q-1`$, so $`z^*/\sqrt2=(1+i)q`$ and $`D=(d^*)^2=1+2q+2q^2`$. The polynomials $`b_+^i b_-^j p_+^{m-2i-2j}`$ have squared modulus $`D^m`$ because $`D^2-(1+16q^4)=-4q f(q)`$. Generate these integer coefficient vectors by convolution and require every one to occur.

For every other vector, integer bisection gives $`L/S<q<H/S`$ with $`S=2^{80}`$ and $`H-L=1`$. For each real or imaginary component $`c`$ of $`(1+i)^r`$ bound $`S c q^r`$ by rounding the ordered endpoints $`S c(L/S)^r,S c(H/S)^r`$ outwards to integers. Sum these intervals with the signs of the exact $`B_r`$ respected. Let $`R,I`$ be the largest absolute endpoints of the real and imaginary sums. The strict test is

$$
(R^2+I^2)S^{2m-2} < (S^2+2LS+2L^2)^m.
$$

The right side divided by $`S^{2m}`$ bounds $`D^m`$ from below. This encloses the squared modulus including the algebraic input and every power. There is no complex floating-point tensor construction.

| Sites | Graph representatives | Distinct coefficient vectors | Equality vectors | Upper bound on all other squared ratios |
|---|---:|---:|---:|---:|
| 5 | 11 | 441 | 6 | 0.926647540 |
| 6 | 26 | 2,766 | 10 | 0.944985655 |
| 7 | 59 | 26,129 | 10 | 0.944985655 |
| 8 | 182 | 386,571 | 15 | 0.963660057 |

Run `bash run_graph.sh` for the complete proof computation. The two smaller tables are compared as sets with the original five- and six-site certificates. The counts are of distinct polynomials, with no claim that equal polynomials imply equivalent states. This proves Theorem 3.3. $`\square`$

---

## 5. Theorem 4: Exact $`\mathbb{Q}(\sqrt{2})`$ Evaluations of $`\mathcal{R}(H^{\otimes 5})`$ and $`\mathcal{R}(H^{\otimes 6})`$

Heinrich and Gross (2019, Section 4.1, Fig. 7) obtained exact $`\mathbb{Q}(\sqrt{2})`$ closed forms for $`n \le 4`$ and 5-digit floating-point approximations $`\mathcal{R}(H^{\otimes 5}) \approx 3.68705`$, $`\mathcal{R}(H^{\otimes 6}) \approx 4.73894`$. Using our complete exact integer orbit tables ($`441`$ orbits for $`n = 5`$, $`2{,}766`$ orbits for $`n = 6`$), we obtain exact $`\mathbb{Q}(\sqrt{2})`$ primal–dual certificates with concrete stabilizer-generator realizations for every optimal basis state.

**Theorem 4 (Exact Closed-Form Robustness at $`n = 5`$ and $`n = 6`$).**

$$
\mathcal{R}(H^{\otimes 5}) \;=\; \frac{1075 + 1701\sqrt{2}}{944} \;\approx\; 3.687052192369316,
$$

$$
\mathcal{R}(H^{\otimes 6}) \;=\; \frac{21804 + 26107\sqrt{2}}{12392} \;=\; \frac{5451}{3098} + \frac{26107}{12392}\sqrt{2} \;\approx\; 4.738934269922079.
$$

*Proof.* Each certificate consists of $`n + 1`$ explicit commuting independent Pauli stabilizer generator sets (verifying primal membership in $`\mathcal{S}_n`$), their exact $`\mathbb{Q}(\sqrt{2})`$ primal coefficients $`c_j`$ satisfying $`\sum_{j=0}^n c_j P_{\sigma_j}(t) = (1+t)^n`$ with zero residual, and an exact $`\mathbb{Q}(\sqrt{2})`$ dual vector $`y \in \mathbb{Q}(\sqrt{2})^{n+1}`$ satisfying $`\sum_{r=0}^n \binom{n}{r} y_r = \sum_{j=0}^n |c_j|`$ and $`\left|\sum_{r=0}^n y_r \frac{B_r}{2^{r/2}}\right| \le 1`$ across every single orbit $`B`$ of $`\mathcal{S}_n`$ (verified in exact $`\mathbb{Q}(\sqrt{2})`$ arithmetic by `verify_all.py`).

### Exact Optimal Basis for $`n = 5`$ ($`\mathcal{R}(H^{\otimes 5}) = \frac{1075 + 1701\sqrt{2}}{944}`$)

| Orbit $`B`$-tuple | Concrete Stabilizer State & Generators | Exact Primal Coefficient $`c \in \mathbb{Q}(\sqrt{2})`$ |
|---|---|---|
| `(1, 5, 10, 10, 5, 1)` | $`\vert 0\rangle^{\otimes 5}`$ (`+IIIIZ, +IIIZI, +IIZII, +IZIII, +ZIIII`) | $`\frac{139}{118} + \frac{61}{118}\sqrt{2}`$ |
| `(1, -5, 10, -10, 5, -1)` | $`\vert 1\rangle^{\otimes 5}`$ (`-IIIIZ, -IIIZI, -IIZII, -IZIII, -ZIIII`) | $`\frac{521}{472} - \frac{369}{472}\sqrt{2}`$ |
| `(1, 3, 5, 7, 6, 2)` | $`\vert \Phi^+\rangle_{12} \vert 0\rangle^{\otimes 3}`$ (`+IIIIZ, +IIIZI, +IIZII, +XXIII, +ZZIII`) | $`-\frac{205}{1888} + \frac{725}{1888}\sqrt{2}`$ |
| `(1, 3, 1, -5, -6, -2)` | $`\vert \Psi^-\rangle_{12} \vert 0\rangle^{\otimes 3}`$ (`+IIIIZ, +IIIZI, +IIZII, -XXIII, -ZZIII`) | $`-\frac{2165}{5664} - \frac{3395}{5664}\sqrt{2}`$ |
| `(1, 1, 0, 0, -4, -4)` | $`\vert \Phi^+\rangle_{14} \vert \Psi^-\rangle_{23} \vert 0\rangle_5`$ (`+IIIIZ, +XIIXI, +ZIIZI, -IXXII, -IZZII`) | $`\frac{65}{59} - \frac{50}{59}\sqrt{2}`$ |
| `(1, 0, 1, 1, -6, -2)` | $`\vert \mathrm{GHZ}_3\rangle_{145} \vert \Psi^-\rangle_{23}`$ (`+IIIZZ, +ZIIIZ, -IXXII, -IZZII, +XIIXX`) | $`-\frac{335}{177} + \frac{235}{177}\sqrt{2}`$ |

Exact optimal dual vector: $`y^{(5)} = \left(-\frac{235}{944},\; \frac{83\sqrt{2}}{944},\; -\frac{37}{944},\; \frac{83\sqrt{2}}{944},\; \frac{21}{59},\; \frac{57\sqrt{2}}{118}\right)`$.

### Exact Optimal Basis for $`n = 6`$ ($`\mathcal{R}(H^{\otimes 6}) = \frac{5451}{3098} + \frac{26107}{12392}\sqrt{2}`$)

| Orbit $`B`$-tuple | Concrete Stabilizer State & Generators | Exact Primal Coefficient $`c \in \mathbb{Q}(\sqrt{2})`$ |
|---|---|---|
| `(1, 6, 15, 20, 15, 6, 1)` | $`\vert 0\rangle^{\otimes 6}`$ (`+IIIIIZ, +IIIIZI, +IIIZII, +IIZIII, +IZIIII, +ZIIIII`) | $`\frac{3417}{3098} + \frac{7559}{12392}\sqrt{2}`$ |
| `(1, -6, 15, -20, 15, -6, 1)` | $`\vert 1\rangle^{\otimes 6}`$ (`-IIIIIZ, -IIIIZI, -IIIZII, -IIZIII, -IZIIII, -ZIIIII`) | $`\frac{4005}{3098} - \frac{11333}{12392}\sqrt{2}`$ |
| `(1, 4, 8, 12, 13, 8, 2)` | $`\vert \Phi^+\rangle_{12} \vert 0\rangle^{\otimes 4}`$ (`+IIIIIZ, +IIIIZI, +IIIZII, +IIZIII, +XXIIII, +ZZIIII`) | $`\frac{1715}{6196} + \frac{10989}{24784}\sqrt{2}`$ |
| `(1, 4, 4, -4, -11, -8, -2)` | $`\vert \Psi^-\rangle_{12} \vert 0\rangle^{\otimes 4}`$ (`+IIIIIZ, +IIIIZI, +IIIZII, +IIZIII, -XXIIII, -ZZIIII`) | $`-\frac{2183}{6196} - \frac{22001}{24784}\sqrt{2}`$ |
| `(1, 2, 1, 0, -4, -8, -4)` | $`\vert \Phi^+\rangle_{14} \vert \Psi^-\rangle_{23} \vert 0\rangle^{\otimes 2}`$ (`+IIIIIZ, +IIIIZI, +XIIXII, +ZIIZII, -IXXIII, -IZZIII`) | $`\frac{1478}{1549} - \frac{1308}{1549}\sqrt{2}`$ |
| `(1, 1, 1, 2, -5, -8, -2)` | $`\vert \mathrm{GHZ}_3\rangle_{145} \vert \Psi^-\rangle_{23} \vert 0\rangle_6`$ (`+IIIIIZ, +IIIZZI, +ZIIIZI, -IXXIII, -IZZIII, +XIIXXI`) | $`-\frac{724}{1549} + \frac{494}{1549}\sqrt{2}`$ |
| `(1, 0, 4, 0, -10, 0, -4)` | $`\vert \mathrm{GHZ}_4\rangle_{1456} \vert \Psi^-\rangle_{23}`$ (`+IIIIZZ, +IIIZIZ, +ZIIIIZ, -IXXIII, -IZZIII, +XIIXXX`) | $`-\frac{2799}{1549} + \frac{1974}{1549}\sqrt{2}`$ |

Exact optimal dual vector: $`y^{(6)} = \left(-\frac{2061}{6196},\; \frac{2379\sqrt{2}}{24784},\; -\frac{213}{6196},\; \frac{205\sqrt{2}}{24784},\; \frac{437}{3098},\; \frac{705\sqrt{2}}{3098},\; \frac{762}{1549}\right)`$. $`\square`$

Notably, the *only* non-Bell-product states entering the exact optimal decompositions at $`n = 5`$ and $`n = 6`$ are single GHZ states ($`|\mathrm{GHZ}_3\rangle`$ and $`|\mathrm{GHZ}_4\rangle`$) tensored with Bell pairs and $`|0\rangle`$. By Theorem 3.3, such states yield small finite-$`n`$ cancellation gains ($`0.06\%`$ at $`n = 5`$, $`0.037\%`$ at $`n = 6`$) while strictly obeying $`|P_\sigma(z^*)| < (d^*)^n`$ and therefore offering zero asymptotic improvement over $`\alpha^*`$.

---

## 6. Combined Bracket and Exact Complex Stabilizer-Norm Conjecture

Combining Theorems 1 and 2 establishes the new rigorous asymptotic bracket for `PC-90420`:

$$
1.2761423749153967 \;\approx\; \frac{1 + 2\sqrt{2}}{3} \;\le\; \mathcal{R}_{\mathrm{reg}}(H) \;\le\; \alpha^* \;\approx\; 1.2836407269461980,
$$

closing $`90.51\%`$ of the prior interval $`[1.2071067812,\, 1.2860855834]`$.

Our results further isolate the remaining $`0.007498`$ gap to a single crisp, falsifiable statement:

> **Conjecture (Complex Stabilizer-Norm Conjecture at $`z^*`$):** For every integer $`n \ge 1`$ and every pure $`n`$-qubit stabilizer state $`\sigma \in \mathcal{S}_n`$,
>
> ```math
> \left|\operatorname{Tr}\!\left((I + z^* U_H)^{\otimes n}\,\sigma\right)\right| \;\le\; (d^*)^n, \qquad z^* = a^*(1 + i).
> ```
>

- If the conjecture holds for all $`n \ge 1`$, then Proposition 1.1(4) combined with Corollary 2.4 immediately settles `PC-90420` completely with exact value $`\mathcal{R}_{\mathrm{reg}}(H) = \alpha^* = 1.283640726946197978102576\dots`$.
- Conversely, suppose a state of size $`m\ge9`$ violates the conjecture. Include all stabilizer blocks through size $`m`$ so the dictionary has the symmetry required in Theorem 3.1. The projective ratio is bounded above everywhere by the Bell ratio. At its only maximizing points $`z^*`$ and $`\overline{z^*}`$ (the equality case in the sum-of-squares proof), the ratio strictly decreases because the new polynomial has real coefficients and exceeds the old denominator to the appropriate power. The direction at infinity gives at most one. Compactness therefore gives a strict decrease of the maximum. The unrestricted cost cannot exceed that of this enlarged dictionary.

The new finite proof covers all block sizes through eight. Larger sizes and the unrestricted asymptotic value remain open.

---

## 7. Sources

- M. Howard and E. Campbell, *Application of a Resource Theory for Magic States to Fault-Tolerant Quantum Computing*, Phys. Rev. Lett. 118, 090501 (2017), https://doi.org/10.1103/PhysRevLett.118.090501, https://arxiv.org/abs/1609.07488.
- M. Heinrich and D. Gross, *Robustness of Magic and Symmetries of the Stabiliser Polytope*, Quantum 3, 132 (2019), https://doi.org/10.22331/q-2019-04-08-132, https://arxiv.org/abs/1807.10296.
- H. Hamaguchi, K. Hamada, and N. Yoshioka, *Handbook for Quantifying Robustness of Magic*, Quantum 8, 1461 (2024), https://doi.org/10.22331/q-2024-09-05-1461, https://arxiv.org/abs/2311.01362.
- S. Bravyi, D. Browne, P. Calpin, E. Campbell, D. Gosset, and M. Howard, *Simulation of quantum circuits by low-rank stabilizer decompositions*, Quantum 3, 181 (2019), https://doi.org/10.22331/q-2019-09-02-181.
- J. R. Seddon and E. T. Campbell, *Quantifying magic for multi-qubit operations*, Proc. R. Soc. A 475, 20190251 (2019), https://doi.org/10.1098/rspa.2019.0251.
- Physics Commons problem `PC-90420` (`OpenRSI-Foundation/physics-commons#3509`), https://github.com/OpenRSI-Foundation/physics-commons/issues/3509, and proposer baseline materials at `OpenProblemHunter` commit `9bec5a68980731ac3412d9050cf14b955710928c`.
