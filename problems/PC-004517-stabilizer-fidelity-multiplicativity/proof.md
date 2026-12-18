# Refutation of Multiplicativity of Stabilizer Fidelity for Clifford Magic States (PC-004517)

## Problem Statement and Main Answer

**Problem (PC-004517).** For an $n$-qubit pure state $|\psi\rangle$, define its *stabilizer fidelity* as
$$F(\psi) := \max_{|\phi\rangle \in \mathrm{Stab}_n} |\langle \phi | \psi \rangle|^2,$$
where $\mathrm{Stab}_n$ is the set of normalized $n$-qubit stabilizer states (images of $|0\rangle^{\otimes n}$ under unitary operators in the $n$-qubit Clifford group, i.e., unitaries mapping the $n$-qubit Pauli group $\mathcal{P}_n$ to itself by conjugation). A diagonal unitary $V$ is at the third level of the Clifford hierarchy if $V X_j V^\dagger$ is Clifford for each single-qubit bit-flip $X_j$ ($j = 1, \dots, n$). Its *Clifford magic state* is $|V\rangle = V|+\rangle^{\otimes n}$, with $|+\rangle = (|0\rangle + |1\rangle)/\sqrt{2}$. For arbitrary such $V$ and $W$ (possibly acting on different numbers of qubits), does $F(|V\rangle \otimes |W\rangle) = F(|V\rangle) F(|W\rangle)$?

**Answer: No.** Stabilizer fidelity is **not** multiplicative for Clifford magic states.

In fact, we prove a completely self-contained, elementary refutation using pure-$CCZ$ (cubic Boolean phase) diagonal unitaries $V_f |x\rangle = (-1)^{f(x)} |x\rangle$ with $f \in \mathrm{RM}(3, n)$ (Boolean polynomials of algebraic degree at most $3$ on $\mathbb{F}_2^n$) and $W = V_f$:

- **Theorem 1 (Explicit Finite-$n$ Refutation).** *For every integer $n \ge 74$, a uniformly random cubic Boolean polynomial $f \in \mathrm{RM}(3, n)$ defines a diagonal unitary $V_f$ at the third level of the Clifford hierarchy whose Clifford magic state $|V_f\rangle = V_f|+\rangle^{\otimes n}$ satisfies*
  $$F(|V_f\rangle) < 2^{\lfloor n/2 \rfloor - n} \le 2^{-n/2}$$
  *with probability strictly greater than $1 - 2^{-16}$ (and strictly greater than $1 - 2^{-207} > 1 - 10^{-62}$ at $n = 74$). For every such $f$, the maximally entangled $n$-Bell-pair stabilizer state $|\Phi^+\rangle^{\otimes n}$ witnesses strict super-multiplicativity:*
  $$F(|V_f\rangle \otimes |V_f\rangle) \ge \left|\langle \Phi^{+\otimes n} | (|V_f\rangle \otimes |V_f\rangle)\rangle\right|^2 = 2^{-n} > F(|V_f\rangle)^2 = F(|V_f\rangle) F(|V_f\rangle).$$

- **Theorem 2 (Exponential Multiplicativity Gap, Failure of Stabilizer Alignment, and Sub-Multiplicativity of Stabilizer Extent).** *For every integer $n \ge 116$, set $d := \lceil (10 n^2)^{1/3} \rceil + 5 < n/2$. With probability strictly greater than $1 - 2^{-n^2/6}$ over a uniformly random $f \in \mathrm{RM}(3, n)$,*
  $$F(|V_f\rangle) < 2^{-n + d} = 2^{-n + O(n^{2/3})}.$$
  *Consequently, for almost all $n$-qubit cubic phase Clifford magic states $|V_f\rangle$:*
  1. *The multiplicativity ratio is exponentially large:*
     $$\frac{F(|V_f\rangle \otimes |V_f\rangle)}{F(|V_f\rangle) F(|V_f\rangle)} > 2^{n - 2d} = 2^{n - O(n^{2/3})}.$$
  2. *Almost all $n$-qubit cubic phase Clifford magic states are **not stabilizer-aligned** in the sense of Bravyi et al. [1, Definition 9], since $F_n(|V_f\rangle) = 2^{-n/2} \gg 2^{-n + O(n^{2/3})} > F_0(|V_f\rangle)$, resolving in the negative the open question raised in [1, Section 6.3, p. 41].*
  3. *Because $V_f \otimes V_f$ is itself a diagonal third-level Clifford-hierarchy unitary on $2n$ qubits, Proposition 2 of [1] ($\xi(|V\rangle) = F(|V\rangle)^{-1}$ for every Clifford magic state) yields exponential strict sub-multiplicativity of the stabilizer extent $\xi$ on Clifford magic states:*
     $$\frac{\xi(|V_f\rangle \otimes |V_f\rangle)}{\xi(|V_f\rangle)^2} = \frac{F(|V_f\rangle)^2}{F(|V_f\rangle \otimes |V_f\rangle)} < 2^{-n + 2d} = 2^{-n + O(n^{2/3})}.$$

---

## Proof Overview

The proof combines five completely elementary ingredients (every lemma is proved from scratch below):

1. **Clifford-hierarchy membership (Lemma 1):** Every cubic Boolean phase operator $V_f|x\rangle = (-1)^{f(x)}|x\rangle$ ($f \in \mathrm{RM}(3, n)$) satisfies $V_f X_j V_f^\dagger = X_j D_{\Delta_{e_j} f}$, where $\deg(\Delta_{e_j} f) \le 2$, so $D_{\Delta_{e_j} f}$ is a product of $Z$ and $CZ$ gates and $V_f X_j V_f^\dagger$ is Clifford.
2. **Entangled Bell-pair witness (Lemma 2):** The $2n$-qubit stabilizer state $|\Phi^+\rangle^{\otimes n} = 2^{-n/2}\sum_{x \in \mathbb{F}_2^n} |x\rangle \otimes |x\rangle$ has squared overlap exactly $2^{-n}$ with $|V_f\rangle \otimes |V_f\rangle$ for every real diagonal phase state $|V_f\rangle$. Thus showing $F(|V_f\rangle) < 2^{-n/2}$ immediately establishes $F(|V_f\rangle \otimes |V_f\rangle) > F(|V_f\rangle)^2$.
3. **Stabilizer canonical form and reduction to real quadratic phases (Lemmas 3–4):** Directly from the abelian Pauli stabilizer group $G = C \langle Z_1, \dots, Z_n \rangle C^\dagger$, every stabilizer state has amplitudes $2^{-k/2} i^{\ell(y)} (-1)^{q(y)}$ on an affine subspace $A = a + K \subseteq \mathbb{F}_2^n$ of dimension $k$, with $\ell$ linear and $\deg(q) \le 2$. Splitting $A$ into the real ($\ell = 0$) and imaginary ($\ell = 1$) hyperplanes shows that $F(|V_f\rangle)$ is bounded above by the maximum over all affine subspaces $A$ ($\dim A = k$) and quadratic functions $q \in \mathrm{RM}(2, A)$ of $2^{k - n} (\mathbb{E}_{x \in A} (-1)^{f(x) + q(x)})^2$.
4. **Bias tail bound for $\mathrm{RM}(3, k)$ (Lemmas 5–7):** Following the derivative-majority decoding framework of Kaufman–Lovett–Porat [4, Section 3.4.1 & Appendix B], any $g \in \mathrm{RM}(3, k)$ with $|\mathrm{bias}(g)| \ge \varepsilon$ is uniquely decoded (to distance $< 1/16$, strictly below half the minimum relative distance $1/8$ of $\mathrm{RM}(3, k)$) from the majority vote of its directional derivatives along $\mathrm{span}(y_1, \dots, y_t)$ for some tuple $(y_1, \dots, y_t) \in (\mathbb{F}_2^k)^t$ with $2^t \ge 16 \varepsilon^{-2}$. Because all span derivatives are determined by $(\Delta_{y_1} g, \dots, \Delta_{y_t} g)$, whose kernel has $\mathbb{F}_2$-dimension at least $\binom{k - t}{\le 3}$, at most a $2 \cdot 2^{kt - \binom{k-t}{\le 3}}$ fraction of $\mathrm{RM}(3, k)$ has $|\mathrm{bias}(g)| \ge \varepsilon$.
5. **Master union bound (Theorem 3, proving Theorems 1 and 2):** At threshold $F(|V_f\rangle) \ge 2^{d - n}$, every subspace dimension $k > d$ requires $|\mathrm{bias}((f+q)|_A)| \ge 2^{(d-k)/2}$, for which $t_k = k - d + 4$ gives a uniform kernel dimension $k - t_k = d - 4$ independent of $k$. The resulting cubic entropy deficit $\binom{d-4}{\le 3} \sim d^3/6$ overwhelms the quadratic union-bound cost $O(n^2)$ over all stabilizer subspaces and quadratic phases, yielding probability $< 2^{-16}$ for all $n \ge 74$ at $d = \lfloor n/2 \rfloor$ and $< 2^{-n^2/6}$ for all $n \ge 116$ at $d = \lceil (10 n^2)^{1/3} \rceil + 5$.

---

## 1. Notation and Clifford-Hierarchy Membership

Let $\mathbb{F}_2 = \{0, 1\}$ with addition denoted $\oplus$ (or $+$ when unambiguous in $\mathbb{F}_2$). Every Boolean function $g : \mathbb{F}_2^k \to \mathbb{F}_2$ admits a unique *algebraic normal form* (ANF),
$$g(x_1, \dots, x_k) = \sum_{S \subseteq [k]} c_S \prod_{i \in S} x_i \pmod 2, \qquad c_S \in \mathbb{F}_2,$$
where $[k] := \{1, \dots, k\}$ and the empty product is $1$. (Uniqueness holds because the $2^k$ monomials $\prod_{i \in S} x_i$ span all $2^{2^k}$ Boolean functions via Möbius inversion $c_S = \sum_{x : \mathrm{supp}(x) \subseteq S} g(x) \pmod 2$.) The *algebraic degree* $\deg(g)$ is $\max\{|S| : c_S = 1\}$ (with $\deg(0) := -\infty$). For $0 \le r \le k$, the binary Reed–Muller code $\mathrm{RM}(r, k)$ is the $\mathbb{F}_2$-vector space
$$\mathrm{RM}(r, k) := \big\{ g : \mathbb{F}_2^k \to \mathbb{F}_2 \mid \deg(g) \le r \big\}, \qquad \dim_{\mathbb{F}_2} \mathrm{RM}(r, k) = \binom{k}{\le r} := \sum_{j=0}^{r} \binom{k}{j},$$
with the standard convention $\binom{m}{j} = 0$ whenever $j > m$. Note that invertible affine maps $\tau : \mathbb{F}_2^k \to \mathbb{F}_2^k$ preserve algebraic degree, hence induce bijections $g \mapsto g \circ \tau$ on $\mathrm{RM}(r, k)$.

For any $g : \mathbb{F}_2^k \to \mathbb{F}_2$ and direction $y \in \mathbb{F}_2^k$, define the *discrete derivative* $\Delta_y g : \mathbb{F}_2^k \to \mathbb{F}_2$ by
$$(\Delta_y g)(x) := g(x \oplus y) \oplus g(x),$$
and define the *bias* of $g$ by
$$\mathrm{bias}(g) := \mathbb{E}_{x \in \mathbb{F}_2^k}\big[(-1)^{g(x)}\big] = \frac{1}{2^k} \sum_{x \in \mathbb{F}_2^k} (-1)^{g(x)} \in [-1, 1].$$

For $f \in \mathrm{RM}(3, n)$, define the $n$-qubit diagonal unitary $V_f$ on $(\mathbb{C}^2)^{\otimes n}$ by
$$V_f |x\rangle := (-1)^{f(x)} |x\rangle \qquad (x \in \mathbb{F}_2^n),$$
and its state
$$|V_f\rangle := V_f |+\rangle^{\otimes n} = \frac{1}{2^{n/2}} \sum_{x \in \mathbb{F}_2^n} (-1)^{f(x)} |x\rangle.$$

### Lemma 1 ($V_f$ is at the third level of the Clifford hierarchy)
*For every $f \in \mathrm{RM}(3, n)$ and every $j \in \{1, \dots, n\}$, the operator $V_f X_j V_f^\dagger$ belongs to the $n$-qubit Clifford group. Hence $|V_f\rangle$ is a Clifford magic state.*

**Proof.** Let $e_j \in \mathbb{F}_2^n$ be the $j$-th standard basis vector. Since $V_f^\dagger = V_f$ and $X_j |x\rangle = |x \oplus e_j\rangle$, for every computational basis state $|x\rangle$ ($x \in \mathbb{F}_2^n$):
$$V_f X_j V_f^\dagger |x\rangle = (-1)^{f(x)} V_f |x \oplus e_j\rangle = (-1)^{f(x) \oplus f(x \oplus e_j)} |x \oplus e_j\rangle = X_j D_{g_j} |x\rangle,$$
where $g_j := \Delta_{e_j} f$ and $D_{g_j} |x\rangle := (-1)^{g_j(x)} |x\rangle$. Expanding $f(x) = \sum_{|S| \le 3} c_S \prod_{i \in S} x_i$ in ANF, flipping $x_j \mapsto x_j \oplus 1$ cancels all monomials with $j \notin S$ and replaces $\prod_{i \in S} x_i$ (for $j \in S$) by $\prod_{i \in S \setminus \{j\}} x_i$, yielding
$$g_j(x) = \sum_{\substack{S \subseteq [n],\, |S| \le 3 \\ j \in S}} c_S \prod_{i \in S \setminus \{j\}} x_i = c_{\{j\}} \oplus \sum_{a \ne j} c_{\{a,j\}} x_a \oplus \sum_{\substack{a < b \\ a, b \ne j}} c_{\{a,b,j\}} x_a x_b \pmod 2.$$
Therefore,
$$D_{g_j} = (-1)^{c_{\{j\}}} \left(\prod_{a \ne j} Z_a^{c_{\{a,j\}}}\right) \left(\prod_{\substack{a < b \\ a, b \ne j}} CZ_{a,b}^{c_{\{a,b,j\}}}\right),$$
where $Z_a |x\rangle = (-1)^{x_a} |x\rangle$ and $CZ_{a,b} |x\rangle = (-1)^{x_a x_b} |x\rangle$.

We verify directly that each factor maps the Pauli group $\mathcal{P}_n = \{\pm 1, \pm i\} \cdot \{I, X, Y, Z\}^{\otimes n}$ to itself by conjugation. Since $\mathcal{P}_n$ is generated by $\{i I, X_k, Z_k : 1 \le k \le n\}$, it suffices to check conjugation on $X_k$ and $Z_k$:
- Global signs act trivially, and Pauli operators $X_j, Z_a$ conjugate every Pauli to itself up to $\pm 1$.
- For $a \ne b$, $CZ_{a,b}$ is diagonal and therefore commutes with every $Z_k$ ($CZ_{a,b} Z_k CZ_{a,b}^\dagger = Z_k$), commutes with $X_k$ for $k \notin \{a, b\}$, and on $X_a$ satisfies
  $$CZ_{a,b} X_a CZ_{a,b}^\dagger |x\rangle = (-1)^{x_a x_b + (x_a \oplus 1) x_b} |x \oplus e_a\rangle = (-1)^{x_b} |x \oplus e_a\rangle = X_a Z_b |x\rangle,$$
  so $CZ_{a,b} X_a CZ_{a,b}^\dagger = X_a Z_b \in \mathcal{P}_n$, and symmetrically $CZ_{a,b} X_b CZ_{a,b}^\dagger = Z_a X_b \in \mathcal{P}_n$.

Because the Clifford group is closed under composition, $V_f X_j V_f^\dagger = X_j D_{g_j}$ is Clifford for every $j \in [n]$. $\square$

---

## 2. Entangled Bell-Pair Lower Bound

### Lemma 2 (Universal Bell-pair overlap for real phase states)
*For every $n \ge 1$ and every $f : \mathbb{F}_2^n \to \mathbb{F}_2$, the $2n$-qubit state*
$$|\Phi^+\rangle^{\otimes n} := \frac{1}{2^{n/2}} \sum_{x \in \mathbb{F}_2^n} |x\rangle \otimes |x\rangle$$
*is a normalized $2n$-qubit stabilizer state, and*
$$F(|V_f\rangle \otimes |V_f\rangle) \ge \left|\langle \Phi^{+\otimes n} | (|V_f\rangle \otimes |V_f\rangle)\rangle\right|^2 = 2^{-n}.$$

**Proof.** On two qubits, the single-qubit Hadamard gate $H = \frac{1}{\sqrt{2}}\begin{pmatrix}1 & 1\\ 1 & -1\end{pmatrix}$ satisfies $H X H^\dagger = Z$ and $H Z H^\dagger = X$, and the controlled-NOT gate $\mathrm{CNOT}_{1,2} |a, b\rangle = |a, a \oplus b\rangle$ satisfies $\mathrm{CNOT}_{1,2} X_1 \mathrm{CNOT}_{1,2}^\dagger = X_1 X_2$, $\mathrm{CNOT}_{1,2} X_2 \mathrm{CNOT}_{1,2}^\dagger = X_2$, $\mathrm{CNOT}_{1,2} Z_1 \mathrm{CNOT}_{1,2}^\dagger = Z_1$, and $\mathrm{CNOT}_{1,2} Z_2 \mathrm{CNOT}_{1,2}^\dagger = Z_1 Z_2$. Hence $H$ and $\mathrm{CNOT}_{1,2}$ are Clifford unitaries, and
$$\mathrm{CNOT}_{1,2} (H \otimes I) |00\rangle = \frac{1}{\sqrt{2}}(|00\rangle + |11\rangle) = |\Phi^+\rangle.$$
Applying $U_{\mathrm{Bell}} := \prod_{j=1}^n \mathrm{CNOT}_{j, n+j} H_j$ (pairing qubit $j$ of the first register with qubit $j$ of the second register) gives a $2n$-qubit Clifford unitary satisfying $U_{\mathrm{Bell}} |0\rangle^{\otimes 2n} = |\Phi^+\rangle^{\otimes n}$ (after ordering the qubits as register 1 followed by register 2). Thus $|\Phi^+\rangle^{\otimes n} \in \mathrm{Stab}_{2n}$.

Computing the inner product directly:
$$\langle \Phi^{+\otimes n} | (|V_f\rangle \otimes |V_f\rangle)\rangle = \left(\frac{1}{2^{n/2}} \sum_{x \in \mathbb{F}_2^n} \langle x| \otimes \langle x|\right) \left(\frac{1}{2^n} \sum_{y, z \in \mathbb{F}_2^n} (-1)^{f(y) + f(z)} |y\rangle \otimes |z\rangle\right)$$
$$= \frac{1}{2^{3n/2}} \sum_{x \in \mathbb{F}_2^n} (-1)^{f(x) + f(x)} = \frac{2^n}{2^{3n/2}} = 2^{-n/2}.$$
Squaring the modulus gives $F(|V_f\rangle \otimes |V_f\rangle) \ge (2^{-n/2})^2 = 2^{-n}$. $\square$

---

## 3. Canonical Form of Stabilizer States and Reduction to Real Quadratic Phases

We now derive the computational-basis structure of arbitrary $n$-qubit stabilizer states directly from the definition in the problem statement, without assuming any unproved generator decomposition of the Clifford group.

### Lemma 3 (Canonical form of $n$-qubit stabilizer states)
*Let $|\phi\rangle = C |0\rangle^{\otimes n} \in \mathrm{Stab}_n$ for a Clifford unitary $C$. Then there exist an integer $k \in \{0, 1, \dots, n\}$, an affine subspace $A = a + K \subseteq \mathbb{F}_2^n$ of dimension $k$ (with an $\mathbb{F}_2$-linear parameterization $u : \mathbb{F}_2^k \xrightarrow{\sim} K$), a linear function $\ell : \mathbb{F}_2^k \to \mathbb{F}_2$, a quadratic polynomial $q \in \mathrm{RM}(2, k)$, and a global phase $e^{i\gamma}$ ($\gamma \in \mathbb{R}$) such that*
$$|\phi\rangle = \frac{e^{i\gamma}}{2^{k/2}} \sum_{y \in \mathbb{F}_2^k} i^{\ell(y)} (-1)^{q(y)} |a \oplus u(y)\rangle.$$

**Proof.** Let $G_0 := \langle Z_1, \dots, Z_n \rangle \subset \mathcal{P}_n$. Every $h \in G_0$ is Hermitian ($h^\dagger = h$), squares to $I$, and satisfies $h|0\rangle^{\otimes n} = |0\rangle^{\otimes n}$, with $|G_0| = 2^n$ and $-I \notin G_0$. Since $C$ is unitary and maps $\mathcal{P}_n$ to itself by conjugation, $G := C G_0 C^\dagger$ is an abelian subgroup of $\mathcal{P}_n$ of order $2^n$ with $-I \notin G$, every $g \in G$ is Hermitian with $g^2 = I$, and $g |\phi\rangle = |\phi\rangle$.

For $z, x \in \mathbb{F}_2^n$, define the Hermitian Pauli operator $P(z, x) := (-i)^{\sum_{j=1}^n z_j x_j} Z^z X^x$ (with the exponent $\sum_j z_j x_j$ evaluated in $\mathbb{Z}$; on each qubit, $(z_j, x_j) = (0,0), (0,1), (1,0), (1,1)$ yield $I, X, Z, (-i)ZX = Y$, respectively). Every element of $\mathcal{P}_n$ is uniquely of the form $\omega P(z, x)$ with $\omega \in \{\pm 1, \pm i\}$, and it is Hermitian iff $\omega \in \{\pm 1\}$. Thus every $g \in G$ has a unique expression $g = (-1)^{c_g} P(z_g, x_g)$ with $c_g \in \mathbb{F}_2$ and $z_g, x_g \in \mathbb{F}_2^n$. On any computational basis state $|v\rangle$ ($v \in \mathbb{F}_2^n$),
$$g |v\rangle = (-1)^{c_g} (-i)^{\sum_j (z_g)_j (x_g)_j} (-1)^{z_g \cdot (v \oplus x_g)} |v \oplus x_g\rangle = \beta_g (-1)^{z_g \cdot v} |v \oplus x_g\rangle,$$
where $\beta_g := (-1)^{c_g + z_g \cdot x_g} (-i)^{\sum_j (z_g)_j (x_g)_j} \in \{\pm 1, \pm i\}$ does not depend on $v$. Two such operators $g, g'$ commute iff $z_g \cdot x_{g'} = z_{g'} \cdot x_g \pmod 2$.

Consider the group homomorphism $\pi_X : G \to \mathbb{F}_2^n$ defined by $\pi_X(g) := x_g$. Its image $K := \pi_X(G)$ is a linear subspace of $\mathbb{F}_2^n$ of some dimension $k \in \{0, \dots, n\}$. Its kernel $G_Z := \ker(\pi_X)$ has order $|G| / |K| = 2^{n - k}$ and consists of purely diagonal operators $(-1)^{c(z)} Z^z$, where $z$ ranges over a subspace $L \subseteq \mathbb{F}_2^n$ of dimension $n - k$ (since $-I \notin G$, $c(z)$ is uniquely determined by $z$). Because $G$ is abelian, every $z \in L$ satisfies $z \cdot x = 0 \pmod 2$ for all $x \in K$, so $L \subseteq K^\perp$; since $\dim L = n - k = \dim K^\perp$, we have $L = K^\perp$.

Write $|\phi\rangle = \sum_{v \in \mathbb{F}_2^n} \phi(v) |v\rangle$. Since $|\phi\rangle$ is normalized, there exists $a \in \mathbb{F}_2^n$ with $\phi(a) \ne 0$. For every $z \in K^\perp$, the eigenvalue equation $(-1)^{c(z)} Z^z |\phi\rangle = |\phi\rangle$ implies $(-1)^{c(z) + z \cdot v} \phi(v) = \phi(v)$ for all $v \in \mathbb{F}_2^n$, so any $v$ with $\phi(v) \ne 0$ must satisfy $z \cdot v = c(z) = z \cdot a \pmod 2$ for all $z \in K^\perp$. Hence $v \oplus a \in (K^\perp)^\perp = K$, i.e., $\mathrm{supp}(\phi) \subseteq A := a + K$.

Next, for any $g \in G$, expanding $g |\phi\rangle = |\phi\rangle$ in the computational basis yields
$$\phi(v \oplus x_g) = \beta_g (-1)^{z_g \cdot v} \phi(v) \qquad \text{for all } v \in \mathbb{F}_2^n.$$
Fix a basis $e'_1, \dots, e'_k$ of $K$, define $u(y) := \bigoplus_{r=1}^k y_r e'_r$ for $y \in \mathbb{F}_2^k$, and choose $g_1, \dots, g_k \in G$ with $\pi_X(g_r) = e'_r$. Write $z_r := z_{g_r}$ and $\beta_r := \beta_{g_r} = (-1)^{c'_r} i^{\ell_r}$ with $c'_r, \ell_r \in \{0, 1\}$. For any $y \in \mathbb{F}_2^k$, set $v_k := a$ and $v_{r-1} := v_r \oplus y_r e'_r$ for $r = k, k-1, \dots, 1$, so that $v_0 = a \oplus u(y)$ and $v_r = a \oplus \bigoplus_{s = r+1}^k y_s e'_s$. Applying the recurrence inductively from $r = k$ down to $r = 1$ gives
$$\phi\big(a \oplus u(y)\big) = \phi(a) \left(\prod_{r=1}^k \beta_r^{y_r}\right) (-1)^{\sum_{r=1}^k y_r (z_r \cdot v_r)}$$
$$= \phi(a) \, i^{\sum_{r=1}^k \ell_r y_r} (-1)^{\sum_{r=1}^k (c'_r + z_r \cdot a) y_r + \sum_{1 \le r < s \le k} (z_r \cdot e'_s) y_r y_s}.$$
For any bits $m_1, \dots, m_k \in \{0, 1\}$ with integer sum $S = \sum_{r=1}^k m_r$, the elementary congruence $S \equiv (S \bmod 2) + 2\binom{S}{2} \pmod 4$ (checkable for $S \bmod 4 \in \{0, 1, 2, 3\}$) together with $\binom{S}{2} = \sum_{1 \le r < s \le k} m_r m_s$ gives
$$i^{\sum_{r=1}^k \ell_r y_r} = i^{\ell(y)} (-1)^{\sum_{1 \le r < s \le k} \ell_r \ell_s y_r y_s}, \qquad \ell(y) := \bigoplus_{r=1}^k \ell_r y_r \in \{0, 1\}.$$
Setting
$$q(y) := \sum_{r=1}^k (c'_r + z_r \cdot a) y_r \oplus \sum_{1 \le r < s \le k} (\ell_r \ell_s + z_r \cdot e'_s) y_r y_s \pmod 2 \in \mathrm{RM}(2, k),$$
we obtain $\phi(a \oplus u(y)) = \phi(a) \, i^{\ell(y)} (-1)^{q(y)}$ for all $y \in \mathbb{F}_2^k$. In particular, $|\phi(x)| = |\phi(a)|$ for all $2^k$ points $x \in A$ and $\phi(x) = 0$ for all $x \notin A$. Normalization $1 = \sum_{x \in A} |\phi(x)|^2 = 2^k |\phi(a)|^2$ forces $\phi(a) = e^{i\gamma} 2^{-k/2}$ for some $\gamma \in \mathbb{R}$. $\square$

### Lemma 4 (Reduction to real quadratic-phase affine subspaces)
*For every $f : \mathbb{F}_2^n \to \mathbb{F}_2$,*
$$F(|V_f\rangle) \le \max_{0 \le k \le n} \;\max_{\substack{A \subseteq \mathbb{F}_2^n \text{ affine} \\ \dim A = k}} \;\max_{q \in \mathrm{RM}(2, A)} 2^{k - n} \left(\mathbb{E}_{x \in A}\big[(-1)^{f(x) \oplus q(x)}\big]\right)^2,$$
*where $\mathrm{RM}(2, A)$ denotes the set of Boolean polynomials of degree at most $2$ in affine coordinates on $A$.*

**Proof.** Let $|\phi\rangle \in \mathrm{Stab}_n$ be arbitrary, written in the canonical form of Lemma 3 on an affine subspace $A = a + K$ of dimension $k$ with coordinates $x = a \oplus u(y)$ ($y \in \mathbb{F}_2^k$). Write $\tilde{f}(y) := f(a \oplus u(y))$. Then
$$\langle \phi | V_f \rangle = e^{-i\gamma} 2^{-(n + k)/2} \sum_{y \in \mathbb{F}_2^k} (-i)^{\ell(y)} (-1)^{\tilde{f}(y) \oplus q(y)}.$$
- **Case 1 ($\ell \equiv 0$).** Then
  $$|\langle \phi | V_f \rangle|^2 = 2^{-(n+k)} \left(\sum_{y \in \mathbb{F}_2^k} (-1)^{\tilde{f}(y) \oplus q(y)}\right)^2 = 2^{k - n} \left(\mathbb{E}_{x \in A}\big[(-1)^{f(x) \oplus q'(x)}\big]\right)^2,$$
  where $q'(a \oplus u(y)) := q(y)$ belongs to $\mathrm{RM}(2, A)$.
- **Case 2 ($\ell \not\equiv 0$).** Then $k \ge 1$, and $\mathbb{F}_2^k$ partitions into two parallel $(k-1)$-dimensional affine hyperplanes $H_b := \{y \in \mathbb{F}_2^k : \ell(y) = b\}$ ($b \in \{0, 1\}$), mapping under $y \mapsto a \oplus u(y)$ to two $(k-1)$-dimensional affine subspaces $A_0, A_1 \subseteq \mathbb{F}_2^n$ of size $2^{k-1}$. Setting $S_b := \sum_{y \in H_b} (-1)^{\tilde{f}(y) \oplus q(y)} \in \mathbb{Z}$, we have $\langle \phi | V_f \rangle = e^{-i\gamma} 2^{-(n+k)/2}(S_0 - i S_1)$, hence
  $$|\langle \phi | V_f \rangle|^2 = \frac{S_0^2 + S_1^2}{2^{n + k}} \le \frac{2 \max(S_0^2, S_1^2)}{2^{n + k}} = \max_{b \in \{0, 1\}} \frac{S_b^2}{2^{n + (k - 1)}} = \max_{b \in \{0, 1\}} 2^{(k-1) - n} \left(\mathbb{E}_{x \in A_b}\big[(-1)^{f(x) \oplus q'_b(x)}\big]\right)^2,$$
  where $q'_b$ is the restriction of $q'$ to $A_b$, which has degree at most $2$ in affine coordinates on $A_b$.

In both cases $|\langle \phi | V_f \rangle|^2$ is bounded by the claimed maximum. $\square$

---

## 4. Bias Tail Bound for Cubic Boolean Polynomials $\mathrm{RM}(3, k)$

We prove three elementary lemmas giving an explicit, non-asymptotic upper bound on the fraction of polynomials in $\mathrm{RM}(3, k)$ with bias at least $\varepsilon$ (following the derivative-majority $\delta$-net method of Kaufman–Lovett–Porat as presented in [4, Section 3.4.1 and Appendix B], tightened for $r = 3$ so that unique decoding occurs directly without recursion).

### Lemma 5 (Minimum relative Hamming weight of $\mathrm{RM}(r, k)$)
*Every nonzero polynomial $p \in \mathrm{RM}(r, k)$ ($0 \le r \le k$) satisfies*
$$\Pr_{x \in \mathbb{F}_2^k}\big[p(x) = 1\big] \ge 2^{-r}.$$

**Proof.** We induct on $k \ge 0$ (for all $0 \le r \le k$). When $r = 0$, the only nonzero polynomial is $p \equiv 1$, giving probability $1 = 2^0$. Suppose $r \ge 1$ and $k \ge 1$, and write $p(x_1, \dots, x_k) = x_k q(x') \oplus s(x')$ where $x' = (x_1, \dots, x_{k-1})$, $q \in \mathrm{RM}(r - 1, k - 1)$, and $s \in \mathrm{RM}(r, k - 1)$.
- If $q \equiv 0$, then $s \not\equiv 0$ has degree at most $\min(r, k-1)$, so by the induction hypothesis $\Pr_x[p(x) = 1] = \Pr_{x'}[s(x') = 1] \ge 2^{-\min(r, k-1)} \ge 2^{-r}$.
- If $q \not\equiv 0$, then for every $x' \in \mathbb{F}_2^{k-1}$ with $q(x') = 1$, the two values $p(x', 0) = s(x')$ and $p(x', 1) = s(x') \oplus 1$ are distinct, so exactly one equals $1$. Therefore,
  $$\Pr_{x \in \mathbb{F}_2^k}[p(x) = 1] = \frac{1}{2}\Pr_{x'}[s(x') = 1] + \frac{1}{2}\Pr_{x'}[s(x') \oplus q(x') = 1] \ge \frac{1}{2}\Pr_{x'}[q(x') = 1] \ge \frac{1}{2} \cdot 2^{-(r-1)} = 2^{-r}. \qquad \square$$

### Lemma 6 (Derivative cocycle identity and kernel dimension)
*Let $k \ge 1$, $t \ge 1$, and fix directions $y_1, \dots, y_t \in \mathbb{F}_2^k$.*
1. *For any $g : \mathbb{F}_2^k \to \mathbb{F}_2$ and any $u, v, x \in \mathbb{F}_2^k$,*
   $$(\Delta_{u \oplus v} g)(x) = (\Delta_v g)(x \oplus u) \oplus (\Delta_u g)(x).$$
   *Consequently, the tuple $(\Delta_{y_1} g, \dots, \Delta_{y_t} g)$ uniquely determines $\Delta_{y_I} g$ on all of $\mathbb{F}_2^k$ for every nonempty subset $I \subseteq [t]$, where $y_I := \bigoplus_{i \in I} y_i$.*
2. *Consider the $\mathbb{F}_2$-linear map $\Phi_{y_1, \dots, y_t} : \mathrm{RM}(3, k) \to \mathrm{RM}(2, k)^t$ defined by $\Phi_{y_1, \dots, y_t}(g) := (\Delta_{y_1} g, \dots, \Delta_{y_t} g)$. Let $r_0 := \dim_{\mathbb{F}_2} \mathrm{span}(y_1, \dots, y_t) \le \min(t, k)$. Then*
   $$\dim_{\mathbb{F}_2} \ker(\Phi_{y_1, \dots, y_t}) = \binom{k - r_0}{\le 3}, \qquad \text{and hence} \qquad |\mathrm{Im}(\Phi_{y_1, \dots, y_t})| \le |\mathrm{RM}(3, k)| \cdot 2^{-\binom{k - t}{\le 3}} \quad (t \le k).$$

**Proof.**
1. By direct cancellation in $\mathbb{F}_2$:
   $$(\Delta_v g)(x \oplus u) \oplus (\Delta_u g)(x) = \big(g(x \oplus u \oplus v) \oplus g(x \oplus u)\big) \oplus \big(g(x \oplus u) \oplus g(x)\big) = g(x \oplus u \oplus v) \oplus g(x) = (\Delta_{u \oplus v} g)(x).$$
   Induction on $|I| \ge 1$ immediately shows that $(\Delta_{y_1} g, \dots, \Delta_{y_t} g)$ determines $\Delta_{y_I} g$ on all of $\mathbb{F}_2^k$ for every nonempty $I \subseteq [t]$.
2. Let $W := \mathrm{span}(y_1, \dots, y_t)$ ($\dim W = r_0$). By part (1), $\{w \in \mathbb{F}_2^k : \Delta_w g \equiv 0\}$ is a linear subspace of $\mathbb{F}_2^k$, so $g \in \ker(\Phi_{y_1, \dots, y_t})$ iff $\Delta_w g \equiv 0$ for all $w \in W$. Choose a basis $w_1, \dots, w_{r_0}$ of $W$, extend it to a basis $w_1, \dots, w_k$ of $\mathbb{F}_2^k$, and let $T \in \mathrm{GL}(k, \mathbb{F}_2)$ map $w_j \mapsto e_j$ ($j = 1, \dots, k$). The map $g \mapsto \tilde{g} := g \circ T^{-1}$ is a linear automorphism of $\mathrm{RM}(3, k)$ satisfying $(\Delta_{e_j} \tilde{g})(z) = (\Delta_{w_j} g)(T^{-1}(z))$, so $\ker(\Phi_{y_1, \dots, y_t})$ is isomorphic to
   $$\{\tilde{g} \in \mathrm{RM}(3, k) : \Delta_{e_1} \tilde{g} = \dots = \Delta_{e_{r_0}} \tilde{g} = 0\}.$$
   In ANF $\tilde{g}(z) = \sum_{|S| \le 3} c_S \prod_{i \in S} z_i$, we have $(\Delta_{e_j} \tilde{g})(z) = \sum_{S \ni j,\, |S| \le 3} c_S \prod_{i \in S \setminus \{j\}} z_i$, which vanishes identically iff $c_S = 0$ for every $S \ni j$. Thus $\tilde{g}$ lies in the kernel iff $c_S = 0$ for all $S$ intersecting $\{1, \dots, r_0\}$, leaving precisely the $\binom{k - r_0}{\le 3}$ monomials supported inside $\{r_0 + 1, \dots, k\}$. By the rank–nullity theorem,
   $$|\mathrm{Im}(\Phi_{y_1, \dots, y_t})| = \frac{|\mathrm{RM}(3, k)|}{|\ker(\Phi_{y_1, \dots, y_t})|} = |\mathrm{RM}(3, k)| \cdot 2^{-\binom{k - r_0}{\le 3}}.$$
   When $t \le k$, $k - r_0 \ge k - t \ge 0$ implies $\binom{k - r_0}{\le 3} \ge \binom{k - t}{\le 3}$. $\square$

### Lemma 7 (Bias tail bound for $\mathrm{RM}(3, k)$)
*Let $k \ge 4$, let $\varepsilon \in (0, 1]$, and let $t \in \{1, \dots, k\}$ satisfy $2^t \ge 16 \varepsilon^{-2}$. Then*
$$\Pr_{g \sim \mathrm{RM}(3, k)}\big[ |\mathrm{bias}(g)| \ge \varepsilon \big] \le 2^{1 + k t - \binom{k - t}{\le 3}}.$$

**Proof.** Let $B(k, \varepsilon) := \{g \in \mathrm{RM}(3, k) : \mathrm{bias}(g) \ge \varepsilon\}$. Since $g \mapsto 1 \oplus g$ is a bijection on $\mathrm{RM}(3, k)$ negating $\mathrm{bias}(g)$, we have $|\{g \in \mathrm{RM}(3, k) : |\mathrm{bias}(g)| \ge \varepsilon\}| \le 2 |B(k, \varepsilon)|$.

Fix $g \in B(k, \varepsilon)$ and write $b := \mathrm{bias}(g) \ge \varepsilon > 0$. Sample $y_1, \dots, y_t \in \mathbb{F}_2^k$ independently and uniformly at random, and set $M := 2^t - 1$. For each nonempty $I \subseteq [t]$, let $y_I := \bigoplus_{i \in I} y_i$. We check that the family $\{y_I : \emptyset \ne I \subseteq [t]\}$ is pairwise independent and marginally uniform on $\mathbb{F}_2^k$:
- *Marginally uniform:* pick $i_0 \in I$; conditioning on $\{y_i : i \ne i_0\}$, $y_{i_0}$ is uniform on $\mathbb{F}_2^k$, so $y_I$ is uniform on $\mathbb{F}_2^k$.
- *Pairwise independent:* for any distinct nonempty $I \ne J \subseteq [t]$, without loss of generality pick $i_0 \in I \setminus J$, and pick any $j_0 \in J$ (if $J \setminus I \ne \emptyset$, pick $j_0 \in J \setminus I$; otherwise $J \subsetneq I$ and $j_0 \in J$ differs from $i_0$). Conditioning on all $y_\ell$ with $\ell \notin \{i_0, j_0\}$, for any $(u, v) \in \mathbb{F}_2^k \times \mathbb{F}_2^k$ the system $y_J = v$ and $y_I = u$ uniquely determines $y_{j_0}$ first and then $y_{i_0}$, hence occurs with probability $2^{-2k}$.

Now fix $x \in \mathbb{F}_2^k$ and define $Z_I := (-1)^{g(x \oplus y_I)} \in \{-1, +1\}$ for $\emptyset \ne I \subseteq [t]$, and $S := \sum_{\emptyset \ne I \subseteq [t]} Z_I$. Since $y_I$ is uniform on $\mathbb{F}_2^k$, $\mathbb{E}[Z_I] = \mathbb{E}_y[(-1)^{g(x \oplus y)}] = b$ and $\mathrm{Var}(Z_I) = 1 - b^2$. By pairwise independence of $\{Z_I\}$,
$$\mathbb{E}[S] = M b, \qquad \mathrm{Var}(S) = \sum_{\emptyset \ne I \subseteq [t]} \mathrm{Var}(Z_I) = M(1 - b^2).$$
Observe that $(\Delta_{y_I} g)(x) = g(x) \oplus g(x \oplus y_I)$ equals $g(x)$ iff $g(x \oplus y_I) = 0$ (i.e., $Z_I = +1$), and equals $1 \oplus g(x)$ iff $Z_I = -1$. Because $M = 2^t - 1$ is odd, the majority vote $\mathrm{Maj}\big((\Delta_{y_I} g)(x) : \emptyset \ne I \subseteq [t]\big)$ has no ties and disagrees with $g(x)$ iff $S < 0$. By Chebyshev's inequality (Markov's inequality on $(S - \mathbb{E}[S])^2$),
$$\Pr_{y_1, \dots, y_t}\Big[\mathrm{Maj}\big((\Delta_{y_I} g)(x) : \emptyset \ne I \subseteq [t]\big) \ne g(x)\Big] = \Pr[S < 0] \le \Pr\big[|S - \mathbb{E}[S]| > \mathbb{E}[S]\big]$$
$$\le \frac{\mathrm{Var}(S)}{(\mathbb{E}[S])^2} = \frac{1 - b^2}{M b^2} \le \frac{1 - \varepsilon^2}{M \varepsilon^2},$$
where the last inequality uses that $b \mapsto b^{-2} - 1$ is decreasing on $(0, 1]$. Since $2^t \ge 16 \varepsilon^{-2}$, we have $M = 2^t - 1 \ge 16 \varepsilon^{-2} - 1$, and therefore
$$\frac{1 - \varepsilon^2}{M \varepsilon^2} \le \frac{\varepsilon^{-2} - 1}{16 \varepsilon^{-2} - 1} < \frac{1}{16}$$
(cross-multiplying gives $16\varepsilon^{-2} - 16 < 16\varepsilon^{-2} - 1$, which holds unconditionally).

Averaging over $x \in \mathbb{F}_2^k$ and exchanging expectations,
$$\mathbb{E}_{y_1, \dots, y_t}\!\left[\Pr_{x \in \mathbb{F}_2^k}\Big[\mathrm{Maj}\big((\Delta_{y_I} g)(x) : \emptyset \ne I \subseteq [t]\big) \ne g(x)\Big]\right] < \frac{1}{16}.$$
Hence for each $g \in B(k, \varepsilon)$ there exists a tuple $Y(g) = (y_1, \dots, y_t) \in (\mathbb{F}_2^k)^t$ such that the majority function $h_g(x) := \mathrm{Maj}((\Delta_{y_I} g)(x) : \emptyset \ne I \subseteq [t])$ satisfies $\mathrm{dist}(g, h_g) := \Pr_x[g(x) \ne h_g(x)] < 1/16$.

Consider the map $\Psi : B(k, \varepsilon) \to \bigsqcup_{Y \in (\mathbb{F}_2^k)^t} \big(\{Y\} \times \mathrm{Im}(\Phi_Y)\big)$ sending $g \mapsto \big(Y(g),\, \Phi_{Y(g)}(g)\big)$. We claim $\Psi$ is **injective**: if $\Psi(g_1) = \Psi(g_2)$, then $Y(g_1) = Y(g_2) = Y$ and $\Phi_Y(g_1) = \Phi_Y(g_2)$, so by Lemma 6(1), $\Delta_{y_I} g_1 = \Delta_{y_I} g_2$ for all nonempty $I \subseteq [t]$, hence $h_{g_1} = h_{g_2}$. By the triangle inequality,
$$\Pr_{x \in \mathbb{F}_2^k}[(g_1 \oplus g_2)(x) = 1] = \mathrm{dist}(g_1, g_2) \le \mathrm{dist}(g_1, h_{g_1}) + \mathrm{dist}(h_{g_2}, g_2) < \frac{1}{16} + \frac{1}{16} = \frac{1}{8}.$$
Since $g_1 \oplus g_2 \in \mathrm{RM}(3, k)$, Lemma 5 ($r = 3$) forces $g_1 \oplus g_2 \equiv 0$, i.e., $g_1 = g_2$.

Counting the codomain of $\Psi$ via Lemma 6(2) yields
$$|B(k, \varepsilon)| \le \sum_{Y \in (\mathbb{F}_2^k)^t} |\mathrm{Im}(\Phi_Y)| \le 2^{k t} \cdot |\mathrm{RM}(3, k)| \cdot 2^{-\binom{k - t}{\le 3}}.$$
Multiplying by $2$ and dividing by $|\mathrm{RM}(3, k)|$ completes the proof. $\square$

---

## 5. Master Union Bound and Proofs of Theorems 1 and 2

Let $\binom{n}{k}_2 := \prod_{j=0}^{k-1} \frac{2^n - 2^j}{2^k - 2^j}$ be the Gaussian binomial coefficient counting $k$-dimensional linear subspaces of $\mathbb{F}_2^n$ (with $\binom{n}{0}_2 = \binom{n}{n}_2 = 1$). Notice the elementary bound for all $1 \le k \le n - 1$:
$$\binom{n}{k}_2 = 2^{k(n - k)} \prod_{j=0}^{k-1} \frac{1 - 2^{-(n-j)}}{1 - 2^{-(k-j)}} < \frac{2^{k(n - k)}}{\prod_{m=1}^{k} (1 - 2^{-m})} < 4 \cdot 2^{k(n - k)},$$
because $\prod_{m=1}^{k} (1 - 2^{-m}) = \frac{1}{2} \prod_{m=2}^{k} (1 - 2^{-m}) \ge \frac{1}{2}\big(1 - \sum_{m=2}^{k} 2^{-m}\big) = \frac{1}{2}(\frac{1}{2} + 2^{-k}) > \frac{1}{4}$ (by the Weierstrass product inequality $\prod_m (1 - a_m) \ge 1 - \sum_m a_m$ for $a_m \in [0, 1)$).

### Theorem 3 (Master Probability Bound on $F(|V_f\rangle)$)
*Let $n \ge 5$ and let $d \in \{4, \dots, n\}$ be an integer. For $f$ drawn uniformly at random from $\mathrm{RM}(3, n)$,*
$$\Pr_{f \sim \mathrm{RM}(3, n)}\big[ F(|V_f\rangle) \ge 2^{d - n} \big] \le \binom{n}{d}_2 2^{n - d - \binom{d}{3}} + \sum_{k = d + 1}^{n} \binom{n}{k}_2 2^{n - k + \frac{k(k+1)}{2} + 1 + k(k - d + 4) - \binom{d - 4}{\le 3}}.$$

**Proof.** Suppose $F(|V_f\rangle) \ge 2^{d - n}$. By Lemma 4, there exist $k \in \{0, \dots, n\}$, a $k$-dimensional affine subspace $A \subseteq \mathbb{F}_2^n$, and $q \in \mathrm{RM}(2, A)$ such that
$$2^{k - n} \left(\mathbb{E}_{x \in A}\big[(-1)^{f(x) \oplus q(x)}\big]\right)^2 \ge 2^{d - n}.$$
Because $|\mathbb{E}[\cdots]| \le 1$, we must have $k \ge d$.

Fix any $k$-dimensional affine subspace $A \subseteq \mathbb{F}_2^n$. Choose an invertible affine map $\tau : \mathbb{F}_2^n \to \mathbb{F}_2^n$ with $\tau(\mathbb{F}_2^k \times \{0\}^{n-k}) = A$. Because $f \mapsto f \circ \tau$ is a bijection on $\mathrm{RM}(3, n)$, restricting $f \circ \tau$ to $x_{k+1} = \dots = x_n = 0$ simply discards all monomials containing variables $x_{k+1}, \dots, x_n$, leaving all $\binom{k}{\le 3}$ monomials in $x_1, \dots, x_k$ of degree $\le 3$ independent and uniform in $\mathbb{F}_2$. Thus $f|_A$ (in affine coordinates on $A$) is uniformly distributed on $\mathrm{RM}(3, k)$.

- **Contribution of $k = d$.** The inequality becomes $|\mathbb{E}_{x \in A}[(-1)^{f(x) \oplus q(x)}]| = 1$, meaning $f|_A \oplus q$ is constant, i.e., $f|_A \in \mathrm{RM}(2, A)$. For a fixed $d$-dimensional affine subspace $A$, a uniform $g \in \mathrm{RM}(3, d)$ lies in $\mathrm{RM}(2, d)$ iff all $\binom{d}{3}$ degree-$3$ ANF coefficients vanish, which occurs with probability $2^{-\binom{d}{3}}$. Since there are $\binom{n}{d}_2 2^{n - d}$ affine subspaces of dimension $d$, the union bound over $A$ contributes $\binom{n}{d}_2 2^{n - d - \binom{d}{3}}$.

- **Contribution of $k \in \{d + 1, \dots, n\}$.** The inequality becomes $|\mathbb{E}_{x \in A}[(-1)^{f(x) \oplus q(x)}]| \ge \varepsilon_k := 2^{(d - k)/2}$. Changing $q$ by the additive constant $1$ leaves $|\mathbb{E}[\cdots]|$ unchanged, so modulo constants there are $2^{k + \binom{k}{2}} = 2^{k(k+1)/2}$ choices of $q \in \mathrm{RM}(2, A) / \mathbb{F}_2$, giving $N(n, k) := \binom{n}{k}_2 2^{n - k + k(k+1)/2}$ pairs $(A, q \bmod 1)$ of dimension $k$. For each fixed pair $(A, q)$, since $q \in \mathrm{RM}(2, k) \subseteq \mathrm{RM}(3, k)$, the polynomial $g := (f + q)|_A$ is uniformly distributed on $\mathrm{RM}(3, k)$. Set $t_k := k - d + 4$. Because $d \ge 4$ and $k \ge d + 1$, we have $5 \le t_k \le k$, $k - t_k = d - 4$, and
  $$2^{t_k} = 16 \cdot 2^{k - d} = 16 \varepsilon_k^{-2}.$$
  Applying Lemma 7 gives
  $$\Pr_{f \sim \mathrm{RM}(3, n)}\big[ |\mathrm{bias}((f + q)|_A)| \ge \varepsilon_k \big] \le 2^{1 + k(k - d + 4) - \binom{d - 4}{\le 3}}.$$
  Summing $N(n, k)$ times this bound over $k = d + 1, \dots, n$ yields the stated master bound. $\square$

### Proof of Theorem 1 (All $n \ge 74$)

Let $n \ge 74$ and set $d := \lfloor n/2 \rfloor \ge 37$, so $n \in \{2d, 2d + 1\}$ and $2^{d - n} \le 2^{-n/2}$. We upper bound each term in Theorem 3 using $\binom{n}{k}_2 < 4 \cdot 2^{k(n - k)}$ (for $k < n$) and $\binom{n}{n}_2 = 1$.

1. **The $k = d$ term.** Its exponent of $2$ is strictly less than
   $$E_0(n, d) := 2 + d(n - d) + n - d - \binom{d}{3} \le d^2 + 2d + 3 - \binom{d}{3} =: -Q(d),$$
   since $n - d \le d + 1$. For $d = 37$, $Q(37) = \binom{37}{3} - (37^2 + 74 + 3) = 7770 - 1446 = 6324$. Moreover, $Q(d + 1) - Q(d) = \binom{d}{2} - (2d + 3) = \frac{(d - 6)(d + 1)}{2} > 0$ for all $d \ge 7$. Thus the $k = d$ term is strictly less than $2^{-6324}$.

2. **The $k \in \{d + 1, \dots, n - 1\}$ terms and the $k = n$ term.** For $k \in \{d + 1, \dots, n - 1\}$, the $k$-th term is strictly less than $2^{E(n, d, k)}$, where
   $$E(n, d, k) := 2 + k(n - k) + n - k + \frac{k(k+1)}{2} + 1 + k(k - d + 4) - \binom{d - 4}{\le 3}$$
   $$= 3 + n + \frac{k^2}{2} + \left(n - d + \frac{7}{2}\right) k - \binom{d - 4}{\le 3}.$$
   For $k = n$, $\binom{n}{n}_2 = 1$ gives the exact exponent
   $$E_{\mathrm{exact}}(n, d, n) := \frac{n(n+1)}{2} + 1 + n(n - d + 4) - \binom{d - 4}{\le 3} = \frac{3}{2} n^2 - n d + \frac{9}{2} n + 1 - \binom{d - 4}{\le 3} = E(n, d, n) - 2.$$
   Observe that $E(n, d, k + 1) - E(n, d, k) = k + n - d + 4 \ge d + 1 + d + 4 = 2d + 5 \ge 79 > 1$ for all $k \in \{d + 1, \dots, n - 1\}$. In particular,
   $$E(n, d, n - 1) = E(n, d, n) - (2n - d + 3) = E_{\mathrm{exact}}(n, d, n) - (2n - d + 1) \le E_{\mathrm{exact}}(n, d, n) - 112,$$
   and summing the geometric bound gives
   $$\sum_{k = d + 1}^{n - 1} 2^{E(n, d, k)} \le 2 \cdot 2^{E(n, d, n - 1)} \le 2^{E_{\mathrm{exact}}(n, d, n) - 111}.$$
   Now bound $E_{\mathrm{exact}}(n, d, n)$ for $n \in \{2d, 2d + 1\}$:
   - If $n = 2d$: $E_{\mathrm{exact}}(2d, d, 2d) = 4d^2 + 9d + 1 - \binom{d - 4}{\le 3}$. At $d = 37$ ($n = 74$), $4(37)^2 + 9(37) + 1 = 5810$ while $\binom{33}{\le 3} = 1 + 33 + 528 + 5456 = 6018$, giving $E_{\mathrm{exact}}(74, 37, 74) = -208$.
   - If $n = 2d + 1$: $E_{\mathrm{exact}}(2d + 1, d, 2d + 1) = 4d^2 + 14d + 7 - \binom{d - 4}{\le 3} =: -P(d)$. Note that for both parities, $E_{\mathrm{exact}}(n, d, n) \le -P(d)$. At $d = 37$ ($n = 75$), $P(37) = 6018 - (5476 + 518 + 7) = 6018 - 6001 = 17$. By Pascal's identity,
     $$P(d + 1) - P(d) = \binom{d - 4}{\le 2} - (8d + 18) = \frac{d^2 - 7d + 14}{2} - (8d + 18) = \frac{d^2 - 23d - 22}{2} > 0$$
     for all $d \ge 24$ (since $d(d - 23) - 22 \ge 24 - 22 = 2$). Therefore $P(d) \ge 17$ for all $d \ge 37$.

3. **Conclusion.** Combining all terms for any $n \ge 74$:
   $$\Pr_{f \sim \mathrm{RM}(3, n)}\big[ F(|V_f\rangle) \ge 2^{\lfloor n/2 \rfloor - n} \big] < 2^{-6324} + (1 + 2^{-111}) 2^{-P(d)} < 2 \cdot 2^{-17} = 2^{-16} < 1.$$
   (At $n = 74$, the exact same bound gives $< 2^{-6324} + (1 + 2^{-111}) 2^{-208} < 2^{-207} < 10^{-62}$.) Hence there exists (in fact, more than a $1 - 2^{-16}$ fraction of) $f \in \mathrm{RM}(3, n)$ with $F(|V_f\rangle) < 2^{\lfloor n/2 \rfloor - n} \le 2^{-n/2}$. By Lemma 1, $V_f$ is a diagonal unitary at the third level of the Clifford hierarchy, and by Lemma 2,
   $$F(|V_f\rangle \otimes |V_f\rangle) \ge 2^{-n} > F(|V_f\rangle)^2 = F(|V_f\rangle) F(|V_f\rangle). \qquad \square$$

### Proof of Theorem 2 (Exponential Gap for All $n \ge 116$)

Let $n \ge 116$ and set $d := \lceil (10 n^2)^{1/3} \rceil + 5$.
1. **Verify $d < n/2$:** Since $d < (10 n^2)^{1/3} + 6$, it suffices to show $(n/2 - 6)^3 > 10 n^2$, which rearranges to
   $$n^3 - 116 n^2 + 432 n - 1728 = n^2(n - 116) + 432(n - 4) > 0,$$
   holding for every $n \ge 116$. Notice also $d \ge \lceil (10 \cdot 116^2)^{1/3} \rceil + 5 = 57$.
2. **Lower bound on $\binom{d - 4}{\le 3}$ and $\binom{d}{3}$:** Setting $u := d - 4 \ge (10 n^2)^{1/3} + 1$, the exact polynomial identity
   $$\binom{u}{\le 3} = 1 + u + \frac{u(u-1)}{2} + \frac{u(u-1)(u-2)}{6} = \frac{u^3 + 5u + 6}{6} = \frac{(u-1)^3 + 3(u-1)^2 + 8(u-1) + 12}{6} > \frac{(u - 1)^3}{6}$$
   yields $\binom{d - 4}{\le 3} > \frac{10 n^2}{6} = \frac{5}{3} n^2$. Furthermore, $\binom{d}{3} - \binom{d - 4}{\le 3} = \frac{9 d^2 - 51 d + 78}{6} > 0$ for all $d \in \mathbb{R}$ (discriminant $51^2 - 4 \cdot 9 \cdot 78 = -207 < 0$), so $\binom{d}{3} > \frac{5}{3} n^2$ as well.
3. **Evaluate Theorem 3:**
   - For $k = d$, since $d < n/2$, $E_0(n, d) = 2 + d(n - d) + n - d - \binom{d}{3} < \frac{1}{4} n^2 + n + 2 - \frac{5}{3} n^2 < -\frac{1}{6} n^2 - 100$.
   - For $k = n$,
     $$E_{\mathrm{exact}}(n, d, n) = \frac{3}{2} n^2 - n\left(d - \frac{9}{2}\right) + 1 - \binom{d - 4}{\le 3} < -\frac{1}{6} n^2 - 116\left(57 - \frac{9}{2}\right) + 1 < -\frac{1}{6} n^2 - 100.$$
   - For $k \in \{d + 1, \dots, n - 1\}$, $E(n, d, k + 1) - E(n, d, k) = k + n - d + 4 > 1$ and $E(n, d, n - 1) = E_{\mathrm{exact}}(n, d, n) - (2n - d + 1) < -\frac{1}{6} n^2 - 100$, so $\sum_{k=d+1}^{n-1} 2^{E(n, d, k)} \le 2 \cdot 2^{-\frac{1}{6} n^2 - 100}$.
   Summing all terms gives $\Pr[F(|V_f\rangle) \ge 2^{d - n}] < 4 \cdot 2^{-n^2/6 - 100} < 2^{-n^2/6}$.

Every $f$ outside this bad event satisfies $F(|V_f\rangle) < 2^{-n + d}$, immediately giving:
1. $F(|V_f\rangle \otimes |V_f\rangle) / F(|V_f\rangle)^2 > 2^{-n} / 2^{-2n + 2d} = 2^{n - 2d} = 2^{n - O(n^{2/3})}$.
2. Using the rank-$2^n$ stabilizer projector $\Pi = I^{\otimes n}$ in Bravyi et al. [1, Definition 9], $F_n(|V_f\rangle) = 2^{-n/2} \langle V_f | I^{\otimes n} | V_f \rangle = 2^{-n/2} > 2^{-n + d} > F_0(|V_f\rangle)$, so $|V_f\rangle$ is not stabilizer-aligned.
3. For the $2n$-qubit diagonal unitary $V_f \otimes V_f$, conjugating any single-qubit $X_j$ on either register yields $(V_f X_j V_f^\dagger) \otimes I$ or $I \otimes (V_f X_j V_f^\dagger)$, both Clifford by Lemma 1. Hence $|V_f\rangle \otimes |V_f\rangle = |V_f \otimes V_f\rangle$ is itself a Clifford magic state. By [1, Proposition 2], $\xi(|V\rangle) = F(|V\rangle)^{-1}$ for every Clifford magic state $|V\rangle$, yielding $\xi(|V_f\rangle \otimes |V_f\rangle) / \xi(|V_f\rangle)^2 = F(|V_f\rangle)^2 / F(|V_f\rangle \otimes |V_f\rangle) < 2^{-n + 2d}$. $\square$

---

## 6. Small-$n$ Context and Why Counterexamples Require Larger $n$

1. **Known positive regime ($n \le 3$):** Bravyi et al. [1, Theorem 5 and Corollary 3] proved that every pure state on $n \le 3$ qubits is stabilizer-aligned, so $F(|V\rangle \otimes |W\rangle) = F(|V\rangle) F(|W\rangle)$ whenever at least one factor acts on $\le 3$ qubits (and indeed whenever $F(|V\rangle) \ge 1/4$ or $F(|W\rangle) \ge 1/4$, by [1, Corollary 4]).
2. **Why $F(|V_f\rangle) < 2^{-n/2}$ cannot occur at small $n$:** Even for a Haar-random $n$-qubit state, the typical maximum overlap over $|\mathrm{Stab}_n| = 2^n \prod_{j=1}^n (2^j + 1) \approx 2^{n^2/2 + O(n)}$ stabilizer states is $\approx (\ln |\mathrm{Stab}_n|) / 2^n \approx \frac{\ln 2}{2} n^2 2^{-n}$, which does not fall below $2^{-n/2}$ until $n \ge 11$. Moreover, for pure cubic Boolean functions $f \in \mathrm{RM}(3, n)$, any $k$-dimensional linear subspace $K \subseteq \mathbb{F}_2^n$ on which the alternating trilinear form $T_f(x, y, z) = \Delta_x \Delta_y \Delta_z f$ vanishes (an isotropic subspace) satisfies $f|_K \in \mathrm{RM}(2, K)$, automatically producing a stabilizer state $|\phi\rangle$ supported on $K$ with $|\langle \phi | V_f \rangle|^2 = 2^{k - n}$. By dimension counting on the Grassmannian ($\dim \mathrm{Gr}(k, n) = k(n - k)$ versus $\binom{k}{3}$ cubic constraints), isotropic subspaces of dimension $k \ge \lceil n/2 \rceil$ generically exist up to $n = 15$ (where $8(15 - 8) = 56 = \binom{8}{3}$), whereas asymptotically the maximum isotropic dimension shrinks to $O(\sqrt{n}) \ll n/2$, permitting the exponential suppression $F(|V_f\rangle) < 2^{-n + O(n^{2/3})}$ established in Theorem 2.
3. **Exact finite-$n$ computational cross-checks:** Our standalone verification script `verify_all.py` independently verifies all finite algebraic lemmas exhaustively at small $n$ (Clifford-hierarchy membership, Bell-pair overlap, exact stabilizer state enumeration for $n = 1, 2, 3$ with counts $6, 60, 1080$, reduction to real quadratic phases, minimum distance $1/8$ of $\mathrm{RM}(3, 3)$ and $\mathrm{RM}(3, 4)$, pairwise independence, cocycle identity, exact kernel dimensions via $\mathbb{F}_2$ Gaussian elimination, exact bias distribution of $\mathrm{RM}(3, 4)$), and certifies the Master Bound of Theorem 3 with exact arbitrary-precision rational arithmetic (`fractions.Fraction`) for all $n \in [74, 250]$ (Theorem 1) and $n \in [116, 400]$ (Theorem 2).

---

## References

1. S. Bravyi, D. Browne, P. Calpin, E. Campbell, D. Gosset, and M. Howard, *Simulation of quantum circuits by low-rank stabilizer decompositions*, Quantum **3**, 181 (2019), `https://arxiv.org/abs/1808.00128`.
2. Z.-W. Liu and A. Winter, *Many-Body Quantum Magic*, PRX Quantum **3**, 020333 (2022), `https://journals.aps.org/prxquantum/pdf/10.1103/PRXQuantum.3.020333`.
3. R. Rubboli, R. Takagi, and M. Tomamichel, *Mixed-state additivity properties of magic monotones based on quantum relative entropies for single-qubit states and beyond*, Quantum **8**, 1492 (2024), `https://quantum-journal.org/papers/q-2024-10-04-1492/pdf/`.
4. O. Sberlo and A. Shpilka, *On the Performance of Reed-Muller Codes with respect to Random Errors and Erasures*, `https://arxiv.org/abs/1811.12447` (Section 3.4.1 and Appendix B, expounding Lemma 2.4 of Kaufman, Lovett, and Porat, IEEE Trans. Inf. Theory **58**(5), 2689–2696 (2012)).
5. A. Heimendahl, F. Montealegre-Mora, F. Vallentin, and D. Gross, *Stabilizer extent is not multiplicative*, Quantum **5**, 400 (2021), `https://quantum-journal.org/papers/q-2021-02-24-400/pdf/`.
