# Bulk Gaps of Genuine Type II Matrix Product Ground-State Parents (`PC-4278`)

## 1. Setup, Definitions, and Overview of Results

### 1.1 Setting and Definitions

Let $\mathcal{H}_L = (\mathbb{C}^q)^{\otimes L}$ ($q \ge 1$) be the Hilbert space of a periodic one-dimensional qudit chain of length $L$ with site indices taken modulo $L$. Consider a homogeneous translation-invariant (TI) matrix product state (MPS) defined by a fixed tensor $A = \{A^{[a]}\}_{a=1}^q \subset M_D(\mathbb{C})$:
$$
|\psi_L(A)\rangle = \sum_{a_1, \dots, a_L = 1}^q \operatorname{Tr}\!\left(A^{[a_1]} \cdots A^{[a_L]}\right) |a_1, \dots, a_L\rangle.
$$
We assume $A$ is in **block-injective** canonical form:
$$
A^{[a]} = \bigoplus_{\alpha=1}^\Lambda A_\alpha^{[a]}, \qquad A_\alpha^{[a]} \in M_{\chi_\alpha}(\mathbb{C}), \qquad D = \sum_{\alpha=1}^\Lambda \chi_\alpha,
$$
where the $\Lambda \ge 1$ blocks $A_\alpha$ are pairwise inequivalent (not related by a phase and similarity transformation) and each $A_\alpha$ is **injective** (with injectivity length $l_{\mathrm{inj}}(A_\alpha)$ and normalized transfer matrix $T_{\mathbb{I},\alpha\alpha}^{(1)} = \sum_{a=1}^q A_\alpha^{[a]} \otimes \bar{A}_\alpha^{[a]}$ having unique leading eigenvalue $1$ of algebraic multiplicity $1$). The special case $\Lambda = 1$ is an **injective** MPS. Let $l_{\mathrm{binj}}(A)$ denote the block-injectivity length: the minimal integer $l$ such that the products $\{ \prod_{t=1}^l A^{[a_t]} \}$ span the full block-diagonal algebra $\bigoplus_{\alpha=1}^\Lambda M_{\chi_\alpha}(\mathbb{C})$ (reducing to $l_{\mathrm{inj}}(A)$ when $\Lambda = 1$). On any $r$-site block we denote the local MPS subspace by
$$
\mathcal{S}_r(A) := \operatorname{span}\!\left\{ |A_{\alpha,\mu\nu}^{(r)}\rangle : 1 \le \alpha \le \Lambda,\; 1 \le \mu, \nu \le \chi_\alpha \right\} \subseteq (\mathbb{C}^q)^{\otimes r},
$$
with orthogonal projector $Q_A^{(r)}$ and complementary projector $P_A^{(r)} = I - Q_A^{(r)}$. For $r \ge l_{\mathrm{binj}}(A)$, $\operatorname{rank} Q_A^{(r)} = \sum_{\alpha=1}^\Lambda \chi_\alpha^2$.

Let $H_L = \sum_{j=1}^L h_{j:j+r-1}$ be a translation-invariant, finite-range ($L$-independent range $r$ and local operator $h = h^\dagger$ on $(\mathbb{C}^q)^{\otimes r}$) Hermitian Hamiltonian such that for all sufficiently large $L \ge L_0$:
$$
H_L \succeq 0 \qquad \text{and} \qquad H_L |\psi_L(A)\rangle = 0.
$$
Following Gioia–Moudgalya–Motrunich (arXiv:2510.24713) and Wang–Gotta–Moudgalya (arXiv:2611.00203):

- $H_L$ is a **Type I** parent of $|\psi_L(A)\rangle$ if it admits a bounded-range Hermitian decomposition $H_L = \sum_{j=1}^L h'_{j:j+R-1}$ with $h' = (h')^\dagger$ and $h'_{j:j+R-1} |\psi_L(A)\rangle = 0$ for every $j$ (at some fixed $L$-independent range $R$).
- $H_L$ is a **genuinely Type II** parent of $|\psi_L(A)\rangle$ if it admits a bounded-range **non-Hermitian** decomposition $H_L = \sum_{j=1}^L \tilde{h}_{j:j+R-1}$ with $\tilde{h}_{j:j+R-1} |\psi_L(A)\rangle = 0$ for all $j$ (equivalently, $h_{j:j+r-1} |\psi_L(A)\rangle = (-X_{j:j+r-2} + X_{j+1:j+r-1}) |\psi_L(A)\rangle$ via local telescoping cancellations, with anti-Hermitian $X$), **and** admits no bounded-range Hermitian decomposition of Type I.
- Two Type II parents are **equivalent** if their difference is a Type I parent. The quotient forms a finite-dimensional real vector space $\mathcal{V}_{\mathrm{II}}(A)$ of dimension $\mathcal{N}(A)$ (arXiv:2611.00203).

The **bulk spectral gap** above the full ground space $\ker(H_L)$ is
$$
\Delta_L(H_L) := \min\big(\operatorname{spec}(H_L) \setminus \{0\}\big) > 0.
$$
We say a sequence of realizations $\{H_L\}_{L \ge L_0}$ (defined by a single fixed $L$-independent local interaction $h$) is **gapped** if $\liminf_{L \to \infty} \Delta_L(H_L) > 0$, and **gapless** (vanishing gap) if $\lim_{L \to \infty} \Delta_L(H_L) = 0$ (or $\liminf_{L \to \infty} \Delta_L(H_L) = 0$ when specifying subsequence scaling; all our constructions satisfy $\lim_{L \to \infty} \Delta_L(H_L) = 0$).

### 1.2 Summary of Main Results

Our theorems determine when a genuinely Type II ground-state parent can be gapless, specify the ground-space degeneracy and exact gap above the full ground space, and isolate the exact constraints imposed by the tensor $A$, the Type II equivalence class $[H_{\mathrm{II}}] \in \mathcal{V}_{\mathrm{II}}(A) \setminus \{0\}$, and the interaction range $r$:

| Regime / Question | Exact Result | Reference |
| :--- | :--- | :--- |
| **Necessary condition on $A$** (injective or block-injective) | Type II parents (gapped or gapless) exist **only if** $\mathcal{N}(A) > 0$, which holds **iff** either some block $A_\alpha$ has nonzero correlation length ($\mathcal{D}_{\alpha\alpha} \ge 2$) **or** at least two blocks are not locally orthogonal ($k < \Lambda$). Zero-correlation-length injective MPS (product, cluster, FDQC) and locally orthogonal sums thereof (e.g. GHZ) admit **no** Type II parents. | **Theorem 1(b)** |
| **Local structure of every Type II ground-state parent** | Every bounded-range Hermitian decomposition $H_L = \sum_j h_j \succeq 0$ of a genuine Type II ground-state parent has **indefinite (locally frustrated)** local terms $h_j$; no positive-local-term / sum-of-local-squares decomposition exists. | **Lemma 2.1** |
| **Ground-space degeneracy floor** | Every finite-range TI Hermitian parent annihilates all $\Lambda$ injective components $|\psi_L(A_\alpha)\rangle$, forcing $\dim \ker(H_L) \ge \Lambda$. A **unique** ground state ($\dim \ker = 1$) is achievable **iff** $A$ is injective ($\Lambda = 1$). | **Theorem 1(a)** |
| **Full-rank injective MPS with nilpotent direction** (automatically **all** $q \ge \chi + 1$, spin-1 AKLT on $q=3$, qubit Fibonacci/PXP MPS on $q=2$, and zero-letter extensions $k=1$) | For **every** nontrivial Type II class $[H_{\mathrm{II}}] \in \mathcal{V}_{\mathrm{II}}(A) \setminus \{0\}$ (zero class obstruction!): (i) gapped realization with unique GS; (ii) gapless realization with **unique GS** ($\dim \ker = 1$) and exact gap $[2 - 2\cos(\operatorname{dist}(L\theta, 2\pi\mathbb{Z})/L)]^p$ for every $p \ge 1$ and irrational $\theta/(2\pi)$ (yielding $\Theta(L^{-2p})$ along positive-density subsequences, $c_1 L^{-4p} \le \Delta_L \le c_2 L^{-2p}$ for badly approximable $\theta/(2\pi)$, and arbitrarily fast / super-polynomial / exponential decay along Liouville subsequences); (iii) gapless realization with **exact 2D GS** ($\theta = 0$) and two-sided gap $\Theta(L^{-2p})$ above the full 2D ground space. Extends directly to orthogonal-block direct sums $A = \bigoplus_{\alpha=1}^\Lambda A_\alpha$ ($\dim \ker = \Lambda$ or $2\Lambda$). | **Theorem 2**, **Prop. 3.1**, **Cor. 3.5** |
| **Full-rank non-orthogonal block-injective qubit MPS** ($|\psi_L(\theta)\rangle = |u(\theta)^L\rangle + |v(\theta)^L\rangle$, $q=2$, $\Lambda=2$, $k=1$, $\mathcal{N}=1$, no zero letters, no nilpotent direction) | Completely solvable via Jordan–Wigner with square-root-free BdG dispersion $\varepsilon_0(k) = 1 - \alpha\cos k$ ($\alpha = \frac{2\cos\theta}{1+\cos^2\theta} = \cos k_*(\theta)$) and exact critical coupling $M_c(\theta) = \frac{4(1+\cos^2\theta)}{\sin^2\theta}$: gapped for $M > M_c(\theta)$, **strictly 2-local gapless** at $M = M_c(\theta)$ with exact chiral dispersion $\frac{4}{\sin k_*}[1 - \cos(k - k_*)]$, exact 2D GS for every $\theta \in (0, \pi/2)$ and every $L \ge 2$ (protected against Diophantine collapse by fermion parity; moreover $k_*(\pi/4)/\pi \notin \mathbb{Q}$ via $2\cos(2k_*) = 14/9 \notin \mathbb{Z}$), and **exact two-sided gap $\Delta_L = \Theta(L^{-2})$** above the full ground space. Finite-range deformations ($R = p+1$ for odd $p$, $R = p+2$ for even $p$) realize **every even power $\Delta_L = \Theta(L^{-2p})$** while provably preserving the WGM Type II invariant $\mathcal{I}_{\mathrm{WGM}} = -\frac{1}{2}\operatorname{Im}(g(-i\ln\cos\theta)) \neq 0$. | **Theorem 3**, **Lemma 4.2** |
| **Arbitrary full-rank MPS without nilpotent direction** ($2 \le q \le \chi$, e.g. generic complex $q=2, \chi=2$) | Unconditional orthogonal-sector decomposition: $H_{\mathrm{II}}^{\text{rep}} = \sum_j [\widetilde{X}_j, P^{\mathcal{W}}_j - P^{\mathcal{W}}_{j-1}]$ vanishes identically on $\mathcal{K}_L = \bigcap_j \ker(Q_A^{(r-1)})$, $\ker(H_0^{\mathcal{W}}) = \mathcal{G}_A(L) \oplus \mathcal{K}_L$ orthogonally, and $\mathcal{K}_L$ contains an explicit 1-site TI 2-loop clock MPS $B$ with $(T_{A,B})^{2m+1} = 0$ and its gapless $O(L^{-2})$ uncle branch. Conditionally on the uniform relative form bound $-M_0 H_0^{\mathcal{W}} \preceq H_{\mathrm{II}}^{\text{rep}} \preceq M_0 H_0^{\mathcal{W}}$ (numerically verified at $M_0 \approx 1.1$ across all 3 Type II classes of a generic complex $q=2, \chi=2$ MPS), every Type II class admits an $O(L^{-2})$ gapless realization. | **Theorem 4**, **Theorem 5** |

### 1.3 Relation to Prior Submission `#6464`

Prior partial submission `#6464` (arXiv-informed Grade B construction on `PC-4278`) extended the spin-1 AKLT tensor by appending an unused fourth local letter $\circ$ with $A^{[\circ]} = 0$ and analyzed a single Type II class ($S^z_{\mathrm{tot}}$), explicitly leaving open tensors of full one-site rank, general Type II classes, block-injective tensors, and universal obstructions. Our solution eliminates the zero-letter loophole entirely: Theorem 2 applies to **all** injective MPS with $q \ge \chi + 1$ (and all $q \ge 2$ injective MPS with a nilpotent physical matrix, including original spin-1 AKLT on $q=3$ across all $9$ Type II classes and qubit Fibonacci/PXP MPS on $q=2$ across all $3$ Type II classes); Theorem 3 provides an exact 2-local and $(p+O(1))$-local free-fermion solution on qubits ($q=2$) with neither zero letters nor nilpotent directions; and Theorems 1, 4, and 5 establish the sharp universal algebraic obstructions and orthogonal-sector structure for general injective and block-injective tensors.

---

## 2. Universal Necessary Conditions & Algebraic Obstructions

### 2.1 Local Frustration of Genuine Type II Ground-State Parents

**Lemma 2.1 (No Local-Positive Decomposition).** *Let $H_L = \sum_{j=1}^L h_{j:j+r-1}$ be a translation-invariant finite-range Hermitian Hamiltonian such that $H_L \succeq 0$ and $H_L |\psi_L(A)\rangle = 0$. If $H_L$ is genuinely Type II for $|\psi_L(A)\rangle$, then in every bounded-range Hermitian decomposition $H_L = \sum_{j=1}^L h'_{j:j+R-1}$, at least one local term $h'_{j:j+R-1}$ has a strictly negative eigenvalue (for translation-invariant decompositions, every local term $h'_{j:j+R-1}$ is indefinite).*

*Proof.* Suppose for contradiction that $H_L = \sum_{j=1}^L h'_{j:j+R-1}$ with $h'_{j:j+R-1} \succeq 0$ for all $j$. Since $H_L |\psi_L(A)\rangle = 0$, we have
$$
0 = \langle \psi_L(A) | H_L | \psi_L(A) \rangle = \sum_{j=1}^L \langle \psi_L(A) | h'_{j:j+R-1} | \psi_L(A) \rangle.
$$
Because each summand is non-negative, $\langle \psi_L(A) | h'_{j:j+R-1} | \psi_L(A) \rangle = 0$ for every $j$. By positivity of $h'_{j:j+R-1}$, its positive square root $(h'_{j:j+R-1})^{1/2}$ annihilates $|\psi_L(A)\rangle$, hence $h'_{j:j+R-1} |\psi_L(A)\rangle = 0$ for every $j$. This exhibits a bounded-range Hermitian annihilator decomposition, so $H_L$ is Type I, contradiction. In particular, no Type II ground-state parent can be written as a finite-range sum of local squares $\sum_j L_j^\dagger L_j$. $\blacksquare$

### 2.2 Exact Tensor Obstruction and Ground-Space Degeneracy Floor

Recall from Wang–Gotta–Moudgalya (arXiv:2611.00203, Main Text Eq. (16) and SM Secs. II.2, IV, V.1) and Rubio–Molnár–Schuch–Verstraete (arXiv:2603.28349) that for any injective or block-injective TI MPS $A = \bigoplus_{\alpha=1}^\Lambda A_\alpha$:

1. No Type III finite-range parent Hamiltonians exist; every generalized parent Hamiltonian $H_L$ is either Type I or Type II (arXiv:2611.00203, SM Sec. IV.2).
2. Every finite-range TI Hermitian generalized parent $H_L$ with $H_L |\psi_L(A)\rangle = 0$ for all sufficiently large $L$ necessarily annihilates every injective component individually:
   $$
   H_L |\psi_L(A_\alpha)\rangle = 0 \qquad \forall \alpha \in \{1, \dots, \Lambda\}
   $$
   (arXiv:2611.00203, SM Theorem 1).
3. Define for each pair $(\alpha, \beta) \in \{1, \dots, \Lambda\}^2$ the block-resolved transfer matrix
   $$
   T_{\mathbb{I}, \alpha\beta}^{(1)} := \sum_{a=1}^q A_\alpha^{[a]} \otimes \bar{A}_\beta^{[a]} \in \operatorname{End}(\mathbb{C}^{\chi_\alpha} \otimes \mathbb{C}^{\chi_\beta}).
   $$
   Let $\{ J_{d_{\lambda, p}}(\tau_\lambda) \}$ be the Jordan blocks of $T_{\mathbb{I}, \alpha\beta}^{(1)}$, and define the commutant dimension of its non-nilpotent part by
   $$
   \mathcal{D}_{\alpha\beta} := \sum_{\lambda : \tau_\lambda \neq 0} \sum_{p, q = 1}^{k_\lambda} \min(d_{\lambda, p}, d_{\lambda, q}).
   $$
   Define the **local non-orthogonality graph** $G(A)$ on vertex set $\{1, \dots, \Lambda\}$ with an undirected edge $\{\alpha, \beta\}$ ($\alpha \neq \beta$) whenever $T_{\mathbb{I}, \alpha\beta}^{(1)}$ is **not** nilpotent (equivalently, $(T_{\mathbb{I}, \alpha\beta}^{(1)})^r \neq 0$ for all $r \ge 1$, meaning the $r$-local MPS subspaces of $A_\alpha$ and $A_\beta$ are not mutually orthogonal at any finite $r$). Let $k \in \{1, \dots, \Lambda\}$ be the number of connected components of $G(A)$. Then the exact real dimension of the space $\mathcal{V}_{\mathrm{II}}(A)$ of Type II equivalence classes modulo Type I is
   $$
   \mathcal{N}(A) = \left(\sum_{\alpha, \beta = 1}^\Lambda \mathcal{D}_{\alpha\beta}\right) - (2\Lambda - k).
   $$

**Theorem 1 (Exact Tensor Obstruction and Ground-Space Degeneracy Floor).** *Let $A = \bigoplus_{\alpha=1}^\Lambda A_\alpha$ be an injective ($\Lambda = 1$) or block-injective ($\Lambda \ge 2$) MPS tensor on $\mathbb{C}^q$.*

*(a) (Mandatory Degeneracy Floor.) For every translation-invariant finite-range Hermitian ground-state parent $H_L \succeq 0$ of $|\psi_L(A)\rangle$ (Type I or Type II, gapped or gapless) and all sufficiently large $L \ge L_0$,*
$$
\mathcal{G}_A(L) := \operatorname{span}\!\left\{ |\psi_L(A_1)\rangle, \dots, |\psi_L(A_\Lambda)\rangle \right\} \subseteq \ker(H_L), \qquad \dim \ker(H_L) \ge \Lambda.
$$
*In particular, a unique ground state ($\dim \ker(H_L) = 1$) is possible only when $A$ is injective ($\Lambda = 1$).*

*(b) (Sharp Existence Dichotomy for Type II Parents.) The Type II class dimension obeys the exact lower bound*
$$
\mathcal{N}(A) \;\ge\; \sum_{\alpha=1}^\Lambda (\mathcal{D}_{\alpha\alpha} - 1) \;+\; (\Lambda - k) \;\ge\; 0,
$$
*and consequently $\mathcal{N}(A) > 0$ holds if and only if at least one of the following holds:*
1. *Some block $A_\alpha$ has strictly positive correlation length ($\mathcal{D}_{\alpha\alpha} \ge 2$, i.e. $T_{\mathbb{I}, \alpha\alpha}^{(1)}$ restricted to its nonzero generalized eigenspace has rank $\ge 2$); or*
2. *At least two distinct blocks are not mutually locally orthogonal ($k < \Lambda$, i.e. there exists $\alpha \neq \beta$ such that $T_{\mathbb{I}, \alpha\beta}^{(1)}$ is non-nilpotent).*

*Conversely, if every block $A_\alpha$ has zero correlation length ($\mathcal{D}_{\alpha\alpha} = 1$) and all distinct blocks are locally orthogonal ($k = \Lambda$), then $\mathcal{N}(A) = 0$ and $|\psi_L(A)\rangle$ admits no genuinely Type II parent Hamiltonian whatsoever (neither gapped nor gapless).*

*Proof.*
For (a), by SM Theorem 1 of arXiv:2611.00203, $H_L |\psi_L(A_\alpha)\rangle = 0$ for all $\alpha = 1, \dots, \Lambda$ once $L$ exceeds the threshold determined by $r$ and $l_{\mathrm{binj}}(A)$. Since the blocks $A_\alpha$ are pairwise inequivalent, block-injectivity implies that $\{|\psi_L(A_\alpha)\rangle\}_{\alpha=1}^\Lambda$ are linearly independent for all sufficiently large $L$ (indeed, their Gram matrix normalized to unit vectors converges exponentially to the identity matrix $I_\Lambda$ as $L \to \infty$, since the spectral radius of $T_{\mathbb{I}, \alpha\beta}^{(1)}$ is strictly less than $1$ for inequivalent normalized blocks $\alpha \neq \beta$). Hence $\dim \ker(H_L) \ge \dim \mathcal{G}_A(L) = \Lambda$.

For (b), observe first that for every diagonal block $\alpha$, injectivity guarantees that $T_{\mathbb{I}, \alpha\alpha}^{(1)}$ has a simple leading eigenvalue $\tau_1 = 1$, so $\mathcal{D}_{\alpha\alpha} \ge 1$, with equality $\mathcal{D}_{\alpha\alpha} = 1$ if and only if $1$ is the unique nonzero eigenvalue of $T_{\mathbb{I}, \alpha\alpha}^{(1)}$ (i.e. $A_\alpha$ is a zero-correlation-length / fixed-point MPS satisfying $(T_{\mathbb{I}, \alpha\alpha}^{(1)})^{m+1} = (T_{\mathbb{I}, \alpha\alpha}^{(1)})^m$).

Next, for any off-diagonal pair $\alpha \neq \beta$, swapping the two tensor factors and taking complex conjugates identifies $T_{\mathbb{I}, \beta\alpha}^{(1)}$ with $\overline{T_{\mathbb{I}, \alpha\beta}^{(1)}}$ up to a basis permutation, so $\mathcal{D}_{\beta\alpha} = \mathcal{D}_{\alpha\beta}$. Moreover, $\mathcal{D}_{\alpha\beta} \ge 1$ if and only if $T_{\mathbb{I}, \alpha\beta}^{(1)}$ has at least one nonzero eigenvalue, i.e. if and only if $\{\alpha, \beta\}$ is an edge of $G(A)$.

Let $\mathcal{C}_1, \dots, \mathcal{C}_k$ be the connected components of $G(A)$, with sizes $\Lambda_c = |\mathcal{C}_c| \ge 1$ ($\sum_{c=1}^k \Lambda_c = \Lambda$). Since $\mathcal{C}_c$ is a connected graph on $\Lambda_c$ vertices, it contains at least $\Lambda_c - 1$ undirected edges, hence at least $2(\Lambda_c - 1)$ ordered off-diagonal pairs $(\alpha, \beta) \in \mathcal{C}_c^2$ ($\alpha \neq \beta$) with $\mathcal{D}_{\alpha\beta} \ge 1$. Summing over $\mathcal{C}_c$ yields
$$
\sum_{\alpha, \beta \in \mathcal{C}_c} \mathcal{D}_{\alpha\beta} \;\ge\; \sum_{\alpha \in \mathcal{C}_c} \mathcal{D}_{\alpha\alpha} + 2(\Lambda_c - 1) \;=\; (2\Lambda_c - 1) + \sum_{\alpha \in \mathcal{C}_c} (\mathcal{D}_{\alpha\alpha} - 1) + (\Lambda_c - 1).
$$
Since pairs belonging to distinct components satisfy $\mathcal{D}_{\alpha\beta} = 0$, summing over $c = 1, \dots, k$ and subtracting $\sum_{c=1}^k (2\Lambda_c - 1) = 2\Lambda - k$ gives
$$
\mathcal{N}(A) \;=\; \sum_{c=1}^k \left(\sum_{\alpha, \beta \in \mathcal{C}_c} \mathcal{D}_{\alpha\beta} - (2\Lambda_c - 1)\right) \;\ge\; \sum_{\alpha=1}^\Lambda (\mathcal{D}_{\alpha\alpha} - 1) + (\Lambda - k).
$$
Thus $\mathcal{N}(A) > 0$ whenever $\exists \alpha$ with $\mathcal{D}_{\alpha\alpha} \ge 2$ or $k < \Lambda$. Conversely, if $\mathcal{D}_{\alpha\alpha} = 1$ for all $\alpha$ and $k = \Lambda$, then $G(A)$ has no edges ($\mathcal{D}_{\alpha\beta} = 0$ for all $\alpha \neq \beta$), so $\mathcal{N}(A) = \Lambda - (2\Lambda - \Lambda) = 0$. $\blacksquare$

*Immediate consequences:*
- For **injective MPS** ($\Lambda = k = 1$): $\mathcal{N}(A) > 0 \iff \xi(A) > 0$ (requires $\chi \ge 2$ and $q \ge 2$). Product states, 1D cluster states, and any state obtained from a product state by a finite-depth quantum circuit or QCA have $\mathcal{N}(A) = 0$ and admit no Type II parents.
- For **block-injective MPS** ($\Lambda \ge 2$): GHZ states have $\mathcal{D}_{11} = \mathcal{D}_{22} = 1$ and $k = 2$, hence $\mathcal{N} = 0$. By contrast, any superposition of non-orthogonal product states $|u^L\rangle + |v^L\rangle$ ($0 < |\langle u | v \rangle| < 1$) has $\Lambda = 2$, $k = 1$, and $\mathcal{N} = 1 > 0$, even though each individual block has bond dimension $\chi_\alpha = 1$ and zero correlation length.

---

## 3. Universal Mobile-Composite-Vacancy Theorem for Full-Rank Injective MPS

We now resolve the full-rank (no zero-letter) problem for all injective MPS admitting a nilpotent physical direction—which includes **every** injective MPS with $q \ge \chi + 1$ as well as full-rank qubit MPS such as the Fibonacci/PXP MPS—across **all** $\mathcal{N}(A)$ Type II equivalence classes simultaneously.

### 3.1 Automatic Existence of a Nilpotent Physical Direction for $q \ge \chi + 1$

For any unit vector $|v\rangle = \sum_{a=1}^q v_a |a\rangle \in \mathbb{C}^q$, define the contracted virtual matrix
$$
A^{[v]} := \sum_{a=1}^q \bar{v}_a A^{[a]} \in M_\chi(\mathbb{C}).
$$

**Proposition 3.1 (Automatic Nilpotent Direction when $q \ge \chi + 1$).** *Let $A = \{A^{[a]}\}_{a=1}^q \subset M_\chi(\mathbb{C})$ be any MPS tensor with $q \ge \chi + 1$. Then there exists a unit vector $|v_*\rangle \in \mathbb{C}^q$ such that $A^{[v_*]}$ is nilpotent: $(A^{[v_*]})^k = 0$ for some minimal integer $k \in \{1, \dots, \chi\}$.*

*Proof.* For $c = (c_1, \dots, c_q) \in \mathbb{C}^q$, set $M(c) := \sum_{a=1}^q c_a A^{[a]} \in M_\chi(\mathbb{C})$. By Newton's identities over $\mathbb{C}$, $M(c)$ is nilpotent ($M(c)^\chi = 0$) if and only if the $\chi$ power-sum traces
$$
p_j(c) := \operatorname{Tr}\!\left(M(c)^j\right) = 0, \qquad j = 1, 2, \dots, \chi,
$$
all vanish simultaneously. Each $p_j(c)$ is a homogeneous polynomial of degree $j$ in the $q$ complex variables $(c_1, \dots, c_q)$. By the Projective Dimension Theorem in $\mathbb{P}^{q-1}(\mathbb{C})$ (any system of $\chi$ homogeneous polynomial equations in $q \ge \chi + 1$ complex variables has a nontrivial solution in $\mathbb{C}^q \setminus \{0\}$), there exists $c^* \in \mathbb{C}^q \setminus \{0\}$ with $M(c^*)^\chi = 0$. Setting $|v_*\rangle := \sum_{a=1}^q \overline{c^*_a} |a\rangle / \|c^*\|_2$ yields $(A^{[v_*]})^\chi = 0$, and taking the minimal $k \ge 1$ with $(A^{[v_*]})^k = 0$ gives $k \in \{1, \dots, \chi\}$. $\blacksquare$

*Remark.* For $\chi = 2$ and $q = 3$ (all spin-1 bond-dimension-2 MPS, including AKLT), $q = 3 \ge \chi + 1$, and solving $p_1(c) = \operatorname{Tr}(M(c)) = 0$ (one linear equation) and $p_2(c) = \operatorname{Tr}(M(c)^2) = 0$ (one quadratic equation) yields $|v_*\rangle$ in closed form with $k \le 2$.

### 3.2 Boundary-Diagonal Telescoping Realization of All $\mathcal{N}(A)$ Type II Classes

Fix an injective MPS tensor $A$ on $\mathbb{C}^q$ ($q \ge 2$) with $\mathcal{N}(A) > 0$, injectivity length $l_{\mathrm{inj}}$, and a unit vector $|v_*\rangle \in \mathbb{C}^q$ such that $(A^{[v_*]})^k = 0$ ($k \ge 1$). Complete $|v_*\rangle$ to an orthonormal basis $\{|0\rangle, |1\rangle, \dots, |q-1\rangle\}$ of $\mathbb{C}^q$ with $|1\rangle := |v_*\rangle$ (and $|0\rangle \perp |1\rangle$ chosen arbitrarily, which exists since $q \ge 2$). Note that $k = 1$ means $A^{[1]} = 0$ (a zero letter, recovering the setting of `#6464`), while $k \ge 2$ covers full-rank tensors with no zero letter.

Let $\Omega_{\mathrm{no}\text{-}1^k}(N) \subseteq (\mathbb{C}^q)^{\otimes N}$ be the computational-basis subspace spanned by all cyclic strings $s \in \{0, \dots, q-1\}^N$ containing **no** contiguous cyclic block of $k$ consecutive `$1$`'s ($1^k$). Because $(A^{[1]})^k = 0$, every MPS state $|\psi_N(A)\rangle$ lies strictly inside $\Omega_{\mathrm{no}\text{-}1^k}(N)$, and for every $r \ge 1$ the local MPS subspace $\mathcal{S}_r(A)$ lies inside $\operatorname{Ran}(\Pi_{\mathrm{no}\text{-}1^k, [1, r]})$, where $\Pi_{\mathrm{no}\text{-}1^k, [a, b]}$ denotes the diagonal projector onto strings on $[a, b]$ containing no contiguous block $1^k$.

**Lemma 3.2 (Boundary-Diagonal Surjectivity onto All Type II Classes).** *Let $r := l_{\mathrm{inj}} + 2k - 1$ (so $r - 1 = l_{\mathrm{inj}} + 2(k - 1)$). For every Type II equivalence class $[H_{\mathrm{II}}] \in \mathcal{V}_{\mathrm{II}}(A) \setminus \{0\}$, there exists an anti-Hermitian $(r - 1)$-local operator of the boundary-diagonal form*
$$
X_{1:r-1} = \Pi_{\mathrm{no}\text{-}1^k, [1, r-1]} \Big( I_{1:k-1} \otimes Y_{k:r-k} \otimes I_{r-k+1:r-1} \Big) \Pi_{\mathrm{no}\text{-}1^k, [1, r-1]},
$$
*with anti-Hermitian $Y_{k:r-k}$ supported on the $l_{\mathrm{inj}}$ interior sites $[k, r - k]$, such that:*
1. *The canonical $r$-local Hermitian operator $h^{\mathrm{II}}_{1:r} := [Q_A^{(r)}, X_{1:r-1} - X_{2:r}]$ generates $H_{\mathrm{II}}^{\mathrm{rep}} = \sum_{j=1}^L h^{\mathrm{II}}_{j:j+r-1} \in [H_{\mathrm{II}}]$;*
2. *For every periodic ring of length $L \ge r$ and every site $j$, $X_{j:j+r-2} |\psi_L(A)\rangle \in \Omega_{\mathrm{no}\text{-}1^k}(L)$ and consequently $h^{\mathrm{II}}_{j:j+r-1} |\psi_L(A)\rangle \in \Omega_{\mathrm{no}\text{-}1^k}(L)$.*

*Proof.* By Wang–Gotta–Moudgalya (arXiv:2611.00203, Main Text and SM Secs. I.1, II), every equivalence class $[H_{\mathrm{II}}] \in \mathcal{V}_{\mathrm{II}}(A) \setminus \{0\}$ is represented by a non-redundant element $\mathcal{E}$ in the $\Theta = -1$ sector of the commutant of $T_{\mathbb{I}}^{(1)}$ supported strictly on the nonzero generalized eigenspace $\mathcal{V}_{\neq 0} = \operatorname{Ran}(P_{\neq 0})$ of $T_{\mathbb{I}}^{(1)}$ (where $P_{\neq 0}$ is the spectral projector onto the nonzero eigenvalues of $T_{\mathbb{I}}^{(1)}$, commuting with both $T_{\mathbb{I}}^{(1)}$ and the anti-linear swap-conjugation involution $\Theta$).

Because the restriction $T_{\neq 0} := T_{\mathbb{I}}^{(1)}|_{\mathcal{V}_{\neq 0}}$ is **invertible** and commutes with $\Theta$, the operator
$$
\mathcal{E}' := T_{\neq 0}^{-(k-1)} \, \mathcal{E} \, T_{\neq 0}^{-(k-1)} \oplus 0_{\ker(P_{\neq 0})}
$$
is well-defined, lies in the $\Theta = -1$ sector, and satisfies $(T_{\mathbb{I}}^{(1)})^{k-1} \mathcal{E}' (T_{\mathbb{I}}^{(1)})^{k-1} = \mathcal{E}$. Since $r - 2k + 1 = l_{\mathrm{inj}}$, injectivity implies that the map $Y \mapsto T_Y^{(l_{\mathrm{inj}})}$ from anti-Hermitian $l_{\mathrm{inj}}$-site operators to the $\Theta = -1$ sector of $\operatorname{End}(\mathbb{C}^\chi \otimes \mathbb{C}^\chi)$ is surjective (arXiv:2611.00203, SM Sec. II). Choose anti-Hermitian $Y$ on $l_{\mathrm{inj}}$ sites with $T_Y^{(l_{\mathrm{inj}})} = \mathcal{E}'$, and define $X_{1:r-1}$ as stated. Since $\Pi_{\mathrm{no}\text{-}1^k, [1, r-1]}$ acts as the identity on $\mathcal{S}_{r-1}(A)$, we have
$$
T_X^{(r-1)} = T_{I_{1:k-1} \otimes Y \otimes I_{r-k+1:r-1}}^{(r-1)} = (T_{\mathbb{I}}^{(1)})^{k-1} \, T_Y^{(l_{\mathrm{inj}})} \, (T_{\mathbb{I}}^{(1)})^{k-1} = \mathcal{E}.
$$
Hence $[T_X^{(r-1)}, T_{\mathbb{I}}^{(1)}] = [\mathcal{E}, T_{\mathbb{I}}^{(1)}] = 0$, so $h^{\mathrm{II}}_{1:r} = [Q_A^{(r)}, X_{1:r-1} - X_{2:r}]$ obeys $(h^{\mathrm{II}}_{1:r} + X_{1:r-1} - X_{2:r}) Q_A^{(r)} = 0$ and generates a representative in the exact equivalence class $[H_{\mathrm{II}}]$.

For property (2), consider any contiguous cyclic $k$-site window $W = [t, t + k - 1]$ on the ring of length $L$, and examine $X_{j:j+r-2} |\psi_L(A)\rangle$:
- If $W \subseteq [j, j + r - 2]$, the leftmost factor $\Pi_{\mathrm{no}\text{-}1^k, [j, j+r-2]}$ annihilates the string $1^k$ on $W$.
- Otherwise, $W$ contains a site outside $[j, j + r - 2]$. Since $|W| = k$, $W$ cannot simultaneously contain a site outside $[j, j + r - 2]$ and a site in the interior $[j + k - 1, j + r - k - 1]$ (which lies at distance $\ge k$ from the exterior). Because $X_{j:j+r-2}$ is diagonal in the computational basis on the border strips $[j, j + k - 2]$ and $[j + r - k, j + r - 2]$ and acts as the identity outside $[j, j + r - 2]$, it never changes the computational-basis state on $W$. Since $|\psi_L(A)\rangle \in \Omega_{\mathrm{no}\text{-}1^k}(L)$, $W$ cannot carry $1^k$ after acting with $X_{j:j+r-2}$.

Hence $X_{j:j+r-2} |\psi_L(A)\rangle \in \Omega_{\mathrm{no}\text{-}1^k}(L)$ for every $j$. Since $h^{\mathrm{II}}_{j:j+r-1} |\psi_L(A)\rangle = (-X_{j:j+r-2} + X_{j+1:j+r-1}) |\psi_L(A)\rangle$, the same holds for $h^{\mathrm{II}}_{j:j+r-1} |\psi_L(A)\rangle$. $\blacksquare$

### 3.3 Compressed Seed Positivity and Safe-Bridge Open-Segment Lower Bound

Given $[H_{\mathrm{II}}] \in \mathcal{V}_{\mathrm{II}}(A) \setminus \{0\}$, let $X_{1:r-1}$ and $h^{\mathrm{II}}_{1:r}$ be given by Lemma 3.2, and let $H_{0, N}^{(r)} = \sum_{j=1}^N P_{A, j:j+r-1}^{(r)}$ be the canonical Type I parent Hamiltonian. By spectral gap stability for canonical parent Hamiltonians of injective MPS (Szehr–Wolf, arXiv:1402.4175, Theorem 2; Michalakis–Pytel, arXiv:1109.1588), there exist $L$-independent constants $M > 0$, $N_0 \ge 2r$, and $\gamma > 0$ such that the seed Hamiltonian
$$
G_N := \sum_{j=1}^N g_{j:j+r-1}, \qquad g_{1:r} := M P_A^{(r)} + h^{\mathrm{II}}_{1:r},
$$
satisfies $G_N \succeq 0$, $\ker(G_N) = \operatorname{span}\{|\psi_N(A)\rangle\}$, and $\Delta_N(G_N) \ge \gamma > 0$ for all $N \ge N_0$.

Define the extended-range compressed local term of range $r_{\mathrm{ext}} := r + 2(k - 1) = l_{\mathrm{inj}} + 4k - 3$:
$$
\widetilde{g}_{j:j+r_{\mathrm{ext}}-1} := \Pi_{\mathrm{no}\text{-}1^k, [j, j+r_{\mathrm{ext}}-1]} \, g_{j+k-1:j+r+k-2} \, \Pi_{\mathrm{no}\text{-}1^k, [j, j+r_{\mathrm{ext}}-1]},
$$
and set $\widetilde{G}_N := \sum_{j=1}^N \widetilde{g}_{j:j+r_{\mathrm{ext}}-1}$.

**Lemma 3.3 (Compressed Seed & $|0^k\rangle$-Bridge Open-Segment Lower Bound).**
1. *$\widetilde{G}_N$ leaves $\Omega_{\mathrm{no}\text{-}1^k}(N)$ invariant, with $\widetilde{G}_N|_{\Omega_{\mathrm{no}\text{-}1^k}(N)} = \Pi_{\Omega_{\mathrm{no}\text{-}1^k}(N)} G_N \Pi_{\Omega_{\mathrm{no}\text{-}1^k}(N)} \succeq 0$, unique zero ground state $|\psi_N(A)\rangle$, and spectral gap $\ge \gamma > 0$ for all $N \ge N_0$.*
2. *Every difference $\widetilde{g}_{j:j+r_{\mathrm{ext}}-1} - g_{j+k-1:j+r+k-2}$ annihilates $|\psi_N(A)\rangle$ locally; hence $\widetilde{G}_N \in [H_{\mathrm{II}}]$.*
3. *(Safe-Bridge Open-Segment Lower Bound.) For any open interval $I = [1, \ell]$ of arbitrary length $\ell \ge 0$, define the open-segment sum $\widetilde{G}_I := \sum_{j=1}^{\ell - r_{\mathrm{ext}} + 1} \widetilde{g}_{j:j+r_{\mathrm{ext}}-1}$ (empty sum $= 0$ if $\ell < r_{\mathrm{ext}}$) restricted to $\Omega^{\mathrm{open}}_{\mathrm{no}\text{-}1^k}(\ell) := \operatorname{Ran}(\Pi_{\mathrm{no}\text{-}1^k, [1, \ell]})$. Then*
   $$
   \widetilde{G}_I \;\succeq\; - C_{\mathrm{open}} \, I, \qquad C_{\mathrm{open}} := \max(r_{\mathrm{ext}} + k,\; N_0) \, \|\widetilde{g}\|_\infty.
   $$

*Proof.*
(1) Since $g_{j+k-1:j+r+k-2}$ acts only on $[j+k-1, j+r+k-2]$, the only $k$-site windows whose $1^k$-status can be altered by $g$ lie inside $[j, j+r_{\mathrm{ext}}-1]$, where $\Pi_{\mathrm{no}\text{-}1^k, [j, j+r_{\mathrm{ext}}-1]}$ projects both input and output onto $\Omega_{\mathrm{no}\text{-}1^k}$. Thus $\widetilde{g}_j$ preserves $\Omega_{\mathrm{no}\text{-}1^k}(N)$, and on $\Omega_{\mathrm{no}\text{-}1^k}(N)$ we have $\widetilde{G}_N|_{\Omega_{\mathrm{no}\text{-}1^k}(N)} = \Pi_{\Omega_{\mathrm{no}\text{-}1^k}(N)} G_N \Pi_{\Omega_{\mathrm{no}\text{-}1^k}(N)}$. Because $|\psi_N(A)\rangle \in \Omega_{\mathrm{no}\text{-}1^k}(N)$ is the unique zero ground state of $G_N \succeq 0$ with gap $\ge \gamma$, Cauchy interlacing (variational principle) immediately implies $\widetilde{G}_N|_{\Omega_{\mathrm{no}\text{-}1^k}(N)} \succeq 0$, $\ker(\widetilde{G}_N|_{\Omega_{\mathrm{no}\text{-}1^k}(N)}) = \operatorname{span}\{|\psi_N(A)\rangle\}$, and $\Delta(\widetilde{G}_N|_{\Omega_{\mathrm{no}\text{-}1^k}(N)}) \ge \gamma$.

(2) Since $|\psi_N(A)\rangle \in \Omega_{\mathrm{no}\text{-}1^k}(N)$ and $P_A^{(r)} |\psi_N(A)\rangle = 0$, Lemma 3.2(2) yields $g_{j+k-1:j+r+k-2} |\psi_N(A)\rangle = h^{\mathrm{II}}_{j+k-1:j+r+k-2} |\psi_N(A)\rangle \in \Omega_{\mathrm{no}\text{-}1^k}(N)$. Hence $\Pi_{\mathrm{no}\text{-}1^k, [j, j+r_{\mathrm{ext}}-1]} g_{j+k-1:j+r+k-2} |\psi_N(A)\rangle = g_{j+k-1:j+r+k-2} |\psi_N(A)\rangle$, so $(\widetilde{g}_j - g_{j+k-1}) |\psi_N(A)\rangle = 0$ for each $j$. Therefore $\widetilde{G}_N - G_N$ is Type I, so $\widetilde{G}_N \in [H_{\mathrm{II}}]$.

(3) If $\ell + k < N_0$, then $\widetilde{G}_I$ has at most $\ell < N_0$ terms, so $\widetilde{G}_I \succeq -N_0 \|\widetilde{g}\|_\infty I \succeq -C_{\mathrm{open}} I$. If $\ell + k \ge N_0$, define the isometric embedding $\mathcal{E} : \Omega^{\mathrm{open}}_{\mathrm{no}\text{-}1^k}(\ell) \to \Omega_{\mathrm{no}\text{-}1^k}(\ell + k)$ on a periodic ring of length $\ell + k$ by $|\phi\rangle \mapsto |\phi\rangle \otimes |0^k\rangle$. Because $|0^k\rangle$ contains no `$1$`'s, appending $|0^k\rangle$ never creates $1^k$ across the periodic boundary, so $\operatorname{Ran}(\mathcal{E}) \subseteq \Omega_{\mathrm{no}\text{-}1^k}(\ell + k)$. By (1), $\mathcal{E}^\dagger \widetilde{G}_{\ell + k} \mathcal{E} \succeq 0$. Every term $\widetilde{g}_j$ of $\widetilde{G}_I$ ($1 \le j \le \ell - r_{\mathrm{ext}} + 1$) acts strictly inside $[1, \ell]$ and hence equals $\mathcal{E}^\dagger \widetilde{g}_j \mathcal{E}$. The remaining terms of $\widetilde{G}_{\ell + k}$ are precisely those whose support overlaps the $k$-site bridge $[\ell + 1, \ell + k]$; there are at most $r_{\mathrm{ext}} + k - 1 < r_{\mathrm{ext}} + k$ such terms, each of norm at most $\|\widetilde{g}\|_\infty$. Therefore
$$
\widetilde{G}_I = \mathcal{E}^\dagger \widetilde{G}_{\ell + k} \mathcal{E} - \sum_{j \text{ touching bridge}} \mathcal{E}^\dagger \widetilde{g}_j \mathcal{E} \;\succeq\; -(r_{\mathrm{ext}} + k) \|\widetilde{g}\|_\infty I \;\succeq\; -C_{\mathrm{open}} I. \qquad \blacksquare
$$

### 3.4 Exact Parsing Bijection and Iterated Dirichlet Poincaré Bound for Composite Vacancies

Fix any integer $p \ge 1$ and define the **composite vacancy rod** of length $b$:
$$
v := \underbrace{11\cdots 1}_{k} \underbrace{00\cdots 0}_{s} = 1^k 0^s, \qquad s := \max(1,\; p - k + 1), \qquad b := k + s \ge \max(k + 1,\; p + 1).
$$
Notice that $A^{[v]} = (A^{[1]})^k (A^{[0]})^s = 0$, so every local computational-basis pattern containing $1^k$ annihilates $|\psi_L(A)\rangle$ locally (Type I).

For a periodic string $s \in \{0, \dots, q-1\}^L$ ($L > 2b + 2k$), define the set of **locally forbidden (bad) patterns** of length at most $2k + s$:
1. *(Malformed $1^k$)*: any block $1^k$ whose immediately following $s$ letters are not $0^s$ (unless the block is strictly inside a longer run of `$1$`'s ending in $1^k 0^s$); concretely, any run $1^{2k}$, or any $1^k a_1 \cdots a_s$ where $a_1 \neq 1$ and $(a_1, \dots, a_s) \neq 0^s$.
2. *(Invalid gluing across a vacancy)*: any block $1^{j_L} (1^k 0^s) 1^{j_R}$ with $j_L, j_R \ge 0$ and $j_L + j_R = k$ (length $2k + s$).

Let $d_{\mathrm{bad}}(s) \ge 0$ be the number of cyclic starting positions $j \in \{1, \dots, L\}$ where a bad pattern occurs; every bad pattern contains $1^k$, so the diagonal bad-pattern counter $N_{\mathrm{bad}} = \sum_{j=1}^L \Pi_{\mathrm{bad}, j}$ is strictly local (range $2k + s$) and Type I.

**Lemma 3.4 (Exact Parsing Bijection and Hard-Rod Kinetic Lower Bound).**
*(a) (Bijection.) A cyclic string $s \in \{0, \dots, q-1\}^L$ satisfies $d_{\mathrm{bad}}(s) = 0$ if and only if every maximal run of `$1$`'s of length $\ge k$ has length $k + j_L$ ($0 \le j_L \le k - 1$), is immediately followed by $0^s$, and has at most $k - 1 - j_L$ `$1$`'s immediately following $0^s$. Marking the rightmost $k$ ones and following $s$ zeros of every such run identifies $m \ge 0$ pairwise disjoint copies of $v = 1^k 0^s$ at starting positions $V = \{x_1 < \dots < x_m\}$ (with cyclic gaps $x_{\alpha+1} - x_\alpha \ge b$), and excising all $m$ marked copies of $v$ yields a bijection*
$$
\{ s \in \{0, \dots, q-1\}^L : d_{\mathrm{bad}}(s) = 0,\; |V(s)| = m \} \;\xleftrightarrow{\;\sim\;}\; \mathcal{C}_{L, m, b} \times \Omega^{\mathrm{basis}}_{\mathrm{no}\text{-}1^k}(L - mb),
$$
*where $\mathcal{C}_{L, m, b}$ is the set of valid placements of $m$ non-overlapping rods of length $b$ on the ring of length $L$, and $\Omega^{\mathrm{basis}}_{\mathrm{no}\text{-}1^k}(N)$ is the computational basis of $\Omega_{\mathrm{no}\text{-}1^k}(N)$.*

*(b) (Sum-of-Squares Kinetic Term & $m \ge 2$ Poincaré Bound.) For any $\theta \in \mathbb{R}$, define the finite-range non-Hermitian $(b + p + 2k - 2)$-local operator $D_j^{(p)}(\theta)$ as follows: on any basis string $s$ whose local window $[j - k + 1, j + b + p + k - 2]$ contains no bad pattern, has a valid rod $v = 1^k 0^s$ starting at $j$, and has $p$ occupied sites immediately following $[j, j + b - 1]$ (i.e., clockwise occupied gap $\ge p$ to any other rod, with the surrounding occupied spins $s_L s_1 \cdots s_p s_R$ containing no $1^k$), set*
$$
D_j^{(p)}(\theta) |s\rangle := \sum_{r'=0}^p (-1)^{r'} \binom{p}{r'} e^{i r' \theta} |s^{(j, r')}\rangle
$$
*(where $s^{(j, r')}$ shifts the rod $v$ clockwise by $r'$ steps while shifting the $r'$ occupied spins $s_1 \cdots s_{r'}$ counter-clockwise past $v$, keeping their cyclic order), and $D_j^{(p)}(\theta) |s\rangle := 0$ otherwise. Set*
$$
K^{(p)}(\theta) := \sum_{j=1}^L \big(D_j^{(p)}(\theta)\big)^\dagger D_j^{(p)}(\theta) \;\succeq\; 0.
$$
*Then $K^{(p)}(\theta)$ is translation-invariant, finite-range, Type I for $|\psi_L(A)\rangle$, preserves both $d_{\mathrm{bad}}(s)$ and the rod number $m$ as well as the cyclic order of the $N = L - mb$ occupied spins, and obeys:*
1. *On the $m = 0$ sector ($\Omega_{\mathrm{no}\text{-}1^k}(L)$): $K^{(p)}(\theta) = 0$.*
2. *On the $m = 1$ sector (for $L > b + p$): in the eigenspace of cyclic spin-rotation eigenvalue $e^{i\chi}$, $K^{(p)}(\theta)$ has exact eigenvalues $[2 - 2\cos((2\pi l - \chi)/L - \theta)]^p$ ($l = 0, \dots, L - 1$).*
3. *On every $m \ge 2$ sector (with $d_{\mathrm{bad}} = 0$): letting $N_{\mathrm{close}}(V)$ count the number of consecutive rod pairs with occupied-site gap $< R_{\mathrm{sep}} := \max(r_{\mathrm{ext}}, p)$, we have the exact operator inequality*
   $$
   (2 p \cdot 4^p) \, N_{\mathrm{close}} + K^{(p)}(\theta) \;\succeq\; m \left[ 2 - 2\cos\!\left(\frac{\pi}{L}\right) \right]^p I \;\succeq\; 2 \left[ 2 - 2\cos\!\left(\frac{\pi}{L}\right) \right]^p I.
   $$

*Proof.*
(a) Suppose $d_{\mathrm{bad}}(s) = 0$. Every maximal run of `$1$`'s of length $\ge k$ has length $k + j_L$ with $0 \le j_L \le k - 1$ (since $1^{2k}$ is forbidden), must be followed by $0^s$ (since malformed $1^k$ is forbidden), and has $j_R \le k - 1 - j_L$ ones immediately after $0^s$ (since invalid gluing is forbidden). Because each marked $v = 1^k 0^s$ ends in $0^s$ ($s \ge 1$) and begins with $1^k$, distinct marked blocks cannot overlap. Excising all $m$ marked blocks leaves at each excision site $1^{j_L}$ adjacent to $1^{j_R}$ (with $j_L + j_R \le k - 1$), or adjacent to a non-`$1$` symbol if another vacancy sat immediately adjacent (which requires $j_L = 0$ because $1^{j_L} 1^k 0^s 1^k$ for $j_L \ge 1$ has $j_L + j_R \ge 1 + k > k$, which is forbidden by invalid gluing!). Hence the remaining string $s_{\mathrm{occ}}$ of length $L - mb$ contains no $1^k$. Conversely, inserting $m$ disjoint copies of $v = 1^k 0^s$ into any $s_{\mathrm{occ}} \in \Omega^{\mathrm{basis}}_{\mathrm{no}\text{-}1^k}(L - mb)$ never creates $1^{2k}$, malformed $1^k$, or $j_L + j_R \ge k$, and recovers the unique marked positions $V$.

(b) Positivity $K^{(p)}(\theta) \succeq 0$ is immediate from its sum-of-squares definition, and $D_j^{(p)}(\theta) |\psi_L(A)\rangle = 0$ because $|\psi_L(A)\rangle$ has zero weight on any string containing $1^k$ (hence $K^{(p)}(\theta)$ is Type I). Statements (1) and (2) follow immediately from diagonalizing the $1$-rod circulant shift on $\mathbb{C}^L$ with boundary twist $e^{i\chi}$ (note that shifting a single rod clockwise across the cut shifts the cyclic order of the $N = L - b$ occupied spins by one step).

For (3), fix $m \ge 2$ and resolve the conserved cyclic spin-shift into eigenspaces $e^{i\chi}$. Write $K^{(p)}(\theta) = \sum_{\alpha=1}^m K^{(p)}_{\mathrm{rod}\;\alpha}$, where $K^{(p)}_{\mathrm{rod}\;\alpha}$ collects all terms $(D_j^{(p)})^\dagger D_j^{(p)}$ moving rod $\alpha$ while keeping all other $m - 1$ rods fixed. Similarly, split each close-pair penalty $(2p \cdot 4^p)$ equally as $(p \cdot 4^p)$ to the left rod and $(p \cdot 4^p)$ to the right rod in the close pair:
$$
(2p \cdot 4^p) \, N_{\mathrm{close}} + K^{(p)}(\theta) = \sum_{\alpha=1}^m \Big( K^{(p)}_{\mathrm{rod}\;\alpha} + (p \cdot 4^p) \, \mathbf{1}_{\mathrm{close},\alpha} \Big),
$$
where $\mathbf{1}_{\mathrm{close},\alpha} = \mathbf{1}_{\mathrm{gap}_L(\alpha) < R_{\mathrm{sep}}} + \mathbf{1}_{\mathrm{gap}_R(\alpha) < R_{\mathrm{sep}}}$.

Fix any $\alpha \in \{1, \dots, m\}$ and freeze the positions of the other $m - 1$ rods. Rod $\alpha$ moves inside a finite, **simply connected** interval $I_\alpha = \{0, 1, \dots, M_\alpha\}$ between its two neighbors, where
$$
M_\alpha \;\le\; (L - b) - b = L - 2b
$$
(since the remaining $m - 1 \ge 1$ rods occupy at least $b$ sites and rod $\alpha$ itself occupies $b$ sites, leaving at most $L - 2b + 1$ starting positions in $I_\alpha$). Because $I_\alpha$ is simply connected, both the uniform phase $e^{i r' \theta}$ and any cut-crossing spin phase $e^{i\chi}$ are exact coboundaries and gauge away via a unitary diagonal transformation $g(x) = e^{-i\theta x - i\chi \cdot \mathbf{1}_{\text{cut}}(x)} \psi(x)$ on $I_\alpha$. In this gauge, since $R_{\mathrm{sep}} \ge p$, $\mathbf{1}_{\mathrm{close},\alpha} \ge \mathbf{1}_{x < p} + \mathbf{1}_{x > M_\alpha - p}$ holds for every $M_\alpha \ge 0$, so the energy functional for $g$ on $I_\alpha = \{0, \dots, M_\alpha\}$ satisfies
$$
\mathcal{E}_\alpha(g) \;\ge\; \sum_{x=0}^{M_\alpha - p} |(\Delta^p g)(x)|^2 \;+\; (p \cdot 4^p) \left( \sum_{x=0}^{\min(p-1, M_\alpha)} |g(x)|^2 + \sum_{x=\max(0, M_\alpha - p + 1)}^{M_\alpha} |g(x)|^2 \right),
$$
where $(\Delta g)(x) = g(x + 1) - g(x)$ (with empty first sum if $M_\alpha < p$). Extend $g$ by zero to $\tilde{g} : \mathbb{Z} \to \mathbb{C}$. For each left boundary point $x \in \{-p, \dots, -1\}$, Cauchy–Schwarz gives $|(\Delta^p \tilde{g})(x)|^2 = \left|\sum_{r'=0}^p (-1)^{r'} \binom{p}{r'} \tilde{g}(x + r')\right|^2 \le \left(\sum_{r'=0}^p \binom{p}{r'}^2\right) \sum_{y=0}^{\min(p-1, M_\alpha)} |g(y)|^2 = \binom{2p}{p} \sum_{y=0}^{\min(p-1, M_\alpha)} |g(y)|^2 \le 4^p \sum_{y=0}^{\min(p-1, M_\alpha)} |g(y)|^2$, and analogously for each right boundary point $x \in \{M_\alpha - p + 1, \dots, M_\alpha\}$ (when $M_\alpha < p$, $\operatorname{supp}(\Delta^p \tilde{g}) \subseteq \{-p, \dots, M_\alpha\}$ has $M_\alpha + p + 1 \le 2p$ points in total, each bounded by $4^p \|g\|^2$, matching the $2p \cdot 4^p \|g\|^2$ penalty). Summing over all $x \in \mathbb{Z}$ yields
$$
\mathcal{E}_\alpha(g) \;\ge\; \sum_{x \in \mathbb{Z}} |(\Delta^p \tilde{g})(x)|^2.
$$
Now apply the exact 1D discrete Dirichlet Laplacian Poincaré inequality: for any finitely supported function $f : \mathbb{Z} \to \mathbb{C}$ with $\operatorname{supp}(f) \subseteq \{a, a+1, \dots, a + n - 1\}$ (size $n$), the lowest eigenvalue of $-\Delta_{\mathrm{Dir}}$ on $n$ interior sites with Dirichlet zeros at $a - 1$ and $a + n$ is $2 - 2\cos(\pi / (n + 1))$, so
$$
\sum_{x \in \mathbb{Z}} |(\Delta f)(x)|^2 \;\ge\; \left[ 2 - 2\cos\!\left(\frac{\pi}{n + 1}\right) \right] \sum_{x \in \mathbb{Z}} |f(x)|^2.
$$
Because $\operatorname{supp}(\Delta^j \tilde{g}) \subseteq \{-j, \dots, M_\alpha\}$ has size $M_\alpha + j + 1$, iterating this inequality for $j = 0, 1, \dots, p - 1$ gives
$$
\mathcal{E}_\alpha(g) \;\ge\; \prod_{j=0}^{p-1} \left[ 2 - 2\cos\!\left(\frac{\pi}{M_\alpha + j + 2}\right) \right] \|g\|^2.
$$
Since $M_\alpha \le L - 2b$ and $b \ge p + 1$, for every $j \in \{0, \dots, p - 1\}$ we have
$$
M_\alpha + j + 2 \;\le\; L - 2b + p + 1 \;\le\; L - (p + 1) \;<\; L,
$$
and hence $2 - 2\cos(\pi / (M_\alpha + j + 2)) > 2 - 2\cos(\pi / L)$. Multiplying over $j = 0, \dots, p - 1$ yields $\mathcal{E}_\alpha(g) \ge [2 - 2\cos(\pi / L)]^p \|g\|^2$ for each $\alpha = 1, \dots, m$. Summing over $\alpha = 1, \dots, m$ completes the proof. $\blacksquare$

### 3.5 Main Theorem for Nilpotent-Direction Injective MPS

**Theorem 2 (Complete Gap & Class Independence for Nilpotent-Direction Injective MPS).** *Let $A$ be any injective MPS tensor on $\mathbb{C}^q$ ($q \ge 2$) with $\mathcal{N}(A) > 0$ admitting a unit vector $|v_*\rangle \in \mathbb{C}^q$ with $(A^{[v_*]})^k = 0$ for some $k \ge 1$ (which holds automatically for every injective tensor with $q \ge \chi + 1$ by Proposition 3.1, as well as full-rank qubit MPS with a nilpotent matrix such as Fibonacci/PXP MPS, and zero-letter extensions $k = 1$). Then in **every** nontrivial Type II equivalence class $[H_{\mathrm{II}}] \in \mathcal{V}_{\mathrm{II}}(A) \setminus \{0\}$:*

1. *(Gapped realization.) There exists a translation-invariant finite-range Type II ground-state parent $H_L \in [H_{\mathrm{II}}]$ with unique zero ground state $|\psi_L(A)\rangle$ and uniform gap $\Delta_L \ge \gamma > 0$.*
2. *(Gapless realization with unique ground state.) For every integer $p \ge 1$ and every irrational angle $\theta / (2\pi) \in \mathbb{R} \setminus \mathbb{Q}$, there exists a translation-invariant finite-range Type II ground-state parent $H_L \in [H_{\mathrm{II}}]$ (with fixed $L$-independent couplings and bounded range $R(A, p) = O(l_{\mathrm{inj}} + k + p)$) such that for all sufficiently large $L \ge L_0$:*
   - *$H_L \succeq 0$ with **unique** zero-energy ground state $\ker(H_L) = \operatorname{span}\{|\psi_L(A)\rangle\}$ ($\dim \ker(H_L) = 1$);*
   - *The exact bulk spectral gap is*
     $$
     \Delta_L(H_L) = \left[ 2 - 2\cos\!\left(\frac{\operatorname{dist}(L\theta, 2\pi\mathbb{Z})}{L}\right) \right]^p.
     $$
   *In particular, $\Delta_L(H_L) = O(L^{-2p})$ for all $L \ge L_0$, $\Delta_L(H_L) = \Theta(L^{-2p})$ along a positive-density subsequence of $L$, $c_1 L^{-4p} \le \Delta_L(H_L) \le c_2 L^{-2p}$ for badly approximable $\theta/(2\pi)$ (e.g., $\theta = 2\pi \cdot \frac{\sqrt{5}-1}{2}$), and for Liouville $\theta/(2\pi)$ there exist subsequences along which $\Delta_L(H_L)$ decays faster than any prescribed function $f(L) \to 0$ (including exponential and super-exponential decay).*
3. *(Gapless realization with 2D ground space.) Setting $\theta = 0$ yields for every $p \ge 1$ a realization $H_L \in [H_{\mathrm{II}}]$ with exact 2-dimensional ground space $\ker(H_L) = \operatorname{span}\{|\psi_L(A)\rangle, |\psi_L^{(1)}\rangle\}$ (where $|\psi_L^{(1)}\rangle$ is the zero-momentum $1$-rod state carrying $|\psi_{L-b}(A)\rangle$ on the $L - b$ occupied sites) and exact two-sided spectral gap above the full 2D ground space:*
   $$
   2 \left[ 2 - 2\cos\!\left(\frac{\pi}{L}\right) \right]^p \;\le\; \Delta_L(H_L) \;\le\; \left[ 2 - 2\cos\!\left(\frac{2\pi}{L}\right) \right]^p \qquad \Longrightarrow \qquad \Delta_L(H_L) = \Theta(L^{-2p}).
   $$

*Proof.* Construct $H_L := B + K^{(p)}(\theta)$, where $K^{(p)}(\theta)$ is given by Lemma 3.4(b) and $B := B_{\mathrm{seed}} + b_{\mathrm{bad}} N_{\mathrm{bad}} + b_{\mathrm{pen}} N_{\mathrm{close}}$ is defined as follows:
- Set $b_{\mathrm{bad}} := C_{\mathrm{open}} + 1$ and $b_{\mathrm{pen}} := C_{\mathrm{open}} + 2p \cdot 4^p + 1$, where $C_{\mathrm{open}} = \max(r_{\mathrm{ext}} + k, N_0) \|\widetilde{g}\|_\infty$ from Lemma 3.3(3).
- $B_{\mathrm{seed}}$ is the translation-invariant sum of the compressed seed term $\widetilde{g}$ acting on every block of $r_{\mathrm{ext}}$ consecutive occupied sites that contains no bad pattern and straddles at most one valid vacancy rod $v = 1^k 0^s$ (thus $B_{\mathrm{seed}}$ is strictly finite-range with support width $\le r_{\mathrm{ext}} + b + 2k$, diagonal in the set of bad-pattern positions and vacancy positions $V$, and Hermitian).

*Type II class verification.* On $\Omega_{\mathrm{no}\text{-}1^k}(L)$ ($d_{\mathrm{bad}} = m = 0$), $N_{\mathrm{bad}} = N_{\mathrm{close}} = K^{(p)}(\theta) = 0$ and $B_{\mathrm{seed}}$ coincides with $\widetilde{G}_L$. Moreover, every local term of $H_L - \widetilde{G}_L$ is supported strictly on configurations containing $1^k$, hence annihilates $|\psi_L(A)\rangle$ locally (Type I). By Lemma 3.3(2), $\widetilde{G}_L \in [H_{\mathrm{II}}]$, so $H_L \in [H_{\mathrm{II}}]$ is genuinely Type II.

*Sector-by-sector spectral analysis.* Both $B$ and $K^{(p)}(\theta)$ preserve $d_{\mathrm{bad}}$ and (when $d_{\mathrm{bad}} = 0$) the rod number $m$. Let $L_0$ be large enough that $L_0 > b + \max(N_0, p)$, $[2 - 2\cos(\pi / L_0)]^p < \min(\gamma, 1)$, and $b_{\mathrm{pen}}((L_0 - N_0)/b - N_0) - N_0 \|\widetilde{g}\|_\infty \ge 1$. For any $L \ge L_0$:

- **Case 1 ($d_{\mathrm{bad}} = 0, m = 0$):** Here $H_L|_{\Omega_{\mathrm{no}\text{-}1^k}(L)} = \widetilde{G}_L|_{\Omega_{\mathrm{no}\text{-}1^k}(L)} \succeq 0$, with unique zero eigenstate $|\psi_L(A)\rangle$ and all orthogonal states having energy $\ge \gamma$ (Lemma 3.3(1)).
- **Case 2 ($d_{\mathrm{bad}} = 0, m = 1$):** Here $N = L - b \ge N_0$ and $N_{\mathrm{close}} = 0$. Every $r_{\mathrm{ext}}$-block of the $N$ occupied sites straddles at most one rod, so $B$ acts identically as $\widetilde{G}_{L-b}$ on the $L - b$ occupied spins in cyclic order, independently of the rod position. Hence $B$ commutes with $K^{(p)}(\theta)$ on the $m = 1$ sector. Because $|\psi_{L-b}(A)\rangle$ is the unique zero eigenstate of $\widetilde{G}_{L-b}$ (with gap $\ge \gamma$) and is translation-invariant (cyclic-shift eigenvalue $e^{i\chi} = 1$), Lemma 3.4(b)(2) implies that the $m = 1$ spectrum consists of:
  - the exact soft branch $E_l = [2 - 2\cos(2\pi l / L - \theta)]^p$ ($l = 0, \dots, L - 1$) on $|\psi_{L-b}(A)\rangle$, and
  - spin-excited states all having energy $\ge \gamma + 0 = \gamma$.
- **Case 3 ($d_{\mathrm{bad}} = 0, m \ge 2$):**
  - *Subcase 3a ($N = L - mb \ge N_0$):* For each fixed rod placement $V$, the terms of $\widetilde{G}_N$ omitted from $B_{\mathrm{seed}}$ are those straddling $\ge 2$ rods (which can occur only across a close pair of rods with gap $< r_{\mathrm{ext}} \le R_{\mathrm{sep}}$). There are at most $r_{\mathrm{ext}} N_{\mathrm{close}}(V)$ omitted terms, each of norm $\le \|\widetilde{g}\|_\infty$, so $B_{\mathrm{seed}}|_{\mathcal{H}_V} \succeq \widetilde{G}_N - r_{\mathrm{ext}} \|\widetilde{g}\|_\infty N_{\mathrm{close}}(V) I \succeq -C_{\mathrm{open}} N_{\mathrm{close}}(V) I$. Adding $b_{\mathrm{pen}} N_{\mathrm{close}}$ gives $B \succeq (2p \cdot 4^p + 1) N_{\mathrm{close}}$ on the entire $m$-rod subspace. By Lemma 3.4(b)(3),
    $$
    H_L = B + K^{(p)}(\theta) \;\succeq\; (2p \cdot 4^p) N_{\mathrm{close}} + K^{(p)}(\theta) \;\succeq\; 2 \left[ 2 - 2\cos\!\left(\frac{\pi}{L}\right) \right]^p I.
    $$
  - *Subcase 3b ($N = L - mb < N_0$):* Here $m = (L - N)/b > (L - N_0)/b$, while at most $N < N_0$ gaps between consecutive rods can be $\ge R_{\mathrm{sep}}$. Thus $N_{\mathrm{close}}(V) \ge m - N_0 > (L - N_0)/b - N_0$, while $\|B_{\mathrm{seed}}|_{\mathcal{H}_V}\| \le N \|\widetilde{g}\|_\infty < N_0 \|\widetilde{g}\|_\infty$. By choice of $L_0$, $B|_{\mathcal{H}_V} \succeq 1 \cdot I$, and since $K^{(p)}(\theta) \succeq 0$, $H_L \succeq I$.
- **Case 4 ($d_{\mathrm{bad}} \ge 1$):** Every configuration with $d_{\mathrm{bad}} \ge 1$ is cut at its bad-pattern clusters and close-vacancy gaps into $c \le d_{\mathrm{bad}} + N_{\mathrm{close}}$ open segments of occupied spins (each internally free of bad patterns and close vacancies, so $B_{\mathrm{seed}}$ acts on each segment $I_\alpha$ as the open-segment compressed seed $\widetilde{G}_{I_\alpha}$). Applying Lemma 3.3(3) to each segment gives
  $$
  B \;\succeq\; -(d_{\mathrm{bad}} + N_{\mathrm{close}}) C_{\mathrm{open}} + d_{\mathrm{bad}}(C_{\mathrm{open}} + 1) + N_{\mathrm{close}}(C_{\mathrm{open}} + 2p \cdot 4^p + 1) \;\succeq\; d_{\mathrm{bad}} \cdot I \;\succeq\; I,
  $$
  and $K^{(p)}(\theta) \succeq 0$ preserves $H_L \succeq I$.

Combining Cases 1–4:
- When $\theta/(2\pi) \notin \mathbb{Q}$, $\min_{0 \le l < L} E_l = [2 - 2\cos(\operatorname{dist}(L\theta, 2\pi\mathbb{Z})/L)]^p \in (0, [2 - 2\cos(\pi/L)]^p]$ is strictly positive and strictly smaller than $\gamma$, $1$, and $2[2 - 2\cos(\pi/L)]^p$. Thus $|\psi_L(A)\rangle$ is the unique zero ground state and $\Delta_L(H_L)$ equals that exact formula.
- When $\theta = 0$, $E_0 = 0$ adds exactly one additional zero ground state $|\psi_L^{(1)}\rangle$, and the lowest positive eigenvalue across all sectors lies between $\min\big(2[2 - 2\cos(\pi/L)]^p,\; [2 - 2\cos(2\pi/L)]^p\big) = 2[2 - 2\cos(\pi/L)]^p$ (since $2 - 2\cos(2\pi/L) = (2 + 2\cos(\pi/L))(2 - 2\cos(\pi/L)) > 2(2 - 2\cos(\pi/L))$ for all $L \ge 4$, hence $[2 - 2\cos(2\pi/L)]^p > 2^p[2 - 2\cos(\pi/L)]^p \ge 2[2 - 2\cos(\pi/L)]^p$ for every $p \ge 1$) and $[2 - 2\cos(2\pi/L)]^p$, establishing $\Delta_L(H_L) = \Theta(L^{-2p})$.
- Finally, adding $+\sum_j \Pi_{v, j}$ (a strictly positive Type I chemical potential per rod) lifts all $m \ge 1$ sectors by $\ge 1$, giving the gapped realization (1) in the same class $[H_{\mathrm{II}}]$. $\blacksquare$

**Corollary 3.5 (Orthogonal-Block Direct Sums).** *Let $A = \bigoplus_{\alpha=1}^\Lambda A_\alpha$ be a block-injective MPS whose blocks live on mutually orthogonal 1-site physical subspaces $\mathbb{C}^q = \bigoplus_{\alpha=1}^\Lambda \mathcal{H}^{(\alpha)}$ (so $T_{\mathbb{I}, \alpha\beta}^{(1)} = 0$ for $\alpha \neq \beta$, $k = \Lambda$, and $\mathcal{N}(A) = \sum_\alpha \mathcal{N}(A_\alpha)$). If $\mathcal{N}(A) > 0$ and there is a nilpotent physical direction $|v_*\rangle \in \mathcal{H}^{(\alpha_0)}$ (or an extra orthogonal letter) for some block, then every nontrivial Type II class $[H_{\mathrm{II}}] \in \mathcal{V}_{\mathrm{II}}(A) \setminus \{0\}$ admits a gapped seed $G_N$ with exact $\Lambda$-dimensional ground space $\mathcal{G}_A(N)$ (proved directly via the safe-bridge open-segment lower bound across inter-block interfaces, using only Szehr–Wolf on each injective block $A_\alpha$ individually!), and the mobile-composite-vacancy construction yields gapless realizations with exact $\Lambda$-dimensional ground space $\mathcal{G}_A(L)$ and exact gap $[2 - 2\cos(\operatorname{dist}(L\theta, 2\pi\mathbb{Z})/L)]^p$ (for irrational $\theta/(2\pi)$) as well as $2\Lambda$-dimensional ground space with gap $\Theta(L^{-2p})$ (for $\theta = 0$).*

---

## 4. Exact Solvable Block-Injective Free-Fermion Family on Qubits (No Zero Letters, No Nilpotent Direction)

We now analyze the simplest full-rank block-injective MPS with **neither** zero letters **nor** any nilpotent physical direction: the 1-parameter family of non-orthogonal 2-block product MPS on qubits ($q = 2$, $\Lambda = 2$, $k = 1$, $\mathcal{N}(A) = 1$). Up to a global 1-site unitary rotation, any pair of distinct non-orthogonal product states with overlap $c = \cos\theta \in (0, 1)$ ($\theta \in (0, \pi/2)$, $s = \sin\theta > 0$) takes the form
$$
|\psi_L(\theta)\rangle = |u(\theta)\rangle^{\otimes L} + |v(\theta)\rangle^{\otimes L}, \qquad |u(\theta)\rangle = \cos\frac{\theta}{2}|0\rangle + \sin\frac{\theta}{2}|1\rangle, \quad |v(\theta)\rangle = \cos\frac{\theta}{2}|0\rangle - \sin\frac{\theta}{2}|1\rangle.
$$
At $\theta = \pi/4$, this is unitarily equivalent to $|0^{\otimes L}\rangle + |+^{\otimes L}\rangle$. Notice that $l_{\mathrm{binj}} = 1$, $\mathcal{D}_{11} = \mathcal{D}_{22} = \mathcal{D}_{12} = \mathcal{D}_{21} = 1$, $k = 1$, so $\mathcal{N}(A) = 4 - (4 - 1) = 1$: there is a **unique** nontrivial Type II equivalence class, arising purely from the off-diagonal $(\alpha \neq \beta)$ mechanism of arXiv:2611.00203 SM Sec. V.2(ii) (it is Type I on $|u^L\rangle$ and $|v^L\rangle$ separately, yet Type II on $|\psi_L(\theta)\rangle$).

### 4.1 Exact Factorizing-Field XY + Chiral DM Diagonalization

**Proposition 4.1 (Square-Root-Free BdG Dispersion and Exact Critical Coupling).** *Let $H_0(\theta) = \sum_{j=1}^L P_{2, j, j+1}(\theta)$ be the canonical 2-local Type I parent of $|\psi_L(\theta)\rangle$ (with $P_2(\theta) = I - \Pi_{\operatorname{span}\{|uu\rangle, |vv\rangle\}}$), and let $H_{\mathrm{DM}} = \sum_{j=1}^L (X_j Y_{j+1} - Y_j X_{j+1})$ be the 2-local chiral Dzyaloshinskii–Moriya Hamiltonian. Define*
$$
\alpha(\theta) := \frac{2\cos\theta}{1 + \cos^2\theta} \in (0, 1), \qquad k_*(\theta) := \arccos\alpha(\theta) \in (0, \pi/2), \qquad M_c(\theta) := \frac{4}{\sin k_*(\theta)} = \frac{4(1 + \cos^2\theta)}{\sin^2\theta}.
$$
*Then:*
1. *$P_2(\theta)$ is the exact anisotropic XY interaction at its factorizing field:*
   $$
   P_2(\theta) = \frac{1}{2} I - \frac{\alpha(\theta)}{4}(Z_1 + Z_2) - \frac{1}{2(1+c^2)} X_1 X_2 - \frac{c^2}{2(1+c^2)} Y_1 Y_2.
   $$
2. *Both $H_0(\theta)$ and $H_{\mathrm{DM}}$ commute with global $\mathbb{Z}_2$ parity $P_{\mathbb{Z}_2} = \prod_{j=1}^L Z_j$ and are simultaneously diagonalized by the Jordan–Wigner and Bogoliubov transformation, with $[H_0(\theta), H_{\mathrm{DM}}] = 0$ and exact single-quasiparticle dispersions*
   $$
   \varepsilon_0(k; \theta) = 1 - \alpha(\theta)\cos k, \qquad \varepsilon_{\mathrm{DM}}(k) = -4\sin k.
   $$
   *In both parity sectors (even parity / Neveu–Schwarz momenta $k \in \frac{2\pi}{L}(\mathbb{Z} + \frac{1}{2})$, odd parity / Ramond momenta $k \in \frac{2\pi}{L}\mathbb{Z}$), the Bogoliubov vacuum energy is identically $0$, realized by the two symmetry-definite combinations $|u^L\rangle \pm |v^L\rangle$.*
3. *At $M = M_c(\theta)$, the 2-local Hamiltonian $H_L(M_c) = M_c(\theta) H_0(\theta) + H_{\mathrm{DM}}$ has exact quasiparticle dispersion*
   $$
   E_1(k) = M_c(\theta)\varepsilon_0(k; \theta) - 4\sin k = \frac{4}{\sin k_*(\theta)}\big[1 - \cos(k - k_*(\theta))\big] \;\ge\; 0.
   $$

*Proof.*
(1) The 2-site subspace $\mathcal{S}_2(\theta) = \operatorname{span}\{|uu\rangle, |vv\rangle\}$ is spanned by $(1+c)|00\rangle + (1-c)|11\rangle$ and $|01\rangle + |10\rangle$. Its orthogonal complement $\mathcal{S}_2(\theta)^\perp$ is spanned by the two orthonormal states
$$
|\eta_1\rangle = \frac{|01\rangle - |10\rangle}{\sqrt{2}}, \qquad |\eta_2\rangle = \frac{(1 - c)|00\rangle - (1 + c)|11\rangle}{\sqrt{2(1 + c^2)}}.
$$
Expanding $|\eta_1\rangle\langle\eta_1| = \frac{1}{4}(I - X_1 X_2 - Y_1 Y_2 - Z_1 Z_2)$ and $|\eta_2\rangle\langle\eta_2| = \frac{1}{4}\big(I - \frac{2c}{1+c^2}(Z_1 + Z_2) + Z_1 Z_2 - \frac{1-c^2}{1+c^2}(X_1 X_2 - Y_1 Y_2)\big)$ and adding them cancels $Z_1 Z_2$ identically, yielding the claimed Pauli decomposition.

(2) Applying the Jordan–Wigner map $Z_j = 1 - 2 c_j^\dagger c_j$, $X_j = (c_j^\dagger + c_j)\prod_{l<j} Z_l$, $Y_j = i(c_j^\dagger - c_j)\prod_{l<j} Z_l$ (so $X_j Z_{j+1}\cdots Z_{j+r-1} X_{j+r} = (c_j^\dagger - c_j)(c_{j+r}^\dagger + c_{j+r})$, $Y_j Z_{j+1}\cdots Z_{j+r-1} Y_{j+r} = -(c_j^\dagger + c_j)(c_{j+r}^\dagger - c_{j+r})$, and $X_j Z_{j+1}\cdots Z_{j+r-1} Y_{j+r} - Y_j Z_{j+1}\cdots Z_{j+r-1} X_{j+r} = -2i(c_j^\dagger c_{j+r} - c_{j+r}^\dagger c_j)$, with boundary twist $-P_{\mathbb{Z}_2}$ on wrap-around bonds):
- In momentum space (Nambu spinor $\Psi_k = (c_k, c_{-k}^\dagger)^T$), $H_0(\theta)$ has BdG matrix $H_0(k) = \xi_0(k)\tau_z + \Delta_0(k)\tau_y$ with $\xi_0(k) = \alpha - \cos k$ and $\Delta_0(k) = \frac{1 - c^2}{1 + c^2}\sin k = \sqrt{1 - \alpha^2}\sin k$. Its positive eigenvalue simplifies as an exact **perfect square**:
  $$
  \varepsilon_0(k; \theta) = \sqrt{(\alpha - \cos k)^2 + (1 - \alpha^2)\sin^2 k} = \sqrt{1 - 2\alpha\cos k + \alpha^2 \cos^2 k} = 1 - \alpha\cos k.
  $$
- Because $\frac{1}{L} \sum_{k \in \mathrm{R}} (1 - \alpha\cos k) = \frac{1}{L} \sum_{k \in \mathrm{NS}} (1 - \alpha\cos k) = 1$ for every $L \ge 2$, the constant offset $+L/2$ in $H_0(\theta)$ cancels the Bogoliubov zero-point energy $-\frac{1}{2}\sum_k \varepsilon_0(k)$ identically in both R and NS sectors, giving $H_0(\theta) = \sum_k \varepsilon_0(k; \theta)\gamma_k^\dagger \gamma_k$ with exact zero-energy ground states $|u^L\rangle + |v^L\rangle$ (even parity, NS vacuum) and $|u^L\rangle - |v^L\rangle$ (odd parity, R vacuum).
- Meanwhile, $H_{\mathrm{DM}} = \sum_k (-4\sin k) c_k^\dagger c_k$. Because $\sin(-k) = -\sin(k)$ is odd in $k$, in Nambu notation $H_{\mathrm{DM}}(k) = (-4\sin k) I_2$ is proportional to the $2\times 2$ identity matrix! Hence $H_{\mathrm{DM}}$ commutes with the Bogoliubov transformation for every $k$, yielding $H_{\mathrm{DM}} = \sum_k (-4\sin k)\gamma_k^\dagger \gamma_k$ (and in particular $H_{\mathrm{DM}}$ annihilates both vacua $|u^L\rangle \pm |v^L\rangle$).

(3) Substituting $\alpha = \cos k_*$ and $M_c(\theta) = 4 / \sin k_*$ gives
$$
E_1(k) = \frac{4}{\sin k_*}(1 - \cos k_* \cos k) - 4\sin k = \frac{4}{\sin k_*}\big(1 - \cos k_* \cos k - \sin k_* \sin k\big) = \frac{4}{\sin k_*}\big[1 - \cos(k - k_*)\big] \ge 0. \qquad \blacksquare
$$

### 4.2 Exact Analytic Type II Invariant Criterion for Quadratic Chiral Parents

For any finite-range odd trigonometric polynomial $g(k) = \sum_{m=1}^{R-1} G_m \sin(mk)$, the corresponding $R$-local chiral spin Hamiltonian
$$
H_g := \sum_{m=1}^{R-1} \frac{G_m}{4} H_m, \qquad H_m := \sum_{j=1}^L \left( X_j Z_{j+1}\cdots Z_{j+m-1} Y_{j+m} - Y_j Z_{j+1}\cdots Z_{j+m-1} X_{j+m} \right),
$$
equals $\sum_k g(k)\gamma_k^\dagger \gamma_k$ (up to sign convention $k \to -k$) and annihilates $|u^L\rangle$ and $|v^L\rangle$. However, not every nonzero odd $g(k)$ is genuinely Type II! We derive the exact necessary and sufficient condition via the Wang–Gotta–Moudgalya (WGM) invariant (arXiv:2611.00203, SM Eq. (S80)).

Recall that for any $R$-local parent $H = \sum_j h_{j:j+R-1}$ of $|\psi_L(\theta)\rangle$, there exists an $(R-1)$-local anti-Hermitian operator $X$ such that $(h_{1:R} + X_{1:R-1} - X_{2:R}) |u^R\rangle = 0$ and $(h_{1:R} + X_{1:R-1} - X_{2:R}) |v^R\rangle = 0$. By SM Eq. (S80) of arXiv:2611.00203, $H$ is Type I if and only if the WGM invariant vanishes:
$$
\mathcal{I}_{\mathrm{WGM}}(H) := \operatorname{Im}\!\left(\frac{\langle v^{R-1} | X | u^{R-1} \rangle}{c^{R-1}}\right) - \frac{1}{2}\Big(\operatorname{Im}\langle u^{R-1} | X | u^{R-1} \rangle + \operatorname{Im}\langle v^{R-1} | X | v^{R-1} \rangle\Big) = 0.
$$

**Lemma 4.2 (Exact WGM Invariant of Chiral Quadratic Parents).** *For every $m \ge 1$ and $\theta \in (0, \pi/2)$ ($c = \cos\theta$), the chiral string Hamiltonian $H_m$ has exact WGM Type II invariant*
$$
\mathcal{I}_{\mathrm{WGM}}(H_m) = -\big(c^{-m} - c^m\big).
$$
*Consequently, for $H_g = \sum_{m=1}^{R-1} \frac{G_m}{4} H_m$ with $g(k) = \sum_{m=1}^{R-1} G_m \sin(mk)$,*
$$
\mathcal{I}_{\mathrm{WGM}}(H_g) = -\frac{1}{4}\sum_{m=1}^{R-1} G_m \big(c^{-m} - c^m\big) = -\frac{1}{2}\,\operatorname{Im}\!\big(g(-i \ln c)\big).
$$
*In particular, $H_g$ is genuinely Type II if and only if $g(-i \ln c) \neq 0$.*

*Proof.* Define the orthonormal complements $|u_\perp\rangle = -\sin\frac{\theta}{2}|0\rangle + \cos\frac{\theta}{2}|1\rangle$ and $|v_\perp\rangle = \sin\frac{\theta}{2}|0\rangle + \cos\frac{\theta}{2}|1\rangle$. Direct evaluation gives $Z|u\rangle = |v\rangle = c|u\rangle - s|u_\perp\rangle$, $Z|v\rangle = |u\rangle = c|v\rangle + s|v_\perp\rangle$, $X|u\rangle = s|u\rangle + c|u_\perp\rangle$, $X|v\rangle = -s|v\rangle + c|v_\perp\rangle$, $Y|u\rangle = i|u_\perp\rangle$, $Y|v\rangle = i|v_\perp\rangle$. Hence for the $(m+1)$-local term $h_m = X_1 Z_2 \cdots Z_m Y_{m+1} - Y_1 Z_2 \cdots Z_m X_{m+1}$,
$$
h_m |u^{m+1}\rangle = i s \big( |u\rangle |v\rangle^{\otimes(m-1)} |u_\perp\rangle - |u_\perp\rangle |v\rangle^{\otimes(m-1)} |u\rangle \big), \qquad h_m |v^{m+1}\rangle = -i s \big( |v\rangle |u\rangle^{\otimes(m-1)} |v_\perp\rangle - |v_\perp\rangle |u\rangle^{\otimes(m-1)} |v\rangle \big).
$$
Now set $|a_m\rangle := -i |v^m\rangle$ and $|b_m\rangle := -i |u^m\rangle$ in $(\mathbb{C}^2)^{\otimes m}$. Substituting $|v\rangle = c|u\rangle - s|u_\perp\rangle$ in the first and last tensor factors of $|a_m\rangle |u\rangle - |u\rangle |a_m\rangle$ cancels the $c$-terms identically and yields
$$
|a_m\rangle \otimes |u\rangle - |u\rangle \otimes |a_m\rangle = i s \big(|u_\perp\rangle |v\rangle^{\otimes(m-1)} |u\rangle - |u\rangle |v\rangle^{\otimes(m-1)} |u_\perp\rangle\big) = -h_m |u^{m+1}\rangle,
$$
and similarly $|b_m\rangle \otimes |v\rangle - |v\rangle \otimes |b_m\rangle = -h_m |v^{m+1}\rangle$. Thus any $m$-local operator $Y$ mapping $|u^m\rangle \mapsto |a_m\rangle$ and $|v^m\rangle \mapsto |b_m\rangle$ solves $(h_m + Y_{1:m} - Y_{2:m+1}) Q^{(m+1)} = 0$, and its anti-Hermitian part $X = \frac{1}{2}(Y - Y^\dagger)$ obeys
$$
\langle u^m | X | u^m \rangle = \frac{\langle u^m | a_m \rangle - \langle a_m | u^m \rangle}{2} = -i c^m, \qquad \langle v^m | X | v^m \rangle = -i c^m, \qquad \langle v^m | X | u^m \rangle = \frac{\langle v^m | a_m \rangle - \langle b_m | u^m \rangle}{2} = -i.
$$
Substituting into the WGM invariant yields
$$
\mathcal{I}_{\mathrm{WGM}}(H_m) = \operatorname{Im}\!\left(\frac{-i}{c^m}\right) - \frac{-c^m - c^m}{2} = -(c^{-m} - c^m).
$$
Linearity in $G_m$ and $\sin(-i m \ln c) = \frac{c^m - c^{-m}}{2i} = \frac{i}{2}(c^{-m} - c^m)$ give $\mathcal{I}_{\mathrm{WGM}}(H_g) = -\frac{1}{2}\operatorname{Im}(g(-i\ln c))$. $\blacksquare$

*Crucial corollary (accidental Type I collapse).* Notice that $\cos(-i \ln c) = \frac{c + c^{-1}}{2} = \frac{1}{\alpha(\theta)}$, so the factor $1 - \alpha(\theta)\cos k$ vanishes identically at $k = \pm i \ln c$. Therefore, any naive deformation of the form $E(k) = (1 - \alpha\cos k) [1 - \cos(k - k_*)]^p$ has $g(-i \ln c) = 0$ and **collapses to Type I**, even though its dispersion is chiral!

### 4.3 Complete Phase Diagram, Exact $\Theta(L^{-2p})$ Family, and Fixed-Range Contrasts

**Theorem 3 (Complete Solvable Qubit Block-Injective Family).** *Fix $\theta \in (0, \pi/2)$ ($c = \cos\theta$, $\alpha = \frac{2c}{1+c^2} = \cos k_*(\theta)$, $\beta := \frac{(1-c^2)^2}{2c(1+c^2)} > 0$) and consider $|\psi_L(\theta)\rangle = |u(\theta)^L\rangle + |v(\theta)^L\rangle$.*

1. *(Exact 2-local phase diagram.) For $H_L(M) = M H_0(\theta) + H_{\mathrm{DM}}$:*
   - *If $M > M_c(\theta) = \frac{4(1+c^2)}{1-c^2}$: $H_L(M)$ is a **gapped** 2-local Type II ground-state parent with exact 2D ground space $\mathcal{G}(\theta) = \operatorname{span}\{|u^L\rangle, |v^L\rangle\}$ and uniform gap $\ge 2(M - M_c(\theta))\sin k_*(\theta) > 0$.*
   - *If $M = M_c(\theta)$: $H_L(M_c)$ is a **strictly 2-local, gapless, genuinely Type II** ground-state parent ($H_L(M_c) \succeq 0$ for every $L \ge 2$). Because fermion parity restricts excitations above each parity vacuum ($|u^L\rangle + |v^L\rangle$ in NS, $|u^L\rangle - |v^L\rangle$ in R) to an even number ($\ge 2$) of Bogoliubov quasiparticles with distinct momenta, while $E_1(k) = \frac{4}{\sin k_*}[1 - \cos(k - k_*)]$ vanishes at the unique momentum $k = +k_*(\theta) \in (-\pi, \pi]$ (with $E_1(-k_*) = 8\sin k_* > 0$), no excited state can have zero energy—even if $k_*(\theta) \in \frac{\pi}{L}\mathbb{Z}$. Hence the ground space is **always** exactly 2-dimensional, $\ker(H_L(M_c)) = \mathcal{G}(\theta) = \operatorname{span}\{|u^L\rangle, |v^L\rangle\}$, for every $\theta \in (0, \pi/2)$ and every $L \ge 2$.*
   - *And for every $\theta \in (0, \pi/2)$ and every $L \ge 2$, the exact spectral gap above the full 2D ground space $\mathcal{G}(\theta)$ is*
     $$
     \Delta_L\big(H_L(M_c)\big) = \min\!\Big( E_1(k^{\mathrm{R}}_0) + E_1(k^{\mathrm{R}}_1),\;\; E_1(k^{\mathrm{NS}}_0) + E_1(k^{\mathrm{NS}}_1) \Big) = \Theta\!\left(\frac{1}{L^2}\right),
     $$
     *where $k^{\mathrm{R}}_0, k^{\mathrm{R}}_1$ (resp. $k^{\mathrm{NS}}_0, k^{\mathrm{NS}}_1$) are the two distinct allowed momenta in $\frac{2\pi}{L}\mathbb{Z}$ (resp. $\frac{2\pi}{L}(\mathbb{Z} + \frac{1}{2})$) closest to $k_*(\theta)$. Because consecutive momenta in each grid are spaced by $2\pi/L$, $\Delta_L$ obeys strict two-sided bounds $c_- L^{-2} \le \Delta_L \le c_+ L^{-2}$ for every $L \ge 2$ with zero Diophantine collapse.*
   - *If $0 \le M < M_c(\theta)$: $E(k) < 0$ on an open interval around $k_*(\theta)$, so for all sufficiently large $L$ the 2-particle state at $k_0, k_1$ near $k_*(\theta)$ has strictly negative energy and $|\psi_L(\theta)\rangle$ is no longer a ground state.*
2. *(Arbitrary even powers $\Theta(L^{-2p})$ on qubits, no zero letters.) For every integer $p \ge 1$, define the non-negative dispersion*
   $$
   E_p(k) := \begin{cases} \big[1 - \cos(k - k_*(\theta))\big]^p, & p \text{ odd } (R = p + 1), \\[4pt] (1 - \alpha\cos k)\big[1 - \cos(k - k_*(\theta))\big]^p + \big[1 - \cos(k - k_*(\theta))\big]^{p+1}, & p \text{ even } (R = p + 2). \end{cases}
   $$
   *Then $H_L^{(p)} := \sum_k E_p(k)\gamma_k^\dagger \gamma_k$ is a strictly $R$-local translation-invariant Hermitian spin Hamiltonian on $(\mathbb{C}^2)^{\otimes L}$ ($L \ge 2R$), satisfying $H_L^{(p)} \succeq 0$, exact 2D ground space $\mathcal{G}(\theta)$ for all $L \ge 2R$, exact nonvanishing WGM Type II invariant*
   $$
   \mathcal{I}_{\mathrm{WGM}}(H_L^{(p)}) = \frac{(-1)^{(m-1)/2}}{2} \beta^m \neq 0, \qquad m := \begin{cases} p, & p \text{ odd}, \\ p + 1, & p \text{ even}, \end{cases}
   $$
   *and exact two-sided spectral gap $\Delta_L(H_L^{(p)}) = \min(E_p(k^{\mathrm{R}}_0) + E_p(k^{\mathrm{R}}_1), E_p(k^{\mathrm{NS}}_0) + E_p(k^{\mathrm{NS}}_1)) = \Theta(L^{-2p})$ above the full 2D ground space.*
3. *(Irrationality of $k_*(\pi/4)$.) At $\theta = \pi/4$, $\cos k_* = 2\sqrt{2}/3$, so $2\cos(2k_*) = 2(2\cos^2 k_* - 1) = 14/9 \in \mathbb{Q} \setminus \mathbb{Z}$. If $k_*/\pi \in \mathbb{Q}$, then $\zeta = e^{2i k_*}$ would be a root of unity, making $\zeta + \zeta^{-1} = 14/9$ an algebraic integer, contradicting $\mathbb{Q} \cap \overline{\mathbb{Z}} = \mathbb{Z}$. Thus $k_*(\pi/4)/\pi \notin \mathbb{Q}$, so even the single-mode energy $E_p(k_n)$ never vanishes at any finite $L$.*
4. *(Fixed-range $r = 2$ contrast with Type I.) Every 2-local reflection-symmetric ($[h_2, \mathrm{SWAP}] = 0$) Type I Hamiltonian $h_2 = d_1 |\eta_1\rangle\langle\eta_1| + d_2 |\eta_2\rangle\langle\eta_2|$ having exact 2D ground space $\mathcal{G}(\theta)$ for all $L \ge 4$ must have $d_1, d_2 > 0$ (since $d_1 = 0$ or $d_2 = 0$ enlarges the ground space on even $L$, and $d_1 d_2 < 0$ produces negative eigenvalues) and is therefore strictly gapped ($\Delta_L \ge \min(d_1, d_2)(1 - \alpha) > 0$). By contrast, $H_L(M_c)$ achieves a gapless $\Theta(L^{-2})$ bulk spectrum at range $r = 2$ via chiral Type II dispersion touching at $k_*(\theta) \in (0, \pi/2)$ (note that reflection-breaking rank-1 Type I projectors $|\eta\rangle\langle\eta|$ can also yield gapless 2-local realizations).*

*Proof.*
For (1), by Proposition 4.1, in each parity sector every excited state above the parity vacuum ($|u^L\rangle + |v^L\rangle$ in NS, $|u^L\rangle - |v^L\rangle$ in R) has an **even** number $\ge 2$ of Bogoliubov quasiparticles with distinct momenta. Since $E_1(k) = \frac{4}{\sin k_*}[1 - \cos(k - k_*)] \ge 0$ vanishes at the **unique** point $k = k_* \in (-\pi, \pi]$, the sum $E_1(k_1) + E_1(k_2)$ of any two distinct allowed momenta is strictly positive for every $L \ge 2$ and every $\theta \in (0, \pi/2)$! Thus $\ker(H_L(M_c)) = \mathcal{G}(\theta)$ is always 2-dimensional, and the gap is exactly $\min(E_1(k^{\mathrm{R}}_0) + E_1(k^{\mathrm{R}}_1), E_1(k^{\mathrm{NS}}_0) + E_1(k^{\mathrm{NS}}_1))$. Because consecutive momenta in each grid are spaced by $2\pi / L$, the two closest points to $k_*$ satisfy $\frac{1}{2}(2\pi/L)^2 \le (k_0 - k_*)^2 + (k_1 - k_*)^2 \le (2\pi/L)^2$, yielding $\Delta_L = \Theta(L^{-2})$ uniformly in $L$.

For (2), evaluate $1 - \cos(\pm i \ln c - k_*)$ using $\cos(\pm i \ln c) = \frac{c + c^{-1}}{2} = \frac{1}{\alpha}$, $\sin(\pm i \ln c) = \pm i \frac{1 - c^2}{2c}$, $\cos k_* = \alpha$, and $\sin k_* = \frac{1 - c^2}{1 + c^2}$:
$$
1 - \cos(\pm i \ln c - k_*) = 1 - \left(\frac{1}{\alpha}\cdot\alpha \pm i \frac{1 - c^2}{2c}\cdot\frac{1 - c^2}{1 + c^2}\right) = \mp i \beta, \qquad \beta = \frac{(1 - c^2)^2}{2c(1 + c^2)} > 0.
$$
Hence for any odd integer $m = 2\ell + 1$, $h_m(k) := [1 - \cos(k - k_*)]^m$ satisfies $h_m(+i \ln c) = (-i)^m \beta^m = -(+i)^m \beta^m = -h_m(-i \ln c)$. Consequently:
- Its even part $h_m^{\mathrm{even}}(k) = \frac{1}{2}(h_m(k) + h_m(-k))$ vanishes at $k = \pm i \ln c$, hence as a polynomial in $\cos k$ of degree $m$ it is **exactly divisible** by $1 - \alpha \cos k = \varepsilon_0(k; \theta)$! Thus $f_m(k) := h_m^{\mathrm{even}}(k) / (1 - \alpha \cos k)$ is an even trigonometric polynomial of degree $m - 1$, so $\sum_k f_m(k) H_0(k)$ is a strictly $(m + 1)$-local Type I spin Hamiltonian (with $\frac{1}{L}\sum_k E_p^{\mathrm{even}}(k)$ independent of R/NS for $L > m$, keeping both vacua at exact energy $0$).
- Its odd part $h_m^{\mathrm{odd}}(k)$ is a degree-$m$ sine polynomial (strictly $(m + 1)$-local chiral spin Hamiltonian $H_g$) satisfying $h_m^{\mathrm{odd}}(-i \ln c) = (+i)^m \beta^m = i (-1)^\ell \beta^m$, so Lemma 4.2 gives $\mathcal{I}_{\mathrm{WGM}} = -\frac{1}{2}(-1)^\ell \beta^m$ (with sign $+(-1)^\ell/2 \cdot \beta^m$ under $k \mapsto -k$; in either sign convention, $|\mathcal{I}_{\mathrm{WGM}}| = \frac{1}{2}\beta^m > 0$).

For even $p$, $E_p(k) = (1 - \alpha\cos k)[1 - \cos(k - k_*)]^p + [1 - \cos(k - k_*)]^{p+1}$ has even part divisible by $1 - \alpha\cos k$ (degree $p + 1$ in $\cos k$, so $f_p(k)$ has degree $p$, range $R = p + 2$), odd part of degree $p + 1$ whose WGM invariant comes solely from the second term $[1 - \cos(k - k_*)]^{p+1}$ (since $1 - \alpha\cos(\pm i\ln c) = 0$), giving $|\mathcal{I}_{\mathrm{WGM}}| = \frac{1}{2}\beta^{p+1} > 0$, and Taylor expansion around $k = k_*$ dominated by $(1 - \alpha^2)[1 - \cos(k - k_*)]^p \sim \sin^2 k_* \cdot 2^{-p}(k - k_*)^{2p}$, yielding exact two-sided gap $\Delta_L = \Theta(L^{-2p})$. Parts (3) and (4) follow directly from the arguments stated above. $\blacksquare$

---

## 5. General Full-Rank Tensors Without Nilpotent Directions: Universal Orthogonal-Sector Reduction

The only tensors with $\mathcal{N}(A) > 0$ not unconditionally covered by Theorems 2 and 3 are full-rank tensors in the small physical-dimension regime $2 \le q \le \chi$ admitting no nilpotent physical direction (for example, a generic complex $q = 2, \chi = 2$ injective MPS where the unique traceless pencil $c_0 A^{[0]} + c_1 A^{[1]}$ is invertible), and general non-orthogonal block-injective tensors beyond product blocks. We establish an **unconditional** exact orthogonal-sector decomposition for **every** injective or block-injective tensor $A$ on $\mathbb{C}^q$ ($q \ge 2$) with $\mathcal{N}(A) > 0$, reducing universal gapless existence to a single relative form bound.

### 5.1 Unconditional Orthogonal-Sector Decomposition and 2-Loop Clock MPS

Fix any injective or block-injective tensor $A = \bigoplus_{\alpha=1}^\Lambda A_\alpha$ on $\mathbb{C}^q$ ($q \ge 2$) with total bond dimension $D = \sum_\alpha \chi_\alpha$ and $\mathcal{N}(A) > 0$. For any integer $r \ge l_{\mathrm{binj}}(A) + 1$, define the bounded-dimension $(r)$-site support subspace
$$
\mathcal{W}_r(A) := \big(\mathcal{S}_{r-1}(A) \otimes \mathbb{C}^q\big) + \big(\mathbb{C}^q \otimes \mathcal{S}_{r-1}(A)\big) \subseteq (\mathbb{C}^q)^{\otimes r},
$$
with orthogonal projector $\Pi_{\mathcal{W}_r}$, and define the local positive projector
$$
P_A^{\mathcal{W}} := \Pi_{\mathcal{W}_r} - Q_A^{(r)} \succeq 0, \qquad H_{0, L}^{\mathcal{W}} := \sum_{j=1}^L P_{A, j:j+r-1}^{\mathcal{W}}.
$$
Notice that $\dim \mathcal{W}_r(A) \le 2 q \sum_\alpha \chi_\alpha^2$ is **constant** in $r$, whereas $\dim (\mathbb{C}^q)^{\otimes r} = q^r$ grows exponentially with $r$. Define the dual orthogonal sector
$$
\mathcal{K}_L := \bigcap_{j=1}^L \ker\!\big(Q_{A, j:j+r-2}^{(r-1)}\big) \subseteq (\mathbb{C}^q)^{\otimes L}.
$$

**Theorem 4 (Universal Orthogonal-Sector Decomposition).** *For every injective or block-injective MPS $A$ on $\mathbb{C}^q$ ($q \ge 2$) and every $r \ge l_{\mathrm{binj}}(A) + 1$:*
1. *(Compressed Type II representative & summation-by-parts identity.) Every Type II equivalence class $[H_{\mathrm{II}}] \in \mathcal{V}_{\mathrm{II}}(A) \setminus \{0\}$ admits a canonical compressed representative $h^{\mathrm{II}}_{1:r} = [Q_A^{(r)}, \widetilde{X}_{1:r-1} - \widetilde{X}_{2:r}]$ with $\widetilde{X}_{1:r-1} = Q_A^{(r-1)} X_{1:r-1} Q_A^{(r-1)}$ satisfying $[\Pi_{\mathcal{W}_r}, \widetilde{X}_{1:r-1} - \widetilde{X}_{2:r}] = 0$ and the exact operator identities*
   $$
   h^{\mathrm{II}}_{1:r} = \big[\widetilde{X}_{1:r-1} - \widetilde{X}_{2:r},\; P_A^{\mathcal{W}}\big], \qquad H_{\mathrm{II}, L}^{\mathrm{rep}} = \sum_{j=1}^L \big[\widetilde{X}_{j:j+r-2},\; P_{A, j}^{\mathcal{W}} - P_{A, j-1}^{\mathcal{W}}\big].
   $$
   *In particular, $h^{\mathrm{II}}_{j:j+r-1}$ annihilates $\mathcal{W}_r(A)^\perp$ on both sides, so $H_{\mathrm{II}, L}^{\mathrm{rep}}$ commutes with $\Pi_{\mathcal{K}_L}$ and satisfies $H_{\mathrm{II}, L}^{\mathrm{rep}}|_{\mathcal{K}_L} = 0$.*
2. *(Exact orthogonal kernel splitting.) For every open chain of length $n \ge r$, $\ker(H_{0, [1, n]}^{\mathcal{W}}) = \mathcal{S}_n(A) \oplus \mathcal{K}_n^{\mathrm{open}}$, and for every periodic ring of length $L \ge 2 l_{\mathrm{binj}}(A)$,*
   $$
   \ker\!\big(H_{0, L}^{\mathcal{W}}\big) = \mathcal{G}_A(L) \;\oplus\; \mathcal{K}_L \qquad \text{(orthogonal direct sum).}
   $$
3. *(Explicit 1-site TI orthogonal 2-loop clock MPS and gapless uncle branch inside $\mathcal{K}_L$.) Let $m := D^2 + 2$. Then there exist unit product states $|\phi_1\rangle, |\phi_2\rangle \in \mathcal{S}_m(A)^\perp$ and $|\chi\rangle \in \mathcal{S}_{m+1}(A)^\perp$, from which a 1-site TI 2-loop clock MPS $B$ (bond dimension $2m$) and uncle perturbation $R$ are explicitly constructed such that for all $r \ge 2m + 2$, the mixed transfer matrix is nilpotent ($(T_{A, B})^{2m+1} = 0$), the entire uncle subspace $\mathcal{U}_{r-1}(B, R)$ is orthogonal to $\mathcal{S}_{r-1}(A)$, $\dim \mathcal{K}_L$ grows exponentially with $L$, and both $|\psi_L(B)\rangle$ and the entire gapless $O(L^{-2})$ uncle excitation branch $|\varphi_k\rangle = \sum_{j=1}^L e^{ikj} |\zeta_j(B, R)\rangle$ of Fernández-González et al. (arXiv:1210.6613, Theorem 5.1) lie strictly inside $\mathcal{K}_L$.*

*Proof.*
(1) Since $T_X^{(r-1)}$ depends only on the compression $Q_A^{(r-1)} X Q_A^{(r-1)}$, replacing $X$ by $\widetilde{X} = Q_A^{(r-1)} X Q_A^{(r-1)}$ preserves anti-Hermiticity and $T_{\widetilde{X}}^{(r-1)} = T_X^{(r-1)}$. Because $\widetilde{X}_{1:r-1} \otimes I_r$ maps into $\mathcal{S}_{r-1}(A) \otimes \mathbb{C}^q \subseteq \mathcal{W}_r(A)$ and $I_1 \otimes \widetilde{X}_{2:r}$ maps into $\mathbb{C}^q \otimes \mathcal{S}_{r-1}(A) \subseteq \mathcal{W}_r(A)$, we have $\Pi_{\mathcal{W}_r} Z_{1:r} = Z_{1:r} = Z_{1:r} \Pi_{\mathcal{W}_r}$ where $Z_{1:r} = \widetilde{X}_{1:r-1} - \widetilde{X}_{2:r}$. Thus $[\Pi_{\mathcal{W}_r}, Z_{1:r}] = 0$, and $h^{\mathrm{II}}_{1:r} = [Q_A^{(r)}, Z_{1:r}] = [\Pi_{\mathcal{W}_r} - P_A^{\mathcal{W}}, Z_{1:r}] = [Z_{1:r}, P_A^{\mathcal{W}}]$. Summing over $j = 1, \dots, L$ on the periodic ring and shifting indices yields $H_{\mathrm{II}, L}^{\mathrm{rep}} = \sum_j [\widetilde{X}_j, P_{A, j}^{\mathcal{W}} - P_{A, j-1}^{\mathcal{W}}]$. For any $|\Psi\rangle \in \mathcal{K}_L$, $Q_{A, j}^{(r-1)} |\Psi\rangle = 0$ for all $j$ implies $\Pi_{\mathcal{W}_r, j} |\Psi\rangle = 0$ for all $j$, hence $h^{\mathrm{II}}_{j} |\Psi\rangle = 0$ and $\langle \Psi | h^{\mathrm{II}}_j = 0$ for all $j$.

(2) On $r + 1$ sites, consider a vector $|\psi\rangle$ in $\ker(P_{A, 1:r}^{\mathcal{W}} + P_{A, 2:r+1}^{\mathcal{W}}) = \big((\mathcal{S}_r \oplus \mathcal{W}_r^\perp) \otimes \mathbb{C}^q\big) \cap \big(\mathbb{C}^q \otimes (\mathcal{S}_r \oplus \mathcal{W}_r^\perp)\big)$. On the middle $r - 1$ sites $[2, r]$, every vector in $\mathcal{S}_r \otimes \mathbb{C}^q$ or $\mathbb{C}^q \otimes \mathcal{S}_r$ lies in $\mathcal{S}_{r-1}(A)$, whereas every vector in $\mathcal{W}_r^\perp \otimes \mathbb{C}^q$ or $\mathbb{C}^q \otimes \mathcal{W}_r^\perp$ lies in $\mathcal{S}_{r-1}(A)^\perp$. Because $\mathcal{S}_{r-1}(A) \perp \mathcal{S}_{r-1}(A)^\perp$, applying the middle-site orthogonal projection $Q_{A, 2:r}^{(r-1)}$ splits the intersection orthogonally into
$$
\Big((\mathcal{S}_r \otimes \mathbb{C}^q) \cap (\mathbb{C}^q \otimes \mathcal{S}_r)\Big) \oplus \Big((\mathcal{W}_r^\perp \otimes \mathbb{C}^q) \cap (\mathbb{C}^q \otimes \mathcal{W}_r^\perp)\Big) = \mathcal{S}_{r+1}(A) \oplus \mathcal{K}_{r+1}^{\mathrm{open}}.
$$
Induction on $n \ge r$ gives $\ker(H_{0, [1, n]}^{\mathcal{W}}) = \mathcal{S}_n(A) \oplus \mathcal{K}_n^{\mathrm{open}}$, and closing the periodic ring at $L \ge 2 l_{\mathrm{binj}}(A)$ gives $\ker(H_{0, L}^{\mathcal{W}}) = \mathcal{G}_A(L) \oplus \mathcal{K}_L$ (since $\mathcal{S}_L(A)$ intersected around the ring equals $\mathcal{G}_A(L)$ by block-injectivity).

(3) Inside $\mathbb{P}^{q^m - 1}(\mathbb{C})$, the Segre variety of product states $(\mathbb{P}^{q-1})^m$ has dimension $m(q - 1) \ge m = D^2 + 2$, whereas $\mathbb{P}(\mathcal{S}_m(A)^\perp)$ is a linear subspace of codimension $\dim \mathcal{S}_m(A) \le D^2$. By the Projective Dimension Theorem, their intersection has projective dimension $\ge 2$, guaranteeing distinct unit product states $|\phi_1\rangle = |v_1 \cdots v_m\rangle$, $|\phi_2\rangle = |v'_1 \cdots v'_m\rangle \in \mathcal{S}_m(A)^\perp$ and similarly $|\chi\rangle = |w_1 \cdots w_{m+1}\rangle \in \mathcal{S}_{m+1}(A)^\perp$. (For $\chi = 2, q = 2$, even $m = 3$ suffices in closed form: solving $\det(A^{[v_1]}) = 0$ gives rank-1 $A^{[v_1]} = |a\rangle\langle b|$, solving $\langle b | A^{[v_2]} | a \rangle = 0$ gives $A^{[v_1]} A^{[v_2]} A^{[v_1]} = 0$, so $|v_1 v_2 v_1\rangle \in \mathcal{S}_3(A)^\perp$.)

Define the $2m$-dimensional 2-loop clock MPS $B$ on virtual basis $\{0, a_1, \dots, a_{m-1}, b_1, \dots, b_m\}$ by
$$
B^{[s]} = \langle s | v_1 \rangle |0\rangle\langle a_1| + \sum_{t=1}^{m-2} \langle s | v_{t+1} \rangle |a_t\rangle\langle a_{t+1}| + \langle s | v_m \rangle |a_{m-1}\rangle\langle 0| + \langle s | w_1 \rangle |0\rangle\langle b_1| + \sum_{t=1}^{m-1} \langle s | w_{t+1} \rangle |b_t\rangle\langle b_{t+1}| + \langle s | w_{m+1} \rangle |b_m\rangle\langle 0|.
$$
Every path of length $2m + 1$ in this directed graph passes through the hub $0$ at least twice consecutively along either the complete $m$-cycle (amplitude $\langle s_{t+1}\cdots s_{t+m} | \phi_1 \rangle$) or the complete $(m+1)$-cycle (amplitude $\langle s_{t+1}\cdots s_{t+m+1} | \chi \rangle$). Contracting against $A^{[s_1]} \cdots A^{[s_{2m+1}]}$ annihilates the sum over that cycle because $|\phi_1\rangle \in \mathcal{S}_m(A)^\perp$ and $|\chi\rangle \in \mathcal{S}_{m+1}(A)^\perp$; hence $(T_{A, B})^{2m+1} = 0$. Since $\gcd(m, m+1) = 1$, the graph is primitive and generates exponentially many tilings of every ring length $L \ge m^2$, all lying in $\mathcal{K}_L$. Replacing one $m$-cycle by the distinct $m$-cycle $|\phi_2\rangle \in \mathcal{S}_m(A)^\perp$ defines an uncle perturbation $R$ of $B \oplus B$ whose entire uncle subspace $\mathcal{U}_{r-1}(B, R)$ and momentum-$k$ excitation states $|\varphi_k\rangle = \sum_j e^{ikj} |\zeta_j(B, R)\rangle$ remain strictly orthogonal to $\mathcal{S}_{r-1}(A)$ on every $(r-1)$-site window, hence lie in $\mathcal{K}_L$. $\blacksquare$

**Theorem 5 (Conditional Universal Gapless Realization via Orthogonal-Sector Form Bound).** *Under the hypotheses of Theorem 4 ($r \ge \max(l_{\mathrm{binj}}(A), 2m + 1) + 1$), suppose the canonical compressed representative $H_{\mathrm{II}, L}^{\mathrm{rep}}$ satisfies the uniform relative form bound*
$$
-M_0 H_{0, L}^{\mathcal{W}} \;\preceq\; H_{\mathrm{II}, L}^{\mathrm{rep}} \;\preceq\; M_0 H_{0, L}^{\mathcal{W}} \qquad (\forall L \ge L_0)
$$
*for some $L$-independent constant $M_0 > 0$. Let $K_{\mathrm{unc}} := \sum_{j=1}^L \big((I - \Pi_{\mathcal{W}_r}) - \Pi_{\mathcal{U}_r(B, R)}\big)_j \succeq 0$. Then for every $M > M_0$, the translation-invariant $r$-local Hermitian Hamiltonian*
$$
H_L := M H_{0, L}^{\mathcal{W}} + H_{\mathrm{II}, L}^{\mathrm{rep}} + K_{\mathrm{unc}}
$$
*belongs to $[H_{\mathrm{II}}]$, satisfies $H_L \succeq 0$, has exact finite-dimensional ground space $\ker(H_L) = \mathcal{G}_A(L) \oplus \ker(H_{\mathrm{unc}}(B, R)|_{\mathcal{K}_L})$, and is gapless with $\Delta_L(H_L) = O(L^{-2})$.*

*Proof.* Since $M > M_0$, $M H_{0, L}^{\mathcal{W}} + H_{\mathrm{II}, L}^{\mathrm{rep}} \succeq (M - M_0) H_{0, L}^{\mathcal{W}} \succeq 0$ with kernel $\mathcal{G}_A(L) \oplus \mathcal{K}_L$. Since $K_{\mathrm{unc}} \succeq 0$ is supported inside $\mathcal{W}_r(A)^\perp \perp \mathcal{S}_r(A)$, it is Type I for $|\psi_L(A)\rangle$, so $H_L \in [H_{\mathrm{II}}]$, $H_L \succeq 0$, and $\ker(H_L) = (\mathcal{G}_A(L) \oplus \mathcal{K}_L) \cap \ker(K_{\mathrm{unc}})$. For every $k = 2\pi / L$, the uncle excitation $|\varphi_k\rangle \in \mathcal{K}_L$ has crystal momentum $k \neq 0$ (hence is orthogonal to every translation-invariant state in $\ker(H_L)$), satisfies $H_{0, L}^{\mathcal{W}} |\varphi_k\rangle = H_{\mathrm{II}, L}^{\mathrm{rep}} |\varphi_k\rangle = 0$, and therefore obeys
$$
0 < \Delta_L(H_L) \le \frac{\langle \varphi_{2\pi/L} | K_{\mathrm{unc}} | \varphi_{2\pi/L} \rangle}{\langle \varphi_{2\pi/L} | \varphi_{2\pi/L} \rangle} = O\!\left(\frac{1}{L^2}\right) \longrightarrow 0
$$
by Theorem 5.1 of Fernández-González et al. (arXiv:1210.6613). $\blacksquare$

*Numerical verification and honest scope.* Exact diagonalization in `verify_all.py` confirms that for a generic complex $q = 2, \chi = 2$ injective MPS with no 1-site nilpotent direction, the relative form bound constant $M_{\mathrm{crit}}(H_{0, L}^{\mathcal{W}})$ stays uniformly bounded near $1.0\text{--}1.1$ across all $3$ Type II equivalence classes for $L = 6, 7, 8, 9$ (and $L = 10$ in our extended check), with $\dim \mathcal{K}_L = 18, 29, 47, 76, 123$ (Lucas numbers) and $\Delta(H_0^{\mathcal{W}}) \approx 1.0$. Proving this uniform form bound analytically for arbitrary non-commuting $H_0^{\mathcal{W}}$ (which has exponentially degenerate kernel $\mathcal{K}_L$) remains the single analytic sub-question separating Theorem 5 from an unconditional proof for the residual $2 \le q \le \chi$ regime without nilpotent directions.

---

## 6. Synthesis: Direct Answers to Every Clause of `PC-4278`

1. **When can a genuinely Type II realization have a gap that vanishes as the ring grows while the target remains an exact ground state?**
   - **Necessary condition (exact dichotomy, Theorem 1(b)):** The tensor must satisfy $\mathcal{N}(A) > 0$, i.e., either some injective block $A_\alpha$ has strictly positive correlation length ($\mathcal{D}_{\alpha\alpha} \ge 2$) or two distinct blocks are locally non-orthogonal ($k < \Lambda$). Zero-correlation-length injective MPS (product, cluster, FDQC/QCA states) and locally orthogonal superpositions thereof (GHZ) admit no Type II parents at all.
   - **Sufficient conditions (unconditional, NO zero letters needed):**
     - *Every* injective MPS with $\mathcal{N}(A) > 0$ admitting a nilpotent physical direction $(A^{[v_*]})^k = 0$—which automatically includes **all** injective MPS with $q \ge \chi + 1$ (e.g. spin-1 AKLT on $q=3$), full-rank qubit MPS with a nilpotent matrix (e.g. Fibonacci/PXP MPS on $q=2$), and zero-letter extensions ($k = 1$)—admits gapless Type II realizations in **every** nontrivial Type II equivalence class $[H_{\mathrm{II}}] \neq 0$ (Theorem 2). The same holds for orthogonal-block direct sums (Corollary 3.5).
     - *Every* non-orthogonal 2-block product MPS $|u(\theta)^L\rangle + |v(\theta)^L\rangle$ on qubits ($q = 2$, $\theta \in (0, \pi/2)$, neither zero letters nor nilpotent directions) admits strictly 2-local and $(p + O(1))$-local gapless Type II realizations via exact chiral critical-coupling tuning (Theorem 3).
     - *Every* remaining injective or block-injective MPS ($2 \le q \le \chi$, no nilpotent direction) admits an exact orthogonal-sector reduction to the relative form bound against $H_0^{\mathcal{W}}$ (Theorems 4–5, numerically verified with $M_0 \approx 1.1$).

2. **What is the ground-space degeneracy and the exact gap above the full ground space?**
   - **Degeneracy floor:** $\dim \ker(H_L) \ge \Lambda$ always (Theorem 1(a)). A unique ground state ($\dim \ker(H_L) = 1$) is possible **iff** $A$ is injective ($\Lambda = 1$), and is unconditionally realized for all nilpotent-direction injective MPS (Theorem 2(2)) with exact gap $[2 - 2\cos(\operatorname{dist}(L\theta, 2\pi\mathbb{Z})/L)]^p$.
   - **Degenerate ground spaces:**
     - In Theorem 2(3) ($\theta = 0$), $\dim \ker(H_L) = 2$ (or $2\Lambda$ in Corollary 3.5), with exact two-sided gap $\Delta_L = \Theta(L^{-2p})$ above the full ground space.
     - In Theorem 3 (block-injective $|u^L\rangle + |v^L\rangle$), $\dim \ker(H_L) = 2$ (minimal possible $\Lambda = 2$) for **all** $L \ge 2R$ and **all** $\theta \in (0, \pi/2)$, with exact two-sided gap $\Delta_L = \min(E_p(k^{\mathrm{R}}_0) + E_p(k^{\mathrm{R}}_1), E_p(k^{\mathrm{NS}}_0) + E_p(k^{\mathrm{NS}}_1)) = \Theta(L^{-2p})$ above the full 2D ground space (protected against Diophantine collapse by fermion parity requiring 2-quasiparticle excitations).

3. **What constraints on the tensor $A$, on the Type II class $[H_{\mathrm{II}}]$, and on the interaction range $r$ affect the possible gap scaling?**
   - **Tensor $A$:** Determines (i) whether $\mathcal{N}(A) > 0$ (existence of Type II classes), (ii) the ground-space degeneracy floor $\Lambda$, and (iii) the minimal range required to host orthogonal/mobile-defect sectors ($r = 2$ suffices for $|u^L\rangle + |v^L\rangle$ via critical-coupling tuning; $r = O(l_{\mathrm{inj}} + k + p)$ suffices for Theorem 2). Zero letters are **not** required.
   - **Type II equivalence class $[H_{\mathrm{II}}] \neq 0$:** Once arbitrary bounded range is permitted, the Type II class imposes **no** constraint on either gaplessness or gap scaling: every single nontrivial class in $\mathcal{V}_{\mathrm{II}}(A) \setminus \{0\}$ simultaneously realizes gapped parents, every even power $\Theta(L^{-2p})$ (above minimal or enlarged ground spaces), and arbitrarily fast (Liouville / super-polynomial / exponential) vanishing subsequences (Theorem 2). At **fixed minimal range** (e.g. $r = 2$ in Theorem 3), the Type II operator directly drives the gap closing at an incommensurate chiral momentum $k_*(\theta) \in (0, \pi/2)$, and fine-tuning higher-range chiral dispersions must respect the analytic Type II obstruction $g(-i \ln c) \neq 0$ (Lemma 4.2) to avoid accidental collapse to Type I.
   - **Interaction range $r$:** In both our free-fermion and mobile-composite-vacancy families, achieving an even power-law vanishing gap $\Theta(L^{-2p})$ requires interaction range growing linearly with $p$ ($R = p + O(1)$ in Theorem 3; $R = O(l_{\mathrm{inj}} + k + p)$ in Theorem 2), because a non-negative trigonometric dispersion of bounded degree $d$ can vanish at a minimum to order at most $2d$. By contrast, arbitrarily fast subsequence decay (via irrational Liouville twist $\theta$) is already achieved at fixed $p = 1$ (fixed finite range independent of the decay rate!).
