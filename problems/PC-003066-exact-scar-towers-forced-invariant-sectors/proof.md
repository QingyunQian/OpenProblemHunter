# Additional Invariant Sectors Forced by Exact Scar Towers (PC-003066)

## Executive Summary

We resolve all three parts of **PC-003066** (*Additional invariant sectors forced by exact scar towers*) in the framework of finite-range local operator algebras and their commutants.

Let $`\mathcal{H}_L = \bigotimes_{x \in \Lambda_L} \mathbb{C}^d`$ be a sequence of finite-dimensional lattice Hilbert spaces ($`|\Lambda_L| = L \to \infty`$), let $`\mathcal{C}_{\mathrm{sym}}`$ be the von Neumann algebra of conventional symmetries decomposing $`\mathcal{H}_L = \bigoplus_\alpha \mathcal{H}_{L,\alpha}`$ (for Abelian symmetries; Section 1 records the immediate reduction to multiplicity spaces for non-Abelian symmetries), and let $`\mathcal{T}_L = \{|\psi_m\rangle\}_{m \in I_L}`$ be a specified orthonormal tower of exact eigenstates respecting the sector decomposition, with $`\mathcal{K}_{L,\alpha} = \mathrm{span}(\mathcal{T}_L \cap \mathcal{H}_{L,\alpha})`$ and orthogonal complement $`\mathcal{K}_{L,\alpha}^\perp = \mathcal{H}_{L,\alpha} \ominus \mathcal{K}_{L,\alpha}`$ (orthogonal projector $`P_\alpha^\perp`$). For each size-independent range $`r \in \mathbb{N}`$, let $`\mathcal{G}_r`$ be the real vector space of all Hermitian operators $`H`$ preserving $`\mathcal{C}_{\mathrm{sym}}`$ and having every $`|\psi_m\rangle \in \mathcal{T}_L`$ as an eigenvector, where $`H`$ is either strictly supported within range $`r`$ or a sum of Hermitian terms of range at most $`r`$, and let $`\mathcal{A}_r = \langle \mathcal{G}_r, \mathbf{1} \rangle`$ with commutant $`\mathcal{C}_r = \mathcal{A}_r'`$.

Our main results are:

1. **Exact characterization and sufficient local-support criterion for fixed-range irreducibility (Theorems 1 and 2):**
   - **Theorem 1 (Algebraic and Local-Marginal Shadow Duality):** Within an occupied sector $`\mathcal{H}_{L,\alpha}`$, $`\mathcal{A}_r`$ acts irreducibly on $`\mathcal{K}_{L,\alpha}^\perp`$ if and only if $`P_\alpha^\perp \mathcal{C}_r P_\alpha^\perp = \mathbb{C} P_\alpha^\perp`$, equivalently if and only if no nontrivial orthogonal projection $`0 < Q < P_\alpha^\perp`$ satisfies the **range-$`r`$ local-marginal shadow inclusion**

     ```math
     \Pi_{\mathcal{V}_r}\bigl(\mathcal{M}(Q)\bigr) \subseteq \Pi_{\mathcal{V}_r}\bigl(\mathcal{M}(\mathcal{T}_L)\bigr),
     ```

     where $`\mathcal{V}_r`$ is the space of symmetric extensive range-$`\le r`$ Hermitian operators, $`\Pi_{\mathcal{V}_r}`$ is Hilbert–Schmidt orthogonal projection onto $`\mathcal{V}_r`$, and $`\mathcal{M}(\mathcal{T}_L), \mathcal{M}(Q)`$ are the respective infinitesimal off-diagonal transition spaces. Across a sequence of system sizes $`L \to \infty`$, fixed-range irreducibility holds iff the stabilizing range $`r_*(\mathcal{T}_L, \alpha_L)`$ stays uniformly bounded in $`L`$; additional blocks are forced for every fixed $`r`$ (at all large $`L`$) iff $`r_*(\mathcal{T}_L, \alpha_L) \to \infty`$.
   - **Theorem 2 (Symmetry-Sector Frustration-Free / Shiraishi–Mori Sufficiency):** Generalizing the no-symmetry existence lemma of Moudgalya and Motrunich [arXiv:2209.03377, Lemma 1] to systems with an on-site $`U(1)`$ charge $`Q = \sum_{x=1}^L q_x`$ having contiguous integer spectrum (e.g., spin-$`s`$ chains, hard-core bosons, spinless fermions), we prove that if at some $`L`$-independent range $`r_0`$ the tower span $`\mathcal{K}_{L,Q}`$ coincides with the common kernel $`\mathcal{K}_{r_0}^{\mathrm{loc}} \cap \mathcal{H}_{L,Q}`$ of translation-covariant range-$`r_0`$ local annihilators (whose shifted partition complements overlap in $`\mathcal{H}_{L,Q}`$), then even the strictly local subalgebra $`\mathcal{A}_{3r_0}^{\mathrm{loc}} \subseteq \mathcal{A}_{3r_0}`$ acts **irreducibly** on $`\mathcal{K}_{L,Q}^\perp`$ for every $`L \ge 3 r_0`$ on PBC (and $`L \ge 4 r_0 - 1`$ on OBC). We also clarify why local-kernel exactness is sufficient (at boundedly larger range) but not strictly necessary at the same range $`r`$, owing to extensive Type II/III operators and spurious kernel states lying in unoccupied symmetry sectors.

2. **Structural conditions forcing additional invariant blocks for every fixed $`r`$ (Theorems 3–6):**
   We establish four rigorous, non-perturbative mechanisms that survive **all** sum-of-range-$`r`$ (Type I, II, and III) cancellations for every size-independent $`r`$:
   - **Theorem 3 (2-Patch Local Indistinguishability / Knill–Laflamme Forcing):** If a subspace $`\mathcal{Q}_L \subseteq \mathcal{H}_{L,\alpha}`$ containing some $`|\psi_m\rangle \in \mathcal{T}_L`$ has growing 2-patch indistinguishability distance $`d(L) \to \infty`$, then for every fixed $`r`$ and $`d(L) > 2r`$, every $`|\phi\rangle \in \mathcal{Q}_L`$ is forced to be an exact eigenstate of every $`H \in \mathcal{G}_r`$ with the same eigenvalue $`E_m(H)`$, yielding $`\mathcal{C}_r \supseteq \mathcal{B}(\mathcal{Q}_L)`$.
   - **Theorem 4 (Zero-Creation / Local-Factorization Subspace Decoupling):** On any lattice $`\Lambda_L`$ in any spatial dimension, if $`\mathbb{C}^d = \mathcal{H}_{\mathrm{in}} \oplus \mathcal{H}_{\mathrm{out}}`$ ($`\mathcal{C}_{\mathrm{sym}}`$-invariant) and $`\mathcal{T}_L \subseteq \mathcal{H}_{\mathrm{in}}^{\otimes L}`$ has full local support $`\mathcal{S}_B(\mathcal{T}_L) = \mathcal{H}_{\mathrm{in}}^{\otimes |B|}`$ on every region $`B`$ of diameter $`\le w(L) \to \infty`$, then every $`H \in \mathcal{G}_r`$ satisfies $`[H, P_{\mathcal{H}_{\mathrm{in}}^{\otimes L}}] = 0`$ once $`w(L) \ge 2(r - 1)`$ (extending immediately to any finite-depth quantum circuit / QCA image $`U_{\mathrm{QCA}}(\mathcal{H}_{\mathrm{in}}^{\otimes L})`$).
   - **Theorem 5 (Growing-Window Classical-Covering + Isolated-Support Diagonal Freezing):** If in addition $`\mathcal{T}_L \subseteq \mathcal{H}_{\mathrm{in}}^{\otimes L}`$ covers all classical patterns of a product basis $`\Sigma^{|B|}`$ on windows of diameter $`\le w(L) \to \infty`$ with range-isolated support, then $`P_{\mathcal{H}_{\mathrm{in}}^{\otimes L}} H P_{\mathcal{H}_{\mathrm{in}}^{\otimes L}}`$ is forced to be **purely diagonal** in $`\Sigma^L`$ for every $`H \in \mathcal{G}_r`$, freezing all $`|\Sigma^L \cap \mathcal{H}_{L,\alpha}|`$ basis states into 1D invariant blocks.
   - **Theorem 6 (Same-Sector Dilute-Defect Vacuum Forcing):** Extending the $`W`$-state vacuum-forcing phenomenon of Gioia, Moudgalya, and Motrunich [arXiv:2510.24713] to *same-sector* forcing, a single delocalized neutral pair state $`|\psi_{\mathrm{dilute}}\rangle \in \mathcal{H}_{L, S^z=0}`$ in a spin-$`1`$ chain forces the vacuum $`|0\cdots 0\rangle \in \mathcal{H}_{L, S^z=0}`$ as an $`O(1)`$ additional invariant block for every fixed $`r`$ ($`L \ge 4r`$).

3. **Affirmative resolution of exponential forced blocks with an asymptotically unit-fraction giant block (Theorems 7 and 8):**
   **Yes — in both the classical (pairwise inequivalent / exponential center) and quantum (non-Abelian degenerate commutant) senses.**
   - **Theorem 7 (Explicit Weakly-Fragmented Spin-$`1`$ Scar Tower — Exponential Center):** On a periodic spin-$`1`$ chain with conventional $`U(1)`$ symmetry $`S^z_{\mathrm{tot}}`$ and an explicit range-$`3`$ nonintegrable Shiraishi–Mori parent Hamiltonian $`H_L = H_{\mathrm{SM}}^{(3)} + h S^z_{\mathrm{tot}}`$ (thermal on $`\mathcal{H}_\pm^\perp`$, equally-spaced exact tower on $`\mathcal{H}_\pm`$), we construct both:
     - **(Variant 7A, all even $`L \ge 8`$):** an $`O(L)`$ De Bruijn covering product-state tower forcing **exact** decoupling and freezing of $`\mathcal{H}_\pm`$ into $`\binom{L}{(L+S^z)/2}`$ **pairwise inequivalent** 1D irreps ($`\dim \mathcal{Z}(\mathcal{A}_r|_{\mathcal{H}_{L,S^z}}) = \binom{L}{(L+S^z)/2} + 1`$) in every occupied bulk sector $`S^z = \mu L`$ ($`|\mu| < 1`$); and
     - **(Variant 7B, single rung per occupied sector, translation-invariant, logarithmic entanglement):** a sequence $`L_n = q_n 2^{w_n}`$ ($`w_n, q_n \to \infty`$) with **one** $`k=0`$ scar state per occupied sector $`S^z = 2 q_n m`$ and entanglement entropy $`\le w_n \ln 2 = O(\ln L_n)`$, forcing at least $`\binom{L_n - 2^{w_n}}{(1+\mu)(L_n - 2^{w_n})/2} = 2^{(1 - o(1)) H_2(\frac{1+\mu}{2}) L_n} / \sqrt{L_n}`$ **pairwise inequivalent** invariant blocks (separated by range-$`1`$ operators $`S^z_j - S^z_{j+k 2^{w_n}} \in \mathcal{G}_1`$).
     In both variants, for every fixed $`r \ge 3`$ and all large $`L`$, $`\mathcal{H}_\pm^\perp \cap \mathcal{H}_{L, S^z}`$ is a **single irreducible block** (by Theorem 2(b)) occupying an asymptotically unit fraction

     ```math
     \frac{D_{\max}(L, S^z)}{\dim \mathcal{H}_{L, S^z}} = 1 - \frac{\binom{L}{(L+S^z)/2}}{T_{L, S^z}} \ge 1 - \left(\frac{4}{9}\right)^{\lfloor \frac{1 - |\mu|}{8} L \rfloor - 1} \longrightarrow 1,
     ```

     with exact scaling $`1 - \sqrt{8/3}\,(2/3)^L(1 + o(1))`$ at $`S^z = 0`$.
   - **Theorem 8 (Purely Quantum / Non-Abelian Commutant Realization):** Using a self-contained symplectic-transitivity proof of existence of pure `[[L, k(L), d(L)]]` self-dual-containing CSS codes with $`k(L) \ge 0.2 L - 2`$ and pure distance $`d(L) \ge \lfloor 0.07 L \rfloor`$ ($`L \ge 32`$ even), embedding $`\mathcal{Q}_L \subset \mathcal{H}_\pm \subset (\mathbb{C}^3)^{\otimes L}`$ shows that retaining even a single state $`|\psi\rangle \in \mathcal{Q}_L`$ forces a $`2^{k(L)}`$-dimensional degenerate invariant subspace ($`\mathcal{C}_r \supseteq M_{2^{k(L)}}(\mathbb{C})`$, $`\dim \mathcal{C}_r \ge 4^{0.2 L - 2}`$) for every fixed $`r \ge 2`$ ($`d(L) > 2r`$), while $`\mathcal{H}_\pm^\perp`$ remains a single irreducible block of fraction $`1 - (2/3)^L \to 1`$.

All analytical claims are independently corroborated to machine precision ($`\le 2.2 \times 10^{-15}`$) by the standalone verification suite `verify_all.py`.

---

## 1. Mathematical Formulation and Preliminaries

Let $`\{\Lambda_L\}`$ be a sequence of finite lattices (graphs with shortest-path metric $`\mathrm{dist}`$) of size $`|\Lambda_L| = L \to \infty`$, with local Hilbert space $`\mathbb{C}^d`$ ($`d \ge 2`$) at each site and global Hilbert space $`\mathcal{H}_L = \bigotimes_{x \in \Lambda_L} \mathbb{C}^d`$.

**Range convention.** A subset $`X \subseteq \Lambda_L`$ has *range at most $`r`$* (written $`\mathrm{range}(X) \le r`$) if $`\mathrm{diam}(X) := \max_{x,y \in X} \mathrm{dist}(x,y) \le r - 1`$. On a 1D chain (with open or periodic boundary conditions, assuming $`L > 2r`$), a set of range $`\le r`$ is contained in a contiguous segment of at most $`r`$ sites ($`r=1`$ is on-site, $`r=2`$ is nearest-neighbor, $`r=3`$ is three-site contiguous). Replacing $`\mathrm{diam}(X) \le r-1`$ by $`\mathrm{diam}(X) \le r`$ merely shifts $`r`$ by $`1`$ and leaves all size-independent statements unchanged.

Let $`\mathcal{O}_r^{\mathrm{loc}} \subset \mathrm{Herm}(\mathcal{H}_L)`$ denote the set of strictly local Hermitian operators supported on some $`X \subseteq \Lambda_L`$ with $`\mathrm{range}(X) \le r`$, and let

$$
\mathcal{O}_r^{\mathrm{ext}} := \mathrm{span}_{\mathbb{R}}\bigl(\mathcal{O}_r^{\mathrm{loc}}\bigr) = \Bigl\{ \sum_{\mathrm{range}(X) \le r} h_X \;\Big|\; h_X = h_X^\dagger,\ \mathrm{supp}(h_X) \subseteq X \Bigr\}
$$

be the real vector space of extensive range-$`\le r`$ Hermitian operators. Clearly $`\mathcal{O}_r^{\mathrm{loc}} \subseteq \mathcal{O}_r^{\mathrm{ext}}`$.

**Conventional symmetries and sectors.** Let $`\mathcal{C}_{\mathrm{sym}} \subseteq \mathcal{B}(\mathcal{H}_L)`$ be the unital $`*`$-algebra generated by the conventional symmetry operators. By the Wedderburn decomposition of finite-dimensional von Neumann algebras, $`\mathcal{H}_L \cong \bigoplus_\alpha \mathcal{V}_{L,\alpha} \otimes \mathcal{W}_{L,\alpha}`$ with $`\mathcal{C}_{\mathrm{sym}} \cong \bigoplus_\alpha \mathbf{1}_{\mathcal{V}_{L,\alpha}} \otimes \mathcal{B}(\mathcal{W}_{L,\alpha})`$ and $`\mathcal{C}_{\mathrm{sym}}' \cong \bigoplus_\alpha \mathcal{B}(\mathcal{V}_{L,\alpha}) \otimes \mathbf{1}_{\mathcal{W}_{L,\alpha}}`$. For Abelian conventional symmetries (such as $`U(1)`$ charge $`S^z_{\mathrm{tot}}`$, $`\mathbb{Z}_2`$, lattice translation $`T`$, or trivial symmetry $`\mathcal{C}_{\mathrm{sym}} = \mathbb{C}\mathbf{1}`$), $`\dim \mathcal{W}_{L,\alpha} = 1`$ and $`\mathcal{H}_{L,\alpha} = \mathcal{V}_{L,\alpha}`$ are simply the joint eigenspaces (symmetry sectors). For non-Abelian symmetries (e.g., $`SU(2)`$), every symmetric operator acts as $`A_\alpha \otimes \mathbf{1}_{\mathcal{W}_{L,\alpha}}`$, so all statements below apply verbatim upon replacing $`\mathcal{H}_{L,\alpha}`$ by the multiplicity space $`\mathcal{V}_{L,\alpha}`$. For clarity of notation, we write $`\mathcal{H}_{L,\alpha}`$ throughout.

**Tower and fixed-range parent algebra.** Let $`\mathcal{T}_L = \{|\psi_m\rangle\}_{m \in I_L} \subset \mathcal{H}_L`$ be an orthonormal family of eigenstates respecting the sector decomposition (each $`|\psi_m\rangle \in \mathcal{H}_{L,\alpha(m)}`$). For each occupied sector $`\alpha`$ (i.e., $`\mathcal{T}_{L,\alpha} := \mathcal{T}_L \cap \mathcal{H}_{L,\alpha} \neq \emptyset`$), set

$$
\mathcal{K}_{L,\alpha} := \mathrm{span}(\mathcal{T}_{L,\alpha}), \qquad \mathcal{K}_{L,\alpha}^\perp := \mathcal{H}_{L,\alpha} \ominus \mathcal{K}_{L,\alpha},
$$

and let $`P_\alpha, P_\alpha^\perp`$ be the orthogonal projectors onto $`\mathcal{H}_{L,\alpha}`$ and $`\mathcal{K}_{L,\alpha}^\perp`$, respectively. For each integer $`r \ge 1`$, define the symmetric range-$`\le r`$ operator space and the tower-preserving generator space:

$$
\mathcal{V}_r := \mathcal{O}_r^{\mathrm{ext}} \cap \mathcal{C}_{\mathrm{sym}}', \qquad \mathcal{G}_r := \Bigl\{ H \in \mathcal{V}_r \;\Big|\; [H, |\psi_m\rangle\langle\psi_m|] = 0\ \forall m \in I_L \Bigr\}.
$$

Because every strictly local symmetric Hermitian operator of range $`\le r`$ lies in $`\mathcal{V}_r`$, $`\mathcal{G}_r`$ is precisely the real linear span of all Hermitian generators described in PC-003066 (both strictly local within range $`r`$ and sums of terms of range at most $`r`$). Define the unital $`*`$-algebra (bond/local parent algebra) and its commutant and center:

$$
\mathcal{A}_r := \langle \mathcal{G}_r, \mathbf{1} \rangle \subseteq \mathcal{B}(\mathcal{H}_L), \qquad \mathcal{C}_r := \mathcal{A}_r' = \{ C \in \mathcal{B}(\mathcal{H}_L) \mid [C, H] = 0\ \forall H \in \mathcal{G}_r \}, \qquad \mathcal{Z}_r := \mathcal{A}_r \cap \mathcal{C}_r.
$$

Because $`\mathcal{G}_r`$ consists of Hermitian operators, $`\mathcal{A}_r`$ is closed under Hermitian conjugation, hence is a finite-dimensional von Neumann algebra satisfying the Double Commutant Theorem $`\mathcal{A}_r'' = \mathcal{A}_r`$. Moreover,

$$
\mathcal{A}_1 \subseteq \mathcal{A}_2 \subseteq \cdots \subseteq \mathcal{A}_{\mathrm{diam}(\Lambda_L)+1} = \bigl(\mathcal{C}_{\mathrm{sym}} \cup \{|\psi_m\rangle\langle\psi_m|\}\bigr)', \qquad \mathcal{C}_1 \supseteq \mathcal{C}_2 \supseteq \cdots \supseteq \mathcal{C}_{\mathrm{diam}(\Lambda_L)+1}.
$$

Because every $`H \in \mathcal{G}_r`$ commutes with $`P_\alpha`$ and with $`|\psi_m\rangle\langle\psi_m|`$, the subspace $`\mathcal{K}_{L,\alpha}^\perp`$ is $`\mathcal{A}_r`$-invariant, and the restricted $`*`$-algebra $`\mathcal{A}_r|_{\mathcal{K}_{L,\alpha}^\perp} \subseteq \mathcal{B}(\mathcal{K}_{L,\alpha}^\perp)`$ admits a Wedderburn decomposition

$$
\mathcal{K}_{L,\alpha}^\perp \cong \bigoplus_{\lambda \in \Lambda_{r,\alpha}} \mathcal{V}_\lambda \otimes \mathcal{W}_\lambda, \qquad \mathcal{A}_r|_{\mathcal{K}_{L,\alpha}^\perp} \cong \bigoplus_{\lambda \in \Lambda_{r,\alpha}} \mathcal{B}(\mathcal{V}_\lambda) \otimes \mathbf{1}_{\mathcal{W}_\lambda},
$$

with irreducible representation dimensions $`D_\lambda := \dim \mathcal{V}_\lambda`$ and multiplicities $`d_\lambda := \dim \mathcal{W}_\lambda`$.

**Remark (Counting additional invariant blocks).** Two natural counts of irreducible invariant blocks inside $`\mathcal{K}_{L,\alpha}^\perp`$ arise from the Wedderburn decomposition:
- The number of **pairwise inequivalent** (mutually non-isomorphic, separated by distinct eigenvalues of $`\mathcal{A}_r`$) irreducible blocks is $`|\Lambda_{r,\alpha}| = \dim \mathcal{Z}(\mathcal{A}_r|_{\mathcal{K}_{L,\alpha}^\perp})`$.
- The **total** number of orthogonal irreducible invariant subspaces (counting multiplicity) is $`\sum_{\lambda \in \Lambda_{r,\alpha}} d_\lambda`$.
Clearly $`\sum_\lambda d_\lambda \ge |\Lambda_{r,\alpha}|`$. An additional block exists iff $`\mathcal{A}_r|_{\mathcal{K}_{L,\alpha}^\perp}`$ is reducible, i.e., $`\sum_\lambda d_\lambda \ge 2`$ (equivalently $`\max_\lambda D_\lambda < \dim \mathcal{K}_{L,\alpha}^\perp`$). In Section 4 we prove exponential growth for the **stronger** count $`|\Lambda_{r,\alpha}|`$ (Theorem 7) and also realize exponential multiplicity $`d_\lambda`$ with a non-Abelian commutant (Theorem 8).

---

## 2. Criterion for Fixed-Range Irreducibility (Question 1)

### Lemma 1.1 (Restriction of Commutants)
Let $`\mathcal{A} \subseteq \mathcal{B}(\mathcal{H})`$ be a unital $`*`$-algebra on a finite-dimensional Hilbert space $`\mathcal{H}`$, and let $`V \subseteq \mathcal{H}`$ be an $`\mathcal{A}`$-invariant subspace with orthogonal projector $`P_V`$. Then the commutant of the restricted algebra $`\mathcal{A}|_V \subseteq \mathcal{B}(V)`$ is

$$
(\mathcal{A}|_V)' = P_V \mathcal{A}' P_V,
$$

identifying $`\mathcal{B}(V)`$ with $`P_V \mathcal{B}(\mathcal{H}) P_V`$.

*Proof.* Since $`\mathcal{A}`$ is a $`*`$-algebra and $`V`$ is $`\mathcal{A}`$-invariant, $`V^\perp`$ is also $`\mathcal{A}`$-invariant, so $`[A, P_V] = 0`$ for every $`A \in \mathcal{A}`$. If $`C \in \mathcal{A}'`$, then $`P_V C P_V (P_V A P_V) = P_V C A P_V = P_V A C P_V = (P_V A P_V) P_V C P_V`$, whence $`P_V \mathcal{A}' P_V \subseteq (\mathcal{A}|_V)'`$. Conversely, if $`B \in (\mathcal{A}|_V)'`$, define $`\widetilde{B} := B \oplus 0_{V^\perp} \in \mathcal{B}(\mathcal{H})`$. Since every $`A \in \mathcal{A}`$ is block-diagonal as $`A|_V \oplus A|_{V^\perp}`$, we have $`[\widetilde{B}, A] = [B, A|_V] \oplus 0 = 0`$, so $`\widetilde{B} \in \mathcal{A}'`$ and $`P_V \widetilde{B} P_V = B`$. $`\square`$

### Theorem 1 (Exact Algebraic and Local-Marginal Shadow Criteria for Fixed-Range Irreducibility)
Equip $`\mathrm{Herm}(\mathcal{H}_L)`$ with the real Hilbert–Schmidt inner product $`\langle X, Y \rangle_{\mathrm{HS}} := \mathrm{Tr}(X Y)`$, and let $`\Pi_{\mathcal{V}_r} : \mathrm{Herm}(\mathcal{H}_L) \to \mathcal{V}_r`$ denote orthogonal projection onto the space $`\mathcal{V}_r`$ of symmetric extensive range-$`\le r`$ Hermitian operators. Define the real subspaces of off-diagonal tower transitions and off-diagonal block transitions (for any orthogonal projector $`Q \in \mathrm{Herm}(\mathcal{H}_L)`$):

$$
\mathcal{M}(\mathcal{T}_L) := \mathrm{span}_{\mathbb{R}} \Bigl\{ i\bigl[A,\, |\psi_m\rangle\langle\psi_m|\bigr] \;\Big|\; A \in \mathrm{Herm}(\mathcal{H}_L),\ m \in I_L \Bigr\}, \qquad \mathcal{M}(Q) := \Bigl\{ i[B, Q] \;\Big|\; B \in \mathrm{Herm}(\mathcal{H}_L) \Bigr\}.
$$

Fix an occupied symmetry sector $`\mathcal{H}_{L,\alpha}`$ with $`\dim \mathcal{K}_{L,\alpha}^\perp \ge 1`$ and a finite range $`r \ge 1`$. Then:

1. **(Shadow criterion for an invariant block)** A subspace $`W = \mathrm{im}(Q) \subseteq \mathcal{K}_{L,\alpha}^\perp`$ (with orthogonal projector $`0 \le Q \le P_\alpha^\perp`$) is $`\mathcal{A}_r`$-invariant if and only if

   ```math
   \Pi_{\mathcal{V}_r}\bigl(\mathcal{M}(Q)\bigr) \subseteq \Pi_{\mathcal{V}_r}\bigl(\mathcal{M}(\mathcal{T}_L)\bigr).
   ```

2. **(Equivalent criteria for irreducibility at range $`r`$)** The following are equivalent:
   - *(a) Irreducibility:* $`\mathcal{A}_r|_{\mathcal{K}_{L,\alpha}^\perp}`$ acts irreducibly on $`\mathcal{K}_{L,\alpha}^\perp`$, i.e., $`\mathcal{A}_r|_{\mathcal{K}_{L,\alpha}^\perp} = \mathcal{B}(\mathcal{K}_{L,\alpha}^\perp)`$.
   - *(b) Minimal commutant:* $`P_\alpha^\perp \mathcal{C}_r P_\alpha^\perp = \mathbb{C} P_\alpha^\perp`$.
   - *(c) Adjoint-Gramian non-degeneracy:* For any real spanning set $`\{H_1, \dots, H_M\}`$ of $`\mathcal{G}_r`$, the positive semidefinite superoperator $`\mathcal{L}_{r,\alpha}(X) := \sum_{a=1}^M \bigl[H_a|_{\mathcal{K}_{L,\alpha}^\perp},\, [H_a|_{\mathcal{K}_{L,\alpha}^\perp}, X]\bigr]`$ on $`\mathcal{B}(\mathcal{K}_{L,\alpha}^\perp)`$ satisfies $`\ker \mathcal{L}_{r,\alpha} = \mathbb{C} P_\alpha^\perp`$.
   - *(d) Absence of local-marginal shadows:* No nontrivial orthogonal projection $`0 < Q < P_\alpha^\perp`$ satisfies $`\Pi_{\mathcal{V}_r}(\mathcal{M}(Q)) \subseteq \Pi_{\mathcal{V}_r}(\mathcal{M}(\mathcal{T}_L))`$.
3. **(Asymptotic stabilizing-range dichotomy)** Define the stabilizing range

   ```math
   r_*(\mathcal{T}_L, \alpha) := \min\Bigl\{ r \in \{1, \dots, \mathrm{diam}(\Lambda_L)+1\} \;\Big|\; \mathcal{A}_r|_{\mathcal{K}_{L,\alpha}^\perp} = \mathcal{B}(\mathcal{K}_{L,\alpha}^\perp) \Bigr\},
   ```

   which is always well-defined and finite because $`\mathcal{A}_{\mathrm{diam}(\Lambda_L)+1}|_{\mathcal{K}_{L,\alpha}^\perp} = \mathcal{B}(\mathcal{K}_{L,\alpha}^\perp)`$. Along a sequence of occupied sectors $`(\mathcal{T}_L, \alpha_L)`$ as $`L \to \infty`$, $`\mathcal{A}_r`$ acts irreducibly on $`\mathcal{K}_{L,\alpha_L}^\perp`$ for some size-independent range $`r`$ (for all sufficiently large $`L`$) if and only if $`\limsup_{L\to\infty} r_*(\mathcal{T}_L, \alpha_L) < \infty`$; conversely, retaining $`\mathcal{T}_L`$ forces additional invariant blocks for **every** fixed $`r`$ (at all sufficiently large $`L \ge L_0(r)`$) if and only if $`\lim_{L\to\infty} r_*(\mathcal{T}_L, \alpha_L) = \infty`$.

*Proof.*
For any $`H, A \in \mathrm{Herm}(\mathcal{H}_L)`$ and any Hermitian operator $`P`$, cyclicity of the trace yields

$$
\langle H,\, i[A, P] \rangle_{\mathrm{HS}} = i\,\mathrm{Tr}\bigl(H(AP - PA)\bigr) = i\,\mathrm{Tr}\bigl(A(PH - HP)\bigr) = \langle A,\, i[P, H] \rangle_{\mathrm{HS}}.
$$

Since $`i[P, H] \in \mathrm{Herm}(\mathcal{H}_L)`$, this vanishes for all $`A \in \mathrm{Herm}(\mathcal{H}_L)`$ iff $`[H, P] = 0`$. Applying this to $`P = |\psi_m\rangle\langle\psi_m|`$ ($`m \in I_L`$) shows that $`\mathcal{G}_r = \mathcal{V}_r \cap \mathcal{M}(\mathcal{T}_L)^\perp`$. Applying the same identity to $`P = Q`$ shows that $`W = \mathrm{im}(Q)`$ is $`\mathcal{A}_r`$-invariant iff $`[H, Q] = 0`$ for all $`H \in \mathcal{G}_r`$, i.e., iff $`\mathcal{G}_r \subseteq \mathcal{M}(Q)^\perp`$. Now, inside the finite-dimensional real inner product space $`\mathcal{V}_r`$, for any subspace $`U \subseteq \mathrm{Herm}(\mathcal{H}_L)`$ we have $`\mathcal{V}_r \cap U^\perp = (\Pi_{\mathcal{V}_r}(U))^{\perp_{\mathcal{V}_r}}`$, because $`\langle H, u \rangle_{\mathrm{HS}} = \langle H, \Pi_{\mathcal{V}_r}(u) \rangle_{\mathrm{HS}}`$ for all $`H \in \mathcal{V}_r`$. Therefore

$$
\mathcal{G}_r \subseteq \mathcal{M}(Q)^\perp \iff \bigl(\Pi_{\mathcal{V}_r}(\mathcal{M}(\mathcal{T}_L))\bigr)^{\perp_{\mathcal{V}_r}} \subseteq \bigl(\Pi_{\mathcal{V}_r}(\mathcal{M}(Q))\bigr)^{\perp_{\mathcal{V}_r}} \iff \Pi_{\mathcal{V}_r}(\mathcal{M}(Q)) \subseteq \Pi_{\mathcal{V}_r}(\mathcal{M}(\mathcal{T}_L)),
$$

proving Part 1.

For Part 2, $`(a) \Leftrightarrow (b)`$ follows immediately from Burnside's theorem / Double Commutant Theorem together with Lemma 1.1: $`\mathcal{A}_r|_{\mathcal{K}_{L,\alpha}^\perp} = \mathcal{B}(\mathcal{K}_{L,\alpha}^\perp)`$ iff $`(\mathcal{A}_r|_{\mathcal{K}_{L,\alpha}^\perp})' = P_\alpha^\perp \mathcal{C}_r P_\alpha^\perp = \mathbb{C} P_\alpha^\perp`$. For $`(b) \Leftrightarrow (c)`$, observe that for any $`X \in \mathcal{B}(\mathcal{K}_{L,\alpha}^\perp)`$,

$$
\mathrm{Tr}\bigl(X^\dagger \mathcal{L}_{r,\alpha}(X)\bigr) = \sum_{a=1}^M \bigl\| \bigl[ H_a|_{\mathcal{K}_{L,\alpha}^\perp},\, X \bigr] \bigr\|_{\mathrm{HS}}^2 \ge 0,
$$

so $`X \in \ker \mathcal{L}_{r,\alpha}`$ iff $`X`$ commutes with every $`H \in \mathcal{G}_r`$, i.e., $`X \in (\mathcal{A}_r|_{\mathcal{K}_{L,\alpha}^\perp})' = P_\alpha^\perp \mathcal{C}_r P_\alpha^\perp`$. For $`(b) \Leftrightarrow (d)`$, since $`P_\alpha^\perp \mathcal{C}_r P_\alpha^\perp`$ is a finite-dimensional von Neumann algebra, it equals $`\mathbb{C} P_\alpha^\perp`$ iff it contains no nontrivial orthogonal projection $`0 < Q < P_\alpha^\perp`$, which by Part 1 is equivalent to $`(d)`$.

For Part 3, at $`r = \mathrm{diam}(\Lambda_L) + 1`$ every Hermitian operator on $`\mathcal{H}_L`$ lies in $`\mathcal{O}_r^{\mathrm{loc}}`$, so $`\mathcal{G}_r = \mathrm{Herm}(\mathcal{H}_L) \cap \mathcal{C}_{\mathrm{sym}}' \cap \{|\psi_m\rangle\langle\psi_m|\}'`$, whose complex linear span restricted to $`\mathcal{K}_{L,\alpha}^\perp`$ is all of $`\mathcal{B}(\mathcal{K}_{L,\alpha}^\perp)`$. Since $`\mathcal{A}_r`$ is monotone non-decreasing in $`r`$, $`\mathcal{A}_r|_{\mathcal{K}_{L,\alpha}^\perp} = \mathcal{B}(\mathcal{K}_{L,\alpha}^\perp)`$ holds iff $`r \ge r_*(\mathcal{T}_L, \alpha)`$, yielding the asymptotic dichotomy immediately. $`\square`$

**Physical interpretation of Theorem 1(1).** Because $`\mathcal{V}_r`$ consists of symmetric sums of range-$`\le r`$ operators, $`\Pi_{\mathcal{V}_r}(X)`$ is completely determined by the symmetric range-$`\le r`$ local marginals $`\{\mathrm{Tr}_{X^c}(X)\}_{\mathrm{range}(X) \le r}`$. Thus a nontrivial block $`W = \mathrm{im}(Q)`$ is forced by the tower at range $`r`$ *if and only if* every infinitesimal transition $`i[B, Q]`$ between $`W`$ and $`\mathcal{K}_{L,\alpha}^\perp \ominus W`$ casts a range-$`r`$ local-marginal "shadow" lying inside the range-$`r`$ local-marginal span of transitions out of the tower $`\mathcal{T}_L`$.

---

### Local-Support / Frustration-Free Sufficiency with On-Site Symmetries

We now connect Theorem 1 to the **local reduced density matrices** of the tower $`\mathcal{T}_L`$. For any region $`X \subseteq \Lambda_L`$, define the **local support subspace** of the tower on $`X`$ and its orthogonal **maximal local annihilator projector**:

$$
\mathcal{S}_X(\mathcal{T}_L) := \sum_{m \in I_L} \mathrm{supp}\bigl(\rho_X(|\psi_m\rangle)\bigr) \subseteq \mathcal{H}_X, \qquad \Pi_X^{(r_0)} := \mathbf{1}_X - P_{\mathcal{S}_X(\mathcal{T}_L)} \qquad (\mathrm{range}(X) \le r_0),
$$

where $`\rho_X(|\psi\rangle) = \mathrm{Tr}_{X^c}(|\psi\rangle\langle\psi|)`$. Define the **range-$`r_0`$ local-support closure** (common kernel of all range-$`\le r_0`$ local annihilators of $`\mathcal{T}_L`$):

$$
\mathcal{K}_{r_0}^{\mathrm{loc}} := \bigcap_{\mathrm{range}(X) \le r_0} \ker\bigl(\Pi_X^{(r_0)}\bigr) = \bigcap_{\mathrm{range}(X) \le r_0} \bigl(\mathcal{S}_X(\mathcal{T}_L) \otimes \mathcal{H}_{X^c}\bigr) \supseteq \mathrm{span}(\mathcal{T}_L).
$$

Note that whenever $`\mathcal{C}_{\mathrm{sym}}`$ is generated by an on-site Abelian symmetry $`Q = \sum_{x \in \Lambda_L} q_x`$ and each $`|\psi_m\rangle`$ is a $`Q`$-eigenstate, every $`\rho_X(|\psi_m\rangle)`$ commutes with $`Q_X = \sum_{x \in X} q_x`$, so $`\mathcal{S}_X(\mathcal{T}_L)`$ is $`Q_X`$-invariant and $`[\Pi_X^{(r_0)}, Q_X] = 0`$.

For systems **without** conventional symmetries ($`\mathcal{C}_{\mathrm{sym}} = \mathbb{C}\mathbf{1}`$), Moudgalya and Motrunich [arXiv:2209.03377, Lemma 1 and App. A] proved that if $`\mathcal{K}_{r_0}^{\mathrm{loc}} = \mathrm{span}(\mathcal{T}_L)`$ and the nonzero projectors $`\{\Pi_X^{(r_0)}\}`$ partition into finitely many dense non-overlapping subsets, then for an $`L`$-independent range $`r_1 = O(r_0)`$, the strictly local Shiraishi–Mori algebra $`\mathcal{A}_{r_1}^{\mathrm{loc}}`$ acts irreducibly on $`\mathcal{K}_L^\perp`$. Here we prove the corresponding **exact symmetry-sector irreducibility theorem** in the presence of an on-site $`U(1)`$ charge conservation law, with no extreme-sector exceptions.

### Lemma 2.1 (2-Block Generation of $`\mathcal{B}^{U(1)}`$ for Contiguous Charges)
Let $`\mathcal{H} = \mathcal{H}_1 \otimes \dots \otimes \mathcal{H}_M`$ ($`M \ge 2`$) where each factor carries a Hermitian charge operator $`Q_k`$ whose eigenvalue spectrum is a contiguous integer interval $`\{0, 1, \dots, Q_{\max, k}\}`$ ($`Q_{\max, k} \ge 1`$). Let $`\mathcal{B}^{U(1)}(\mathcal{H})`$ denote the commutant of $`Q = \sum_{k=1}^M Q_k`$ in $`\mathcal{B}(\mathcal{H})`$. Then the $`*`$-algebra generated by all nearest-neighbor two-block $`U(1)`$-conserving operators $`\mathcal{B}^{U(1)}(\mathcal{H}_k \otimes \mathcal{H}_{k+1})`$ ($`1 \le k \le M - 1`$) equals all of $`\mathcal{B}^{U(1)}(\mathcal{H})`$.

*Proof.* Choose an orthonormal eigenbasis $`\{|n_k, \gamma_k\rangle\}`$ of each $`\mathcal{H}_k`$ with $`Q_k |n_k, \gamma_k\rangle = n_k |n_k, \gamma_k\rangle`$ ($`0 \le n_k \le Q_{\max, k}`$). Denote the generated $`*`$-algebra by $`\mathcal{U}`$.
1. All on-site diagonal projectors $`|n_k, \gamma_k\rangle\langle n_k, \gamma_k|`$ and all on-site charge-preserving transitions $`|n_k, \gamma_k'\rangle\langle n_k, \gamma_k|`$ lie in $`\mathcal{U}`$; taking products across $`k=1,\dots,M`$ yields every diagonal rank-$`1`$ projector $`|\mathbf{n}, \boldsymbol{\gamma}\rangle\langle \mathbf{n}, \boldsymbol{\gamma}| \in \mathcal{U}`$ and connects all multiplicity labels $`\boldsymbol{\gamma}`$ at fixed charge tuple $`\mathbf{n} = (n_1,\dots,n_M)`$.
2. For any fixed total charge $`Q_{\mathrm{tot}} = \sum_{k=1}^M n_k`$, any charge tuple $`\mathbf{n}`$ can be transformed into the unique left-packed canonical tuple $`\mathbf{n}^* = (Q_{\max,1}, \dots, Q_{\max,s-1}, r_s, 0, \dots, 0)`$ (where $`Q_{\mathrm{tot}} = \sum_{k<s} Q_{\max,k} + r_s`$, $`0 \le r_s < Q_{\max,s}`$) by a finite sequence of adjacent elementary moves $`(n_k, n_{k+1}) \mapsto (n_k + 1, n_{k+1} - 1)`$ whenever $`n_k < Q_{\max, k}`$ and $`n_{k+1} > 0`$. Because every spectrum is contiguous, each intermediate charge lies in $`\{0,\dots,Q_{\max,k}\}`$ and each step is realized by an operator in $`\mathcal{B}^{U(1)}(\mathcal{H}_k \otimes \mathcal{H}_{k+1}) \subseteq \mathcal{U}`$.
3. Multiplying these transition operators with the diagonal rank-$`1`$ projectors from Step 1 generates every matrix unit $`|\mathbf{n}', \boldsymbol{\gamma}'\rangle\langle \mathbf{n}, \boldsymbol{\gamma}|`$ with $`\sum n_k' = \sum n_k`$, hence $`\mathcal{U} = \mathcal{B}^{U(1)}(\mathcal{H})`$. $`\square`$

### Lemma 2.2 (Exact 3-Block $`U(1)`$ Irreducibility for a Disjoint Partition)
Consider a 1D chain of length $`L \ge 3 r_0`$ with on-site $`U(1)`$ charge $`Q = \sum_{x=1}^L q_x`$ whose on-site spectrum is a contiguous integer interval $`\{0, 1, \dots, q_{\max}\}`$ ($`q_{\max} \ge 1`$). Partition the chain into $`N = \lfloor L/r_0 \rfloor \ge 3`$ disjoint contiguous blocks $`B_1, \dots, B_N`$ of exact size $`r_0`$ plus a (possibly empty) remainder block $`R_{\mathrm{rem}}`$ of size $`\delta = L - N r_0 < r_0`$. Let $`\Pi_B \neq 0`$ be a $`U(1)`$-commuting orthogonal projector on $`(\mathbb{C}^d)^{\otimes r_0}`$ with $`\mathcal{I} := \mathrm{im}(\Pi_B) \neq \{0\}`$ and $`\mathcal{K} := \ker(\Pi_B)`$, let $`\Pi_{B_k}`$ be the copy of $`\Pi_B`$ on block $`B_k`$ ($`1 \le k \le N`$), and set

$$
\mathcal{T}_\beta := \mathcal{K}^{\otimes N} \otimes \mathcal{H}_{R_{\mathrm{rem}}}, \qquad \Pi^{(2)}_{k, k+1} := \mathbf{1}_{B_k \cup B_{k+1}} - (\mathbf{1}_{B_k} - \Pi_{B_k})(\mathbf{1}_{B_{k+1}} - \Pi_{B_{k+1}}).
$$

Let $`\mathcal{A}_\beta \subseteq \mathcal{A}_{3r_0}^{\mathrm{loc}}`$ be the unital $`*`$-algebra generated by all strictly local $`U(1)`$-conserving Hermitian operators of range at most $`3 r_0`$ that annihilate $`\mathcal{T}_\beta`$. Then for **every** total charge sector $`Q \in \{0, 1, \dots, L q_{\max}\}`$, $`\mathcal{A}_\beta`$ acts **irreducibly** on $`\mathcal{T}_\beta^\perp \cap \mathcal{H}_{L, Q}`$.

*Proof.* Set $`Q_{\max} := r_0 q_{\max}`$. Since $`\Pi_B`$ commutes with $`Q_B`$, choose an orthonormal eigenbasis $`\{|u\rangle\}`$ of $`\mathcal{I}`$ with definite charges $`q_u \in \{0, \dots, Q_{\max}\}`$. Observe that $`\mathcal{A}_\beta`$ contains:
- all 2-block operators $`\Pi^{(2)}_{k,k+1} \mathcal{B}^{U(1)}(\mathcal{H}_{B_k \cup B_{k+1}}) \Pi^{(2)}_{k,k+1}`$ ($`1 \le k \le N-1`$, range $`2 r_0`$), in particular the projected swap $`U_{k,k+1} := \Pi^{(2)}_{k,k+1} S_{B_k, B_{k+1}} \Pi^{(2)}_{k,k+1}`$ where $`S_{B_k, B_{k+1}}`$ swaps $`B_k \leftrightarrow B_{k+1}`$;
- all 3-block spectator operators $`|u\rangle\langle u|_{B_{k-1}} \otimes \mathcal{B}^{U(1)}(\mathcal{H}_{B_k \cup B_{k+1}})`$ ($`2 \le k \le N-1`$, range $`3 r_0`$);
- and, when $`R_{\mathrm{rem}} \neq \emptyset`$, the boundary spectator operators $`|u\rangle\langle u|_{B_{N-1}} \otimes \mathcal{B}^{U(1)}(\mathcal{H}_{B_N \cup R_{\mathrm{rem}}})`$ (support size $`2 r_0 + \delta \le 3 r_0 - 1 < 3 r_0`$).

**Step 1 (Full $`U(1)`$ control on $`B_j^c`$ conditioned on a defect $`|u\rangle`$ at $`B_j`$).** Fix any $`|u\rangle \in \mathcal{I}`$. For each $`k \in \{2, \dots, N\}`$, define the partial isometry in $`\mathcal{A}_\beta`$:

$$
W_k := \left(\prod_{j=1}^{k-2} U_{j, j+1}\right) \bigl(|u\rangle\langle u|_{B_1} \otimes \mathbf{1}_{B_1^c}\bigr) \in \mathcal{A}_\beta,
$$

where the ordered product applies $`U_{1,2}`$ first and $`U_{k-2, k-1}`$ last (empty product for $`k=2`$). Whenever block $`B_1`$ is in state $`|u\rangle \in \mathcal{I}`$, each step acts on a state with $`|u\rangle \in \mathcal{I}`$ on the left block of the pair, which lies in $`\mathrm{im}(\Pi^{(2)}_{j,j+1})`$; hence $`U_{j,j+1}`$ performs an exact swap, and

$$
W_k \bigl(|u\rangle_{B_1} \otimes |v_2, \dots, v_N, v_{\mathrm{rem}}\rangle\bigr) = |v_2, \dots, v_{k-1}\rangle_{B_1 \dots B_{k-2}} \otimes |u\rangle_{B_{k-1}} \otimes |v_k, \dots, v_N, v_{\mathrm{rem}}\rangle_{B_k \dots R_{\mathrm{rem}}}.
$$

On any vector orthogonal to $`|u\rangle_{B_1}`$, $`W_k`$ vanishes. Therefore, for every $`h^{\mathrm{sym}} \in \mathcal{B}^{U(1)}(\mathcal{H}_{B_k \cup B_{k+1}})`$ ($`2 \le k \le N-1`$),

$$
W_k^\dagger \Bigl(|u\rangle\langle u|_{B_{k-1}} \otimes h^{\mathrm{sym}}_{B_k \cup B_{k+1}}\Bigr) W_k = |u\rangle\langle u|_{B_1} \otimes h^{\mathrm{sym}}_{B_k \cup B_{k+1}} \in \mathcal{A}_\beta,
$$

and similarly for $`k = N`$ with $`h^{\mathrm{sym}} \in \mathcal{B}^{U(1)}(\mathcal{H}_{B_N \cup R_{\mathrm{rem}}})`$. Applying Lemma 2.1 to the tensor product $`\mathcal{H}_{B_2} \otimes \dots \otimes \mathcal{H}_{B_N} \otimes \mathcal{H}_{R_{\mathrm{rem}}}`$ (every factor has contiguous integer charge spectrum $`\{0,\dots,|B| q_{\max}\}`$) yields

$$
|u\rangle\langle u|_{B_1} \otimes \mathcal{B}^{U(1)}(\mathcal{H}_{B_1^c}) \subseteq \mathcal{A}_\beta.
$$

Conjugating by the analogous swap transport $`W_{1 \to j} \in \mathcal{A}_\beta`$ from $`B_1`$ to any $`B_j`$ ($`1 \le j \le N`$) gives $`|u\rangle\langle u|_{B_j} \otimes \mathcal{B}^{U(1)}(\mathcal{H}_{B_j^c}) \subseteq \mathcal{A}_\beta`$ for every $`j \in \{1, \dots, N\}`$ and every $`|u\rangle \in \mathcal{I}`$.

**Step 2 (Irreducibility on each single-defect subspace $`V_u`$).** For each $`|u\rangle \in \mathcal{I}`$, define $`V_u := \sum_{j=1}^N \bigl(|u\rangle_{B_j} \otimes \mathcal{H}_{B_j^c}\bigr) \cap \mathcal{H}_{L, Q}`$. Let $`W \subseteq V_u`$ be any nonzero $`\mathcal{A}_\beta`$-invariant subspace, and pick a nonzero $`|\phi\rangle \in W`$. Since $`|\phi\rangle \in V_u`$, there exists $`j \in \{1, \dots, N\}`$ such that $`(|u\rangle\langle u|_{B_j} \otimes \mathbf{1})|\phi\rangle \neq 0`$; applying $`W_{1 \to j}^\dagger \in \mathcal{A}_\beta`$ produces a nonzero vector $`|u\rangle_{B_1} \otimes |\chi\rangle \in W`$ with $`|\chi\rangle \in \mathcal{H}_{B_1^c, Q - q_u}`$. By Step 1, $`\mathcal{A}_\beta`$ acts transitively on $`|u\rangle_{B_1} \otimes \mathcal{H}_{B_1^c, Q - q_u}`$, so $`|u\rangle_{B_1} \otimes \mathcal{H}_{B_1^c, Q - q_u} \subseteq W`$. Applying $`W_{1 \to j}`$ for every $`j = 1, \dots, N`$ then shows $`|u\rangle_{B_j} \otimes \mathcal{H}_{B_j^c, Q - q_u} \subseteq W`$, hence $`W = V_u`$. Thus every nonzero $`V_u`$ is an irreducible $`\mathcal{A}_\beta`$-module.

**Step 3 (Connecting distinct defect basis states $`V_u`$ and $`V_{u'}`$).** Let $`|u\rangle, |u'\rangle \in \mathcal{I}`$ be two defect states with $`V_u \neq \{0\}`$ and $`V_{u'} \neq \{0\}`$ in sector $`Q`$. We show that $`\mathcal{A}_\beta V_u \cap V_{u'} \neq \{0\}`$, which forces $`V_u`$ and $`V_{u'}`$ to lie in the same irreducible component.
- If $`q_u = q_{u'}`$, then $`|u'\rangle\langle u|_{B_1} \otimes \mathbf{1} \in \Pi_{B_1} \mathcal{B}^{U(1)}(\mathcal{H}_{B_1}) \Pi_{B_1} \subseteq \mathcal{A}_\beta`$ maps $`|u\rangle_{B_1} \otimes \mathcal{H}_{B_1^c, Q - q_u}`$ isomorphically onto $`|u'\rangle_{B_1} \otimes \mathcal{H}_{B_1^c, Q - q_{u'}}`$.
- If $`q_u \neq q_{u'}`$, assume without loss of generality $`0 \le q_u < q_{u'} \le Q_{\max}`$. Since $`V_u, V_{u'} \neq \{0\}`$, the total charge satisfies $`q_{u'} \le Q \le (L - r_0) q_{\max} + q_u`$. Set $`Q_{\mathrm{rest}} := (L - 2 r_0) q_{\max} \ge r_0 q_{\max} = Q_{\max}`$ (since $`L \ge 3 r_0`$).
  - *Subcase (i):* $`Q - q_{u'} \le Q_{\mathrm{rest}}`$. Since $`Q - q_{u'} \ge 0`$, there exists a state $`|\tilde{z}\rangle`$ on $`(B_1 \cup B_2)^c`$ of charge $`Q - q_{u'}`$. Pick charge eigenstates $`|c_{q_{u'}-q_u}\rangle, |c_0\rangle \in \mathcal{H}_{B_2}`$ of charges $`q_{u'} - q_u \in [1, Q_{\max}]`$ and $`0`$ (existent by contiguity). Then $`|u\rangle_{B_1} |c_{q_{u'}-q_u}\rangle_{B_2} |\tilde{z}\rangle \in V_u`$ and $`|u'\rangle_{B_1} |c_0\rangle_{B_2} |\tilde{z}\rangle \in V_{u'}`$ both have total charge $`Q`$, and the 2-block operator $`|u'\rangle\langle u|_{B_1} \otimes |c_0\rangle\langle c_{q_{u'}-q_u}|_{B_2} + \mathrm{h.c.} \in \Pi^{(2)}_{1,2} \mathcal{B}^{U(1)}(\mathcal{H}_{B_1 \cup B_2}) \Pi^{(2)}_{1,2} \subseteq \mathcal{A}_\beta`$ maps the first vector onto the second.
  - *Subcase (ii):* $`Q - q_{u'} > Q_{\mathrm{rest}}`$. Consider $`Q' := Q - q_u - Q_{\max}`$. Because $`Q \le (L - r_0) q_{\max} + q_u = Q_{\mathrm{rest}} + Q_{\max} + q_u`$, we have $`Q' \le Q_{\mathrm{rest}}`$; and because $`Q > Q_{\mathrm{rest}} + q_{u'} \ge Q_{\max} + q_{u'}`$, we have $`Q' > q_{u'} - q_u \ge 1 > 0`$. Thus $`0 \le Q' \le Q_{\mathrm{rest}}`$, so there exists $`|\tilde{z}\rangle`$ on $`(B_1 \cup B_2)^c`$ of charge $`Q'`$. Picking charge eigenstates $`|c_{Q_{\max}}\rangle, |c_{Q_{\max}-(q_{u'}-q_u)}\rangle \in \mathcal{H}_{B_2}`$, the 2-block operator $`|u'\rangle\langle u|_{B_1} \otimes |c_{Q_{\max}-(q_{u'}-q_u)}\rangle\langle c_{Q_{\max}}|_{B_2} + \mathrm{h.c.} \in \mathcal{A}_\beta`$ maps $`|u\rangle_{B_1}|c_{Q_{\max}}\rangle_{B_2}|\tilde{z}\rangle \in V_u`$ onto $`|u'\rangle_{B_1}|c_{Q_{\max}-(q_{u'}-q_u)}\rangle_{B_2}|\tilde{z}\rangle \in V_{u'}`$.

Since $`\mathcal{T}_\beta^\perp \cap \mathcal{H}_{L, Q} = \sum_{u} V_u`$ and each nonzero $`V_u`$ is irreducible and connected to every other nonzero $`V_{u'}`$ under $`\mathcal{A}_\beta`$, the sum $`\mathcal{T}_\beta^\perp \cap \mathcal{H}_{L, Q}`$ is irreducible under $`\mathcal{A}_\beta`$. $`\square`$

### Theorem 2 (Sufficient Local-Support Criterion for Fixed-Range Irreducibility)
Let $`\mathcal{T}_L`$ be a tower of eigenstates on a 1D chain of length $`L`$ (OBC or PBC), and let $`\Pi_X^{(r_0)} = \mathbf{1}_X - P_{\mathcal{S}_X(\mathcal{T}_L)}`$ be its maximal range-$`r_0`$ local annihilators.
- **(a) Trivial symmetry ($`\mathcal{C}_{\mathrm{sym}} = \mathbb{C}\mathbf{1}`$):** Suppose at some $`L`$-independent range $`r_0`$, $`\mathcal{K}_{r_0}^{\mathrm{loc}} = \mathrm{span}(\mathcal{T}_L)`$, and the nonzero projectors $`\{\Pi_X^{(r_0)}\}`$ partition into finitely many dense disjoint subsets $`\mathcal{P}_\beta`$ with bounded spacing $`\ell_{\max}`$. Then for $`r_1 = 2 r_0 + \ell_{\max}`$ and all sufficiently large $`L`$, $`\mathcal{A}_{r_1}^{\mathrm{loc}} \subseteq \mathcal{A}_{r_1}`$ acts irreducibly on $`\mathcal{K}_L^\perp`$ [arXiv:2209.03377, Lemma 1].
- **(b) On-site $`U(1)`$ symmetry ($`\mathcal{C}_{\mathrm{sym}} = \langle Q \rangle`$, contiguous integer on-site charge spectrum):** Suppose at some $`L`$-independent range $`r_0`$, there exists a nonzero $`U(1)`$-commuting projector $`\Pi_B`$ on $`r_0`$ contiguous sites whose translates $`\Pi_{[j, j+r_0-1]} \le \Pi_{[j, j+r_0-1]}^{(r_0)}`$ annihilate $`\mathcal{T}_L`$ for every contiguous $`r_0`$-site block, such that in an occupied sector $`\mathcal{H}_{L, Q}`$:
  1. **(Exact local-kernel closure)** $`\mathcal{K}_{r_0}^{\mathrm{loc}} \cap \mathcal{H}_{L, Q} = \mathcal{K}_{L, Q}`$; and
  2. **(Partition-complement overlap)** For the finitely many shifted disjoint partitions $`\mathcal{P}_\beta`$ covering all $`r_0`$-site blocks (with kernels $`\mathcal{T}_\beta`$), the graph with edges $`\{\beta, \beta'\}`$ whenever $`\mathcal{T}_\beta^\perp \cap \mathcal{T}_{\beta'}^\perp \cap \mathcal{H}_{L, Q} \neq \{0\}`$ is connected (this holds automatically for all bulk sectors at large $`L`$, since $`\dim(\mathcal{T}_\beta \cap \mathcal{H}_{L, Q}) / \dim \mathcal{H}_{L, Q}`$ decays exponentially in $`L`$).
  Then for all $`L \ge 3 r_0`$ on PBC (and all $`L \ge 4 r_0 - 1`$ on OBC), even the strictly local algebra $`\mathcal{A}_{3 r_0}^{\mathrm{loc}} \subseteq \mathcal{A}_{3 r_0}`$ acts **irreducibly** on $`\mathcal{K}_{L, Q}^\perp`$.

*Proof of (b).* Cover all contiguous $`r_0`$-site blocks by finitely many disjoint partitions $`\mathcal{P}_\beta`$: on PBC ($`L = N r_0 + \delta \ge 3 r_0`$, $`0 \le \delta < r_0`$), take the $`r_0 + \delta < 2 r_0`$ cyclic partitions starting at sites $`s \in \{1, \dots, r_0\} \cup \{N r_0 + 1, \dots, L\}`$, each having $`N \ge 3`$ contiguous blocks of size $`r_0`$ and a single contiguous remainder of size $`\delta < r_0`$; on OBC ($`L \ge 4 r_0 - 1`$), take the $`r_0`$ shifted partitions starting at sites $`s \in \{1, \dots, r_0\}`$, each having $`N_s = \lfloor (L - s + 1)/r_0 \rfloor \ge 3`$ contiguous blocks plus a left remainder $`R_L`$ of size $`s - 1 < r_0`$ and a right remainder $`R_R`$ of size $`< r_0`$ (with $`R_L`$ handled verbatim in Lemma 2.2 by the left boundary spectator $`|u\rangle\langle u|_{B_2} \otimes \mathcal{B}^{U(1)}(\mathcal{H}_{R_L \cup B_1})`$ of support size $`2 r_0 + s - 1 < 3 r_0`$). For each $`\beta`$, Lemma 2.2 gives that $`\mathcal{A}_\beta \subseteq \mathcal{A}_{3 r_0}^{\mathrm{loc}}`$ acts irreducibly on $`\mathcal{T}_\beta^\perp \cap \mathcal{H}_{L, Q}`$. Because two irreducible invariant subspaces of a $`*`$-algebra whose intersection is nonzero lie inside a single irreducible invariant subspace, condition (2) implies that $`\mathcal{A}_{3 r_0}^{\mathrm{loc}}`$ acts irreducibly on

$$
\sum_{\beta} \bigl(\mathcal{T}_\beta^\perp \cap \mathcal{H}_{L, Q}\bigr) = \Bigl(\bigcap_\beta \mathcal{T}_\beta\Bigr)^\perp \cap \mathcal{H}_{L, Q} = \bigl(\mathcal{K}_{r_0}^{\mathrm{loc}}\bigr)^\perp \cap \mathcal{H}_{L, Q} = \mathcal{K}_{L, Q}^\perp. \qquad \square
$$

**Remark (Role of Type II/III operators and unoccupied sectors).**
1. Theorem 2 gives a clean *sufficient* local-support condition for fixed-range irreducibility, illustrated by the spin-$`1`$ $`XY`$ $`\pi`$-bimagnon tower (verified irreducible at $`r = 2`$ in all occupied $`S^z`$ sectors in Section 5) and the PBC AKLT tower in occupied even-$`S^z`$ sectors at $`r = 3`$ [arXiv:2209.03377, Sec. V.C & App. D].
2. Exactness of $`\mathcal{K}_r^{\mathrm{loc}} \cap \mathcal{H}_{L,\alpha} = \mathcal{K}_{L,\alpha}`$ is **not** strictly necessary at the *same* range $`r`$: extensive sum-of-range-$`r`$ operators (Type II / Type III) can break spurious states in $`\mathcal{K}_r^{\mathrm{loc}}`$. For example, for the PBC AKLT tower at $`r = 2`$, $`\dim \mathcal{K}_2^{\mathrm{loc}} = 2^L + 2`$, whereas the range-$`2`$ Type II AKLT Hamiltonian $`H_{\mathrm{AKLT}}`$ itself does not preserve those exponentially many spurious states [arXiv:2209.03377, Sec. V.C].
3. Likewise, additional forced states that lie in **unoccupied** symmetry sectors do not obstruct irreducibility within occupied sectors — e.g., $`|1_{\pm\pi/2}\rangle`$ ($`S^z = L-1`$) and $`|F\rangle`$ ($`S^z = L`$, $`L = 4k+2`$) for PBC AKLT with $`U(1)`$ symmetry, or $`|\bar{0}\rangle`$ ($`N_{\mathrm{tot}} = 0`$) forced by $`|W\rangle`$ ($`N_{\mathrm{tot}} = 1`$) under $`U(1)`$ conservation [arXiv:2510.24713].

---

## 3. Conditions Forcing Additional Invariant Blocks for Every Fixed $`r`$ (Question 2)

By Theorem 1(3), additional invariant blocks are forced for every fixed $`r`$ (at sufficiently large $`L`$) iff the stabilizing range diverges: $`r_*(\mathcal{T}_L, \alpha_L) \to \infty`$. Because $`\mathcal{G}_r`$ includes **arbitrary sums** of range-$`\le r`$ Hermitian terms (allowing nontrivial Type II and Type III cancellations across overlapping local terms), proving that a block is forced for every fixed $`r`$ requires obstructions that cannot be broken by any sum-of-range-$`r`$ rewriting. We establish four sharp, general mechanisms.

### Theorem 3 (2-Patch Local Indistinguishability / Knill–Laflamme Forcing)
Let $`|\psi_m\rangle \in \mathcal{T}_{L,\alpha}`$ and $`|\phi\rangle \in \mathcal{H}_{L,\alpha}`$ be normalized states. Suppose that for a fixed range $`r`$, every pair of regions $`X, Y \subseteq \Lambda_L`$ with $`\mathrm{range}(X) \le r`$ and $`\mathrm{range}(Y) \le r`$ satisfies

$$
\rho_{X \cup Y}(|\phi\rangle) = \rho_{X \cup Y}(|\psi_m\rangle).
$$

Then for **every** $`H \in \mathcal{G}_r`$ (with $`H |\psi_m\rangle = E_m |\psi_m\rangle`$), one has $`H |\phi\rangle = E_m |\phi\rangle`$.

Consequently, if there exists a subspace $`\mathcal{Q}_L \subseteq \mathcal{H}_{L,\alpha}`$ containing some $`|\psi_m\rangle \in \mathcal{T}_{L,\alpha}`$ whose 2-patch indistinguishability distance $`d(L)`$ satisfies $`d(L) \to \infty`$ as $`L \to \infty`$ (i.e., $`\rho_S(|\phi\rangle) = \rho_S(|\psi_m\rangle)`$ for every $`|\phi\rangle \in \mathcal{Q}_L`$ and every subset $`S \subseteq \Lambda_L`$ of size $`|S| < d(L)`$, as holds for any quantum error-correcting code of distance $`d(L)`$ by the Knill–Laflamme conditions), then for **every** fixed range $`r`$ and all $`L`$ with $`d(L) > 2r`$ (more precisely, whenever $`|X \cup Y| < d(L)`$ for all range-$`\le r`$ regions $`X, Y`$), every $`|\phi\rangle \in \mathcal{Q}_L`$ satisfies $`H |\phi\rangle = E_m(H) |\phi\rangle`$ for all $`H \in \mathcal{G}_r`$. Thus $`\mathcal{C}_r \supseteq \mathcal{B}(\mathcal{Q}_L)`$, forcing $`\dim(\mathcal{Q}_L \cap \mathcal{K}_{L,\alpha}^\perp)`$ additional degenerate 1D invariant blocks.

*Proof.* Write $`H = \sum_{\mathrm{range}(X) \le r} h_X`$ with $`h_X = h_X^\dagger`$. Because $`\rho_X(|\phi\rangle) = \rho_X(|\psi_m\rangle)`$ for every range-$`\le r`$ region $`X`$ and $`\rho_{X \cup Y}(|\phi\rangle) = \rho_{X \cup Y}(|\psi_m\rangle)`$ for every pair of range-$`\le r`$ regions $`X, Y`$:

$$
\langle \phi | H | \phi \rangle = \sum_X \mathrm{Tr}\bigl(h_X \rho_X(|\phi\rangle)\bigr) = \sum_X \mathrm{Tr}\bigl(h_X \rho_X(|\psi_m\rangle)\bigr) = \langle \psi_m | H | \psi_m \rangle = E_m,
$$

$$
\langle \phi | H^2 | \phi \rangle = \sum_{X, Y} \mathrm{Tr}\bigl(h_X h_Y \rho_{X \cup Y}(|\phi\rangle)\bigr) = \sum_{X, Y} \mathrm{Tr}\bigl(h_X h_Y \rho_{X \cup Y}(|\psi_m\rangle)\bigr) = \langle \psi_m | H^2 | \psi_m \rangle = E_m^2.
$$

Therefore $`\|(H - E_m)|\phi\rangle\|^2 = \langle \phi | H^2 | \phi \rangle - 2 E_m \langle \phi | H | \phi \rangle + E_m^2 = 0`$, so $`H|\phi\rangle = E_m |\phi\rangle`$. For any $`|\phi\rangle, |\phi'\rangle \in \mathcal{Q}_L`$, both lie in the $`E_m(H)`$-eigenspace of every $`H \in \mathcal{G}_r`$, hence $`|\phi\rangle\langle\phi'| \in \mathcal{C}_r`$ and $`\mathcal{B}(\mathcal{Q}_L) \subseteq \mathcal{C}_r`$. $`\square`$

*Physical scope:* Theorem 3 immediately applies to topologically ordered scar manifolds (e.g., a 2D toric code ground-state scar on a genus-$`g`$ surface has code distance $`d(L) = \Theta(\sqrt{L}) \to \infty`$ and forces all $`4^g - 1`$ other topological sectors in the same symmetry sector for every fixed $`r`$) and to high-rate quantum error-correcting codes (Theorem 8 below).

### Theorem 4 (Zero-Creation / Local-Factorization Subspace Decoupling)
Let $`\Lambda_L`$ be any sequence of lattices, and suppose the on-site Hilbert space decomposes orthogonally as $`\mathbb{C}^d = \mathcal{H}_{\mathrm{in}} \oplus \mathcal{H}_{\mathrm{out}}`$ ($`\dim \mathcal{H}_{\mathrm{in}} = d_{\mathrm{in}} \ge 1`$, $`\dim \mathcal{H}_{\mathrm{out}} = d - d_{\mathrm{in}} \ge 1`$) with on-site projectors $`P_{\mathrm{in}, x}, P_{\mathrm{out}, x} = \mathbf{1}_x - P_{\mathrm{in}, x}`$. Set $`\mathcal{H}_{\mathrm{in}}^{\otimes L} := \bigotimes_{x \in \Lambda_L} \mathcal{H}_{\mathrm{in}}`$ with projector $`P_{\mathrm{in}} := \bigotimes_{x \in \Lambda_L} P_{\mathrm{in}, x}`$. Suppose the tower satisfies $`\mathcal{T}_L \subseteq \mathcal{H}_{\mathrm{in}}^{\otimes L}`$ together with the **growing-window full-support condition**: there exists $`w(L) \to \infty`$ such that for every region $`B \subseteq \Lambda_L`$ of diameter $`\mathrm{diam}(B) \le w(L)`$,

$$
\mathcal{S}_B(\mathcal{T}_L) := \sum_{m \in I_L} \mathrm{supp}\bigl(\rho_B(|\psi_m\rangle)\bigr) = \mathcal{H}_{\mathrm{in}}^{\otimes |B|}.
$$

Then for **every** fixed range $`r \ge 1`$ and all $`L`$ such that $`w(L) \ge 2(r - 1)`$ (on a 1D chain: every contiguous window of length $`\le 2r - 1`$), every sum-of-range-$`r`$ Hermitian operator $`H \in \mathcal{G}_r`$ satisfies

$$
[H, P_{\mathrm{in}}] = 0.
$$

Consequently, in every occupied sector $`\alpha`$ where both $`\mathcal{H}_{\mathrm{in}}^{\otimes L} \cap \mathcal{K}_{L,\alpha}^\perp \neq \{0\}`$ and $`(\mathcal{H}_{\mathrm{in}}^{\otimes L})^\perp \cap \mathcal{H}_{L,\alpha} \neq \{0\}`$, $`\mathcal{A}_r`$ is forced to decompose into at least two nontrivial invariant subspaces inside $`\mathcal{K}_{L,\alpha}^\perp`$ for every fixed $`r`$.

*Proof.* Write $`H = \sum_{\mathrm{range}(X) \le r} h_X`$ with $`h_X = h_X^\dagger`$. Decompose $`\mathbf{1} - P_{\mathrm{in}}`$ into mutually orthogonal projectors indexed by the nonempty subset $`A \subseteq \Lambda_L`$ of sites occupied by $`\mathcal{H}_{\mathrm{out}}`$:

$$
\mathbf{1} - P_{\mathrm{in}} = \sum_{\emptyset \neq A \subseteq \Lambda_L} P_A^{(\mathrm{out})}, \qquad P_A^{(\mathrm{out})} := \Bigl(\bigotimes_{x \in A} P_{\mathrm{out}, x}\Bigr) \otimes \Bigl(\bigotimes_{y \notin A} P_{\mathrm{in}, y}\Bigr).
$$

Fix any nonempty subset $`A \subseteq \Lambda_L`$. Because $`h_X`$ acts as the identity outside $`X`$, if $`A \not\subseteq X`$ then there is a site $`x \in A \setminus X`$ where $`P_{\mathrm{out}, x} \mathbf{1}_x P_{\mathrm{in}, x} = 0`$, whence $`P_A^{(\mathrm{out})} h_X P_{\mathrm{in}} = 0`$. Therefore

$$
K_A := P_A^{(\mathrm{out})} H P_{\mathrm{in}} = \sum_{\substack{X \supseteq A \\ \mathrm{range}(X) \le r}} P_A^{(\mathrm{out})} h_X P_{\mathrm{in}}.
$$

If $`\mathrm{diam}(A) > r - 1`$, the sum is empty and $`K_A = 0`$. If $`\mathrm{diam}(A) \le r - 1`$, pick any reference site $`a_0 \in A`$. Every $`X \supseteq A`$ with $`\mathrm{diam}(X) \le r - 1`$ satisfies $`\mathrm{dist}(y, a_0) \le r - 1`$ for all $`y \in X`$, so $`X`$ is contained in the ball $`B := \{y \in \Lambda_L : \mathrm{dist}(y, a_0) \le r - 1\}`$, which has $`\mathrm{diam}(B) \le 2(r - 1) \le w(L)`$ (on a 1D chain, $`|B| \le 2r - 1`$). Thus every term in $`K_A`$ acts as the identity on $`\mathcal{H}_{\mathrm{in}}^{\otimes B^c}`$, meaning

$$
K_A = \widetilde{K}_B \otimes P_{\mathrm{in}, B^c}
$$

for a strictly local operator $`\widetilde{K}_B : \mathcal{H}_{\mathrm{in}}^{\otimes |B|} \to \mathcal{H}_B`$ supported on $`B`$. Now, for every $`|\psi_m\rangle \in \mathcal{T}_L \subseteq \mathcal{H}_{\mathrm{in}}^{\otimes L}`$, since $`H |\psi_m\rangle = E_m |\psi_m\rangle \in \mathcal{H}_{\mathrm{in}}^{\otimes L}`$ and $`P_A^{(\mathrm{out})} P_{\mathrm{in}} = 0`$,

$$
K_A |\psi_m\rangle = P_A^{(\mathrm{out})} H |\psi_m\rangle = E_m P_A^{(\mathrm{out})} |\psi_m\rangle = 0.
$$

Tracing over $`B^c`$ gives $`\widetilde{K}_B \rho_B(|\psi_m\rangle) \widetilde{K}_B^\dagger = \mathrm{Tr}_{B^c}(K_A |\psi_m\rangle\langle\psi_m| K_A^\dagger) = 0`$, hence $`\widetilde{K}_B \rho_B(|\psi_m\rangle) = 0`$ for every $`m \in I_L`$. Therefore $`\widetilde{K}_B`$ annihilates $`\sum_{m \in I_L} \mathrm{supp}(\rho_B(|\psi_m\rangle)) = \mathcal{S}_B(\mathcal{T}_L) = \mathcal{H}_{\mathrm{in}}^{\otimes |B|}`$, forcing $`\widetilde{K}_B = 0`$ and $`K_A = 0`$. Summing over all nonempty $`A \subseteq \Lambda_L`$ gives $`(\mathbf{1} - P_{\mathrm{in}}) H P_{\mathrm{in}} = 0`$. Since $`H = H^\dagger`$, taking adjoints gives $`P_{\mathrm{in}} H (\mathbf{1} - P_{\mathrm{in}}) = 0`$, so $`[H, P_{\mathrm{in}}] = 0`$. $`\square`$

**Corollary 4.1 (Short-Range Entangled / QCA Subspaces).** If $`U_{\mathrm{QCA}}`$ is any strict quantum cellular automaton (or finite-depth quantum circuit) of size-independent spread $`s`$, and $`\mathcal{T}_L \subseteq U_{\mathrm{QCA}}(\mathcal{H}_{\mathrm{in}}^{\otimes L})`$ is such that $`U_{\mathrm{QCA}}^\dagger \mathcal{T}_L`$ satisfies the hypothesis of Theorem 4, then every $`H \in \mathcal{G}_r`$ satisfies $`[H, U_{\mathrm{QCA}} P_{\mathrm{in}} U_{\mathrm{QCA}}^\dagger] = 0`$ once $`w(L) \ge 2(r + 2s - 1)`$, because $`U_{\mathrm{QCA}}^\dagger H U_{\mathrm{QCA}}`$ is a sum of Hermitian terms of range at most $`r + 2s`$.

### Theorem 5 (Growing-Window Classical-Covering + Isolated-Support Diagonal Freezing)
In the setting of Theorem 4, fix an orthonormal product basis $`\{|\sigma\rangle : \sigma \in \Sigma^L\}`$ of $`\mathcal{H}_{\mathrm{in}}^{\otimes L}`$ ($`|\Sigma| = d_{\mathrm{in}} \ge 2`$). For any $`\sigma, \sigma' \in \Sigma^L`$, write $`\Delta(\sigma, \sigma') := \{x \in \Lambda_L : \sigma_x \neq \sigma'_x\}`$ for their difference set. Suppose there exist a growing scale $`w(L) \to \infty`$ and subsets $`S_{L, m} \subseteq \mathrm{supp}_\Sigma(|\psi_m\rangle) := \{\sigma \in \Sigma^L : \langle \sigma | \psi_m \rangle \neq 0\}`$ such that:
1. **(Classical local covering)** For every region $`B \subseteq \Lambda_L`$ of diameter $`\mathrm{diam}(B) \le w(L)`$ and every local pattern $`s \in \Sigma^{|B|}`$, there exist $`m \in I_L`$ and $`\sigma \in S_{L, m}`$ with $`\sigma|_B = s`$.
2. **(Growing pairwise separation within each tower state)** For every fixed range $`r \ge 1`$ and all sufficiently large $`L`$, whenever $`m \in I_L`$ and $`\sigma, \sigma' \in \mathrm{supp}_\Sigma(|\psi_m\rangle)`$ are distinct ($`\sigma \neq \sigma'`$), the difference set $`\Delta(\sigma, \sigma')`$ is neither contained in any ball $`B_{r-1}(a_0) = \{y : \mathrm{dist}(y, a_0) \le r - 1\}`$ nor contained in any union $`A \cup A'`$ of two regions satisfying $`\mathrm{range}(A) \le r`$ and $`\mathrm{range}(A') \le r`$. *(On any bounded-degree lattice, this holds automatically whenever $`\min_m \min_{\sigma \neq \sigma' \in \mathrm{supp}_\Sigma(|\psi_m\rangle)} d_H(\sigma, \sigma') \to \infty`$, and vacuously for product-state towers where $`|\mathrm{supp}_\Sigma(|\psi_m\rangle)| = 1`$.)*

Then for **every** fixed range $`r \ge 1`$ and all sufficiently large $`L`$ (with $`w(L) \ge 2(r - 1)`$ and Condition 2 holding at range $`r`$), every $`H \in \mathcal{G}_r`$ satisfies:
1. $`[H, P_{\mathrm{in}}] = 0`$, and
2. $`H_{\mathrm{in}} := P_{\mathrm{in}} H P_{\mathrm{in}}`$ is **purely diagonal** in the product basis $`\{|\sigma\rangle : \sigma \in \Sigma^L\}`$.

Consequently, every product state $`|\sigma\rangle \in \Sigma^L`$ is a simultaneous eigenstate of all of $`\mathcal{A}_r`$, forcing at least $`|\Sigma^L \cap \mathcal{H}_{L,\alpha}| - \dim \mathcal{K}_{L,\alpha}`$ additional 1D invariant blocks in every occupied sector $`\alpha`$.

*Proof.*
**Step 1 (Decoupling $`[H, P_{\mathrm{in}}] = 0`$).** Fix any ball $`B = B_{r-1}(a_0)`$ ($`\mathrm{diam}(B) \le 2(r - 1) \le w(L)`$) and any $`s \in \Sigma^{|B|}`$. By Condition 1, pick $`m \in I_L`$ and $`\sigma \in S_{L, m}`$ with $`\sigma|_B = s`$. By Condition 2, no $`\sigma' \in \mathrm{supp}_\Sigma(|\psi_m\rangle) \setminus \{\sigma\}`$ can agree with $`\sigma`$ on $`B^c`$, because otherwise $`\Delta(\sigma, \sigma') \subseteq B = B_{r-1}(a_0)`$. Hence the partial contraction $`\langle \sigma|_{B^c} | \psi_m \rangle = \langle \sigma | \psi_m \rangle \, |s\rangle_B`$ is a nonzero multiple of $`|s\rangle_B`$, showing $`|s\rangle_B \in \mathrm{supp}(\rho_B(|\psi_m\rangle))`$. Since $`s \in \Sigma^{|B|}`$ is arbitrary, $`\mathcal{S}_B(\mathcal{T}_L) = \mathcal{H}_{\mathrm{in}}^{\otimes |B|}`$ for every ball $`B = B_{r-1}(a_0)`$, and the proof of Theorem 4 immediately yields $`[H, P_{\mathrm{in}}] = 0`$.

**Step 2 (Diagonal freezing inside $`\mathcal{H}_{\mathrm{in}}^{\otimes L}`$).** Since $`H_{\mathrm{in}} = P_{\mathrm{in}} H P_{\mathrm{in}} = \sum_{\mathrm{range}(X) \le r} P_{\mathrm{in}} h_X P_{\mathrm{in}}`$, consider any nonempty subset $`A \subseteq \Lambda_L`$ and any pair of local configurations $`u, v \in \Sigma^{|A|}`$ differing at **every** site of $`A`$ ($`u_x \neq v_x`$ for all $`x \in A`$), and define the transition amplitude function $`F_{A; u \leftarrow v} : \Sigma^{|A^c|} \to \mathbb{C}`$ by

$$
F_{A; u \leftarrow v}(z) := \langle u_A, z_{A^c} | H_{\mathrm{in}} | v_A, z_{A^c} \rangle.
$$

A local term $`P_{\mathrm{in}} h_X P_{\mathrm{in}}`$ contributes to $`F_{A; u \leftarrow v}(z)`$ only if $`A \subseteq X`$. Hence:
- If $`\mathrm{diam}(A) > r - 1`$, then $`F_{A; u \leftarrow v} \equiv 0`$.
- If $`\mathrm{diam}(A) \le r - 1`$, pick $`a_0 \in A`$; every $`X \supseteq A`$ with $`\mathrm{range}(X) \le r`$ lies inside $`B := B_{r-1}(a_0)`$ ($`\mathrm{diam}(B) \le 2(r - 1) \le w(L)`$), so $`F_{A; u \leftarrow v}(z)`$ depends **only** on $`z|_{B \setminus A}`$.

Now fix any $`s \in \Sigma^{|B|}`$ satisfying $`s|_A = v`$. By Condition 1, choose $`m \in I_L`$ and $`\sigma \in S_{L, m}`$ with $`\sigma|_B = s`$. Let $`\tau \in \Sigma^L`$ be obtained from $`\sigma`$ by replacing $`\sigma|_A = v`$ with $`u`$ while keeping $`\tau|_{A^c} = \sigma|_{A^c}`$, so $`\Delta(\sigma, \tau) = A`$ has $`\mathrm{range}(A) \le r`$. By Condition 2:
- $`\tau \notin \mathrm{supp}_\Sigma(|\psi_m\rangle)`$ (otherwise $`\Delta(\sigma, \tau) = A \subseteq A \cup A`$); and
- no $`\sigma' \in \mathrm{supp}_\Sigma(|\psi_m\rangle) \setminus \{\sigma\}`$ satisfies $`\mathrm{range}(\Delta(\tau, \sigma')) \le r`$ (otherwise $`\Delta(\sigma, \sigma') \subseteq A \cup \Delta(\tau, \sigma')`$, a union of two sets of range $`\le r`$).

Because $`H_{\mathrm{in}}`$ only connects configurations whose difference set has range $`\le r`$, we have $`\langle \tau | H_{\mathrm{in}} | \sigma' \rangle = 0`$ for all $`\sigma' \in \mathrm{supp}_\Sigma(|\psi_m\rangle) \setminus \{\sigma\}`$, and hence

$$
0 = E_m \langle \tau | \psi_m \rangle = \langle \tau | H_{\mathrm{in}} | \psi_m \rangle = \langle \sigma | \psi_m \rangle \, F_{A; u \leftarrow v}(\sigma|_{B \setminus A}).
$$

Since $`\langle \sigma | \psi_m \rangle \neq 0`$, it follows that $`F_{A; u \leftarrow v}(s|_{B \setminus A}) = 0`$. As $`s|_{B \setminus A} \in \Sigma^{|B \setminus A|}`$ was arbitrary, $`F_{A; u \leftarrow v} \equiv 0`$ identically for every nonempty $`A`$ and every $`u \neq v`$. Thus $`H_{\mathrm{in}}`$ is purely diagonal in $`\{|\sigma\rangle : \sigma \in \Sigma^L\}`$. $`\square`$

### Theorem 6 (Same-Sector Dilute-Defect Vacuum Forcing — $`O(1)`$ Forced Blocks)
Consider a 1D periodic spin-$`1`$ chain $`\mathcal{H}_L = (\mathbb{C}^3)^{\otimes L}`$ (local basis $`\{|+\rangle, |0\rangle, |-\rangle\}`$) with conventional $`U(1)`$ symmetry $`S^z_{\mathrm{tot}} = \sum_{j=1}^L S^z_j`$. Suppose $`\mathcal{T}_L`$ contains the delocalized neutral two-defect state in the $`S^z = 0`$ sector:

$$
|\psi_{\mathrm{dilute}}\rangle := \frac{1}{\sqrt{L(L - 1)}} \sum_{1 \le x \neq y \le L} |+_x, -_y\rangle \in \mathcal{H}_{L, S^z = 0},
$$

where $`|+_x, -_y\rangle`$ has $`|+\rangle`$ at site $`x`$, $`|-\rangle`$ at site $`y`$, and $`|0\rangle`$ on all other sites. Then for **every** fixed range $`r \ge 1`$ and all $`L \ge 4r`$, every $`H \in \mathcal{G}_r`$ (sum of range-$`\le r`$ $`U(1)`$-conserving Hermitian terms having $`|\psi_{\mathrm{dilute}}\rangle`$ as an eigenstate) MUST also have the vacuum state $`|00\cdots 0\rangle \in \mathcal{H}_{L, S^z = 0}`$ as an exact eigenstate.

*Proof.* Expand any $`H \in \mathcal{G}_r`$ uniquely in the normal-ordered creation/annihilation operator-string basis relative to $`|0\rangle`$, using the on-site basis $`\{\mathbf{1}_j,\; |\sigma\rangle\langle 0|_j,\; |0\rangle\langle \sigma|_j,\; |\sigma\rangle\langle \tau|_j : \sigma, \tau \in \{+,-\}\}`$ (generalizing the hard-core boson basis of [arXiv:2510.24713, Def. 1]). Because $`H`$ is a sum of range-$`\le r`$ $`U(1)`$-conserving terms, every basis string $`S`$ with nonzero coefficient $`c_S`$ has support inside a contiguous region of length $`\le r`$ and conserves $`S^z`$. Partition the strings by their number $`m`$ of operators annihilating a nonzero spin ($`|0\rangle\langle\sigma|`$ or $`|\sigma\rangle\langle\tau|`$) and $`n`$ of operators creating a nonzero spin ($`|\sigma\rangle\langle 0|`$ or $`|\sigma\rangle\langle\tau|`$). Acting on $`|0\cdots 0\rangle`$, every term with $`m \ge 1`$ vanishes, while the $`n = m = 0`$ term is proportional to $`\mathbf{1}`$; hence $`|0\cdots 0\rangle`$ is an eigenstate of $`H`$ iff every purely creation ($`m = 0, n \ge 1`$) string vanishes.

Take any purely creation string $`S_A = \prod_{j \in A} |\sigma_j\rangle\langle 0|_j`$ with nonempty support $`A`$ of range $`\le r`$ ($`\mathrm{diam}(A) \le r - 1`$) and $`U(1)`$-neutral labels $`\sigma_j \in \{+,-\}`$, $`\sum_{j \in A} \sigma_j = 0`$ (which forces $`|A| \ge 2`$ even). Since $`L \ge 4r`$ and $`A`$ lies in a contiguous segment of length at most $`r`$ (say $`A \subseteq \{0, \dots, r-1\}`$ in $`\mathbb{Z}_L`$), choosing $`x := 2r - 1`$ and $`y := 3r - 1`$ guarantees $`\mathrm{dist}(x, A) \ge r`$, $`\mathrm{dist}(y, A) \ge r`$, and $`\mathrm{dist}(x, y) \ge r`$ (since $`L - (3r - 1) \ge r + 1 > r`$). Let $`|\Phi_{A; x, y}\rangle`$ be the basis product state with $`\sigma_j`$ on $`A`$, $`|+\rangle`$ at $`x`$, $`|-\rangle`$ at $`y`$, and $`|0\rangle`$ elsewhere. Note that $`|\Phi_{A; x, y}\rangle`$ has $`|A| + 2 \ge 4`$ nonzero spins, so $`\langle \Phi_{A; x, y} | \psi_{\mathrm{dilute}} \rangle = 0`$. Now evaluate $`\langle \Phi_{A; x, y} | H | \psi_{\mathrm{dilute}} \rangle = 0`$ term by term:
- Strings with $`m \ge 3`$ annihilate every two-defect configuration $`|+_u, -_v\rangle`$.
- A string with $`m = 2`$ must annihilate both $`u, v`$ and create all $`|A| + 2`$ sites of $`A \cup \{x, y\}`$, impossible because $`\mathrm{diam}(A \cup \{x, y\}) \ge r > r - 1`$.
- A string with $`m = 1`$ annihilates one of $`\{u, v\}`$ and leaves at most one site $`w \in A \cup \{x, y\}`$ untouched; since $`|A| \ge 2`$ and $`|\{x, y\}| = 2`$, the remaining set $`(A \cup \{x, y\}) \setminus \{w\}`$ still contains at least one site of $`A`$ and at least one of $`\{x, y\}`$, whose distance is $`\ge r > r - 1`$, impossible.
- A purely creation string ($`m = 0`$) with support $`A'`$ ($`\mathrm{diam}(A') \le r - 1`$, $`|A'| \ge 2`$) acting on $`|+_u, -_v\rangle`$ produces $`A' \cup \{u, v\} = A \cup \{x, y\}`$. Because $`x`$ and $`y`$ are each at distance $`\ge r > r - 1`$ from every other site in $`A \cup \{x, y\}`$ and $`|A'| \ge 2`$, neither $`x`$ nor $`y`$ can belong to $`A'`$. Thus $`A' = A`$, $`\{u, v\} = \{x, y\}`$, and the local labels on $`A'`$ must match $`\sigma_j`$.

Hence $`S_A`$ is the **unique** string contributing to $`\langle \Phi_{A; x, y} | H | \psi_{\mathrm{dilute}} \rangle`$, giving $`c_{S_A} / \sqrt{L(L-1)} = 0 \implies c_{S_A} = 0`$. Therefore every purely creation term vanishes identically, and $`H |0\cdots 0\rangle = \Omega |0\cdots 0\rangle`$. $`\square`$

---

## 4. Exponentially Many Forced Blocks with an Asymptotically Unit-Fraction Giant Block (Question 3)

We now prove that the answer to Question 3 is **emphatically YES**: retaining an exact scar tower in a finite-range, nonintegrable lattice Hamiltonian can force **exponentially many** additional invariant blocks for **every** fixed range $`r`$, while the largest invariant block remains a **single irreducible thermal block** occupying an **asymptotically unit fraction** $`1 - O(e^{-\kappa L}) \to 1`$ of every occupied bulk symmetry sector. We give two complementary constructions realizing both **classical weak fragmentation** (exponential center $`\dim \mathcal{Z}_r`$, pairwise inequivalent blocks) and **quantum degenerate weak fragmentation** (exponential non-Abelian commutant).

### Lemma 4.1 (Exact Exponential Bound on the Fraction of $`\mathcal{H}_\pm`$ Inside $`\mathcal{H}_{L, S^z}`$)
For a spin-$`1`$ chain of length $`L`$, let $`\mathcal{H}_\pm := \mathrm{span}(\{+,-\}^L) \subset (\mathbb{C}^3)^{\otimes L}`$ and let $`T_{L, S^z} := \dim(\mathcal{H}_{L, S^z})`$. For any magnetization $`S^z`$ with $`L + S^z`$ even and $`|S^z| = |\mu| L < L`$, set $`m_\pm := (L \pm S^z)/2`$ and $`m_{\min} := \min(m_+, m_-) = \frac{1 - |\mu|}{2} L`$. Then:
1. *(Exact combinatorial identity)*

   ```math
   \dim(\mathcal{H}_\pm \cap \mathcal{H}_{L, S^z}) = \binom{L}{m_+}, \qquad \frac{T_{L, S^z}}{\binom{L}{m_+}} = \sum_{k=0}^{m_{\min}} a_k, \qquad a_k := \frac{m_+! \, m_-!}{(2k)!\, (m_+ - k)!\, (m_- - k)!}.
   ```

2. *(Non-asymptotic exponential decay for every $`|\mu| < 1`$)* Setting $`k_* := \lfloor m_{\min} / 4 \rfloor - 1`$, whenever $`k_* \ge 0`$,

   ```math
   \frac{\dim(\mathcal{H}_\pm \cap \mathcal{H}_{L, S^z})}{\dim \mathcal{H}_{L, S^z}} \le \left(\frac{4}{9}\right)^{k_*} = \left(\frac{4}{9}\right)^{\lfloor \frac{1 - |\mu|}{8} L \rfloor - 1}, \qquad \frac{\dim(\mathcal{H}_\pm^\perp \cap \mathcal{H}_{L, S^z})}{\dim \mathcal{H}_{L, S^z}} \ge 1 - \left(\frac{4}{9}\right)^{\lfloor \frac{1 - |\mu|}{8} L \rfloor - 1}.
   ```

3. *(Sharp asymptotics at $`S^z = 0`$)* As $`L \to \infty`$ through even integers,

   ```math
   \frac{\dim(\mathcal{H}_\pm \cap \mathcal{H}_{L, 0})}{\dim \mathcal{H}_{L, 0}} = \frac{\binom{L}{L/2}}{T_{L, 0}} = \sqrt{\frac{8}{3}} \left(\frac{2}{3}\right)^L \bigl(1 + O(L^{-1})\bigr).
   ```

*Proof.* Every spin-$`1`$ configuration of magnetization $`S^z = m_+ - m_-`$ has $`2k`$ sites in $`|0\rangle`$, $`m_+ - k`$ in $`|+\rangle`$, and $`m_- - k`$ in $`|-\rangle`$ for a unique $`0 \le k \le m_{\min}`$, giving $`T_{L, S^z} = \sum_{k=0}^{m_{\min}} \frac{L!}{(2k)!(m_+ - k)!(m_- - k)!}`$ and Part 1 immediately. For Part 2, for every $`0 \le k \le k_*`$, we have $`2k + 2 \le m_{\min} / 2`$ and $`m_\pm - k \ge \frac{3}{4} m_{\min}`$, so

$$
\frac{a_{k+1}}{a_k} = \frac{(m_+ - k)(m_- - k)}{(2k + 1)(2k + 2)} \ge \frac{(3 m_{\min} / 4)^2}{(m_{\min} / 2)^2} = \frac{9}{4}.
$$

Since $`a_0 = 1`$, induction gives $`a_{k_*} \ge (9/4)^{k_*}`$, whence $`T_{L, S^z} / \binom{L}{m_+} \ge a_{k_*} \ge (9/4)^{k_*}`$. For Part 3, standard local CLT / Stirling asymptotics give $`T_{L, 0} = [x^0](x + 1 + x^{-1})^L = \frac{3^L}{\sqrt{4\pi L/3}}(1 + O(L^{-1}))`$ and $`\binom{L}{L/2} = \frac{2^L}{\sqrt{\pi L/2}}(1 + O(L^{-1}))`$, whose ratio is $`\sqrt{8/3}\,(2/3)^L(1 + O(L^{-1}))`$. $`\square`$

### Theorem 7 (Explicit Weakly-Fragmented Spin-$`1`$ Scar Tower — Exponential Center & Unit-Fraction Giant Block)
Consider a 1D periodic spin-$`1`$ chain $`\mathcal{H}_L = (\mathbb{C}^3)^{\otimes L}`$ with conventional on-site $`U(1)`$ symmetry $`\mathcal{C}_{\mathrm{sym}} = \langle S^z_{\mathrm{tot}} \rangle`$ and the range-$`3`$ nonintegrable Shiraishi–Mori parent Hamiltonian

$$
H_L := \sum_{j=1}^L \Pi_{[j, j+2]}^{(0)} \, h_{[j, j+2]}^{\mathrm{sym}} \, \Pi_{[j, j+2]}^{(0)} + h S^z_{\mathrm{tot}} \qquad (h \neq 0),
$$

where $`\Pi_{[j, j+2]}^{(0)} := \mathbf{1}_{[j, j+2]} - P_{\{+,-\}^3}`$ is the three-site projector annihilating $`\mathcal{H}_\pm := \mathrm{span}(\{+,-\}^L)`$, and $`h_{[j, j+2]}^{\mathrm{sym}}`$ is a generic $`U(1)`$-conserving three-site Hermitian operator. By Lemma 2.2 (with $`r_0 = 1`$, $`\Pi_B = |0\rangle\langle 0|`$), the range-$`3`$ Shiraishi–Mori algebra acts **irreducibly** on $`\mathcal{H}_\pm^\perp \cap \mathcal{H}_{L, S^z}`$ in every sector $`|S^z| \le L - 1`$, so generic $`H_L`$ is thermal and nonintegrable on $`\mathcal{H}_\pm^\perp`$, while every state in $`\mathcal{H}_\pm \cap \mathcal{H}_{L, S^z}`$ is an exact eigenstate of $`H_L`$ with energy $`h S^z`$.

We specify two explicit exact scar towers $`\mathcal{T}_L \subset \mathcal{H}_\pm`$ of $`H_L`$:

#### Variant 7A (All even $`L \ge 8`$, De Bruijn covering product-state tower)
For any even $`L \ge 8`$, set $`w(L) := \lfloor \log_2(L/2) \rfloor`$ (so $`p := 2^{w(L)} \le L/2`$ and $`w(L) \to \infty`$), let $`B_w \in \{+,-\}^p`$ be a binary De Bruijn sequence of order $`w`$ (balanced: $`S^z(B_w) = 0`$), write $`L = q p + \delta`$ with $`q = \lfloor L/p \rfloor \ge 2`$ and even $`0 \le \delta < p`$, and set $`u_0 := B_w^{\otimes q} (+-)^{\delta/2} \in \{+,-\}^L`$ (satisfying $`S^z(u_0) = 0`$). Let $`\mathcal{T}_{L, 0} := \{ T^t |u_0\rangle : 0 \le t < L \}`$ (at most $`L`$ product states in $`S^z = 0`$), and for any chosen family of additional even sectors $`S^z = 2m`$ ($`|2m| \le c L`$ with fixed $`c \in (0, 1)`$), include one product state $`|\tau^{(m)}\rangle \in \mathcal{H}_\pm \cap \mathcal{H}_{L, 2m}`$. Let $`\mathcal{T}_L := \mathcal{T}_{L, 0} \cup \{|\tau^{(m)}\rangle\}`$.

Then for **every** fixed range $`r \ge 3`$ and every even $`L \ge 2 \cdot 2^{2r - 1}`$ (so $`w(L) \ge 2r - 1`$):
1. **(Exact commutant)** In every occupied sector $`S^z = 2m`$,

   ```math
   P_{2m} \mathcal{C}_r P_{2m} = \mathrm{span}\Bigl(\bigl\{ |\sigma\rangle\langle\sigma| : \sigma \in \{+,-\}^L,\ S^z(\sigma) = 2m \bigr\} \cup \bigl\{ P_{\mathcal{H}_\pm^\perp \cap \mathcal{H}_{L, 2m}} \bigr\}\Bigr).
   ```

2. **(Exponentially many pairwise inequivalent forced blocks)** Inside $`\mathcal{K}_{L, 2m}^\perp`$, $`\mathcal{A}_r`$ decomposes into a single irreducible giant block $`\mathcal{H}_\pm^\perp \cap \mathcal{H}_{L, 2m}`$ plus

   ```math
   N_{\mathrm{extra}}^{\mathrm{ineq}}(L, 2m) = \binom{L}{L/2 + m} - |\mathcal{T}_{L, 2m}| = \Theta\!\left(\frac{2^{L H_2(\frac{1 + \mu}{2})}}{\sqrt{L}}\right) \qquad (\mu = 2m / L)
   ```

   **pairwise inequivalent** 1D irreducible blocks (so $`\dim \mathcal{Z}(\mathcal{A}_r|_{\mathcal{H}_{L, 2m}}) = \binom{L}{L/2 + m} + 1`$ grows exponentially in $`L`$).
3. **(Asymptotically unit-fraction giant block)** By Lemma 4.1,

   ```math
   \frac{D_{\max}(L, 2m)}{\dim \mathcal{H}_{L, 2m}} = \frac{\dim(\mathcal{H}_\pm^\perp \cap \mathcal{H}_{L, 2m})}{\dim \mathcal{H}_{L, 2m}} = 1 - \frac{\binom{L}{L/2 + m}}{T_{L, 2m}} \ge 1 - \left(\frac{4}{9}\right)^{\lfloor \frac{1 - |\mu|}{8} L \rfloor - 1} \longrightarrow 1.
   ```

#### Variant 7B (Single rung per occupied sector, translation-invariant, equally spaced, logarithmic entanglement)
Consider the sequence $`L_n = q_n p_n`$ with $`p_n = 2^{w_n}`$ and both $`w_n \to \infty`$, $`q_n \to \infty`$ (concretely $`w_n = n`$, $`q_n = 2^n`$, $`L_n = 4^n`$). Define **one** translation-invariant ($`k = 0`$) scar state $`|\Psi_m\rangle \in \mathcal{H}_\pm \cap \mathcal{H}_{L_n, 2 q_n m}`$ in each occupied sector $`S^z = 2 q_n m`$ ($`m \in \{-p_n/2, \dots, p_n/2\}`$):
- At $`m = 0`$ ($`S^z = 0`$): $`|\Psi_0\rangle := \frac{1}{\sqrt{p_n}} \sum_{t=0}^{p_n - 1} T^t |B_{w_n}^{\otimes q_n}\rangle`$;
- At $`m \neq 0`$: $`|\Psi_m\rangle := \frac{1}{\sqrt{|\mathcal{O}(u_m)|}} \sum_{t=0}^{|\mathcal{O}(u_m)| - 1} T^t |u_m^{\otimes q_n}\rangle`$, where $`u_m \in \{+,-\}^{p_n}`$ has $`S^z(u_m) = 2m`$.

Every rung $`|\Psi_m\rangle`$ is an exact eigenstate of translation-invariant $`H_{L_n}`$ with equally spaced energy $`E_m = 2 q_n h m`$ and bipartite entanglement entropy at most $`w_n \ln 2 \le \frac{1}{2} \ln L_n`$. Then for **every** fixed range $`r \ge 3`$ and all $`n`$ such that $`w_n \ge 2r - 1`$ and $`q_n \ge r + 1`$:
1. Every $`H \in \mathcal{G}_r`$ (under $`\mathcal{C}_{\mathrm{sym}} = \langle S^z_{\mathrm{tot}} \rangle`$) satisfies $`[H, P_{\mathcal{H}_\pm}] = 0`$ and $`P_{\mathcal{H}_\pm} H P_{\mathcal{H}_\pm}`$ is purely diagonal in $`\{+,-\}^{L_n}`$.
2. The range-$`1`$ $`U(1)`$-conserving operators $`O_{j, k} := S^z_j - S^z_{j + (k-1)p_n}`$ ($`1 \le j \le p_n`$, $`2 \le k \le q_n`$) annihilate every $`|\Psi_m\rangle`$ (hence lie in $`\mathcal{G}_1 \subseteq \mathcal{G}_r`$) and separate at least

   ```math
   N_{\mathrm{extra}}^{\mathrm{ineq}}(L_n, 2 q_n m) \ge \binom{(q_n - 1) p_n}{(q_n - 1)(p_n/2 + m)} - 1 = \Theta\!\left(\frac{2^{(1 - 1/q_n) H_2(\frac{1+\mu}{2}) L_n}}{\sqrt{L_n}}\right)
   ```

   **pairwise inequivalent** invariant blocks inside $`\mathcal{H}_\pm \cap \mathcal{K}_{L_n, 2 q_n m}^\perp`$ (exponential in $`L_n`$ for every fixed $`|\mu| = |2m/p_n| < 1`$).
3. $`\mathcal{H}_\pm^\perp \cap \mathcal{H}_{L_n, 2 q_n m}`$ is a **single irreducible block** of $`\mathcal{A}_r`$ occupying an asymptotically unit fraction $`1 - \Theta(e^{-\kappa(\mu) L_n}) \to 1`$ of $`\mathcal{H}_{L_n, 2 q_n m}`$.
4. *(Bonus with translation symmetry $`\mathcal{C}_{\mathrm{sym}} = \langle S^z_{\mathrm{tot}}, T \rangle`$)* If translation invariance is also imposed on $`\mathcal{G}_r`$, every $`H \in \mathcal{G}_r`$ still decouples and diagonalizes $`\mathcal{H}_\pm`$, forcing all $`\ge \frac{1}{L_n}\binom{L_n}{(L_n + S^z)/2} - 1`$ translation-orbit states $`|\mathcal{O}(\sigma), k=0\rangle \in \mathcal{H}_\pm \cap \mathcal{K}_{L_n, S^z, k=0}^\perp`$ to be 1D invariant blocks (exponential in $`L_n`$), while numerical checks at $`L = 4, 5, 6, 7`$ confirm irreducibility of $`\mathcal{H}_\pm^\perp \cap \mathcal{H}_{L, 0, k=0}`$ at $`r = 3`$.

*Proof of Theorem 7.*
**Variant 7A:** Because $`q \ge 2`$, $`u_0`$ contains $`B_w^{\otimes 2}`$ as a contiguous substring of length $`2p`$, which in turn contains every binary word $`s \in \{+,-\}^w`$ as a contiguous substring starting at some index $`i \in \{0, \dots, p-1\}`$. Given any contiguous window $`[j, j+w-1]`$ on the periodic ring $`\mathbb{Z}_L`$ and any $`s \in \{+,-\}^w`$, the cyclic shift $`t := (j - i) \bmod L`$ yields $`(T^t u_0)|_{[j, j+w-1]} = s`$. Since every state in $`\mathcal{T}_L`$ is a product state, Condition 2 of Theorem 5 holds vacuously. Whenever $`w(L) \ge 2r - 1`$, Theorem 5 yields $`[H, P_{\mathcal{H}_\pm}] = 0`$ and $`P_{\mathcal{H}_\pm} H P_{\mathcal{H}_\pm}`$ diagonal in $`\{+,-\}^L`$ for every $`H \in \mathcal{G}_r`$. Conversely, all on-site operators $`S^z_j \in \mathcal{G}_1 \subseteq \mathcal{G}_r`$ preserve every product state in $`\mathcal{T}_L`$ and separate all $`\binom{L}{L/2 + m}`$ basis states of $`\mathcal{H}_\pm \cap \mathcal{H}_{L, 2m}`$ by their distinct eigenvalue tuples $`(\sigma_1, \dots, \sigma_L)`$. Meanwhile, all range-$`3`$ $`U(1)`$-conserving operators annihilating $`\mathcal{H}_\pm`$ belong to $`\mathcal{G}_3 \subseteq \mathcal{G}_r`$, so Lemma 2.2 (with $`r_0 = 1`$, $`\Pi_B = |0\rangle\langle 0|`$) proves that $`\mathcal{A}_r`$ acts irreducibly on $`\mathcal{H}_\pm^\perp \cap \mathcal{H}_{L, 2m}`$. Combining these two facts establishes the exact commutant in (1), the exact block count in (2), and (via Lemma 4.1) the unit-fraction limit in (3).

**Variant 7B:** Because $`B_{w_n}`$ is a binary De Bruijn sequence of order $`w_n`$, its $`p_n = 2^{w_n}`$ cyclic shifts cover every $`w_n`$-bit word on every contiguous $`w_n`$-site window of the periodic ring of length $`L_n = q_n p_n`$. Moreover, $`B_{w_n}`$ is aperiodic (its unique run of $`w_n`$ consecutive $`+`$'s starts at a single position) and balanced ($`S^z(B_{w_n}) = 0`$), so for every $`0 < |t - t'| < p_n`$, $`T^t B_{w_n}`$ and $`T^{t'} B_{w_n}`$ differ in at least $`2`$ positions. Repeating $`q_n`$ times gives pairwise Hamming distance

$$
d_H\bigl(T^t(B_{w_n}^{\otimes q_n}),\, T^{t'}(B_{w_n}^{\otimes q_n})\bigr) \ge 2 q_n > 2r
$$

whenever $`q_n \ge r + 1`$. Since any union $`A \cup A'`$ of two sets of range $`\le r`$ (or any ball $`B_{r-1}(a_0)`$ of size $`\le 2r - 1`$) contains at most $`2r`$ sites, Condition 2 of Theorem 5 holds for $`|\Psi_0\rangle`$ (and identically for every $`|\Psi_m\rangle`$ with $`m \neq 0`$, since distinct cyclic shifts of $`u_m`$ have equal magnetization and therefore differ in at least $`2`$ positions per $`p_n`$-block, giving $`d_H \ge 2 q_n > 2r`$). Because $`w_n \ge 2r - 1`$, Theorem 5 yields $`[H, P_{\mathcal{H}_\pm}] = 0`$ and $`P_{\mathcal{H}_\pm} H P_{\mathcal{H}_\pm}`$ purely diagonal in $`\{+,-\}^{L_n}`$ for every $`H \in \mathcal{G}_r`$.

For (2), every basis state occurring in any rung $`|\Psi_m\rangle`$ is $`p_n`$-periodic, so $`O_{j, k} |\Psi_m\rangle = (S^z_j - S^z_{j + (k-1)p_n}) |\Psi_m\rangle = 0`$ for all $`m`$; since $`O_{j, k}`$ is a sum of two range-$`1`$ $`U(1)`$-conserving Hermitian operators, $`O_{j, k} \in \mathcal{G}_1 \subseteq \mathcal{G}_r`$. Fix one period block $`\sigma^{(1)} \in \{+,-\}^{p_n}`$ of magnetization $`2m`$ and let $`(\sigma^{(2)}, \dots, \sigma^{(q_n)}) \in \{+,-\}^{L_n - p_n}`$ range over all configurations of total magnetization $`2(q_n - 1)m`$ (there are exactly $`\binom{(q_n-1)p_n}{(q_n-1)(p_n/2 + m)}`$ such tuples). The map $`(\sigma^{(2)}, \dots, \sigma^{(q_n)}) \mapsto \bigl(O_{j, k}(\sigma^{(1)}, \sigma^{(2)}, \dots, \sigma^{(q_n)})\bigr)_{j, k} = (\sigma^{(1)}_j - \sigma^{(k)}_j)_{j, k}`$ is strictly injective because $`\sigma^{(k)}_j = \sigma^{(1)}_j - O_{j, k}`$. Thus these configurations have pairwise distinct eigenvalue tuples under $`\mathcal{A}_r`$ and hence define pairwise inequivalent invariant blocks inside $`\mathcal{H}_\pm \cap \mathcal{H}_{L_n, 2q_n m}`$. Subtracting at most $`1`$ for the tower state $`|\Psi_m\rangle`$ yields (2). Part (3) follows identically from Lemma 2.2 and Lemma 4.1, and Part (4) follows because $`T`$-invariance restricts $`\mathcal{G}_r`$ to a subspace of the non-TI $`\mathcal{G}_r`$, preserving decoupling and diagonalization on $`\mathcal{H}_\pm`$ while commuting with $`T`$. $`\square`$

---

### Theorem 8 (Purely Quantum / Non-Abelian Commutant Realization via Embedded Pure CSS Codes)
Consider a 1D spin-$`1`$ chain $`\mathcal{H}_L = (\mathbb{C}^3)^{\otimes L}`$ with trivial conventional symmetry ($`\mathcal{C}_{\mathrm{sym}} = \mathbb{C}\mathbf{1}`$) and range-$`2`$ nonintegrable Shiraishi–Mori parent Hamiltonian $`H_L = \sum_{j=1}^{L-1} \bigl(|0\rangle\langle 0|_j \otimes h_{j+1} + h_j' \otimes |0\rangle\langle 0|_{j+1}\bigr)`$ (which annihilates $`\mathcal{H}_\pm = \mathrm{span}(\{+,-\}^L)`$ and acts thermally and irreducibly on $`\mathcal{H}_\pm^\perp`$).

For every even $`L \ge 32`$, there exists a pure self-dual-containing quantum CSS code $`\mathcal{Q}_L \subset \mathcal{H}_\pm \cong (\mathbb{C}^2)^{\otimes L}`$ of parameters `[[L, k(L), d(L)]]` with

$$
k(L) \ge 0.2 L - 2, \qquad d(L) \ge \lfloor 0.07 L \rfloor.
$$

For any choice of a tower $`\mathcal{T}_L \subset \mathcal{Q}_L`$ (even a single state $`|\psi\rangle \in \mathcal{Q}_L`$), for **every** fixed range $`r \ge 2`$ and every even $`L > \max(32,\, (2r + 1)/0.07)`$:
1. Every $`H \in \mathcal{G}_r`$ satisfies $`[H, P_{\mathcal{H}_\pm}] = 0`$ and acts as a scalar $`E(H) \mathbf{1}_{\mathcal{Q}_L}`$ on the entire $`2^{k(L)}`$-dimensional code space $`\mathcal{Q}_L`$, so $`\mathcal{C}_r \supseteq \mathcal{B}(\mathcal{Q}_L) \cong M_{2^{k(L)}}(\mathbb{C})`$ (forcing $`2^{k(L)} - |\mathcal{T}_L| \ge 2^{0.2 L - 2} - |\mathcal{T}_L|`$ additional degenerate 1D invariant blocks and commutant dimension $`\dim \mathcal{C}_r \ge 4^{0.2 L - 2}`$).
2. $`\mathcal{H}_\pm^\perp`$ is a **single irreducible giant block** of $`\mathcal{A}_r`$ occupying an asymptotically unit fraction

   ```math
   \frac{\dim(\mathcal{H}_\pm^\perp)}{\dim \mathcal{H}_L} = \frac{3^L - 2^L}{3^L} = 1 - \left(\frac{2}{3}\right)^L \longrightarrow 1.
   ```

*Proof.*
**Step 1 (Self-contained symplectic existence of pure linear-rate, linear-distance CSS codes).** Let $`L = 2n + 2 \ge 32`$ be even, let $`\mathbf{1} = (1, \dots, 1) \in \mathbb{F}_2^L`$, and consider the even-weight subspace $`\mathbf{1}^\perp \subset \mathbb{F}_2^L`$ ($`\dim = L - 1`$). Because $`\mathbf{1} \in \mathbf{1}^\perp`$ is the radical of the standard dot product restricted to $`\mathbf{1}^\perp`$, the quotient $`V := \mathbf{1}^\perp / \langle \mathbf{1} \rangle \cong \mathbb{F}_2^{2n}`$ carries a non-degenerate alternating bilinear (symplectic) form $`\omega(\bar{x}, \bar{y}) := x \cdot y \pmod 2`$. Fix $`m := \lfloor 0.4 L \rfloor \le n - 1`$, and pick an $`m`$-dimensional isotropic subspace $`\overline{W} \subset V`$ ($`\overline{W} \subseteq \overline{W}^\perp`$) uniformly at random. Its preimage $`W := \pi^{-1}(\overline{W}) \subset \mathbf{1}^\perp`$ is a self-orthogonal subspace ($`W \subseteq W^\perp`$) of dimension $`m + 1`$ containing $`\mathbf{1}`$, so $`W^\perp \subseteq \mathbf{1}^\perp`$ has dimension $`L - m - 1`$ and defines a CSS code $`\mathcal{Q}_L`$ (with $`X`$-stabilizers $`X(W)`$ and $`Z`$-stabilizers $`Z(W)`$) encoding

$$
k(L) = \dim(W^\perp / W) = L - 2(m + 1) \ge 0.2 L - 2
$$

logical qubits. Any nonzero Pauli operator $`P = X(a) Z(b)`$ commuting with all stabilizers has $`a, b \in W^\perp \subseteq \mathbf{1}^\perp`$ (not both zero). Thus $`\mathcal{Q}_L`$ is **pure of distance at least $`d`$** whenever $`W^\perp`$ contains no nonzero vector $`v`$ of weight $`1 \le \mathrm{wt}(v) < d`$.

Because $`W^\perp \subseteq \mathbf{1}^\perp`$, no odd-weight vector lies in $`W^\perp`$. Every even-weight vector $`v \in \mathbb{F}_2^L`$ with $`2 \le \mathrm{wt}(v) < d < L`$ projects to a nonzero element $`\bar{v} \in V \setminus \{0\}`$, with $`v \in W^\perp \iff \bar{v} \in \overline{W}^\perp`$. Because the symplectic group $`\mathrm{Sp}(2n, \mathbb{F}_2)`$ acts transitively on $`V \setminus \{0\}`$ and preserves the uniform distribution on $`m`$-dimensional isotropic subspaces, double counting yields for every $`\bar{v} \in V \setminus \{0\}`$:

$$
\Pr\bigl[\bar{v} \in \overline{W}^\perp\bigr] = \frac{|\overline{W}^\perp \setminus \{0\}|}{|V \setminus \{0\}|} = \frac{2^{2n - m} - 1}{2^{2n} - 1} < 2^{-m}.
$$

Set $`d := \lfloor 0.07 L \rfloor < L/2`$. By a union bound and the elementary binomial entropy inequality $`\sum_{j=0}^{d-1} \binom{L}{j} \le 2^{L H_2(d/L)}`$,

$$
\Pr\bigl[\exists v \in W^\perp,\ 1 \le \mathrm{wt}(v) < d\bigr] \le \sum_{j=1}^{d-1} \binom{L}{j} 2^{-m} < 2^{L H_2(0.07) - m}.
$$

Since $`H_2(0.07) = -0.07\log_2(0.07) - 0.93\log_2(0.93) < 0.366`$ and $`m = \lfloor 0.4 L \rfloor > 0.4 L - 1`$, for all even $`L \ge 32`$ we have $`L H_2(0.07) - m < -0.034 L + 1 < 0`$, so the failure probability is strictly less than $`1`$. Hence a pure `[[L, k(L), d(L)]]` CSS code $`\mathcal{Q}_L \subset \mathcal{H}_\pm`$ exists.

**Step 2 (Decoupling, code-space freezing, and giant-block irreducibility).** Fix any range $`r \ge 2`$ and let $`L`$ be large enough that $`d(L) > 2r`$. Because $`\mathcal{Q}_L`$ is pure of distance $`d(L)`$, every non-identity Pauli string $`P`$ on $`\mathcal{H}_\pm`$ of weight $`< d(L)`$ anticommutes with at least one stabilizer, so $`\langle \psi | P | \psi \rangle = 0`$ for all $`|\psi\rangle \in \mathcal{Q}_L`$. Consequently:
- On every region $`B`$ of size $`|B| \le 2r - 1 < d(L)`$, $`\rho_B(|\psi\rangle) = 2^{-|B|} P_{\mathcal{H}_{\pm, B}}`$ has full support on $`\mathcal{H}_{\pm, B}`$, so Theorem 4 forces $`[H, P_{\mathcal{H}_\pm}] = 0`$ for every $`H \in \mathcal{G}_r`$.
- On every pair of range-$`\le r`$ regions $`X, Y`$, $`|X \cup Y| \le 2r < d(L)`$, so $`\rho_{X \cup Y}(|\phi\rangle) = 2^{-|X \cup Y|} P_{\mathcal{H}_{\pm, X \cup Y}} = \rho_{X \cup Y}(|\psi\rangle)`$ for every $`|\phi\rangle \in \mathcal{Q}_L`$; Theorem 3 therefore forces $`H |\phi\rangle = E(H) |\phi\rangle`$ for all $`|\phi\rangle \in \mathcal{Q}_L`$, establishing $`\mathcal{C}_r \supseteq \mathcal{B}(\mathcal{Q}_L)`$.
- Finally, all range-$`2`$ operators $`\{|0\rangle\langle 0|_j \otimes h_{j+1}, h_{j-1} \otimes |0\rangle\langle 0|_j\}`$ annihilate $`\mathcal{H}_\pm \supseteq \mathcal{T}_L`$, hence belong to $`\mathcal{G}_2 \subseteq \mathcal{G}_r`$, and by Theorem 2(a) [arXiv:2209.03377, App. A] generate $`\mathcal{B}(\mathcal{H}_\pm^\perp)`$ irreducibly. $`\square`$

---

## 5. Independent Numerical Verification

All key theorems and constructions are independently verified by the standalone script `verify_all.py` (exact output archived in `verification_output.txt`):

| Check | Model / Theorem Tested | System Size & Sector | Key Verified Quantitative Results |
| :--- | :--- | :--- | :--- |
| **1** | Spin-$`1`$ $`XY`$ $`\pi`$-bimagnon tower (Theorem 2 / Q1) | $`L=4, 6`$, $`r=2`$, all occupied $`S^z`$ | Exact irreducibility in every occupied sector: blocks `[9], [18], [9]` ($`L=4`$) and `[20], [89], [140], [89], [20]` ($`L=6`$). |
| **2** | 8-state De Bruijn covering tower + Shadow Duality (Theorems 1, 4, 5, 7A) | $`L=6`$, $`S^z=0`$ ($`D=141`$), $`r=2`$ | $`\dim \mathcal{V}_2 = 96`$, $`\dim \mathcal{G}_2 = 60`$; $`\max \vert \langle \perp \vert  H \vert  \pm \rangle\vert  = 1.025 \times 10^{-16}`$; $`\max \text{off-diag}_{\mathcal{H}_\pm} = 6.090 \times 10^{-16}`$; $`20/20`$ pairwise inequivalent 1D blocks in $`\mathcal{H}_\pm`$ ($`12`$ forced extra blocks); Shadow residual $`= 1.040 \times 10^{-15}`$ (forced block) vs $`5.000 \times 10^{-1}`$ (non-invariant state); $`\mathcal{A}_2`$ blocks on $`\mathcal{H}_\pm^\perp`$: `[60, 30, 30, 1]`. |
| **3** | Single TI De Bruijn state $`\vert \psi_{B_3}\rangle`$ (Theorem 5 & 7B) | $`L=8`$, $`S^z=0`$ ($`D=1107`$), $`r=2`$ | Raw $`\dim \mathcal{G}_2 = 97`$; $`\max \vert \langle \perp \vert  H \vert  \pm \rangle\vert  = 2.127 \times 10^{-15}`$; $`\max \text{off-diag}_{\mathcal{H}_\pm} = 0.000`$. |
| **4** | Range-$`3`$ $`U(1)`$ Shiraishi–Mori irreducibility on $`\mathcal{H}_\pm^\perp`$ (Lemma 2.2 / Theorem 2(b) & TI bonus) | $`L=4, 5, 6`$ (all $`S^z`$, non-TI); $`L=4..7`$ ($`S^z=0, k=0`$, TI) | Single irreducible giant block in **every** sector $`\vert S^z\vert  \le L-1`$ for $`L=4,5,6`$; TI $`(S^z=0, k=0)`$ single irreducible block `[4], [11], [22], [57]` for $`L=4,5,6,7`$. |
| **5** | Same-sector dilute-defect vacuum forcing (Theorem 6) | $`L=5, 6, 7`$, $`S^z=0`$, $`r=2`$ | Vacuum leakage $`\Vert (1 - \vert 0\cdots 0\rangle\langle 0\cdots 0\vert ) H \vert 0\cdots 0\rangle\Vert  \le 5.095 \times 10^{-16}`$ across all generators in $`\mathcal{G}_2`$. |
| **6** | Embedded pure `[[5,1,3]]` QEC code + asymptotics (Theorems 7 & 8) | $`L=5`$, $`(\mathbb{C}^3)^{\otimes 5}`$, $`r=1`$; $`L \le 200`$ bounds | $`\max \vert \langle \perp \vert  H \vert  \pm \rangle\vert  = 2.289 \times 10^{-16}`$; $`\max \Vert H\vert \phi_0\rangle - E\vert \phi_0\rangle\Vert  = 9.082 \times 10^{-16}`$; range-$`2`$ SM algebra on $`\mathcal{H}_\pm^\perp`$ irreducible `[211]`; $`H_2(0.07) = 0.365924 < 0.4`$ with exact CSS union bound $`< 1`$ verified for all even $`L \in [32, 200]`$; $`\binom{L}{L/2}/T_{L,0} \to \sqrt{8/3}\,(2/3)^L`$ confirmed up to $`L=40`$. |

---

## References (All Directly Opened and Verified)

1. S. Moudgalya and O. I. Motrunich, *Exhaustive Characterization of Quantum Many-Body Scars using Commutant Algebras*, Phys. Rev. X **14**, 041069 (2024), [arXiv:2209.03377](https://arxiv.org/abs/2209.03377).
2. S. Moudgalya and O. I. Motrunich, *Hilbert Space Fragmentation and Commutant Algebras*, Phys. Rev. X **12**, 011050 (2022), [arXiv:2108.10324](https://arxiv.org/abs/2108.10324).
3. S. Moudgalya, B. A. Bernevig, and N. Regnault, *Quantum Many-Body Scars and Hilbert Space Fragmentation: A Review of Exact Results*, Rep. Prog. Phys. **85**, 086501 (2022), [arXiv:2109.00548](https://arxiv.org/abs/2109.00548).
4. L. Gioia, S. Moudgalya, and O. I. Motrunich, *Distinct Types of Parent Hamiltonians for Quantum States: Insights from the $`W`$ State as a Quantum Many-Body Scar*, [arXiv:2510.24713](https://arxiv.org/abs/2510.24713).
5. S. Mohapatra, S. Moudgalya, and A. C. Balram, *Additional quantum many-body scars of the spin-$`1`$ $`XY`$ model with Fock-space cages and commutant algebras*, [arXiv:2511.14878](https://arxiv.org/abs/2511.14878) (DOI: `10.1103/4tv9-q7g7`).
