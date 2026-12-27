# Exact Finite-Depth Local Clifford Equivalence of the Odd-$n$ $\mathbb{Z}_n$ Four-Color-Cube Model to Ten 4-Planar X-Cube Models

**Problem:** Physics Commons `PC-4932` (`PC-004932`)  
**Primary Source:** E. Wickenden, M. Qi, A. Dua, and M. Hermele, *Planon-modular fracton orders*, Phys. Rev. B **112**, 115129 (2025), `arXiv:2412.14320`.  
**Answer:** **Yes.** For every odd integer $n \ge 3$ (prime or composite), after finite unit-cell coarsening to the sublattice $\mathcal{T}'' = \langle x^{4n}, y^{4n}, z^{4n}\rangle$ (index $32n^3$ in the face-centered cubic lattice $\mathcal{T} = \langle xy, yz, zx\rangle$) and stacking with finitely many product ancilla qudits in $|0\rangle$ and $|+\rangle$ states, the $\mathbb{Z}_n$ four-color-cube (FCC) fracton stabilizer Hamiltonian is unitarily equivalent via an explicit, strictly finite-depth, translation-invariant local $\mathbb{Z}_n$ CSS Clifford circuit (built purely from local two-qudit controlled-SUM gates) to a decoupled stack of **ten** $\mathbb{Z}_n$ 4-planar X-cube models and **$32n - 40$** decoupled two-dimensional $\mathbb{Z}_n$ toric code layers per $\mathcal{T}''$ unit cell.

---

## 1. Main Theorem and Explicit Target Stack

Let $n \ge 3$ be any odd integer, and let $\mathcal{T} = \langle xy, yz, zx\rangle \subset \mathbb{Z}^3$ be the face-centered cubic (fcc) translation group, with cubic sublattice $\mathcal{T}' = \langle x^2, y^2, z^2\rangle$ ($[\mathcal{T}:\mathcal{T}'] = 4$) and coarse cubic sublattice
$$\mathcal{T}'' = \langle X, Y, Z \rangle := \langle x^{4n}, y^{4n}, z^{4n}\rangle \subset \mathcal{T}' \subset \mathcal{T}, \qquad [\mathcal{T}:\mathcal{T}''] = 32n^3.$$
Write $R = \mathbb{Z}_n\mathcal{T}$, $R' = \mathbb{Z}_n\mathcal{T}'$, and $R'' = \mathbb{Z}_n\mathcal{T}'' = \mathbb{Z}_n[X^{\pm 1}, Y^{\pm 1}, Z^{\pm 1}]$. Let the seven mobility plane orientations of the FCC model be denoted
$$A = \{x, y, z, 3, x^+, y^+, z^+\},$$
where $\mu \in \{x, y, z\}$ denotes the $\{100\}$ plane normal to $\hat{\mu}$, and $\alpha \in \{3, x^+, y^+, z^+\}$ denotes the four $\{111\}$ planes with normal vectors proportional to $(1,1,1)$, $(1,-1,-1)$, $(-1,1,-1)$, and $(-1,-1,1)$, respectively.

Consider the five 4-element plane-orientation geometries in $A$ (in every one of which every triple of planes intersects at a single point):
$$G_3 = \{x,y,z,3\}, \quad G_{x^+} = \{x,y,z,x^+\}, \quad G_{y^+} = \{x,y,z,y^+\}, \quad G_{z^+} = \{x,y,z,z^+\}, \quad G_{111} = \{3,x^+,y^+,z^+\}.$$
For each geometry $G \in \{G_3, G_{x^+}, G_{y^+}, G_{z^+}, G_{111}\}$, define two exact $\mathbb{Z}_n$ 4-planar X-cube CSS stabilizer Hamiltonians $H_{\mathrm{4XC}}^{(G)}$ and its $X \leftrightarrow Z$ dual $H_{\mathrm{4XC}}^{(G)*}$:
- For $G_3$: $H_{\mathrm{4XC}}^{(G_3)}$ is the standard $\mathbb{Z}_n$ 4-planar X-cube model of Ref. [1, Sec. V.E, Eq. (1)] placed on the cubic lattice $\mathcal{T}'' = \langle X, Y, Z\rangle$.
- For $G_{\mu^+}$ ($\mu \in \{x,y,z\}$): $H_{\mathrm{4XC}}^{(G_{\mu^+})}$ is obtained from $H_{\mathrm{4XC}}^{(G_3)}$ by the $180^\circ$ lattice rotation about the $\hat{\mu}$-axis (e.g., $(X,Y,Z) \mapsto (X, Y^{-1}, Z^{-1})$ for $G_{x^+}$).
- For $G_{111}$: $H_{\mathrm{4XC}}^{(G_{111})}$ is the standard $\mathbb{Z}_n$ 4-planar X-cube model placed on the coarse fcc lattice $\mathcal{T}_{111} = \langle u_1, u_2, u_3\rangle := \langle (xy)^{2n}, (zx)^{2n}, (yz)^{2n}\rangle$ (in which $\mathcal{T}'' = \langle u_1 u_2 u_3^{-1}, u_1 u_2^{-1} u_3, u_1^{-1} u_2 u_3\rangle$ has index $4$), and coarsened to $\mathcal{T}''$.

Let $H_{\mathrm{TC}}$ denote the decoupled stack of two-dimensional $\mathbb{Z}_n$ toric code layers on $\mathcal{T}''$ consisting of:
- $8(n-1)$ layers per $\mathcal{T}''$ unit cell along each of the three $\{100\}$ orientations $\mu \in \{x, y, z\}$, and
- $2(n-2)$ layers per $\mathcal{T}''$ unit cell along each of the four $\{111\}$ orientations $\alpha \in \{3, x^+, y^+, z^+\}$,

for a total of $3 \cdot 8(n-1) + 4 \cdot 2(n-2) = 32n - 40$ layers per $\mathcal{T}''$ unit cell.

**Theorem 1 (Main Result).** *For every odd integer $n \ge 3$, let $H_{\mathrm{FCC}}''$ be the $\mathbb{Z}_n$ FCC stabilizer Hamiltonian coarsened to $\mathcal{T}'' = \langle x^{4n}, y^{4n}, z^{4n}\rangle$, and let*
$$H_{\mathrm{target}} := \bigoplus_{G \in \{G_3, G_{x^+}, G_{y^+}, G_{z^+}, G_{111}\}} \Big( H_{\mathrm{4XC}}^{(G)} \oplus H_{\mathrm{4XC}}^{(G)*} \Big) \oplus H_{\mathrm{TC}}.$$
*Then, upon adding $32n^3 + 96n + 24$ product ancilla qudits per $\mathcal{T}''$ unit cell to $H_{\mathrm{FCC}}''$ ($32n+8$ in $|+\rangle$ and $32n^3 + 64n + 16$ in $|0\rangle$) and $96n^3 + 32n + 8$ product ancilla qudits per $\mathcal{T}''$ unit cell to $H_{\mathrm{target}}$ ($32n^3$ in $|+\rangle$ and $64n^3 + 32n + 8$ in $|0\rangle$), there exists a strictly finite-depth, $\mathcal{T}''$-translation-invariant local $\mathbb{Z}_n$ CSS Clifford unitary circuit $U_C$ (a finite product of depth-1 layers of mutually disjoint two-qudit $\mathrm{CSUM}$ gates) such that $U_C$ maps the exact stabilizer group of the stabilized $H_{\mathrm{FCC}}''$ bijectively onto the exact stabilizer group of the stabilized $H_{\mathrm{target}}$ (with invertible Laurent-polynomial stabilizer basis changes $W_2 \in \mathrm{GL}(R'')$ and $(U_0^\dagger)^{-1} \in E(R'')$). Consequently, $U_C$ maps the exact ground-state subspace of $H_{\mathrm{FCC}}'' \otimes \mathrm{anc}_1$ unitarily onto that of $H_{\mathrm{target}} \otimes \mathrm{anc}_2$ both in infinite volume and on every finite periodic torus of $\mathcal{T}''$.*

**Proof Roadmap.** The proof consists of five completely self-contained algebraic lemmas:
1. **Lemma 1 (Exactness of the $\mathbb{Z}_n$ FCC $p$-modular sequence):** Self-contained proof (without external computer-algebra black boxes) that $0 \to G_{\mathrm{FCC}}^Z \xrightarrow{\sigma_{\mathrm{FCC}}^Z} P_{\mathrm{FCC}}^Z \xrightarrow{\epsilon_{\mathrm{FCC}}^X} E_{\mathrm{FCC}}^X \xrightarrow{\pi_{\mathrm{FCC}}^X} Q_{\mathrm{FCC}}^X \xrightarrow{\omega_{\mathrm{FCC}}^X} C_{\mathrm{FCC}}^X \to 0$ is exact over $R = \mathbb{Z}_n\mathcal{T}$ for every $n \ge 2$.
2. **Lemma 2 (Exactness of the target CSS free resolutions):** Self-contained proof (via the Buchsbaum–Eisenbud criterion and unimodular reduction) that every summand of $H_{\mathrm{target}}$ has an exact 3-term free resolution over $R''$ whose $H_0$ is the kernel of its constraint map $\omega_{\mathrm{target}}^X$ for every $n \ge 2$.
3. **Lemma 3 (Trivialization of $\mathcal{T}''$-action and $2n \times 2n$ channel splitting):** Explicit block-upper-triangular basis changes $M_1(T)$ ($\det = 2n-1 \equiv -1 \pmod n$) and $M_2(T)$ ($\det = (n-1)^2 \equiv +1 \pmod n$) splitting $Q_{\mathrm{FCC},a}^X = Q_{\mathrm{FCC},a,\mathrm{non\text{-}tc}}^X \oplus Q_{\mathrm{FCC},a,\mathrm{tc}}^X$ over $R''_a = \mathbb{Z}_n[T_a^{\pm 1}]$ for every $n \ge 3$.
4. **Lemma 4 (Exact $R''$-module and $p$-theory isomorphism over $\mathbb{Z}[1/2]$):** Explicit $40 \times 40$ orientation-preserving change-of-basis matrix $P_{\mathrm{mat}}$ (orientation block determinants $2^8$ on $x,y,z$ and $-2^4$ on $3,x^+,y^+,z^+$) and $20 \times 20$ constraint change-of-basis matrix $C_{\mathrm{mat}}$ ($\det = 2^{24}$), all invertible in $\mathbb{Z}[1/2]$ and hence in $\mathbb{Z}_n$ for every odd $n \ge 3$, establishing $S_{\mathrm{FCC}}^X \cong S_{\mathrm{target}}^X$ as $R''$-modules (and simultaneously block-diagonalizing the planon braiding pairing $\Phi_a$ into 10 decoupled 4-planar X-cube models plus $32n-40$ decoupled 2D toric code layers).
5. **Lemma 5 (3-Shear CSS Stabilization Theorem):** Elementary homological algebra theorem valid over any commutative ring $R''$ lifting any $R''$-module isomorphism $S_1^X \cong S_2^X$ between exact 3-term CSS free resolutions to an explicit elementary CSS symplectic matrix $\mathcal{V} = \operatorname{diag}(V_1, (V_1^\dagger)^{-1})$ with $V_1 \in E_N(R'')$ a product of three block shears, hence a strictly finite-depth local $\mathbb{Z}_n$ `CSUM` Clifford circuit.

---

## 2. Lemma 1: Exactness of the $\mathbb{Z}_n$ FCC $p$-Modular Sequence

### 2.1 Standard Symplectic Form and Regular Sequence at $G^Z, P^Z$

In Ref. [1, Sec. V.F], the $\mathbb{Z}_n$ FCC model on $\mathcal{T} = \langle xy, yz, zx\rangle$ has two qudits, one $Z$-stabilizer, and one $X$-stabilizer per fcc site. Upon the on-site Pauli relabeling $\mathcal{Z}_1 = \mathcal{Z}_x$, $\mathcal{Z}_2 = \mathcal{Z}_y$, $\mathcal{X}_1 = \mathcal{X}_y$, $\mathcal{X}_2 = \mathcal{X}_x^\dagger$, the commutation form takes the standard symplectic block form $\lambda = \begin{pmatrix} 0 & I_2 \\ -I_2 & 0 \end{pmatrix}$. Setting
$$\sigma_\mu := (1 - \mu^2)(1 + \nu\rho)(1 - \nu\bar{\rho}), \qquad f_1 := -\overline{xy}\,\sigma_x, \qquad f_2 := -\overline{yz}\,\sigma_y,$$
we have the self-antipode identities $\overline{f_1} = f_1$ and $\overline{f_2} = f_2$ (since $\overline{\sigma_\mu} = (\overline{\mu\nu})^2 \sigma_\mu$). In the standard symplectic basis, the $Z$-stabilizer and $X$-excitation maps over $R = \mathbb{Z}_n\mathcal{T}$ are
$$\sigma_{\mathrm{FCC}}^Z = \begin{pmatrix} -f_2 \\ f_1 \end{pmatrix} : R \to R^2, \qquad \epsilon_{\mathrm{FCC}}^X = \begin{pmatrix} f_1 & f_2 \end{pmatrix} : R^2 \to R,$$
with $\sigma_{\mathrm{FCC}}^X = -(\epsilon_{\mathrm{FCC}}^X)^\dagger = \binom{-f_1}{-f_2}$ and $\epsilon_{\mathrm{FCC}}^Z = (\sigma_{\mathrm{FCC}}^Z)^\dagger = (-f_2, f_1)$, satisfying $\epsilon_{\mathrm{FCC}}^X \sigma_{\mathrm{FCC}}^Z = 0$.

**Claim 1.1.** *For every integer $n \ge 2$, the Koszul complex $K_\bullet(n): 0 \to R \xrightarrow{\sigma_{\mathrm{FCC}}^Z} R^2 \xrightarrow{\epsilon_{\mathrm{FCC}}^X} R \to 0$ is exact at $G^Z = R$ and $P^Z = R^2$, and $M_{\mathbb{Z}} := R_{\mathbb{Z}} / (f_1, f_2)$ is torsion-free over $\mathbb{Z}$.*

*Proof.* Write $R_{\mathbb{Z}} = \mathbb{Z}\mathcal{T} \cong \mathbb{Z}[u^{\pm 1}, v^{\pm 1}, w^{\pm 1}]$ (where $u=xy, v=yz, w=zx$). For any field $k \in \{\mathbb{Q}\} \cup \{\mathbb{F}_p : p \text{ prime}\}$, both $k\mathcal{T}$ and the ambient ring $k[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}] = k\mathcal{T} \oplus x\,k\mathcal{T}$ are unique factorization domains. Up to monomial units in $k[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$,
$$f_1 \sim (1 - x)(1 + x)(1 + yz)(z - y), \qquad f_2 \sim (1 - y)(1 + y)(1 + zx)(x - z).$$
Each factor is linear in at least one variable with coprime coefficients and hence irreducible in $k[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$, and no factor of $f_1$ is a unit multiple of any factor of $f_2$ (even in characteristic $2$, where $1 - x = 1 + x$). Thus $\gcd(f_1, f_2) = 1$ in $k[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$, hence also in $k\mathcal{T}$. In a UFD, coprime elements form a regular sequence, so $H_2(K_\bullet \otimes_{\mathbb{Z}} k) = H_1(K_\bullet \otimes_{\mathbb{Z}} k) = 0$ for $k = \mathbb{Q}$ and every $k = \mathbb{F}_p$.

Since $R_{\mathbb{Z}}$ and $R_{\mathbb{Z}}^2$ are $\mathbb{Z}$-torsion-free, vanishing over $\mathbb{Q}$ implies $H_2(K_\bullet(\mathbb{Z})) = H_1(K_\bullet(\mathbb{Z})) = 0$, so $K_\bullet(\mathbb{Z})$ is a free $\mathbb{Z}$-resolution of $M_{\mathbb{Z}} = R_{\mathbb{Z}} / (f_1, f_2)$. Consequently, for every prime $p$,
$$\operatorname{Tor}_1^{\mathbb{Z}}(M_{\mathbb{Z}}, \mathbb{F}_p) \cong H_1(K_\bullet(\mathbb{Z}) \otimes_{\mathbb{Z}} \mathbb{F}_p) = 0.$$
Thus $M_{\mathbb{Z}}$ has no $p$-torsion for any prime $p$, so $M_{\mathbb{Z}}$ is torsion-free (hence flat) over $\mathbb{Z}$. Therefore $\operatorname{Tor}_j^{\mathbb{Z}}(M_{\mathbb{Z}}, \mathbb{Z}_n) = 0$ for all $j \ge 1$ and all $n \ge 2$, which implies $H_2(K_\bullet(n)) = H_1(K_\bullet(n)) = 0$ for every integer $n \ge 2$. $\square$

### 2.2 Exactness at $E^X$ and $Q^X$

Recall from Ref. [1, Sec. V.F] the plane-charge module $Q_{\mathrm{FCC}}^X = \bigoplus_{a \in A} R_a$ and map $\pi_{\mathrm{FCC}}^X : R \to Q_{\mathrm{FCC}}^X$ given by $(p_z, p_x, p_y, \epsilon_{z^+}p_{z^+}, \epsilon_{x^+}p_{x^+}, \epsilon_{y^+}p_{y^+}, p_3)^T$, where the seven component kernels in $R_{\mathbb{Z}} = \mathbb{Z}\mathcal{T}$ are
$$I_x = (1-y^2, 1-z^2), \quad I_y = (1-z^2, 1-x^2), \quad I_z = (1-x^2, 1-y^2), \quad I_3 = (1-x\bar{y}, 1-y\bar{z}),$$
$$I_{x^+} = (1+xy, 1+zx), \quad I_{y^+} = (1+yz, 1+xy), \quad I_{z^+} = (1+zx, 1+yz).$$

**Claim 1.2.** *Over $R_{\mathbb{Z}} = \mathbb{Z}\mathcal{T}$, $\ker(\pi_{\mathrm{FCC},\mathbb{Z}}^X) = \bigcap_{a \in A} I_a = (f_1, f_2)_{\mathbb{Z}}$.*

*Proof.* Direct substitution shows $f_1, f_2 \in I_a$ for every $a \in A$, so $(f_1, f_2)_{\mathbb{Z}} \subseteq I_{\mathbb{Z}} := \bigcap_{a \in A} I_a$. Because $R_{\mathbb{Z}} / (f_1, f_2)_{\mathbb{Z}}$ is $\mathbb{Z}$-torsion-free (Claim 1.1), it suffices to prove $I_{\mathbb{Q}} \subseteq (f_1, f_2)_{\mathbb{Q}}$ over $\mathbb{Q}$. Embed $\mathbb{Q}\mathcal{T} \hookrightarrow A_{\mathbb{Q}} := \mathbb{Q}[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$ and factor
$$\sigma_x = \prod_{i=1}^4 g_i \quad (g_1 = 1-x,\ g_2 = 1+x,\ g_3 = 1+yz,\ g_4 = 1-y\bar{z}),$$
$$\sigma_y = \prod_{j=1}^4 h_j \quad (h_1 = 1-y,\ h_2 = 1+y,\ h_3 = 1+zx,\ h_4 = 1-z\bar{x}).$$
Every one of the $16$ ideals $(g_i, h_j) \subset A_{\mathbb{Q}}$ contains one of the seven ideals $I_a$:
- $(1 \pm x, 1 \pm y) \supseteq I_z$;
- $(1 \pm x, 1+zx)$ and $(1 \pm x, 1-z\bar{x})$ contain $I_y = (1-x^2, 1-z^2)$;
- $(1+yz, 1 \pm y)$ and $(1-y\bar{z}, 1 \pm y)$ contain $I_x = (1-y^2, 1-z^2)$;
- $(1+yz, 1+zx) = I_{z^+}$, $(1+yz, 1-z\bar{x}) = I_{y^+}$, $(1-y\bar{z}, 1+zx) = I_{x^+}$, $(1-y\bar{z}, 1-z\bar{x}) = I_3$.

Now let $r \in I_{\mathbb{Q}} \subset A_{\mathbb{Q}}$. Then $r \in (g_i, h_j)$ for all $1 \le i, j \le 4$.
1. Fix $j \in \{1,2,3,4\}$. The quotient $A_{\mathbb{Q}}/(h_j)$ is a two-variable Laurent polynomial UFD over $\mathbb{Q}$, in which the images $\bar{g}_1, \bar{g}_2, \bar{g}_3, \bar{g}_4$ are pairwise coprime:
   - for $h_1 = 1-y$ ($y=1$): $1-x, 1+x, 1+z, 1-\bar{z}$;
   - for $h_2 = 1+y$ ($y=-1$): $1-x, 1+x, 1-z, 1+\bar{z}$;
   - for $h_3 = 1+zx$ ($z=-x^{-1}$): $1-x, 1+x, 1-y\bar{x}, 1+xy$;
   - for $h_4 = 1-z\bar{x}$ ($z=x$): $1-x, 1+x, 1+xy, 1-y\bar{x}$.
   Hence $\bar{r} \in \bigcap_{i=1}^4 (\bar{g}_i) = (\bar{\sigma}_x)$ in $A_{\mathbb{Q}}/(h_j)$, so $r \in (\sigma_x, h_j)$ for all $j = 1, 2, 3, 4$.
2. Since $h_1 + h_2 = 2 \in \mathbb{Q}^\times$, $(h_1)$ and $(h_2)$ are comaximal, so $r \in (\sigma_x, h_1) \cap (\sigma_x, h_2) = (\sigma_x, h_1 h_2)$.
3. Write $r = a \sigma_x + b h_1 h_2 \in (\sigma_x, h_3)$. In the UFD $A_{\mathbb{Q}}/(h_3) \cong \mathbb{Q}[x^{\pm 1}, y^{\pm 1}]$, $\overline{h_1 h_2} = 1 - y^2$ is coprime to $\bar{\sigma}_x = (1-x^2)(1-y\bar{x})(1+xy)$, forcing $b \in (\sigma_x, h_3)$ and hence $r \in (\sigma_x, h_1 h_2 h_3)$.
4. Write $r = a' \sigma_x + b' h_1 h_2 h_3 \in (\sigma_x, h_4)$. In the UFD $A_{\mathbb{Q}}/(h_4) \cong \mathbb{Q}[x^{\pm 1}, y^{\pm 1}]$, $\overline{h_1 h_2 h_3} = (1-y^2)(1+x^2)$ is coprime to $\bar{\sigma}_x = (1-x^2)(1+xy)(1-y\bar{x})$, forcing $b' \in (\sigma_x, h_4)$ and hence $r \in (\sigma_x, h_1 h_2 h_3 h_4) = (\sigma_x, \sigma_y)_{A_{\mathbb{Q}}}$.
5. Because $A_{\mathbb{Q}} = \mathbb{Q}\mathcal{T} \oplus x\,\mathbb{Q}\mathcal{T}$ is $\mathbb{Z}_2$-graded by total degree parity and $r, \sigma_x, \sigma_y \in \mathbb{Q}\mathcal{T}$ all have even parity, $r \in (\sigma_x, \sigma_y)_{\mathbb{Q}\mathcal{T}} = (f_1, f_2)_{\mathbb{Q}}$. $\square$

**Claim 1.3.** *Over $\mathbb{Z}$ and over $\mathbb{Z}_n$ for every $n \ge 2$, the explicit constraint map $\omega_{\mathrm{FCC}}^X : Q_{\mathrm{FCC}}^X \to C_{\mathrm{FCC}}^X \cong \mathbb{Z}_n^{20}$ of Ref. [1, Eqs. (31)–(38)] satisfies $\ker \omega_{\mathrm{FCC}}^X = \operatorname{im} \pi_{\mathrm{FCC}}^X$, and the full $p$-modular sequence is exact for every $n \ge 2$.*

*Proof.* Passing to the cubic sublattice $\mathcal{T}' = \langle x^2, y^2, z^2\rangle$ with basis sites $\mathbf{f}_3 = 1$, $\mathbf{f}_{x^+} = yz$, $\mathbf{f}_{y^+} = xz$, $\mathbf{f}_{z^+} = xy$, define generators $\mathbf{q}_{\mu 3} = -p_\mu(\mathbf{f}_3)$, $\mathbf{q}_{\mu' \mu^+} = p_{\mu'}(\mathbf{f}_{\mu^+})$, $t\mathbf{s}_3 = p_3(\mathbf{f}_3)$, $\mathbf{s}_{\mu^+} = -p_{\mu^+}(\mathbf{f}_3)$ of $Q_{\mathrm{FCC},\mathbb{Z}}^X$, with $\mathcal{T}'$-action $\mu^{2a}\nu^{2b}\rho^{2c} \mathbf{q}_{\mu\alpha} = t^a \mathbf{q}_{\mu\alpha}$, $\mu^{2a}\nu^{2b}\rho^{2c} \mathbf{s}_{\mu^+} = t^{b+c-a} \mathbf{s}_{\mu^+}$, and $\mu^{2a}\nu^{2b}\rho^{2c} \mathbf{s}_3 = t^{-(a+b+c)}\mathbf{s}_3$. Define $C_{\mathrm{FCC},\mathbb{Z}}^X := Q_{\mathrm{FCC},\mathbb{Z}}^X / \operatorname{im}\pi_{\mathrm{FCC},\mathbb{Z}}^X$ with canonical quotient $\omega$. Direct evaluation of $\pi_{\mathrm{FCC},\mathbb{Z}}^X$ produces the following elements of $\operatorname{im}\pi_{\mathrm{FCC},\mathbb{Z}}^X$:
1. The twelve $\{100\}$ planons $\Delta_1 \mathbf{q}_{\mu\alpha} = (t - 2 + t^{-1})\mathbf{q}_{\mu\alpha}$ (from $\tilde{\mathbf{p}}_{\mu 3} = \overline{\mu\rho}d_\nu^+ d_\nu^- d_\mu$ and its shifts by $yz, xz, xy$) and the four $\{111\}$ planons $\Delta_2 \mathbf{s}_\alpha = (t^2 - 2 + t^{-2})\mathbf{s}_\alpha$ (from $\tilde{\mathbf{p}}_3 = \bar{x}^2 d_x^+ d_y^+ d_x d_y$ and $\tilde{\mathbf{p}}_{\mu^+} = -\mu^2 d_\mu^+ d_\nu (\rho^2-\nu^2)$);
2. The $\langle 100\rangle$ lineon $\mathbf{l}_{xy} = (1+xy)(1-x\bar{y})$ and its cubic symmetries/translates, whose images $(t-1)\mathbf{q}_{x,3} + (1-t^{-1})\mathbf{q}_{y,z^+}$ together with $\Delta_1 \mathbf{q}_{\mu\alpha} \in \operatorname{im}\pi$ prove that $\mathfrak{d}_\alpha := \omega(\varepsilon_{\mu\alpha} t^k(1-t)\mathbf{q}_{\mu,\alpha^\mu})$ is independent of $\mu \in \{x,y,z\}$ and $k \in \mathbb{Z}$, yielding $\omega(t^k \mathbf{q}_{\mu\alpha}) = \mathfrak{q}_{\mu\alpha} - k\varepsilon_{\mu\alpha}\mathfrak{d}_{\alpha^\mu}$ for all $k \in \mathbb{Z}$;
3. The four fractons $\pi(\mathbf{f}_3) = -(\mathbf{q}_3 + \mathbf{s} - (1+t)\mathbf{s}_3)$ and $\pi(\mathbf{f}_{\mu^+}) = \mathbf{q}_{\mu^+} + \mathbf{s} - (1+t)\mathbf{s}_{\mu^+}$, which give $\omega(t\mathbf{s}_\alpha) = \mathfrak{s} - \mathfrak{s}_\alpha + \mathfrak{q}_\alpha$;
4. The translated fractons $x^2 \pi(\mathbf{f}_3), y^2 \pi(\mathbf{f}_3), z^2 \pi(\mathbf{f}_3), x^2 \pi(\mathbf{f}_{x^+})$ (each containing a single $t^{-1}\mathbf{s}_\alpha$ term!), which give $\omega(t^{-1}\mathbf{s}_\alpha) = -(\mathfrak{s}_\alpha + \mathfrak{s}) + \mathfrak{q}_\alpha - (\mathfrak{q} + \mathfrak{d}_\alpha)$; and the translated fractons $x^{-2}\pi(\mathbf{f}_3)$, $\mu^{-2}\pi(\mathbf{f}_{\mu^+})$ (each containing a single $t^2\mathbf{s}_\alpha$ term!), which give $\omega(t^2\mathbf{s}_\alpha) = (\mathfrak{s}_\alpha - 2\mathfrak{s}) - (\mathfrak{q} + \mathfrak{d} - \mathfrak{d}_\alpha)$.

Together with the 4-term recurrence $\omega(\Delta_2 t^k \mathbf{s}_\alpha) = 0$, these four initial values ($k = -1, 0, 1, 2$) uniquely determine $\omega(t^k \mathbf{s}_\alpha)$ for all $k \in \mathbb{Z}$ as the exact linear combinations of the $20$ generators $\{\mathfrak{q}_{\mu\alpha}, \mathfrak{d}_\alpha, \mathfrak{s}_\alpha\}$ in Ref. [1, Eq. (32)]. Letting $\tilde{C}_{\mathbb{Z}}^X = \mathbb{Z}^{20}$ be the free abelian group on these $20$ symbols with the $\mathcal{T}'$-action induced by Eqs. (33)–(38) of Ref. [1] and homomorphism $\tilde{\omega}_{\mathbb{Z}}^X : Q_{\mathrm{FCC},\mathbb{Z}}^X \to \tilde{C}_{\mathbb{Z}}^X$, direct check verifies $\tilde{\omega}_{\mathbb{Z}}^X(\pi_{\mathrm{FCC},\mathbb{Z}}^X(\mathbf{f}_\alpha)) = 0$ for all $\alpha$ and $\mathcal{T}'$-equivariance of $\tilde{\omega}_{\mathbb{Z}}^X$, giving $\operatorname{im}\pi_{\mathrm{FCC},\mathbb{Z}}^X \subseteq \ker\tilde{\omega}_{\mathbb{Z}}^X \subseteq \ker\omega = \operatorname{im}\pi_{\mathrm{FCC},\mathbb{Z}}^X$. Hence $\tilde{\omega}_{\mathbb{Z}}^X = \omega$ and $C_{\mathrm{FCC},\mathbb{Z}}^X \cong \mathbb{Z}^{20}$.

Finally, since both $\operatorname{im}\pi_{\mathrm{FCC},\mathbb{Z}}^X \subset Q_{\mathrm{FCC},\mathbb{Z}}^X$ (a subgroup of a free abelian group) and $C_{\mathrm{FCC},\mathbb{Z}}^X \cong \mathbb{Z}^{20}$ are free (hence flat) over $\mathbb{Z}$, tensoring the two short exact sequences $0 \to (f_1, f_2)_{\mathbb{Z}} \to R_{\mathbb{Z}} \to \operatorname{im}\pi_{\mathrm{FCC},\mathbb{Z}}^X \to 0$ and $0 \to \operatorname{im}\pi_{\mathrm{FCC},\mathbb{Z}}^X \to Q_{\mathrm{FCC},\mathbb{Z}}^X \to C_{\mathrm{FCC},\mathbb{Z}}^X \to 0$ with $\mathbb{Z}_n$ preserves exactness for every integer $n \ge 2$. Combined with Claim 1.1, the entire $\mathbb{Z}_n$ FCC $p$-modular sequence is exact for every $n \ge 2$. $\square$

---

## 3. Lemma 2: Exactness of the Target CSS Free Resolutions

We verify that every summand of $H_{\mathrm{target}}$ admits an exact 3-term free resolution over $R''$ with $H_0$ equal to the kernel of its constraint map for every integer $n \ge 2$.

### 3.1 The $\mathbb{Z}_n$ 4-Planar X-Cube Model

On the simple cubic lattice $\mathcal{T}_{\mathrm{sc}} = \langle x, y, z\rangle$ with ring $R_{\mathrm{sc}} = \mathbb{Z}_n[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$, the $\mathbb{Z}_n$ 4-planar X-cube model of Ref. [1, Sec. V.E, Eq. (1)] has $G^Z = E^X = G^X = E^Z = R_{\mathrm{sc}}^3$, $P^Z = P^X = R_{\mathrm{sc}}^6$, and excitation maps
$$\epsilon_{\mathrm{4XC}}^Z = \begin{pmatrix} 0 & d_y & -d_z & y-z & 0 & 0 \\ -d_x & 0 & d_z & 0 & z-x & 0 \\ d_x & -d_y & 0 & 0 & 0 & x-y \end{pmatrix}, \qquad \epsilon_{\mathrm{4XC}}^X = \begin{pmatrix} -1 & -1 & -1 & -1 & -1 & -1 \\ \bar{y}+\bar{z} & \bar{z}+\bar{x} & \bar{x}+\bar{y} & 1+\bar{x} & 1+\bar{y} & 1+\bar{z} \\ -\overline{yz} & -\overline{zx} & -\overline{xy} & -\bar{x} & -\bar{y} & -\bar{z} \end{pmatrix},$$
where $d_\mu = 1 - \mu$, $\sigma_{\mathrm{4XC}}^Z = (\epsilon_{\mathrm{4XC}}^Z)^\dagger$, and $\sigma_{\mathrm{4XC}}^X = -(\epsilon_{\mathrm{4XC}}^X)^\dagger$. Direct multiplication gives $\epsilon_{\mathrm{4XC}}^X (\epsilon_{\mathrm{4XC}}^Z)^\dagger = 0$.

**Claim 2.1.** *For every integer $n \ge 2$, both $p$-modular sequences*
$$0 \to R_{\mathrm{sc}}^3 \xrightarrow{(\epsilon_{\mathrm{4XC}}^Z)^\dagger} R_{\mathrm{sc}}^6 \xrightarrow{\epsilon_{\mathrm{4XC}}^X} R_{\mathrm{sc}}^3 \xrightarrow{\pi_{\mathrm{4XC}}^X} R_{xyzw} \xrightarrow{\omega_{\mathrm{4XC}}^X} \mathbb{Z}_n^3 \to 0,$$
$$0 \to R_{\mathrm{sc}}^3 \xrightarrow{-(\epsilon_{\mathrm{4XC}}^X)^\dagger} R_{\mathrm{sc}}^6 \xrightarrow{\epsilon_{\mathrm{4XC}}^Z} R_{\mathrm{sc}}^3 \xrightarrow{\pi_{\mathrm{4XC}}^Z} R_{xyzw} \xrightarrow{\omega_{\mathrm{4XC}}^Z} \mathbb{Z}_n \to 0$$
*are exact over $R_{\mathrm{sc}} = \mathbb{Z}_n[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$.*

*Proof.*
1. **Exactness at $G$ and $P$ (Buchsbaum–Eisenbud criterion):** Over any field $k \in \{\mathbb{Q}\} \cup \{\mathbb{F}_p : p \text{ prime}\}$, $A_k = k[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$ is a 3-dimensional regular (hence Cohen–Macaulay) UFD. Computing $3 \times 3$ minors explicitly:
   - For $\epsilon_{\mathrm{4XC}}^Z$: the minors on columns $(0,1,3)$ and $(2,4,5)$ are $(x-1)(y-1)(y-z)$ and $-(x-y)(x-z)(z-1)$, which are coprime in $A_k$ for every field $k$ (all six linear factors are pairwise non-associate irreducibles).
   - For $\epsilon_{\mathrm{4XC}}^X$: up to monomial units in $A_k$, the minors on columns $(0,1,2)$, $(0,3,4)$, and $(1,3,5)$ are $-(x-y)(x-z)(y-z)$, $(x-y)(y-1)(z-1)$, and $(x-1)(x-z)(z-1)$. Their greatest common divisor is $1$ in $A_k$ for every field $k$.

   Hence $\operatorname{rk}(\epsilon_{\mathrm{4XC}}^Z) = \operatorname{rk}(\epsilon_{\mathrm{4XC}}^X) = 3$, $\operatorname{rk}(\sigma) + \operatorname{rk}(\epsilon) = 6$, and the ideals of $3 \times 3$ minors $I_3(\epsilon_{\mathrm{4XC}}^Z)$ and $I_3(\epsilon_{\mathrm{4XC}}^X)$ have height (and therefore depth) $\ge 2$ over $A_k$. By the Buchsbaum–Eisenbud acyclicity criterion [2], both 3-term complexes $0 \to A_k^3 \to A_k^6 \to A_k^3$ are exact at the first two terms for $k = \mathbb{Q}$ and every $k = \mathbb{F}_p$. Exactly as in Claim 1.1, this implies that both cokernels over $\mathbb{Z}[x^{\pm 1}, y^{\pm 1}, z^{\pm 1}]$ have vanishing $\operatorname{Tor}_1^{\mathbb{Z}}(-, \mathbb{F}_p)$ for all primes $p$, hence are $\mathbb{Z}$-torsion-free and flat over $\mathbb{Z}$, so both complexes remain exact upon tensoring with $\mathbb{Z}_n$ for every $n \ge 2$.

2. **Exactness at $E^X$ directly over $\mathbb{Z}_n$:** Apply the unimodular row transformation $U_2 = \begin{pmatrix} 1 & 1 & 1 \\ 0 & 1 & 1+z \\ 0 & 0 & 1 \end{pmatrix} \in \mathrm{SL}_3(R_{\mathrm{sc}})$ sending $(a,b,c)^T \mapsto (s, u, c)^T$ with $s = a+b+c$ and $u = b + (1+z)c$. Then $\pi_{\mathrm{4XC}}^X(s,u,c) = (p_x(s), p_y(s), p_z(s), p_w(\bar{z}s + (1-\bar{z})u))$, while
   $$U_2\,\epsilon_{\mathrm{4XC}}^X = \begin{pmatrix} -\overline{yz}(1-y)(1-z) & -\overline{zx}(1-z)(1-x) & -\overline{xy}(1-x)(1-y) & 0 & 0 & 0 \\ \overline{yz}(y-1) & \overline{zx}(x-1) & \overline{xy}(x+y-z-1) & \bar{x}(x-z) & \bar{y}(y-z) & 0 \\ -\overline{yz} & -\overline{zx} & -\overline{xy} & -\bar{x} & -\bar{y} & -\bar{z} \end{pmatrix}.$$
   Let $(s, u, c)^T \in \ker \pi_{\mathrm{4XC}}^X$. Since $s \in \ker p_x \cap \ker p_y \cap \ker p_z = (1-y, 1-z) \cap (1-z, 1-x) \cap (1-x, 1-y)$, and $(1-x)$ (resp. $(1-y)$) is a non-zero-divisor modulo $(1-y, 1-z)$ (resp. $(1-z, 1-x)$) over $\mathbb{Z}_n$, we obtain $s \in ((1-y)(1-z), (1-z)(1-x), (1-x)(1-y))$. Subtracting a combination of columns $0, 1, 2$ reduces to $s = 0$. Then $(1-\bar{z}) u \in \ker p_w = (x-z, y-z)$; since $1-\bar{z}$ is a non-zero-divisor in $R_{\mathrm{sc}}/(x-z, y-z) \cong \mathbb{Z}_n[z^{\pm 1}]$, we have $u \in (x-z, y-z)$. Subtracting columns $3, 4$ reduces to $s = u = 0$, and subtracting $(-zc)$ times column $5$ (whose third entry is the unit $-\bar{z}$) reduces to $(0,0,0)^T$. Thus $\ker \pi_{\mathrm{4XC}}^X = \operatorname{im} \epsilon_{\mathrm{4XC}}^X$.

3. **Exactness at $E^Z$ directly over $\mathbb{Z}_n$:** Let $(a,b,c)^T \in \ker \pi_{\mathrm{4XC}}^Z$, so $a \in (1-y, 1-z) = (1-y, y-z)$, $b \in (1-x, z-x)$, $c \in (1-x, 1-y) = (x-y, 1-y)$, and $a+b+c \in (x-y, y-z)$. Subtracting combinations of columns $1, 3$ of $\epsilon_{\mathrm{4XC}}^Z$ eliminates $a$; subtracting columns $0, 4$ eliminates $b$. Then $c = r(x-y) + s(1-y) \in (x-y, y-z)$, and since $1-y$ is a non-zero-divisor in $R_{\mathrm{sc}}/(x-y, y-z) \cong \mathbb{Z}_n[y^{\pm 1}]$, we get $s \in (x-y, y-z)$, so $c \in (x-y, (1-y)(y-z))$. Both generators are realized in $\operatorname{im}\epsilon_{\mathrm{4XC}}^Z$ with $a=b=0$: column $5$ is $(0, 0, x-y)^T$, and $(y-z)(\text{col }1) - (1-y)(\text{col }3) = (0, 0, (y-1)(y-z))^T$. Thus $\ker \pi_{\mathrm{4XC}}^Z = \operatorname{im} \epsilon_{\mathrm{4XC}}^Z$.

4. **Exactness at $Q^Z$ and $Q^X$:** For $(q_x, q_y, q_z, q_w) \in \ker \omega_{\mathrm{4XC}}^Z$ (i.e., $c_x(q_x)+c_y(q_y)+c_z(q_z)+c_w(q_w)=0$), lifting $q_\mu$ to $r_\mu(\mu) \in \mathbb{Z}_n[\mu^{\pm 1}]$ and subtracting $\pi_{\mathrm{4XC}}^Z(r_x, r_y, r_z)$ reduces to $(0, 0, 0, (1-t)r(t)) = \pi_{\mathrm{4XC}}^Z(-(1-y)r(x), 0, 0)$. For $(q_x, q_y, q_z, q_w) \in \ker \omega_{\mathrm{4XC}}^X$ (i.e., $c_x(q_x) = c_y(q_y) = c_z(q_z) = c_w(q_w) =: c_0$), subtracting $\pi_{\mathrm{4XC}}^X(c_0, 0, 0)$ (in $(s,u,c)$ coordinates) reduces to $c_a(q_a) = 0$ for all $a$; subtracting $\pi_{\mathrm{4XC}}^X((1-x)r_x(x), 0, 0)$ etc. eliminates $q_x, q_y, q_z$, leaving $(0, 0, 0, (1-\bar{t})r_w(t)) = \pi_{\mathrm{4XC}}^X(0, r_w(z), 0)$. $\square$

### 3.2 All Ten 4-Planar X-Cube Copies and 2D Toric Code Layers on $\mathcal{T}''$

- For $G_3, G_{x^+}, G_{y^+}, G_{z^+}$, each copy is obtained from Claim 2.1 on $\mathcal{T}'' = \langle X, Y, Z\rangle$ by an automorphism of $\mathcal{T}''$ (and $X \leftrightarrow Z$ duality for the dual copies), preserving exactness and realizing the exact plane-ring kernels of $R''_x, R''_y, R''_z, R''_\alpha$.
- For $G_{111}$, recall $\mathcal{T}_{111} = \langle u_1, u_2, u_3\rangle$ with $\mathcal{T}'' = \langle X, Y, Z\rangle \subset \mathcal{T}_{111}$ given by $X = u_1 u_2 u_3^{-1}$, $Y = u_1 u_2^{-1} u_3$, $Z = u_1^{-1} u_2 u_3$ (index $|\det\begin{pmatrix} 1&1&-1\\1&-1&1\\-1&1&1\end{pmatrix}| = 4$). Coarsening $R_{\mathcal{T}_{111}}$ to the index-4 subring $R''$ is an exact functor sending free $R_{\mathcal{T}_{111}}$-modules of rank $r$ to free $R''$-modules of rank $4r$ (so $(G, P, E) = ((R'')^{12}, (R'')^{24}, (R'')^{12})$ per copy). The four planar quotients of $\mathcal{T}_{111}$ map $(u_1, u_2, u_3)$ to their four plane variables, and the images of $(X, Y, Z)$ are:
  - $u_1$-plane ($u_2=u_3=1$): $(X, Y, Z) \mapsto (u_1, u_1, u_1^{-1})$, kernel $(XY^{-1}-1, ZX-1) = \ker(R'' \to R''_{z^+})$;
  - $u_2$-plane ($u_3=u_1=1$): $(X, Y, Z) \mapsto (u_2, u_2^{-1}, u_2)$, kernel $(ZX^{-1}-1, YZ-1) = \ker(R'' \to R''_{y^+})$;
  - $u_3$-plane ($u_1=u_2=1$): $(X, Y, Z) \mapsto (u_3^{-1}, u_3, u_3)$, kernel $(YZ^{-1}-1, XY-1) = \ker(R'' \to R''_{x^+})$;
  - $w$-plane ($u_1=u_2=u_3=t$): $(X, Y, Z) \mapsto (t, t, t)$, kernel $(XY^{-1}-1, YZ^{-1}-1) = \ker(R'' \to R''_3)$.
  In all four cases, $\mathcal{T}'' \to \mathcal{T}_{111}/\mathcal{T}_{111,\alpha} \cong \mathbb{Z}$ is **surjective**, so restricting the plane-charge module $R_{\mathcal{T}_{111}, \alpha}$ to $R''$ yields an exact $R''$-module isomorphism $i^*(R_{\mathcal{T}_{111}, \alpha}) \cong R''_\alpha$ (rank 1, with no extra copies). Thus $H_{\mathrm{4XC}}^{(G_{111})}$ and $H_{\mathrm{4XC}}^{(G_{111})*}$ have exact 3-term free resolutions over $R''$ with $H_0 = \ker(\omega_{\mathrm{4XC}, F}^{(G_{111})})$ and $H_0 = \ker(\omega_{\mathrm{4XC}, L}^{(G_{111})})$, respectively.
- For every $a \in A$, the planar subgroup $\mathcal{T}''_a \subset \mathcal{T}''$ is a direct summand of $\mathcal{T}'' \cong \mathbb{Z}^3$ (e.g., $\mathcal{T}''_3 = \langle XY^{-1}, YZ^{-1}\rangle$ with complement $\langle Z\rangle$). Placing a 2D $\mathbb{Z}_n$ toric code layer in each $a$-plane gives the exact Koszul complex $0 \to R'' \xrightarrow{\binom{1-g_2}{-(1-g_1)}} (R'')^2 \xrightarrow{(1-g_1, 1-g_2)} R'' \to R''_a \to 0$ over $R''$ for every $n \ge 2$.

---

## 4. Lemma 3: Trivialization of $\mathcal{T}''$-Action and $2n \times 2n$ Channel Splitting

Coarsen the $\mathbb{Z}_n$ FCC model from $\mathcal{T}' = \langle x^2, y^2, z^2\rangle$ to $\mathcal{T}'' = \langle X, Y, Z\rangle = \langle x^{4n}, y^{4n}, z^{4n}\rangle$ (a linear coarsening factor of $2n$, index $8n^3$ in $\mathcal{T}'$, total index $32n^3$ in $\mathcal{T}$). Under $\mathcal{T}''$:
- Every generator $X, Y, Z$ acts on $Q_{\mathrm{FCC},a}^X$ through $T_a := t_a^{\pm 2n}$ (specifically, $X \mathbf{q}_{x,\alpha} = t_x^{2n}\mathbf{q}_{x,\alpha}$, $X \mathbf{s}_3 = t_3^{-2n}\mathbf{s}_3$, $X \mathbf{s}_{x^+} = t_{x^+}^{-2n}\mathbf{s}_{x^+}$, $Y \mathbf{s}_{x^+} = t_{x^+}^{2n}\mathbf{s}_{x^+}$, etc.).
- Checking Ref. [1, Eqs. (31)–(32)] under $k \mapsto k + 2n$ (which preserves the parity of $k$):
  $$\omega_{\mathrm{FCC}}^X(t^{k+2n}\mathbf{q}_{\mu\alpha}) - \omega_{\mathrm{FCC}}^X(t^k \mathbf{q}_{\mu\alpha}) = -2n\,\varepsilon_{\mu\alpha}\,\mathfrak{d}_{\alpha^\mu} \equiv 0 \pmod n,$$
  $$\omega_{\mathrm{FCC}}^X(t^{k+2n}\mathbf{s}_\alpha) - \omega_{\mathrm{FCC}}^X(t^k \mathbf{s}_\alpha) = \pm\Big(-2n\,\mathfrak{s} - n(\mathfrak{q} + \dots)\Big) \equiv 0 \pmod n.$$
  Thus $\mathcal{T}''$ acts **trivially** on $C_{\mathrm{FCC}}^X \cong \mathbb{Z}_n^{20}$ for every integer $n \ge 2$.

**Lemma 3 (Exact Channel Splitting over $R''_a = \mathbb{Z}_n[T^{\pm 1}]$).** *Let $n \ge 3$ be any integer, $m = 2n$, and view $\mathbb{Z}_n[t^{\pm 1}]$ as a free module of rank $2n$ over $R''_a = \mathbb{Z}_n[T^{\pm 1}]$ ($T = t^{2n}$). Let $\Delta_1 = t - 2 + t^{-1}$ and $\Delta_2 = t^2 - 2 + t^{-2}$. Then:*
1. *The $2n$ elements $\{1, t\} \cup \{t^k \Delta_1 : k = 2, 3, \dots, 2n-1\}$ form an $R''_a$-basis of $\mathbb{Z}_n[t^{\pm 1}]$.*
2. *The $2n$ elements $\{1, t, t^2, t^3\} \cup \{t^k \Delta_2 : k = 4, 5, \dots, 2n-1\}$ form an $R''_a$-basis of $\mathbb{Z}_n[t^{\pm 1}]$.*

*Proof.* Write the change-of-basis matrix $M_r(T)$ ($r \in \{1, 2\}$) expressing the proposed basis in the standard $R''_a$-basis $\{1, t, \dots, t^{2n-1}\}$.
- For $r = 1$: columns $0, 1$ equal $\binom{I_2}{0}$. For $k \in \{2, \dots, 2n-1\}$, $t^k \Delta_1 = t^{k-1} - 2t^k + t^{k+1}$; for $k = 2$, $t^{k-1} = t^1$ lies in row $1$, and for $k = 2n-1$, $t^{k+1} = t^{2n} = T \cdot 1$ lies in row $0$. Thus $M_1(T) = \begin{pmatrix} I_2 & A_1(T) \\ 0 & B_1 \end{pmatrix}$ is block upper triangular, where the lower-right $(2n-2)\times(2n-2)$ block $B_1 = \operatorname{tridiag}_{2n-2}(1, -2, 1)$ is **independent of $T$**. By induction ($D_1 = -2$, $D_2 = 3$, $D_k = -2D_{k-1} - D_{k-2}$), $\det\operatorname{tridiag}_k(1,-2,1) = (-1)^k(k+1)$. Therefore
  $$\det M_1(T) = \det B_1 = (-1)^{2n-2}(2n-1) = 2n - 1 \equiv -1 \pmod n \in \mathbb{Z}_n^\times.$$
- For $r = 2$: columns $0,1,2,3$ equal $\binom{I_4}{0}$. For $k \in \{4, \dots, 2n-1\}$, $t^k \Delta_2 = t^{k-2} - 2t^k + t^{k+2}$; the terms for $k \in \{4, 5\}$ ($t^{k-2} \in \{t^2, t^3\}$) and $k \in \{2n-2, 2n-1\}$ ($t^{k+2} \in \{T\cdot 1, T\cdot t\}$) all land in rows $0,1,2,3$. Thus $M_2(T) = \begin{pmatrix} I_4 & A_2(T) \\ 0 & B_2 \end{pmatrix}$ is block upper triangular, where the $T$-independent $(2n-4)\times(2n-4)$ block $B_2$ decouples by parity of $k$ into two $(n-2)\times(n-2)$ copies of $\operatorname{tridiag}_{n-2}(1, -2, 1)$. Therefore
  $$\det M_2(T) = \det B_2 = \big((-1)^{n-2}(n-1)\big)^2 = (n-1)^2 \equiv +1 \pmod n \in \mathbb{Z}_n^\times.$$
In both cases $M_r(T) \in \mathrm{GL}_{2n}(\mathbb{Z}_n[T^{\pm 1}])$, proving that both sets are $R''_a$-module bases. $\square$

Applying Lemma 3 to every generator $\mathbf{q}_{\mu\alpha}^X$ (four per $\mu \in \{x,y,z\}$) and $\mathbf{s}_\alpha^X$ (one per $\alpha \in \{3, x^+, y^+, z^+\}$) yields an exact $R''$-module direct sum decomposition
$$Q_{\mathrm{FCC}}^X = Q_{\mathrm{non\text{-}tc}}^X \oplus Q_{\mathrm{tc}}^X,$$
where:
- $Q_{\mathrm{tc}}^X = \bigoplus_{\mu \in \{x,y,z\}} (R''_\mu)^{8(n-1)} \oplus \bigoplus_{\alpha \in \{3,x^+,y^+,z^+\}} (R''_\alpha)^{2(n-2)}$ is generated by elements $t^k \Delta_1 \mathbf{q}_{\mu\alpha}^X$ ($2 \le k \le 2n-1$) and $t^k \Delta_2 \mathbf{s}_\alpha^X$ ($4 \le k \le 2n-1$), **all of which lie in $\ker \omega_{\mathrm{FCC}}^X$**;
- $Q_{\mathrm{non\text{-}tc}}^X = \bigoplus_{\mu \in \{x,y,z\}} (R''_\mu)^8 \oplus \bigoplus_{\alpha \in \{3,x^+,y^+,z^+\}} (R''_\alpha)^4$ has the $40$ free $R''_a$-generators $\{t^k \mathbf{q}_{\mu\alpha}^X : k \in \{0,1\}\}$ and $\{t^\ell \mathbf{s}_\alpha^X : \ell \in \{0,1,2,3\}\}$;
- Since $\mathcal{T}''$ acts trivially on $C_{\mathrm{FCC}}^X \cong \mathbb{Z}_n^{20}$, the restriction $\omega_{\mathrm{FCC}}^X|_{Q_{\mathrm{non\text{-}tc}}^X}$ factors as
  $$Q_{\mathrm{non\text{-}tc}}^X \xrightarrow{\bigoplus_a c_a^{\oplus d_a}} \mathbb{Z}_n^{40} \xrightarrow{\ W\ } \mathbb{Z}_n^{20} = C_{\mathrm{FCC}}^X,$$
  where $c_a : R''_a \to \mathbb{Z}_n$ evaluates at $T_a = 1$, and $W \in M_{20 \times 40}(\mathbb{Z})$ is the exact integer matrix whose columns are $\omega_{\mathrm{FCC}}^X(t^k \mathbf{q}_{\mu\alpha})$ and $\omega_{\mathrm{FCC}}^X(t^\ell \mathbf{s}_\alpha)$.

---

## 5. Lemma 4: Exact $\mathbb{Z}[1/2]$ Decomposition into Ten 4-Planar X-Cube Models

Assume now that $n \ge 3$ is **odd**, so $2 \in \mathbb{Z}_n^\times$ and every matrix over $\mathbb{Z}[1/2]$ whose determinant is a signed power of $2$ reduces modulo $n$ to an invertible matrix over $\mathbb{Z}_n$.

For each of the five geometries $G \in \{G_3, G_{x^+}, G_{y^+}, G_{z^+}, G_{111}\}$, define two sets of four orientation-pure vectors in $Q_{\mathrm{non\text{-}tc}}^X$ (a fracton-sector quartet $\{F_G(o) : o \in G\}$ and a lineon-sector quartet $\{L_G(o) : o \in G\}$), for a total of $5 \times 8 = 40$ vectors:

1. **Lineon quartets $L_{G_\alpha}$ ($\alpha \in \{3, x^+, y^+, z^+\}$, $G_\alpha = \{x, y, z, \alpha\}$):**
   $$L_{G_\alpha}(\mu) := \sum_{\gamma \in \{3,x^+,y^+,z^+\}} c_{\alpha,\gamma}\,\varepsilon_{\mu, \gamma^\mu}\,(1 - t_\mu)\,\mathbf{q}_{\mu, \gamma^\mu} \quad (\mu \in \{x, y, z\}),$$
   $$L_{G_\alpha}(\alpha) := (1 + t_\alpha - t_\alpha^2 - t_\alpha^3)\,\mathbf{s}_\alpha = (1+t_\alpha)^2(1-t_\alpha)\,\mathbf{s}_\alpha,$$
   where $c_{\alpha,\gamma} := -1$ if $\gamma = \alpha$ and $+1$ if $\gamma \neq \alpha$. Direct evaluation of $W$ gives
   $$W\big(L_{G_\alpha}(x)\big) = W\big(L_{G_\alpha}(y)\big) = W\big(L_{G_\alpha}(z)\big) = W\big(L_{G_\alpha}(\alpha)\big) = \mathfrak{d} - 2\mathfrak{d}_\alpha.$$
2. **Lineon quartet $L_{G_{111}}$ ($G_{111} = \{3, x^+, y^+, z^+\}$):**
   $$L_{G_{111}}(\alpha) := (1 - t_\alpha - t_\alpha^2 + t_\alpha^3)\,\mathbf{s}_\alpha = (1-t_\alpha)^2(1+t_\alpha)\,\mathbf{s}_\alpha \quad (\alpha \in \{3, x^+, y^+, z^+\}),$$
   for which $W(L_{G_{111}}(\alpha)) = 2\mathfrak{q} + \mathfrak{d} + 4\mathfrak{s}$ is identical for all four $\alpha$.
3. **Fracton quartets $F_{G_\alpha}$ ($\alpha \in \{3, x^+, y^+, z^+\}$):**
   Set $u_{\alpha,\mu} := \mathbf{q}_{\mu,\alpha} - \sum_{\beta \neq \alpha} \mathbf{q}_{\mu,\beta}$ and $S_{\alpha\beta} := \frac{3}{4}$ if $\alpha = \beta$ else $\frac{1}{4}$. Define:
   $$F_{G_\alpha}(x) := u_{\alpha, x} - \sum_{\beta \in \{3,x^+,y^+,z^+\}} S_{\alpha\beta}\,L_{G_\beta}(x), \qquad F_{G_\alpha}(y) := u_{\alpha, y}, \qquad F_{G_\alpha}(z) := u_{\alpha, z},$$
   $$F_{G_\alpha}(\alpha) := -(1 + t_\alpha)^2\,\mathbf{s}_\alpha = (-1 - 2t_\alpha - t_\alpha^2)\,\mathbf{s}_\alpha.$$
   Using $W(-(1+t_\alpha)^2 \mathbf{s}_\alpha) = -\sum_{\mu} W(u_{\alpha,\mu}) + (\mathfrak{d} - \mathfrak{d}_\alpha)$ and $\sum_\beta S_{\alpha\beta}(\mathfrak{d} - 2\mathfrak{d}_\beta) = \mathfrak{d} - \mathfrak{d}_\alpha$, we obtain the exact zero-sum identity
   $$W\big(F_{G_\alpha}(x)\big) + W\big(F_{G_\alpha}(y)\big) + W\big(F_{G_\alpha}(z)\big) + W\big(F_{G_\alpha}(\alpha)\big) = 0.$$
4. **Fracton quartet $F_{G_{111}}$ ($G_{111} = \{3, x^+, y^+, z^+\}$):**
   $$F_{G_{111}}(\alpha) := \tfrac{1}{4}(1 - t_\alpha)^2(7 + 3t_\alpha)\,\mathbf{s}_\alpha = \tfrac{1}{4}(7 - 11t_\alpha + t_\alpha^2 + 3t_\alpha^3)\,\mathbf{s}_\alpha \quad (\alpha \in \{3, x^+, y^+, z^+\}),$$
   which satisfies $\sum_{\alpha} W(F_{G_{111}}(\alpha)) = 0$.

**Lemma 4 (Exact $R''$-Module and $p$-Theory Decomposition).** *Let $P_{\mathrm{mat}} \in M_{40 \times 40}(\mathbb{Z}[1/2])$ be the matrix whose columns are the $40$ vectors $\{F_G(o), L_G(o)\}$, and let $C_{\mathrm{mat}} \in M_{20 \times 20}(\mathbb{Z}[1/2])$ be the matrix whose $20$ columns are $\{W(F_G(o_1)), W(F_G(o_2)), W(F_G(o_3)), W(L_G(o_1))\}$ over the five geometries $G = \{o_1, o_2, o_3, o_4\}$. Then:*
1. *$P_{\mathrm{mat}}$ is strictly block-diagonal by orientation $a \in A$, with exact orientation-block determinants*
   $$\det P_{\mathrm{mat}}|_x = \det P_{\mathrm{mat}}|_y = \det P_{\mathrm{mat}}|_z = 2^8 = 256, \qquad \det P_{\mathrm{mat}}|_3 = \det P_{\mathrm{mat}}|_{x^+} = \det P_{\mathrm{mat}}|_{y^+} = \det P_{\mathrm{mat}}|_{z^+} = -2^4 = -16.$$
2. *$\det C_{\mathrm{mat}} = 2^{24} = 16\,777\,216$.*
3. *Over $\mathbb{Z}[1/2]$ (and hence over $\mathbb{Z}_n$ for every odd $n \ge 3$), $C_{\mathrm{mat}}^{-1}\, W\, P_{\mathrm{mat}} = W_{\mathrm{target}}$ is the exact block-diagonal direct sum of the five fracton-sector 4-planar X-cube constraint matrices $\begin{pmatrix} 1&0&0&-1\\0&1&0&-1\\0&0&1&-1 \end{pmatrix}$ and the five lineon-sector 4-planar X-cube constraint matrices $\begin{pmatrix} 1&1&1&1 \end{pmatrix}$.*
4. *Consequently, for every odd integer $n \ge 3$, there is an exact $R''$-module isomorphism*
   $$\phi : S_{\mathrm{FCC}}^X = \ker(\omega_{\mathrm{FCC}}^X) \xrightarrow{\ \sim\ } \Bigg(\bigoplus_{G \in \{G_3, G_{x^+}, G_{y^+}, G_{z^+}, G_{111}\}} \Big( S_{\mathrm{4XC}, F}^{(G)} \oplus S_{\mathrm{4XC}, L}^{(G)} \Big)\Bigg) \oplus S_{\mathrm{TC}}^X = S_{\mathrm{target}}^X.$$

*Proof.* Items (1)–(3) are finite exact identities over $\mathbb{Z}[1/2]$ (verified symbolically in `verify_all.py`). Because $P_{\mathrm{mat}}$ is block-diagonal by orientation $a \in A$ with constant entries in $\mathbb{Z}[1/2] \to \mathbb{Z}_n$, it defines an $R''$-module automorphism of $Q_{\mathrm{non\text{-}tc}}^X = \bigoplus_{a \in A} (R''_a)^{d_a}$ commuting with $\bigoplus_a c_a^{\oplus d_a}$; and because $\mathcal{T}''$ acts trivially on $C_{\mathrm{FCC}}^X$, $C_{\mathrm{mat}}$ defines an $R''$-module automorphism of $C_{\mathrm{FCC}}^X$. Extending by the identity on $Q_{\mathrm{tc}}^X$ (on which $\omega_{\mathrm{FCC}}^X = 0$) gives an $R''$-module isomorphism between $\omega_{\mathrm{FCC}}^X$ and $\omega_{\mathrm{target}}^X$, and restricting to kernels gives the $R''$-module isomorphism $\phi : S_{\mathrm{FCC}}^X \xrightarrow{\sim} S_{\mathrm{target}}^X$. $\square$

*Remark (Full $p$-theory braiding consistency).* Although Lemma 5 below requires only the $R''$-module isomorphism $\phi : S_{\mathrm{FCC}}^X \xrightarrow{\sim} S_{\mathrm{target}}^X$, it is also illuminating that the very same matrix $P_{\mathrm{mat}}$ simultaneously decouples the coarsened planon braiding matrix $M_1$ of Ref. [1, Sec. V.F] into $20$ completely independent $(\pm 4)$ fracton-lineon pairs $F_G(o) \leftrightarrow L_G(o)$ with identically zero cross-braiding between any two distinct copies among the ten 4-planar X-cube models (and with the decoupled 2D toric code layers $Q_{\mathrm{tc}}$ strictly orthogonal to $Q_{\mathrm{non\text{-}tc}}$ under $\llangle \cdot, \cdot \rrangle_T$, with Gram determinants $\det G_{\mathrm{tc}, \mu} = 2n-1 \equiv -1 \pmod n$ and $\det G_{\mathrm{tc}, \alpha} = (n-1)^2 \equiv +1 \pmod n$).

---

## 6. Lemma 5: The 3-Shear CSS Stabilization Theorem

We now lift the $R''$-module isomorphism $\phi : S_{\mathrm{FCC}}^X \xrightarrow{\sim} S_{\mathrm{target}}^X$ directly to an explicit finite-depth local $\mathbb{Z}_n$ CSS Clifford circuit.

**Lemma 5 (3-Shear CSS Stabilization Theorem).** *Let $\mathcal{R}$ be any commutative ring (in our application, $\mathcal{R} = R'' = \mathbb{Z}_n[X^{\pm 1}, Y^{\pm 1}, Z^{\pm 1}]$), and let*
$$\mathcal{F}_1 : 0 \to G_1 \xrightarrow{d_2} P_1 \xrightarrow{d_1} E_1 \xrightarrow{\pi_1} S_1 \to 0, \qquad \mathcal{F}_2 : 0 \to G_2 \xrightarrow{d'_2} P_2 \xrightarrow{d'_1} E_2 \xrightarrow{\pi_2} S_2 \to 0$$
*be two exact sequences of finitely generated free $\mathcal{R}$-modules $G_i, P_i, E_i$ (representing two exact CSS stabilizer codes with $Z$-stabilizer maps $\sigma_i^Z = d_{2,i}$, $X$-excitation maps $\epsilon_i^X = d_{1,i}$, $X$-stabilizer maps $\sigma_i^X = -d_{1,i}^\dagger$, and $Z$-excitation maps $\epsilon_i^Z = d_{2,i}^\dagger$). Suppose $\phi : S_1 \xrightarrow{\sim} S_2$ is an $\mathcal{R}$-module isomorphism.*

*Define the stabilized free modules $M_1 := P_1 \oplus E_2$ and $M_2 := E_1 \oplus P_2$, and stabilize $\mathcal{F}_1$ (resp. $\mathcal{F}_2$) by adding $|+\rangle$-ancillas $0 \to 0 \to E_2 \xrightarrow{I} E_2 \to 0$ and $|0\rangle$-ancillas $0 \to M_2 \xrightarrow{I} M_2 \to 0 \to 0$ (resp. $|+\rangle$-ancillas $E_1$ and $|0\rangle$-ancillas $M_1$), yielding exact complexes on the common qudit module $\widetilde{P} := M_1 \oplus M_2$:*
$$\widetilde{\mathcal{F}}_1 : 0 \to G_1 \oplus M_2 \xrightarrow{\tilde{d}_2} M_1 \oplus M_2 \xrightarrow{\tilde{d}_1} E_1 \oplus E_2 \to 0, \qquad \widetilde{\mathcal{F}}_2 : 0 \to M_1 \oplus G_2 \xrightarrow{\tilde{d}'_2} M_1 \oplus M_2 \xrightarrow{\tilde{d}'_1} E_1 \oplus E_2 \to 0,$$
*where $\tilde{d}_1 = (q_1, 0)$, $\tilde{d}'_1 = (0, q_2)$ with $q_1 = \operatorname{diag}(d_1, I_{E_2}) : M_1 \to E_1 \oplus E_2$ and $q_2 = \operatorname{diag}(I_{E_1}, d'_1) : M_2 \to E_1 \oplus E_2$, and $\tilde{d}_2 = \begin{pmatrix} \iota_1 & 0 \\ 0 & I_{M_2} \end{pmatrix}$, $\tilde{d}'_2 = \begin{pmatrix} I_{M_1} & 0 \\ 0 & \iota_2 \end{pmatrix}$ with $\iota_1 = \binom{d_2}{0} : G_1 \hookrightarrow M_1$ and $\iota_2 = \binom{0}{d'_2} : G_2 \hookrightarrow M_2$.*

*Then there exist elementary matrices $U_0 \in E(E_1 \oplus E_2)$ and $V_1 \in E(M_1 \oplus M_2)$ (each an explicit product of three off-diagonal block-shear matrices over $\mathcal{R}$) and an invertible matrix $W_2 \in \mathrm{GL}_{\mathcal{R}}(G_1 \oplus M_2, M_1 \oplus G_2)$ such that:*
$$U_0\,\tilde{d}_1\,V_1^{-1} = \tilde{d}'_1 \qquad \text{and} \qquad V_1\,\tilde{d}_2 = \tilde{d}'_2\,W_2.$$

*Proof.*
1. **Degree-0 3-shear automorphism $U_0$:** Since $E_1, E_2$ are free and $\pi_1, \pi_2$ are surjective, lift $\phi$ and $\phi^{-1}$ to $\mathcal{R}$-linear maps $f_0 : E_1 \to E_2$ and $g_0 : E_2 \to E_1$ satisfying $\pi_2 f_0 = \phi \pi_1$ and $\pi_1 g_0 = \phi^{-1} \pi_2$. Define the product of three elementary block-shear matrices on $E_1 \oplus E_2$:
   $$U_0 := \begin{pmatrix} I_{E_1} & 0 \\ f_0 & I_{E_2} \end{pmatrix} \begin{pmatrix} I_{E_1} & -g_0 \\ 0 & I_{E_2} \end{pmatrix} \begin{pmatrix} I_{E_1} & 0 \\ f_0 & I_{E_2} \end{pmatrix} = \begin{pmatrix} I - g_0 f_0 & -g_0 \\ f_0(2I - g_0 f_0) & I - f_0 g_0 \end{pmatrix} \in E(E_1 \oplus E_2).$$
   Set $\tilde{\pi}_1 = (\pi_1, 0) : E_1 \oplus E_2 \to S_1$ and $\tilde{\pi}_2 = (0, \pi_2) : E_1 \oplus E_2 \to S_2$. For any $(e_1, e_2) \in E_1 \oplus E_2$,
   $$\tilde{\pi}_2(U_0(e_1, e_2)) = \pi_2\big(2f_0 e_1 - f_0 g_0 f_0 e_1 + e_2 - f_0 g_0 e_2\big) = 2\phi\pi_1(e_1) - \phi\pi_1(e_1) + \pi_2(e_2) - \pi_2(e_2) = \phi\tilde{\pi}_1(e_1, e_2).$$
   Therefore $U_0$ restricts to an $\mathcal{R}$-module isomorphism $U_0 : \operatorname{im}(q_1) = \ker(\tilde{\pi}_1) \xrightarrow{\sim} \ker(\tilde{\pi}_2) = \operatorname{im}(q_2)$, with inverse $U_0^{-1} : \operatorname{im}(q_2) \xrightarrow{\sim} \operatorname{im}(q_1)$.

2. **Degree-1 3-shear automorphism $V_1$:** Because $M_1$ and $M_2$ are free and $q_1 : M_1 \twoheadrightarrow \operatorname{im}(q_1)$, $q_2 : M_2 \twoheadrightarrow \operatorname{im}(q_2)$ are surjective, there exist $\mathcal{R}$-linear lifts $F_1 : M_1 \to M_2$ and $G_1 : M_2 \to M_1$ satisfying
   $$q_2 F_1 = U_0 q_1 \qquad \text{and} \qquad q_1 G_1 = U_0^{-1} q_2.$$
   (Explicitly, given any chain lifts $f_1, g_1$ and null-homotopies $h_0, k_0$ with $g_0 f_0 - I = d_1 h_0$ and $f_0 g_0 - I = d'_1 k_0$, one has $F_1 = \begin{pmatrix} (I-g_0 f_0)d_1 & -g_0 \\ (I-k_0 d'_1)f_1 & -k_0 \end{pmatrix}$ and $G_1 = \begin{pmatrix} -h_0 & g_1 \\ -f_0(2I-g_0 f_0) & (I-f_0 g_0)d'_1 \end{pmatrix}$.) Define the product of three elementary block-shear matrices on $M_1 \oplus M_2$:
   $$V_1 := \begin{pmatrix} I_{M_1} & 0 \\ F_1 & I_{M_2} \end{pmatrix} \begin{pmatrix} I_{M_1} & -G_1 \\ 0 & I_{M_2} \end{pmatrix} \begin{pmatrix} I_{M_1} & 0 \\ F_1 & I_{M_2} \end{pmatrix} \in E(M_1 \oplus M_2).$$
   For any $(m_1, m_2) \in M_1 \oplus M_2$,
   $$\tilde{d}'_1(V_1(m_1, m_2)) = q_2\big(2F_1 m_1 - F_1 G_1 F_1 m_1 + m_2 - F_1 G_1 m_2\big)$$
   $$= 2 U_0 q_1 m_1 - U_0 q_1 G_1 F_1 m_1 + q_2 m_2 - U_0 q_1 G_1 m_2 = 2 U_0 q_1 m_1 - U_0 q_1 m_1 + q_2 m_2 - q_2 m_2 = U_0 \tilde{d}_1(m_1, m_2),$$
   proving $\tilde{d}'_1 V_1 = U_0 \tilde{d}_1$, i.e., $U_0 \tilde{d}_1 V_1^{-1} = \tilde{d}'_1$.

3. **Induced invertible stabilizer redefinition $W_2$:** Since $U_0$ and $V_1$ are bijections and $\tilde{d}'_1 V_1 = U_0 \tilde{d}_1$, $V_1$ maps $\ker(\tilde{d}_1) = \operatorname{im}(\tilde{d}_2)$ bijectively onto $\ker(\tilde{d}'_1) = \operatorname{im}(\tilde{d}'_2)$, with $V_1^{-1}$ providing the inverse bijection. Because $\tilde{d}_2$ and $\tilde{d}'_2$ are injective, $W_2 := (\tilde{d}'_2)^{-1} \circ V_1 \circ \tilde{d}_2$ is a well-defined $\mathcal{R}$-module isomorphism $G_1 \oplus M_2 \xrightarrow{\sim} M_1 \oplus G_2$ with inverse $W_2^{-1} = (\tilde{d}_2)^{-1} \circ V_1^{-1} \circ \tilde{d}'_2$, satisfying $V_1 \tilde{d}_2 = \tilde{d}'_2 W_2$. $\square$

---

## 7. Proof of Theorem 1 (Realization by a Finite-Depth Local $\mathbb{Z}_n$ Clifford Circuit)

*Proof of Theorem 1.* Let $n \ge 3$ be any odd integer. By Lemmas 1, 2, 3, and 4, the coarsened $\mathbb{Z}_n$ FCC code $\mathcal{C}_1$ and the target stack $\mathcal{C}_2$ of ten $\mathbb{Z}_n$ 4-planar X-cube models plus $32n - 40$ decoupled 2D $\mathbb{Z}_n$ toric code layers per $\mathcal{T}''$ unit cell have exact 3-term free resolutions over $R'' = \mathbb{Z}_n[X^{\pm 1}, Y^{\pm 1}, Z^{\pm 1}]$ with ranks:
- $\mathcal{C}_1$: $\operatorname{rk}(G_1, P_1, E_1) = (32n^3, 64n^3, 32n^3)$;
- $\mathcal{C}_2$: $\operatorname{rk}(G_2, P_2, E_2) = (8\cdot 3 + 2\cdot 12 + (32n-40), \ 8\cdot 6 + 2\cdot 24 + 2(32n-40), \ 8\cdot 3 + 2\cdot 12 + (32n-40)) = (32n + 8, 64n + 16, 32n + 8)$,

and isomorphic $X$-excitation modules $\phi : S_{\mathrm{FCC}}^X \xrightarrow{\sim} S_{\mathrm{target}}^X$ over $R''$.

Applying Lemma 5 yields stabilized codes $\widetilde{\mathcal{C}}_1$ and $\widetilde{\mathcal{C}}_2$ on the common qudit space $\widetilde{P} = M_1 \oplus M_2$ of rank $96n^3 + 96n + 24$ per $\mathcal{T}''$ unit cell (adding $32n + 8$ $|+\rangle$-ancillas and $32n^3 + 64n + 16$ $|0\rangle$-ancillas to $\mathcal{C}_1$, and $32n^3$ $|+\rangle$-ancillas and $64n^3 + 32n + 8$ $|0\rangle$-ancillas to $\mathcal{C}_2$), together with $U_0 \in E(E_1 \oplus E_2)$, $V_1 \in E(\widetilde{P})$, and $W_2 \in \mathrm{GL}(R'')$ satisfying $U_0 \tilde{d}_1 V_1^{-1} = \tilde{d}'_1$ and $V_1 \tilde{d}_2 = \tilde{d}'_2 W_2$.

Consider the CSS symplectic automorphism $\mathcal{V} = \operatorname{diag}(V_1, (V_1^\dagger)^{-1})$ on $\widetilde{P}^Z \oplus \widetilde{P}^X$. It preserves the standard symplectic form $\lambda = \begin{pmatrix} 0 & I \\ -I & 0 \end{pmatrix}$ identically ($\mathcal{V}^\dagger \lambda \mathcal{V} = \lambda$), and transforms both stabilizer sectors exactly:
- **$Z$-stabilizers:** $V_1 \tilde{\sigma}_1^Z = V_1 \tilde{d}_2 = \tilde{d}'_2 W_2 = \tilde{\sigma}_2^Z W_2$, with $W_2 \in \mathrm{GL}(R'')$;
- **$X$-stabilizers:** $(V_1^\dagger)^{-1} \tilde{\sigma}_1^X = -(V_1^\dagger)^{-1} \tilde{d}_1^\dagger = -(\tilde{d}_1 V_1^{-1})^\dagger = -(U_0^{-1}\tilde{d}'_1)^\dagger = \tilde{\sigma}_2^X (U_0^\dagger)^{-1}$, with $(U_0^\dagger)^{-1} \in E(R'') \subset \mathrm{GL}(R'')$.

Finally, $V_1$ is a product of three off-diagonal block-shear matrices $\begin{pmatrix} I & 0 \\ F_1 & I \end{pmatrix}$, $\begin{pmatrix} I & -G_1 \\ 0 & I \end{pmatrix}$, $\begin{pmatrix} I & 0 \\ F_1 & I \end{pmatrix}$. Every off-diagonal block-shear matrix factors as a finite product of commuting elementary transvections $I + c\,g^{-1} e_{ji}$ with $i \neq j$, $c \in \mathbb{Z}_n$, and $g \in \mathcal{T}''$. Each single transvection $I + c\,g^{-1} e_{ji}$ ($i \neq j$) is implemented by the **depth-1** layer of mutually disjoint local two-qudit controlled-SUM gates
$$U(i, j, g, c) = \prod_{\mathbf{r} \in \mathcal{T}''} \big(\mathrm{CSUM}_{(\mathbf{r}, j) \to (\mathbf{r}+g, i)}\big)^{-c},$$
where $\mathrm{CSUM}_{a \to b}|u\rangle_a |v\rangle_b = |u\rangle_a |v + u \bmod n\rangle_b$ conjugates $Z_a \mapsto Z_a$, $Z_b \mapsto Z_b Z_a^{-1}$, $X_a \mapsto X_a X_b$, $X_b \mapsto X_b$, realizing precisely $\operatorname{diag}(I + c\,g^{-1}e_{ji}, (I - c\,g\,e_{ij}))$ on $P^Z \oplus P^X$. Because $V_1$ has finitely many nonzero off-diagonal polynomial entries (each with finite support in $\mathcal{T}''$), multiplying these depth-1 layers gives an explicit, strictly finite-depth, $\mathcal{T}''$-translation-invariant local $\mathbb{Z}_n$ Clifford unitary circuit $U_C$ mapping the stabilizer group of $\widetilde{H}_{\mathrm{FCC}}$ bijectively onto that of $\widetilde{H}_{\mathrm{target}}$. Since $W_2$ and $(U_0^\dagger)^{-1}$ remain invertible modulo $(X^a-1, Y^b-1, Z^c-1)$ for all $a,b,c \ge 1$, $U_C$ maps the exact ground-state subspace of $\widetilde{H}_{\mathrm{FCC}}$ unitarily onto that of $\widetilde{H}_{\mathrm{target}}$ both in infinite volume and on every finite periodic torus of $\mathcal{T}''$. $\square$

---

## 8. Contrast with Even $n$ and Independent Finite-Torus Cross-Checks

1. **Why odd $n$ is sharp (even $n$ obstruction):** In Lemma 4, $P_{\mathrm{mat}}$ and $C_{\mathrm{mat}}$ require inverting $2$ (with $\det C_{\mathrm{mat}} = 2^{24}$). As established in Ref. [1] and independently reproduced by Smith Normal Form in `verify_all.py`, for every even $n$ the weighted QSS retains 2-torsion $\mathcal{W}_5 = \mathcal{W}_6 = \mathbb{Z}_2^2 \neq 0$, certifying intrinsic weight-7 fractons and ruling out any decomposition into 4-planar X-cube models (for which $\mathcal{W}_4 = \mathcal{W}_5 = \mathcal{W}_6 = 0$) even under arbitrary non-Clifford finite-depth local unitaries.
2. **Exact microscopic ground-state degeneracy cross-checks:** Theorem 1 predicts that on any finite periodic torus $\mathcal{T}'' / \langle X^a, Y^b, Z^c\rangle$ (equivalently, $\mathcal{T}'$ cubic torus of size $(2na, 2nb, 2nc)$),
   $$\log_n \mathrm{GSD}_{\mathrm{FCC}}(2na, 2nb, 2nc) = 8\,\log_n\mathrm{GSD}_{\mathrm{4XC}}^{(G_3)}(a,b,c) + 2\,\log_n\mathrm{GSD}_{\mathrm{4XC}}^{(G_{111})}(a,b,c) + 2\big(8(n-1)(a+b+c) + 8(n-2)\gcd(a,b,c)\big).$$
   In `verify_all.py`, we compute both sides independently from the microscopic stabilizers via exact finite-field linear algebra (including CRT block reduction for FCC and direct Hermite-normal-form lattice stabilizers for $G_3$ and $G_{111}$):
   - $n = 3$, $(a,b,c) = (1,1,1)$ ($\mathcal{T}'$ size $6\times 6\times 6$): $\log_3\mathrm{GSD}_{\mathrm{FCC}} = 162 = 8\cdot 5 + 2\cdot 5 + 112$;
   - $n = 3$, $(a,b,c) = (2,1,1)$ ($12\times 6\times 6$): $210 = 8\cdot 7 + 2\cdot 5 + 144$;
   - $n = 3$, $(a,b,c) = (2,2,1)$ ($12\times 12\times 6$): $258 = 8\cdot 9 + 2\cdot 5 + 176$;
   - $n = 3$, $(a,b,c) = (3,1,1)$ ($18\times 6\times 6$): $260 = 8\cdot 9 + 2\cdot 6 + 176$ (capturing the exact $+2$ $\operatorname{Tor}_1$ jump from the two $G_{111}$ copies!);
   - $n = 3$, $(a,b,c) = (3,2,1)$ ($18\times 12\times 6$): $308 = 8\cdot 11 + 2\cdot 6 + 208$ (again capturing the exact $+2$ $\operatorname{Tor}_1$ jump!);
   - $n = 5$, $(a,b,c) = (1,1,1)$ ($10\times 10\times 10$): $\log_5\mathrm{GSD}_{\mathrm{FCC}} = 290 = 8\cdot 5 + 2\cdot 5 + 240$.
   In particular, for isotropic tori $L = 2n a$, this recovers the exact scaling $\log_n\mathrm{GSD}_{\mathrm{FCC}}(L) = 32 L - 30$ (for $n \nmid a$).

---

## References

1. E. Wickenden, M. Qi, A. Dua, and M. Hermele, *Planon-modular fracton orders*, Phys. Rev. B **112**, 115129 (2025), `https://arxiv.org/abs/2412.14320`.
2. D. A. Buchsbaum and D. Eisenbud, *What makes a complex exact?*, J. Algebra **25** (1973), 259–268. (Standard acyclicity criterion for bounded free complexes over Noetherian rings.)
