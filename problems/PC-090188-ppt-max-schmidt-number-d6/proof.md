# Partial Resolution of PC-90188: Strict Improvement $M_{\mathrm{PPT}}(6) \ge 4$ and an Explicit Rational Indecomposable $3$-Positive Map on $M_6(\mathbb{C})$

## Summary of Main Results

For equal local dimensions $d \ge 2$, let
$$M_{\mathrm{PPT}}(d) := \max \Big\{ \operatorname{SN}(\rho_{AB}) : \rho_{AB} \in \mathcal{D}(\mathbb{C}^d \otimes \mathbb{C}^d),\;\; \rho_{AB}^{T_B} \succeq 0 \Big\}$$
be the largest Schmidt number achievable by a bipartite positive-partial-transpose (PPT) density operator on $\mathbb{C}^d \otimes \mathbb{C}^d$. Equivalently, by Choi–Jamiołkowski duality, $M_{\mathrm{PPT}}(d) > k$ holds if and only if there exists an indecomposable $k$-positive linear map $\Phi : M_d(\mathbb{C}) \to M_d(\mathbb{C})$.

Prior to this work, exact values were known for $d \in \{2, 3, 4\}$ ($M_{\mathrm{PPT}}(2) = 1$, $M_{\mathrm{PPT}}(3) = 2$, and $M_{\mathrm{PPT}}(4) = 3$), while for $d = 6$ the best known lower bound across all constructions (as summarized in PC-90188 `#1993` and Johnston–Lovitz `arXiv:2609.11849`)—including Pál–Vértesi ($d/2 = 3$), Park (`arXiv:2602.09860`, $k \le d/2 - 1 = 2$), Krebs–Gachechiladze ($M_{\mathrm{PPT}}(4,5) \ge 3$, $M_{\mathrm{PPT}}(7) \ge 4$), Johnston–Lovitz (`arXiv:2609.11849`, $d - \lfloor\sqrt{2d - 1}\rfloor = 6 - 3 = 3$), and embedding Singh's $d = 4$ state (`arXiv:2612.20617`)—was $M_{\mathrm{PPT}}(6) \ge 3$ (and similarly $M_{\mathrm{PPT}}(6, 7) \ge 3$).

We prove the following unconditional lower bound and map-theoretic theorems:

- **Theorem 1 (Explicit rank-$14$ two-quhex PPT state with $\operatorname{SN} \ge 4$).** *For $\lambda_a = \lambda_c = 1000$, $\lambda_b = 500$, $\lambda_N = 10^8$, $\lambda_B = 2 \times 10^5$, and every real $\delta$ with $0 < \delta \le 1/(2 \times 10^6)$ (in particular, $\delta = 1/(2 \times 10^6)$), the explicit rational operator $R_\delta$ on $\mathbb{C}^6 \otimes \mathbb{C}^6$ constructed in Section 3 has rank $14$, strictly positive-definite partial transpose $R_\delta^\Gamma \succ 0$, and its normalized density matrix $\rho_\delta := R_\delta / \operatorname{Tr}(R_\delta)$ satisfies $\operatorname{SN}(\rho_\delta) \ge 4$. Consequently,*
  $$M_{\mathrm{PPT}}(6) \ge 4 \qquad \text{and} \qquad M_{\mathrm{PPT}}(6, 7) \ge 4.$$
  *In particular, $M_{\mathrm{PPT}}(6) \in \{4, 5, 6\}$, reducing the smallest known equal local dimension for a PPT state of Schmidt number $4$ from $d = 7$ to $d = 6$.*

- **Theorem 2 (Explicit rational indecomposable $3$-positive map on $M_6(\mathbb{C})$).** *For $\delta = 1/(2 \times 10^6)$, there exists an explicit rational $3$-block-positive Schmidt-number witness $W_6 \in M_{36}(\mathbb{Q})$ satisfying $\operatorname{Tr}(W_6 R_\delta) = -1/3 < 0$ whose spectrum consists of exactly $1$ negative and $35$ positive eigenvalues. Equivalently, $\Phi_6(Z) := \operatorname{Tr}_A[(Z^T \otimes I_6) W_6]$ is an explicit rational indecomposable $3$-positive linear map $\Phi_6 : M_6(\mathbb{C}) \to M_6(\mathbb{C})$.*

- **Corollary 3 (Uniformly indecomposable Choi decompositions onto $5 \otimes 6$).** *For every unit vector $|u\rangle \in \mathbb{C}^6$ on either subsystem, the rank-$5$ local projection of $\rho_\delta$ onto $u^\perp \otimes \mathbb{C}^6 \cong \mathbb{C}^5 \otimes \mathbb{C}^6$ (or $\mathbb{C}^6 \otimes u^\perp$) is a nonzero PPT state of Schmidt number at least $3$, explicitly detected by the $2$-positive indecomposable Schur-complement map $Z_u : M_5(\mathbb{C}) \to M_6(\mathbb{C})$ obtained from the Choi decomposition of $W_6$ along $|u\rangle$, whose Choi matrix has $1$ negative and $29$ positive eigenvalues.*

*Scope note on remaining open parts of PC-90188:* This solution establishes a strict new lower bound $M_{\mathrm{PPT}}(6) \ge 4$ (and $M_{\mathrm{PPT}}(6, 7) \ge 4$) and constructs an explicit rational indecomposable $3$-positive map on $M_6(\mathbb{C})$. The exact values of $M_{\mathrm{PPT}}(5)$ and $M_{\mathrm{PPT}}(6)$ remain open. (Regarding the general square upper bound $M_{\mathrm{PPT}}(d) \le d - 1$, note open challenge `#2340` citing a 16 December 2026 preprint by Konstantin reporting $M_{\mathrm{PPT}}(d) \le d - 1$, pending independent review; unconditionally our result narrows $M_{\mathrm{PPT}}(6)$ to $\{4, 5, 6\}$, and combined with $M_{\mathrm{PPT}}(6) \le 5$ to $\{4, 5\}$.)

---

## 1. Preliminaries and the Rank-Preservation Symmetry Lemma

We identify any matrix $X \in M_{m \times n}(\mathbb{C})$ with the bipartite vector $|X\rangle = \sum_{i=0}^{m-1}\sum_{j=0}^{n-1} X_{ij} |i\rangle \otimes |j\rangle \in \mathbb{C}^m \otimes \mathbb{C}^n$, so that $\operatorname{SR}(|X\rangle) = \operatorname{rank}(X)$ and $\langle X | Y \rangle = \operatorname{Tr}(X^\dagger Y)$, with Hilbert–Schmidt norm $\|X\|_{\mathrm{HS}} = \sqrt{\operatorname{Tr}(X^\dagger X)}$. We write $P_X := |X\rangle\langle X|$ and denote partial transposition on the first subsystem by $\Gamma := T_A \otimes \mathrm{id}_B$; its matrix elements are $(P_X^\Gamma)_{ij,kl} = X_{kj}\overline{X_{il}}$. Since every operator constructed below is real symmetric, $R^{T_A} = (R^{T_B})^T$, so $R^{T_A} \succ 0 \iff R^{T_B} \succ 0$.

Our key algebraic generalization of Singh's local-extension mechanism (`arXiv:2612.20617`, Section IV) removes the restriction that the bottom rows have full row rank:

### Lemma 1 (Rank-Preservation Symmetry Lemma)
*Let $p, q \ge 1$ and $d = p + q$. Consider a block matrix*
$$X = \begin{pmatrix} A & B^T \\ B & C \end{pmatrix} \in M_d(\mathbb{C}),$$
*where $A \in M_p(\mathbb{C})$, $B \in M_{q \times p}(\mathbb{C})$, and $C \in M_q(\mathbb{C})$ is symmetric ($C = C^T$). Denote the bottom $q$ rows of $X$ by $D := [\,B \;\; C\,] \in M_{q \times d}(\mathbb{C})$. Let $k \in \{1, \dots, q\}$ be any integer. If $\operatorname{rank}(X) \le k$ and $\operatorname{rank}(D) \ge k$, then $A$ is symmetric ($A = A^T$).*

**Proof.** Since $D$ is a row-submatrix of $X$, we have $k \le \operatorname{rank}(D) \le \operatorname{rank}(X) \le k$, so $\operatorname{rank}(D) = \operatorname{rank}(X) = k$. Because $\operatorname{row}(D) \subseteq \operatorname{row}(X)$ and both subspaces have dimension $k$, they are equal: $\operatorname{row}(D) = \operatorname{row}(X)$. Hence every row of the top block $[\,A \;\; B^T\,]$ is a linear combination of the rows of $D = [\,B \;\; C\,]$, so there exists a matrix $L \in M_{p \times q}(\mathbb{C})$ satisfying
$$[\,A \;\; B^T\,] = L[\,B \;\; C\,], \qquad \text{i.e.,} \qquad A = LB \quad \text{and} \quad B^T = LC.$$
Transposing $B^T = LC$ and using $C = C^T$ gives $B = C^T L^T = C L^T$. Substituting into $A = LB$ yields
$$A = L C L^T,$$
which satisfies $A^T = (L C L^T)^T = L C^T L^T = L C L^T = A$. $\blacksquare$

**Remark.** Crucially, Lemma 1 requires neither invertibility of $C$ nor $\operatorname{rank}(D) = q$. Applying it at $(p, q, k) = (2, 4, 3)$ on $\mathbb{C}^6 \otimes \mathbb{C}^6$ allows a $4 \times 4$ non-symmetric submatrix $X_4$ (whose antisymmetry lies strictly in its first two columns, hence inside $B$ rather than $C$) to be embedded into $D = [\,B \;\; C\,]$ while keeping $C = C^T$ identically symmetric!

---

## 2. The $2 \otimes 4$ Core State and Quadratic Form

For completeness, we recall the $2 \otimes 4$ core operator $\tau$ and quadratic form $q(y)$ from Singh (`arXiv:2612.20617`, Section III) with $s = 1/9$. Define five linearly independent vectors $|D_0\rangle, \dots, |D_4\rangle \in \mathbb{C}^2 \otimes \mathbb{C}^4$ by
$$|D_0\rangle = |00\rangle, \qquad |D_j\rangle = |0,j\rangle + |1,j-1\rangle \;\; (j = 1, 2, 3), \qquad |D_4\rangle = |13\rangle,$$
and weights
$$(h_0, h_1, h_2, h_3, h_4) := \left(\frac{10}{9},\; 1,\; 1,\; 9,\; \frac{730}{9}\right), \qquad \tau := \sum_{j=0}^4 h_j P_{D_j}.$$
For any $y = (y_0, y_1, y_2, y_3, y_4)^T \in \mathbb{C}^5$, the vector $|D(y)\rangle := \sum_{j=0}^4 y_j |D_j\rangle$ has $2 \times 4$ Hankel coefficient matrix
$$D(y) = \begin{pmatrix} y_0 & y_1 & y_2 & y_3 \\ y_1 & y_2 & y_3 & y_4 \end{pmatrix}.$$
Define the linear functional $f(y) := y_1 + 3 y_3$ and the Hermitian quadratic form $q(y) := y^\dagger H y$ by
$$q(y) := \left|y_0 + \frac{81}{10} y_2\right|^2 + \left|y_4 + \frac{9}{10} y_2\right|^2 + \frac{7511}{450}|y_2|^2 + \frac{80}{9}|y_3|^2 - 3|f(y)|^2,$$
whose Hermitian matrix is
$$H = \begin{pmatrix}
1 & 0 & 81/10 & 0 & 0 \\
0 & -3 & 0 & -9 & 0 \\
81/10 & 0 & 748/9 & 0 & 9/10 \\
0 & -9 & 0 & -163/9 & 0 \\
0 & 0 & 9/10 & 0 & 1
\end{pmatrix}.$$

### Lemma 2 (Properties of the Core Form)
*The quadratic form $q(y) = y^\dagger H y$ satisfies:*
1. $\sum_{j=0}^4 h_j H_{jj} = \frac{10}{9} - 3 + \frac{748}{9} - 163 + \frac{730}{9} = -\frac{2}{3}$.
2. *If $f(y) = 0$, then $q(y) \ge 0$.*
3. *If $\operatorname{rank} D(y) \le 1$, then $q(y) \ge 0$.*

**Proof.** Property (1) is direct rational arithmetic:
$$\frac{10 + 748 + 730}{9} - 3 - 163 = \frac{1488}{9} - 166 = \frac{496}{3} - \frac{498}{3} = -\frac{2}{3}.$$
Property (2) is immediate from the definition of $q(y)$, since every term other than $-3|f(y)|^2$ is nonnegative. For property (3), if $\operatorname{rank} D(y) \le 1$, then either the first row vanishes—in which case $y = y_4 e_4$ and $q(y) = |y_4|^2 \ge 0$—or the second row is a scalar multiple $z \in \mathbb{C}$ of the first row, giving $y = y_0(1, z, z^2, z^3, z^4)^T$. For $z = 0$, $q(y) = |y_0|^2 \ge 0$. For $z \ne 0$, setting $t := |z|^2 > 0$, $u := t - 1$, and $v := t(t - 9)$, direct expansion gives the exact polynomial identity
$$q\big((1, z, z^2, z^3, z^4)^T\big) = u^2 + v^2 + 2 u v \left(\frac{9}{10}\frac{\operatorname{Re}(z^2)}{t} - \frac{1}{18}\right).$$
Since $|\operatorname{Re}(z^2)| \le |z|^2 = t$, the parenthesized factor satisfies
$$\left|\frac{9}{10}\frac{\operatorname{Re}(z^2)}{t} - \frac{1}{18}\right| \le \frac{9}{10} + \frac{1}{18} = \frac{43}{45} < 1,$$
whence $q((1, z, z^2, z^3, z^4)^T) \ge (|u| - |v|)^2 \ge 0$. By homogeneity, $q(y) \ge 0$ for all $y$ with $\operatorname{rank} D(y) \le 1$. $\blacksquare$

---

## 3. Construction of the Rank-$14$ State $R_\delta$ on $\mathbb{C}^6 \otimes \mathbb{C}^6$

We embed the $2 \otimes 4$ core $D(y)$ into rows $\{4, 5\}$ and columns $\{0, 1, 2, 3\}$ of a $6 \times 6$ matrix, nest Singh's $4 \times 4$ extension $X_4$ inside rows $\{2, 3, 4, 5\}$ and columns $\{0, 1, 2, 3\}$, and perform a second symmetric-plus-antisymmetric lift to rows $\{0, 1\}$ and columns $\{4, 5\}$.

For any $\delta \in \mathbb{R}$, $y = (y_0, \dots, y_4)^T \in \mathbb{C}^5$, and nine free complex scalars $(a, b, c, u, v, w, z_4, z_5, z_6) \in \mathbb{C}^9$, define the $6 \times 6$ matrix
$$X_\delta(y, a, b, c, u, v, w, z_4, z_5, z_6) := \left(\begin{array}{cc|cccc}
u & v + \delta f(y) & a & b - \delta f(y) & y_0 & y_1 \\
v - \delta f(y) & w & b + \delta f(y) & c & y_1 & y_2 \\ \hline
a & b + \delta f(y) & y_0 & y_1 & y_2 & y_3 \\
b - \delta f(y) & c & y_1 & y_2 & y_3 & y_4 \\
y_0 & y_1 & y_2 & y_3 & z_4 & z_5 \\
y_1 & y_2 & y_3 & y_4 & z_5 & z_6
\end{array}\right),$$
where $f(y) = y_1 + 3 y_3$. Let $\mathcal{R}_\delta \subset \mathbb{C}^6 \otimes \mathbb{C}^6$ denote the linear space of all such vectors $|X_\delta\rangle$.

### Explicit $14$-Vector Basis and Operator $R_\delta$

Let $E_{ij} := |i\rangle\langle j| \in M_6(\mathbb{C})$ for $0 \le i, j \le 5$. Define the skew-perturbation matrix
$$J_{\mathrm{full}} := (E_{21} - E_{30}) + (E_{12} - E_{03}) + (E_{01} - E_{10}),$$
and define the $14$ basis matrices of $\mathcal{R}_\delta$:
1. **Five core-extended matrices $Y_0, \dots, Y_4$** (corresponding to $y = e_0, \dots, e_4$ with all other parameters $0$):
   $$\begin{aligned}
   Y_0^{(0)} &= E_{04} + E_{22} + E_{40}, \\
   Y_1^{(0)} &= E_{05} + E_{14} + E_{23} + E_{32} + E_{41} + E_{50}, \\
   Y_2^{(0)} &= E_{15} + E_{24} + E_{33} + E_{42} + E_{51}, \\
   Y_3^{(0)} &= E_{25} + E_{34} + E_{43} + E_{52}, \\
   Y_4^{(0)} &= E_{35} + E_{53},
   \end{aligned}$$
   and
   $$Y_0 := Y_0^{(0)}, \quad Y_1 := Y_1^{(0)} + \delta J_{\mathrm{full}}, \quad Y_2 := Y_2^{(0)}, \quad Y_3 := Y_3^{(0)} + 3\delta J_{\mathrm{full}}, \quad Y_4 := Y_4^{(0)}.$$
2. **Three level-1 coupling matrices** (for $a, b, c$):
   $$M_a := E_{20} + E_{02}, \qquad M_b := E_{21} + E_{30} + E_{12} + E_{03}, \qquad M_c := E_{31} + E_{13}.$$
3. **Three top-left symmetric matrices** (for $u, w, v$ on $\{0, 1\} \times \{0, 1\}$):
   $$M_u := E_{00}, \qquad M_w := E_{11}, \qquad M_v := E_{01} + E_{10}.$$
4. **Three bottom-right symmetric matrices** (for $z_4, z_6, z_5$ on $\{4, 5\} \times \{4, 5\}$):
   $$M_{44} := E_{44}, \qquad M_{55} := E_{55}, \qquad M_{45} := E_{45} + E_{54}.$$

These $14$ matrices are linearly independent: $Y_0, \dots, Y_4$ are uniquely read off from entries $(4,0), (4,1), (4,2), (4,3), (5,3)$ where all remaining $9$ matrices vanish; $M_a, M_b, M_c$ are uniquely read off from $(2,0), (2,1)+(3,0), (3,1)$ where the last $6$ matrices vanish; and the last $6$ matrices have pairwise disjoint supports. Thus $\dim \mathcal{R}_\delta = 14$.

Fix positive weights $\lambda_a = \lambda_c = 1000$, $\lambda_b = 500$, $\lambda_N = 10^8$, and $\lambda_B = 2 \times 10^5$, and define the unnormalized operator and normalized state
$$R_\delta := \sum_{j=0}^4 h_j P_{Y_j} + \lambda_a P_{M_a} + \lambda_b P_{M_b} + \lambda_c P_{M_c} + \lambda_N N_{\mathrm{top}} + \lambda_B N_{\mathrm{bot}}, \qquad \rho_\delta := \frac{R_\delta}{\operatorname{Tr}(R_\delta)},$$
where
$$N_{\mathrm{top}} := 2 P_{M_u} + 2 P_{M_w} + P_{M_v}, \qquad N_{\mathrm{bot}} := 2 P_{M_{44}} + 2 P_{M_{55}} + P_{M_{45}}.$$
Clearly $R_\delta \succeq 0$ has exact rank $14$, range $\mathcal{R}_\delta$, and trace
$$\operatorname{Tr}(R_\delta) = 601{,}206{,}212 + \frac{5}{9} + 492\delta^2.$$
For $\delta = 1/(2 \times 10^6)$, this equals the exact rational number $\operatorname{Tr}(R_\delta) = 5410855913000000001107 / (9 \times 10^{12})$.

### Structural Identities of $\mathcal{R}_\delta$

Every matrix $X \in \mathcal{R}_\delta$ satisfies three crucial identities:
1. **Block symmetry of the $6 \times 6$ matrix.** Writing $X = \begin{pmatrix} A_2 & B_2^T \\ B_2 & C_2 \end{pmatrix}$ with $A_2 \in M_2(\mathbb{C})$, $B_2 \in M_{4 \times 2}(\mathbb{C})$, $C_2 \in M_4(\mathbb{C})$:
   - $C_2 = C_2^T$ is identically symmetric;
   - the off-diagonal blocks are exact transposes of one another ($X[0:2, 2:6] = (X[2:6, 0:2])^T$);
   - $X - X^T = 2\delta f(y)(E_{01} - E_{10})$, so $A_2 - A_2^T = 2\delta f(y) J$, where $J := \begin{pmatrix} 0 & 1 \\ -1 & 0 \end{pmatrix}$.
2. **Nested $4 \times 4$ block symmetry.** The $4 \times 4$ submatrix $X_4 := X[2:6, 0:4]$ (rows $\{2, 3, 4, 5\}$, columns $\{0, 1, 2, 3\}$) is
   $$X_4 = \begin{pmatrix} a & b + \delta f(y) & y_0 & y_1 \\ b - \delta f(y) & c & y_1 & y_2 \\ y_0 & y_1 & y_2 & y_3 \\ y_1 & y_2 & y_3 & y_4 \end{pmatrix} = \begin{pmatrix} A_1 & B_1^T \\ B_1 & C_1 \end{pmatrix},$$
   which has $C_1 = C_1^T$ symmetric, off-diagonal blocks transposes of one another, and $X_4 - X_4^T = 2\delta f(y) \begin{pmatrix} J & 0 \\ 0 & 0 \end{pmatrix}$.
3. **Exact core projection.** Projecting $R_\delta$ onto Alice's subspace $\operatorname{span}\{|4\rangle, |5\rangle\}$ and Bob's subspace $\operatorname{span}\{|0\rangle, |1\rangle, |2\rangle, |3\rangle\}$ annihilates $M_a, M_b, M_c, N_{\mathrm{top}}, N_{\mathrm{bot}}$ and maps $|Y_j\rangle \mapsto |D_j\rangle$, giving identically
   $$(P_{\{4,5\}} \otimes P_{\{0,1,2,3\}}) R_\delta (P_{\{4,5\}} \otimes P_{\{0,1,2,3\}}) = \tau = \sum_{j=0}^4 h_j P_{D_j}.$$

---

## 4. Proof of Theorem 1 ($\operatorname{SN}(\rho_\delta) \ge 4$ and Strict PPT)

### Part A: Proof that $\operatorname{SN}(\rho_\delta) \ge 4$ for every $\delta \ne 0$

**Claim.** *For any $\delta \ne 0$ and every matrix $X = X_\delta(y, \dots) \in \mathcal{R}_\delta$ with $\operatorname{rank}(X) \le 3$, we have $q(y) \ge 0$.*

**Proof of Claim.** Let $D := X[2:6, 0:6] = [\,B_2 \;\; C_2\,] \in M_{4 \times 6}(\mathbb{C})$ be the bottom $4$ rows of $X$. Since $\operatorname{rank}(X) \le 3$, we have $\operatorname{rank}(D) \le 3$, leaving two exhaustive cases:

- **Case I: $\operatorname{rank}(D) = 3$.** Apply Lemma 1 to $X = \begin{pmatrix} A_2 & B_2^T \\ B_2 & C_2 \end{pmatrix}$ with $(p, q, k) = (2, 4, 3)$ (using $C_2 = C_2^T$). This forces $A_2 = A_2^T$, hence $2\delta f(y) J = A_2 - A_2^T = 0$. Since $\delta \ne 0$, we obtain $f(y) = 0$, so $q(y) \ge 0$ by Lemma 2(2).
- **Case II: $\operatorname{rank}(D) \le 2$.** Then the $4 \times 4$ column-submatrix $X_4 = X[2:6, 0:4]$ of $D$ also satisfies $\operatorname{rank}(X_4) \le 2$. Consider its bottom two rows $D(y) = X[4:6, 0:4] = [\,B_1 \;\; C_1\,] \in M_{2 \times 4}(\mathbb{C})$:
  - *Subcase IIa: $\operatorname{rank} D(y) \le 1$.* Then $q(y) \ge 0$ directly by Lemma 2(3).
  - *Subcase IIb: $\operatorname{rank} D(y) = 2$.* Apply Lemma 1 to $X_4 = \begin{pmatrix} A_1 & B_1^T \\ B_1 & C_1 \end{pmatrix}$ with $(p, q, k) = (2, 2, 2)$ (using $C_1 = C_1^T$). This forces $A_1 = A_1^T$, hence $2\delta f(y) J = A_1 - A_1^T = 0$, so $f(y) = 0$ and $q(y) \ge 0$ by Lemma 2(2).

This proves the Claim. Now suppose for contradiction that $\operatorname{SN}(\rho_\delta) \le 3$, so $R_\delta = \sum_\ell P_{X^{(\ell)}}$ for finitely many unnormalized matrices $X^{(\ell)} \in \mathcal{R}_\delta$ with $\operatorname{rank}(X^{(\ell)}) \le 3$. Write $y^{(\ell)} \in \mathbb{C}^5$ for the $y$-parameters of $X^{(\ell)}$. Projecting the decomposition onto rows $\{4, 5\}$ and columns $\{0, 1, 2, 3\}$ yields
$$\sum_{j=0}^4 h_j P_{D_j} = \tau = \sum_\ell P_{D(y^{(\ell)})}.$$
Because $|D_0\rangle, \dots, |D_4\rangle$ are linearly independent, comparing matrix elements in this basis gives $\sum_\ell y_i^{(\ell)} \overline{y_j^{(\ell)}} = h_i \delta_{ij}$ for all $0 \le i, j \le 4$. Combining the Claim with Lemma 2(1) yields
$$0 \le \sum_\ell q(y^{(\ell)}) = \sum_{i,j=0}^4 H_{ij} \sum_\ell \overline{y_i^{(\ell)}} y_j^{(\ell)} = \sum_{j=0}^4 h_j H_{jj} = -\frac{2}{3} < 0,$$
a contradiction. Therefore $\operatorname{SN}(\rho_\delta) \ge 4$.

### Part B: Proof that $R_\delta^\Gamma \succ 0$ for all $0 \le \delta \le 1/(2 \times 10^6)$

**Step 1: Exact block-diagonal decomposition at $\delta = 0$.**
At $\delta = 0$, every basis matrix $X$ has nonzero entries $(i, j)$ with a constant value of $i + j$ (specifically $i + j = 4 + r$ for $Y_r^{(0)}$; $i + j = 2, 3, 4$ for $M_a, M_b, M_c$; $i + j = 0, 1, 2$ for $M_u, M_v, M_w$; and $i + j = 8, 9, 10$ for $M_{44}, M_{45}, M_{55}$). Because $(P_X^\Gamma)_{ij,kl} = X_{kj} X_{il}$, a nonzero entry requires $k + j = i + l$, i.e., $j - i = l - k$. Thus $R_0^\Gamma$ decomposes as an exact orthogonal direct sum of $11$ diagonal blocks indexed by $m = j - i \in \{-5, -4, \dots, +5\}$, symmetric under $m \leftrightarrow -m$:

- **$m = \pm 5$** on $(05)$ and $(50)$: $B_{\pm 5} = [h_1] = [1]$.
- **$m = \pm 4$** on $(04, 15)$ and $(40, 51)$:
  $$B_{\pm 4} = \begin{pmatrix} h_0 & h_1 \\ h_1 & h_2 \end{pmatrix} = \begin{pmatrix} 10/9 & 1 \\ 1 & 1 \end{pmatrix}.$$
- **$m = \pm 3$** on $(03, 14, 25)$ and $(30, 41, 52)$:
  $$B_{\pm 3} = \begin{pmatrix} \lambda_b & 0 & h_1 \\ 0 & h_1 & h_2 \\ h_1 & h_2 & h_3 \end{pmatrix} = \begin{pmatrix} 500 & 0 & 1 \\ 0 & 1 & 1 \\ 1 & 1 & 9 \end{pmatrix}.$$
- **$m = \pm 2$** on $(02, 13, 24, 35)$ and $(20, 31, 42, 53)$:
  $$B_{\pm 2} = \begin{pmatrix} \lambda_a & \lambda_b & h_0 & h_1 \\ \lambda_b & \lambda_c & h_1 & h_2 \\ h_0 & h_1 & h_2 & h_3 \\ h_1 & h_2 & h_3 & h_4 \end{pmatrix} = \begin{pmatrix} 1000 & 500 & 10/9 & 1 \\ 500 & 1000 & 1 & 1 \\ 10/9 & 1 & 1 & 9 \\ 1 & 1 & 9 & 730/9 \end{pmatrix}.$$
- **$m = \pm 1$** on $(01, 12, 23, 34, 45)$ and $(10, 21, 32, 43, 54)$:
  $$B_{\pm 1} = \begin{pmatrix} \lambda_N & 0 & \lambda_b & 0 & h_1 \\ 0 & \lambda_b & 0 & h_1 & h_2 \\ \lambda_b & 0 & h_1 & h_2 & h_3 \\ 0 & h_1 & h_2 & h_3 & 0 \\ h_1 & h_2 & h_3 & 0 & \lambda_B \end{pmatrix} = \begin{pmatrix} 10^8 & 0 & 500 & 0 & 1 \\ 0 & 500 & 0 & 1 & 1 \\ 500 & 0 & 1 & 1 & 9 \\ 0 & 1 & 1 & 9 & 0 \\ 1 & 1 & 9 & 0 & 2\times 10^5 \end{pmatrix}.$$
- **$m = 0$** on $(00, 11, 22, 33, 44, 55)$:
  $$B_0 = \begin{pmatrix} 2\lambda_N & \lambda_N & \lambda_a & \lambda_b & h_0 & h_1 \\ \lambda_N & 2\lambda_N & \lambda_b & \lambda_c & h_1 & h_2 \\ \lambda_a & \lambda_b & h_0 & h_1 & h_2 & h_3 \\ \lambda_b & \lambda_c & h_1 & h_2 & h_3 & h_4 \\ h_0 & h_1 & h_2 & h_3 & 2\lambda_B & \lambda_B \\ h_1 & h_2 & h_3 & h_4 & \lambda_B & 2\lambda_B \end{pmatrix}.$$

**Step 2: Uniform lower bound $R_0^\Gamma \succ \gamma I_{36}$ with $\gamma := \frac{3}{20000} = 1.5 \times 10^{-4}$.**
We verify $B_m - \gamma I \succ 0$ for each block type:
- $m = \pm 5$: $1 - \gamma > 0$.
- $m = \pm 4$: $\operatorname{Tr}(B_{\pm 4}) = 19/9$ and $\det(B_{\pm 4}) = 1/9$, so $\lambda_{\min}(B_{\pm 4}) \ge \det/\operatorname{Tr} = 1/19 > 0.052 > \gamma$.
- $m = \pm 3$: Subtracting $\frac{1}{2} I_3$, the Schur complement of the top-left diagonal $\operatorname{diag}(499.5, 0.5)$ in $8.5$ is $8.5 - \frac{1}{499.5} - 2 > 6 > 0$, so $B_{\pm 3} \succ \frac{1}{2} I_3 \succ \gamma I_3$.
- $m = \pm 2$: In $B_{\pm 2} - \gamma I_4$, the bottom-right $2 \times 2$ block $G_\gamma = \begin{pmatrix} 1 - \gamma & 9 \\ 9 & 730/9 - \gamma \end{pmatrix}$ has positive trace and exact determinant $\det(G_\gamma) = \frac{355660081}{3600000000} \approx 0.09879 > 0$, so $G_\gamma \succ 0$. Its exact rational $2 \times 2$ Schur complement is
  $$S_2 = \begin{pmatrix} \frac{102979199594600317}{576169331220000} & -\frac{736319375500}{3200940729} \\ -\frac{736319375500}{3200940729} & \frac{2497222153019757}{7113201620000} \end{pmatrix} \approx \begin{pmatrix} 178.7308 & -230.0322 \\ -230.0322 & 351.0687 \end{pmatrix},$$
  which has positive diagonal entries and $\det(S_2) \approx 9831.97 > 0$, so $B_{\pm 2} - \gamma I_4 \succ 0$.
- $m = \pm 1$: Permuting indices to $[(01, 12, 45) \mid (23, 34)]$, the leading $3 \times 3$ block $A_1$ of $B_{\pm 1} - \gamma I_5$ is strictly diagonally dominant (diagonal excess $> 498$), hence $A_1 \succ 0$. Its exact rational $2 \times 2$ Schur complement $S_1 \approx \begin{pmatrix} 0.996945 & 1.000000 \\ 1.000000 & 8.997850 \end{pmatrix}$ has positive diagonal and $\det(S_1) \approx 7.9704 > 0$, so $B_{\pm 1} - \gamma I_5 \succ 0$.
- $m = 0$: Permuting indices to $[(00, 11, 44, 55) \mid (22, 33)]$, the leading $4 \times 4$ block $A_0$ of $B_0 - \gamma I_6$ is strictly diagonally dominant (diagonal excess $> 199{,}997$), hence $A_0 \succ 0$. Its exact rational $2 \times 2$ Schur complement $S_0 \approx \begin{pmatrix} 1.105718 & 0.995307 \\ 0.995307 & 0.975083 \end{pmatrix}$ has positive diagonal and $\det(S_0) \approx 0.08753 > 0$, so $B_0 - \gamma I_6 \succ 0$.

Hence $R_0^\Gamma \succ \gamma I_{36}$ (in fact $\lambda_{\min}(R_0^\Gamma) \approx 1.6577 \times 10^{-4} > \gamma$).

**Step 3: Elementary Frobenius–Weyl perturbation bound for $\Delta := R_\delta^\Gamma - R_0^\Gamma$.**
Only $Y_1 = Y_1^{(0)} + \delta J_{\mathrm{full}}$ (weight $h_1 = 1$) and $Y_3 = Y_3^{(0)} + 3\delta J_{\mathrm{full}}$ (weight $h_3 = 9$) depend on $\delta$. Expanding $P_{Y_1}^\Gamma + 9 P_{Y_3}^\Gamma$ gives the exact identity
$$\Delta = \delta\, C(Y_1^{(0)}) + 27\delta\, C(Y_3^{(0)}) + 82\delta^2\, P_{J_{\mathrm{full}}}^\Gamma, \qquad C(Y) := \big(|J_{\mathrm{full}}\rangle\langle Y| + |Y\rangle\langle J_{\mathrm{full}}|\big)^\Gamma.$$
Because partial transposition is an orthogonal permutation of matrix entries, it preserves the Hilbert–Schmidt norm:
$$\big\|\big(|J_{\mathrm{full}}\rangle\langle Y|\big)^\Gamma\big\|_{\mathrm{op}} \le \big\|\big(|J_{\mathrm{full}}\rangle\langle Y|\big)^\Gamma\big\|_{\mathrm{HS}} = \big\||J_{\mathrm{full}}\rangle\langle Y|\big\|_{\mathrm{HS}} = \|J_{\mathrm{full}}\|_{\mathrm{HS}}\,\|Y\|_{\mathrm{HS}}.$$
Direct counting of $\pm 1$ entries yields $\|J_{\mathrm{full}}\|_{\mathrm{HS}} = \sqrt{6}$, $\|Y_1^{(0)}\|_{\mathrm{HS}} = \sqrt{6}$, and $\|Y_3^{(0)}\|_{\mathrm{HS}} = 2$. Therefore:
$$\|C(Y_1^{(0)})\|_{\mathrm{op}} \le 2\sqrt{6}\sqrt{6} = 12, \qquad \|C(Y_3^{(0)})\|_{\mathrm{op}} \le 2\sqrt{6}\cdot 2 = 4\sqrt{6} < 10, \qquad \|P_{J_{\mathrm{full}}}^\Gamma\|_{\mathrm{op}} \le (\sqrt{6})^2 = 6.$$
By the triangle inequality, for every $0 \le \delta \le 1/(2 \times 10^6)$,
$$\|\Delta\|_{\mathrm{op}} \le (12 + 27 \cdot 10)\delta + (82 \cdot 6)\delta^2 = 282\delta + 492\delta^2 \le \frac{141{,}000{,}123}{10^{12}} < 1.42 \times 10^{-4} < \frac{3}{20000} = \gamma.$$
By Weyl's inequality, $\lambda_{\min}(R_\delta^\Gamma) \ge \lambda_{\min}(R_0^\Gamma) - \|\Delta\|_{\mathrm{op}} > \gamma - \gamma = 0$, proving $R_\delta^\Gamma \succ 0$. (In addition, exact rational $LDL^T$ factorization in `verify_all.py` independently certifies all $36$ pivots of $R_\delta^\Gamma$ are strictly positive both at $\delta = 1/(2 \times 10^6)$ and even at $\delta = 1/2000$.)

Combining Parts A and B establishes $M_{\mathrm{PPT}}(6) \ge 4$, and trivial isometric embedding $\mathbb{C}^6 \otimes \mathbb{C}^6 \hookrightarrow \mathbb{C}^6 \otimes \mathbb{C}^7$ gives $M_{\mathrm{PPT}}(6, 7) \ge 4$. $\blacksquare$

---

## 5. Proof of Theorem 2 and Corollary 3 (Explicit Rational $3$-Positive Map $\Phi_6$)

Fix $\delta = 1/(2 \times 10^6)$. Let $S \in M_{36 \times 14}(\mathbb{Q})$ be the matrix whose columns are the $14$ basis vectors of $\mathcal{R}_\delta$, let $P_6 := S(S^T S)^{-1} S^T$ be the orthogonal projection onto $\mathcal{R}_\delta$, and let $\Pi_6 := I_{36} - P_6$. Define the coordinate-extraction map $E_6 : \mathbb{C}^{36} \to \mathbb{C}^5$ by
$$E_6 |X\rangle := (X_{40},\, X_{41},\, X_{42},\, X_{43},\, X_{53})^T,$$
which satisfies $E_6 |X_\delta(y, \dots)\rangle = y$ (i.e., $E_6 S = [\,I_5 \;\; 0_{5 \times 9}\,]$) and $\|E_6 |X'\rangle\|_2 \le \|X'\|_{\mathrm{HS}}$ since the five entries are distinct.

Define the explicit rational constants
$$M := 1 + \sum_{i,j=0}^4 |H_{ij}| = \frac{1289}{9}, \qquad \epsilon := \frac{1}{3\operatorname{Tr}(R_\delta)}, \qquad \eta_1 := \frac{\epsilon}{100 M}, \qquad \eta_2 := \frac{\delta \eta_1^3}{20}, \qquad d_0 := \frac{\delta \eta_1 \eta_2^2}{4}, \qquad \mu := \frac{M}{d_0^2},$$
and define the explicit rational Hermitian operator
$$W_6 := P_6 E_6^\dagger H E_6 P_6 + \epsilon I_{36} + \mu \Pi_6 \in M_{36}(\mathbb{Q}).$$

### Step 1: Detection and Exact Eigenvalue Signature $(1\text{ neg}, 35\text{ pos})$
Since $P_6 R_\delta = R_\delta$, $\Pi_6 R_\delta = 0$, and $E_6 |Y_j\rangle = e_j$ while $E_6$ annihilates the other $9$ basis vectors,
$$\operatorname{Tr}(W_6 R_\delta) = \sum_{j=0}^4 h_j H_{jj} + \epsilon \operatorname{Tr}(R_\delta) = -\frac{2}{3} + \frac{1}{3} = -\frac{1}{3} < 0.$$
On the $35$-dimensional hyperplane $\mathcal{H} := \{|X\rangle \in \mathbb{C}^{36} : f(E_6 P_6 |X\rangle) = 0\}$, every nonzero $|X\rangle \in \mathcal{H}$ has $y := E_6 P_6 |X\rangle$ satisfying $f(y) = 0$, hence $q(y) \ge 0$ by Lemma 2(2), and therefore
$$\langle X | W_6 | X \rangle = q(y) + \epsilon \|X\|_{\mathrm{HS}}^2 + \mu \|\Pi_6 |X\rangle\|^2 \ge \epsilon \|X\|_{\mathrm{HS}}^2 > 0.$$
By the Courant–Fischer min-max theorem, $W_6$ has at least $35$ strictly positive eigenvalues. Since $R_\delta \succeq 0$ and $\operatorname{Tr}(W_6 R_\delta) = -1/3 < 0$, $W_6$ must have at least one strictly negative eigenvalue. Thus $W_6$ has **exactly $1$ negative and $35$ positive eigenvalues**.

### Step 2: Quantitative Proof of Strict $3$-Block Positivity
Let $X \in M_6(\mathbb{C})$ satisfy $\operatorname{rank}(X) \le 3$ and $\|X\|_{\mathrm{HS}} = 1$. Write $|X'\rangle := P_6 |X\rangle \in \mathcal{R}_\delta$, $y := E_6 |X'\rangle \in \mathbb{C}^5$, and $d := \|X - X'\|_{\mathrm{HS}} = \|\Pi_6 |X\rangle\|$. Then $\|y\|_2 \le \|X'\|_{\mathrm{HS}} \le \|X\|_{\mathrm{HS}} = 1$, $\|H\|_{\mathrm{op}} \le \|H\|_{\mathrm{HS}} \le \sum_{i,j}|H_{ij}| < M$, and
$$\langle X | W_6 | X \rangle = q(y) + \epsilon + \mu d^2.$$
If $d \ge d_0$, then $\mu d^2 \ge M$, while $q(y) \ge -M \|y\|_2^2 \ge -M$, giving $\langle X | W_6 | X \rangle \ge \epsilon > 0$.

Assume now that $d < d_0$. Denote the nested submatrices of $X$ and $X'$ by
$$D^{(2)}_X := X[4:6, 0:4], \quad X^{(4)}_X := X[2:6, 0:4], \quad D^{(4)}_X := X[2:6, 0:6],$$
and $D(y) = X'[4:6, 0:4]$, $X'_4 = X'[2:6, 0:4]$, $D' = X'[2:6, 0:6]$. Each pair differs by at most $d$ in Hilbert–Schmidt (hence operator) norm. We consider three exhaustive cases:

- **Case 1: $\sigma_2(D^{(2)}_X) < \eta_1$.**
  Choose a unit left singular vector $u = (\alpha, \beta) \in \mathbb{C}^2$ ($|\alpha|^2 + |\beta|^2 = 1$) with $\|u D^{(2)}_X\|_2 = \sigma_2(D^{(2)}_X) < \eta_1$. Define $F_{\alpha,\beta} : \mathbb{C}^5 \to \mathbb{C}^4$ by $(F_{\alpha,\beta} y)_j := \alpha y_j + \beta y_{j+1}$ ($0 \le j \le 3$), so $(F_{\alpha,\beta} y)^T = u D(y)$ and
  $$\|F_{\alpha,\beta} y\|_2 \le \|u D^{(2)}_X\|_2 + \|u(D(y) - D^{(2)}_X)\|_2 < \eta_1 + d.$$
  Set $w := F_{\alpha,\beta} y$. If $|\beta| \ge |\alpha|$ (so $|\beta| \ge 1/\sqrt{2}$ and $|\alpha|/|\beta| \le 1$), solve $F_{\alpha,\beta} v = w$ with $v_0 = 0$ and $v_{j+1} = (w_j - \alpha v_j)/\beta$ for $j = 0, 1, 2, 3$; by induction $|v_j| \le \sqrt{2}\sum_{r=0}^{j-1} |w_r| \le 2\sqrt{2}\|w\|_2$, so $\|v\|_2 \le 4\sqrt{2}\|w\|_2 < 6\|w\|_2$. If $|\alpha| > |\beta|$, set $v_4 = 0$ and back-substitute identically to obtain $\|v\|_2 < 6\|w\|_2$. Since $y - v \in \ker F_{\alpha,\beta}$, the orthogonal projection $y'$ of $y$ onto $\ker F_{\alpha,\beta}$ satisfies $\|y'\|_2 \le \|y\|_2 \le 1$, $\operatorname{rank} D(y') \le 1$ (as $u D(y') = 0$), and $\|y - y'\|_2 \le \|v\|_2 < 6(\eta_1 + d) < 12\eta_1$ (using $d < d_0 < \eta_1$). By Lemma 2(3), $q(y') \ge 0$, and therefore
  $$q(y) = q(y') + \langle y - y', H y \rangle + \langle y', H(y - y') \rangle \ge -\|H\|_{\mathrm{op}}(\|y\|_2 + \|y'\|_2)\|y - y'\|_2 > -24 M \eta_1 = -\frac{24}{100}\epsilon > -\epsilon.$$
  Thus $\langle X | W_6 | X \rangle > 0$.

- **Case 2: $\sigma_2(D^{(2)}_X) \ge \eta_1$ and $\sigma_3(D^{(4)}_X) < \eta_2$.**
  Since $X^{(4)}_X$ is a column-submatrix of $D^{(4)}_X$, $\sigma_4(X^{(4)}_X) \le \sigma_3(X^{(4)}_X) \le \sigma_3(D^{(4)}_X) < \eta_2$. Let $\widetilde{X}_4 \in M_4(\mathbb{C})$ be the best rank-$\le 2$ approximation (truncated SVD) of $X^{(4)}_X$. Then $\|\widetilde{X}_4\|_{\mathrm{op}} \le \|X^{(4)}_X\|_{\mathrm{op}} \le \|X\|_{\mathrm{HS}} = 1$,
  $$\|X^{(4)}_X - \widetilde{X}_4\|_{\mathrm{HS}} = \sqrt{\sigma_3(X^{(4)}_X)^2 + \sigma_4(X^{(4)}_X)^2} < \sqrt{2}\,\eta_2,$$
  and $\|\widetilde{X}_4 - X'_4\|_{\mathrm{op}} \le \|\widetilde{X}_4 - X'_4\|_{\mathrm{HS}} < \sqrt{2}\,\eta_2 + d$. Letting $\widetilde{D}_2$ and $\widetilde{T}_2$ be the bottom two and top two rows of $\widetilde{X}_4$, Weyl's singular-value inequality and $\eta_2 < \eta_1/4$ give
  $$\sigma_2(\widetilde{D}_2) \ge \sigma_2(D^{(2)}_X) - \|D^{(2)}_X - \widetilde{D}_2\|_{\mathrm{op}} > \eta_1 - \sqrt{2}\,\eta_2 > \frac{\eta_1}{2} > 0.$$
  Since $\operatorname{rank}(\widetilde{X}_4) \le 2$ and $\operatorname{rank}(\widetilde{D}_2) = 2$, the matrix $L_1 := \widetilde{T}_2 \widetilde{D}_2^+ \in M_2(\mathbb{C})$ satisfies $\widetilde{T}_2 = L_1 \widetilde{D}_2$ and $\|L_1\|_{\mathrm{op}} \le \|\widetilde{T}_2\|_{\mathrm{op}}/\sigma_2(\widetilde{D}_2) < 2/\eta_1$. Setting $K_1 := [\,I_2 \;\; -L_1\,] \in M_{2 \times 4}(\mathbb{C})$, we have $K_1 \widetilde{X}_4 = 0$ and $\|K_1\|_{\mathrm{op}} = \|K_1^T\|_{\mathrm{op}} = \sqrt{1 + \|L_1\|_{\mathrm{op}}^2} < \sqrt{1 + 4\eta_1^{-2}}$, whence
  $$\|K_1 X'_4 K_1^T\|_{\mathrm{op}} = \|K_1(X'_4 - \widetilde{X}_4)K_1^T\|_{\mathrm{op}} < (1 + 4\eta_1^{-2})(\sqrt{2}\,\eta_2 + d).$$
  Using the nested antisymmetry identity $X'_4 - (X'_4)^T = 2\delta f(y) \begin{pmatrix} J & 0 \\ 0 & 0 \end{pmatrix}$, the antisymmetric part of $K_1 X'_4 K_1^T$ is identically
  $$\frac{1}{2}\Big(K_1 X'_4 K_1^T - (K_1 X'_4 K_1^T)^T\Big) = \frac{1}{2} K_1 \big(X'_4 - (X'_4)^T\big) K_1^T = \delta f(y) J.$$
  Since taking the antisymmetric part is nonexpansive in operator norm and $\|J\|_{\mathrm{op}} = 1$, using $\sqrt{2} < 3/2$ and our exact choices of $\eta_2, d_0$ gives
  $$\delta |f(y)| \le \|K_1 X'_4 K_1^T\|_{\mathrm{op}} < (1 + 4\eta_1^{-2})\left(\frac{3}{2}\eta_2 + d_0\right) < \delta \eta_1.$$
  Thus $|f(y)| < \eta_1$, so $q(y) \ge -3|f(y)|^2 > -3\eta_1^2 > -\epsilon$, yielding $\langle X | W_6 | X \rangle > 0$.

- **Case 3: $\sigma_3(D^{(4)}_X) \ge \eta_2$.**
  Since $\operatorname{rank}(X) \le 3$ and $\sigma_3(D^{(4)}_X) \ge \eta_2 > 0$, we have $\operatorname{rank}(D^{(4)}_X) = \operatorname{rank}(X) = 3$. Hence the top two rows $T_X := X[0:2, 0:6]$ satisfy $T_X = L_2 D^{(4)}_X$ with $L_2 := T_X (D^{(4)}_X)^+ \in M_{2 \times 4}(\mathbb{C})$ and $\|L_2\|_{\mathrm{op}} \le \|T_X\|_{\mathrm{op}}/\sigma_3(D^{(4)}_X) \le 1/\eta_2$. Putting $K_2 := [\,I_2 \;\; -L_2\,] \in M_{2 \times 6}(\mathbb{C})$ gives $K_2 X = 0$ and $\|K_2\|_{\mathrm{op}} = \|K_2^T\|_{\mathrm{op}} \le \sqrt{1 + \eta_2^{-2}}$, so
  $$\|K_2 X' K_2^T\|_{\mathrm{op}} = \|K_2(X' - X)K_2^T\|_{\mathrm{op}} \le (1 + \eta_2^{-2}) d < (1 + \eta_2^{-2}) d_0 < \delta \eta_1.$$
  By the $6 \times 6$ antisymmetry identity $X' - (X')^T = 2\delta f(y)(E_{01} - E_{10})$, the antisymmetric part of $K_2 X' K_2^T$ is again $\delta f(y) J$, whence $\delta |f(y)| \le \|K_2 X' K_2^T\|_{\mathrm{op}} < \delta \eta_1$. Therefore $|f(y)| < \eta_1$, so $q(y) \ge -3\eta_1^2 > -\epsilon$ and $\langle X | W_6 | X \rangle > 0$.

In all cases $\langle X | W_6 | X \rangle > 0$ for every unit vector $|X\rangle \in \mathbb{C}^6 \otimes \mathbb{C}^6$ of Schmidt rank $\le 3$. Hence $W_6$ is strictly $3$-block positive, and the map $\Phi_6(Z) := \operatorname{Tr}_A[(Z^T \otimes I_6) W_6]$ is $3$-positive. Because $\operatorname{Tr}(W_6 R_\delta) = -1/3 < 0$ while $R_\delta$ is PPT, $\Phi_6$ cannot be decomposable. This proves Theorem 2. $\blacksquare$

### Proof of Corollary 3 (Choi Decomposition along Arbitrary Local Directions)
Let $|u\rangle \in \mathbb{C}^6$ be any unit vector, and work in an orthonormal basis of the first subsystem whose first vector is $|u\rangle$. Partition $W_6 = \begin{pmatrix} A_u & B_u \\ B_u^\dagger & C_u \end{pmatrix}$ with $A_u = (\langle u | \otimes I_6) W_6 (|u\rangle \otimes I_6) \in M_6(\mathbb{C})$. For every nonzero $|b\rangle \in \mathbb{C}^6$, $\langle b | A_u | b \rangle = \langle u \otimes b | W_6 | u \otimes b \rangle > 0$ (since $|u \otimes b\rangle$ has Schmidt rank $1 \le 3$), so $A_u \succ 0$. Forming the Choi / Schur-complement decomposition
$$W_6 = L_u + \begin{pmatrix} 0 & 0 \\ 0 & Z_u \end{pmatrix}, \qquad L_u := \begin{pmatrix} A_u & B_u \\ B_u^\dagger & B_u^\dagger A_u^{-1} B_u \end{pmatrix} \succeq 0, \qquad Z_u := C_u - B_u^\dagger A_u^{-1} B_u \in M_{30}(\mathbb{C}),$$
for any vector $|x\rangle \in u^\perp \otimes \mathbb{C}^6 \cong \mathbb{C}^5 \otimes \mathbb{C}^6$ of Schmidt rank at most $2$, every vector $|\psi_b\rangle := |u\rangle \otimes |b\rangle + |x\rangle$ ($|b\rangle \in \mathbb{C}^6$) has Schmidt rank at most $3$ by subadditivity, so
$$\langle x | Z_u | x \rangle = \min_{|b\rangle \in \mathbb{C}^6} \langle \psi_b | W_6 | \psi_b \rangle \ge 0.$$
Thus $Z_u$ is $2$-block positive (equivalently, the Choi matrix of a $2$-positive map $M_5(\mathbb{C}) \to M_6(\mathbb{C})$). Letting $R_u$ denote the $30 \times 30$ principal submatrix of $R_\delta$ on $u^\perp \otimes \mathbb{C}^6$, $R_u$ is PPT and
$$\operatorname{Tr}(Z_u R_u) = \operatorname{Tr}(W_6 R_\delta) - \operatorname{Tr}(L_u R_\delta) = -\frac{1}{3} - \operatorname{Tr}(L_u R_\delta) \le -\frac{1}{3} < 0,$$
so $R_u \ne 0$ has $\operatorname{SN}(R_u) \ge 3$ and $Z_u$ is indecomposable. Finally, block Gaussian elimination shows $W_6$ is congruent to $A_u \oplus Z_u$; since $A_u \succ 0$ has signature $(0, 6)$ and $W_6$ has signature $(1, 35)$, Sylvester's Law of Inertia implies that $Z_u$ has exactly $1$ negative and $29$ positive eigenvalues. The identical argument applies to the second subsystem by swapping parties. $\blacksquare$

---

## 6. Independent Verification Summary

The self-contained script `verify_all.py` (executed with `python3 -I verify_all.py`, output captured verbatim in `verification_output.txt`) independently verifies every claim above in exact rational arithmetic (SymPy) and adversarial floating-point tests (NumPy/SciPy):
1. Exact rank $14$, exact trace $5410855913000000001107 / (9 \times 10^{12})$, exact $2 \otimes 4$ core projection $\tau$, and exact symbolic antisymmetry identities for $X'$ and $X'_4$.
2. Exact core quadratic form identities ($\sum_j h_j H_{jj} = -2/3$, SOS decomposition, and rank-$1$ bound $43/45 < 1$).
3. Exact block-diagonal decomposition of $R_0^\Gamma$ into $11$ diagonal blocks, exact rational $LDL^T$ proofs of $B_m - \frac{3}{20000} I \succ 0$ for all $11$ blocks, exact Frobenius–Weyl bound $141000123 / 10^{12} < 3/20000$, and direct exact rational $LDL^T$ certificates that all $36$ pivots of $R_\delta^\Gamma$ are strictly positive (both at $\delta = 1/(2 \times 10^6)$ and at $\delta = 1/2000$).
4. Exact rational verification of all quantitative inequalities in Cases 1, 2, 3 for $W_6$, exact rational detection $\operatorname{Tr}(W_6 R_\delta) = -1/3$, and exact rational Sylvester inertia $(1\text{ neg}, 35\text{ pos})$.
5. Adversarial BFGS minimization confirming a strictly positive $4$th-singular-value floor on $\mathcal{R}_\delta \cap \{q(y) \le -0.05\}$, $1{,}000$ sampled range vectors, Choi-decomposition checks on $5$ random Haar directions plus exact rational SymPy verification at $|u\rangle = |0\rangle$, and negative controls ($\delta = 0$ explicit rank-$2$ counterexample with $q(y) = -220 < 0$ whose rank jumps to $6$ once $\delta > 0$; maximally entangled state $\Phi_6$ failing PPT with $-1/6$).
