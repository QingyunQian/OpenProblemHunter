# A uniform loss of logical dimension for fully T-addressed subcodes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Let the original code, the local phases and the subcode $\mathcal D$ be as in [subcodes.md](https://github.com/QingyunQian/OpenProblemHunter/blob/8d451c4ae4629064561a9f01ac19d64c5e5b88a2/problems/quantum-information/PC-090433-local-phase-obstruction/subcodes.md). In particular the support of $\mathcal D$ in the original coset basis is an affine binary space of codimension $c$, and the individual T addresses preserve $\mathcal D$ in one common encoding. This support condition includes every stabilizer subcode. Write $K_{\rm log}$ for the original logical qubit count and $k$ for that of $\mathcal D$. The field $E$ has order $2^a$, and $m_i=2\nu(M+2i)$ for $1\le i\le8$.

**Theorem.** For sufficiently large tower members with $M\ge257$ and $\nu\ge4$,
$$
             k\le (1-\rho)K_{\rm log},\qquad
             \rho=\left(\frac23\right)^8
                          \left(1-\frac{3}{2}\frac{184}{2072}\right)>\frac1{30}.
                                                                    \tag{1}
$$
The bound is uniform in the size of the chosen coefficient field and applies to arbitrary bounded-range physical diagonal phases, with no restriction on the angles. It does not exclude a subcode of positive rate.

For **integer powers of physical T** on local parities there is a shorter proof, which only needs Sections 1 and 2 below. The arbitrary-angle proof uses the [multivariable difference theorem](differences.md) and a second-order calculation to accommodate the possibility that the physical phase takes sixteenth-root values outside the subcode.

## 1. Supported strings and separated subspaces

Translate by a cocycle representing any supported logical index, and normalize each gate by its phase there. We use $Z$ and $A$ for the full $E$-spaces of cocycles and coboundaries. Let $W\subseteq Z$ be the inverse image of the translated support in $Z/A$. It is a binary subspace of codimension $c$ containing $A$. The translated local functions keep their supports. Each gate is constant on each supported coset by diagonality and preservation of the subcode. In particular its normalized phase is one on $A$. On $W$ its values are one and a primitive eighth root $\exp(\pm 2\pi i/8)$. Invert a gate if necessary so the nontrivial value has positive sign, and denote the binary selector of this value by $g:W\to\mathbf F_2$. Thus $g(0)=0$. The joint tuples of selectors must number at least $2^k$, by the distinct joint eigenvalue tuples of the individual logical T gates. These support and spectrum arguments are given in [subcodes.md](https://github.com/QingyunQian/OpenProblemHunter/blob/8d451c4ae4629064561a9f01ac19d64c5e5b88a2/problems/quantum-information/PC-090433-local-phase-obstruction/subcodes.md) and require no special choice of logical basis.

For a **binary** space $U$ write $U_E=U\otimes_{\mathbf F_2}E$. The original scalar action of $E^\times$ on $Z$ gives a splitting
$$
                  Z_E=\bigoplus_{j\in\mathbf Z/a} V_j,\qquad
        \lambda\text{ acts on }V_j\text{ by }\lambda^{2^j}.
$$
Each $V_j$ has dimension $\dim_E Z$ over $E$. This follows in one original field coordinate from the independent maps $z\mapsto z^{2^j}$, or by diagonalizing the scalar action after scalar extension. For $A_E$ the same splitting holds with dimension $\dim_E A$ per index. Let $\Phi$ be the semilinear automorphism of $Z_E$ squaring the extension coefficients in a binary basis. It preserves the extended spaces of all binary subspaces and sends $V_j$ to $V_{j+1}$. Write $V_S=\bigoplus_{j\in S}V_j$.

We need a large collection of indices whose three shifts do not cluster on any axis. Put
$$
     J=\left\lfloor\frac{m_6}{3}\right\rfloor,\qquad
     G_i=\max(J+1,m_i-2J),\qquad w_i=m_i-G_i-\nu-3 .
$$
For $\epsilon\in\{0,1\}$ the points $0,J,2J+\epsilon$ modulo $m_i$ are distinct and their largest cyclic gap is at most $G_i$. Thus their smallest containing arc has length at least $m_i-G_i$, measured in steps. Write $\delta_i=2/3-w_i/m_i\ge0$, as the largest gap is at least $m_i/3$. Since $m_i-m_6=4\nu(i-6)$ and $m_6/3-1<J\le m_6/3$, we have
$$
       G_i-\frac{m_i}3\le 2+\frac{4\nu}3
                         \big((6-i)_++2(i-6)_+\big).
$$
Here $x_+=\max(x,0)$. The terms in parentheses sum to $15+2\cdot3=21$. Hence
$$
         \sum_i\delta_i\le\frac{36\nu+40}{m_1}\le\frac{184}{2072},
         \qquad
         \prod_i\frac{w_i}{m_i}
           \ge\left(\frac23\right)^8\left(1-\frac32\sum_i\delta_i\right)
           \ge\rho .
$$

Choose $R\subset\mathbf Z/a$ by intersecting the inverse images of cyclic intervals of $w_i$ consecutive residues in the eight groups modulo $m_i$. There is a choice for which $|R|/a\ge\prod_i w_i/m_i\ge\rho$, by choosing the eight starting points independently uniformly and taking the expected size. Use the enlargements
$$
                    R'=R\cup(R-1),\qquad R''=R'\cup(R-2).
$$
For either $\epsilon=0,1$, take any three indices in
$$
                        R'',\quad R''+J,\quad R''+2J+\epsilon,
                                                                    \tag{2}
$$
one in each set. On each axis at least one pair has cyclic distance at least $\nu+2$. Indeed otherwise the three projected indices lie in an arc of length $\nu+1$ in steps. For this last fact, lift the other two relative to the first to offsets in $[-(\nu+1),\nu+1]$. Since $m_i>3(\nu+1)$, they too must be at ordinary distance at most $\nu+1$. But $R''$ projects inside an arc of length $w_i+1$ in steps. Subtracting that arc from the putative common arc would place $0,J,2J+\epsilon$ in an arc of length at most $w_i+\nu+2<m_i-G_i$. This proves the separation assertion.

We will find a **common** subspace $D\subseteq W_E\cap V_R$ of dimension at least $|R|\dim_E Z-c$ with the following property. Each $g$ is a function of binary linear forms on $W$ whose scalar extensions vanish on $D$ and $A_E$. To see why this suffices, take the common kernel $N\subseteq W$ of all those binary forms. Its extension contains $A_E+D$, so
$$
\begin{aligned}
    \dim_{\mathbf F_2} N
       &\ge \dim_{\mathbf F_2} A+|R|(\dim_E Z-\dim_E A)-c\\
       &=\dim_{\mathbf F_2} A+\frac{|R|}{a}K_{\rm log}-c .
\end{aligned}
$$
Every tuple of phases is constant on each coset of $N$ in $W$. Hence
$$
            k\le\dim_{\mathbf F_2} W-\dim_{\mathbf F_2} N
                   \le (1-|R|/a)K_{\rm log}.
$$
This gives (1).

## 2. Short proof for physical T on parities

On $Z$ each exponent modulo eight is a sum of integer multiples of local binary parities. Translation of the physical input changes the coefficients by signs after normalization. Thus $g$ is binary linear on $W$. Its physical exponent has third difference at zero equal to four times the local trilinear form that sums $p(x)p(y)p(z)$ over odd-coefficient parities $p$. This follows by expanding a parity on the three inputs. The form vanishes on $A^3$ and equals $g^{\otimes3}$ on $W^3$.

By the [multilinear theorem](https://github.com/QingyunQian/OpenProblemHunter/blob/8d451c4ae4629064561a9f01ac19d64c5e5b88a2/problems/quantum-information/PC-090433-local-phase-obstruction/multi/README.md), this trilinear form vanishes after scalar extension on $V_R\times V_{R+J}\times V_{R+2J}$. Its restriction to the three individual eigenspaces is the corresponding Frobenius component on cocycles, and (2) gives the required separation. Vanishing on all coboundary tuples suffices for that theorem. For $x\in W_E\cap V_R$ use $x,\Phi^Jx,\Phi^{2J}x$ as arguments. We obtain $g_E(x)^{1+2^J+2^{2J}}=0$, so $g_E(x)=0$. Take $D=W_E\cap V_R$, whose dimension is at least $|R|\dim_E Z-c$. This completes the shorter proof.

## 3. The order-four difference and quadratic selectors

For general local diagonal gates, by [differences.md](differences.md) the exponent $F$ on $Z$ has values modulo sixteen and satisfies $D_5 F=0$. Its mixed differences $D_tF$ for $t=3,4$ vanish after projecting their first three arguments to the three scalar characters given by the powers of two with indices as in (2). Indeed in the exclusion test of [Section 1 of differences.md](differences.md), lists representing these three powers and having combined length at most four must have each original index zero or one step behind the respective final index. A separated pair in (2) therefore retains distance at least $\nu+1$ on its axis. The other argument, if present, is unrestricted by Fourier inversion.

On $W$ the exponent satisfies $F=2g$ modulo sixteen. All differences $D_t$ here are based at zero. From $X_x^2=-2X_x$ for the translation difference operators one has
$$
                       4D_3F=0,\qquad 2D_4F=0
$$
by repeating directions up to five inputs. Consequently $D_3g=0$ modulo two on $W$ and $g$ is a binary polynomial of degree at most two. Indeed higher differences also vanish modulo two, and on binary basis vectors the differences give the square-free coefficients.

The alternating bilinear polarization of $g$ has rank at most two. Otherwise there are four coordinates in a symplectic basis for which the restriction is $x_1x_2+x_3x_4$ plus a linear form over the binary field. Such a basis is obtained by choosing a pair of vectors pairing to one and passing to their orthogonal complement successively. In the integer multilinear representative for $g$ modulo four the coefficient of $x_1x_2x_3x_4$ would be $-2$. Indeed binary addition is ordinary summation minus twice the sum of pair products modulo four, and the only pair contributing to this coefficient consists of the two quadratics. This contradicts $D_4F\in8\mathbf Z/16$ on these four directions.

For a genuinely quadratic $g$ we therefore have $g=uv+l$ over the binary field, with $u,v$ independent linear forms and $l$ linear. The three forms vanish on $A$, since $g$ is constant on its cosets. In fact invariance of $g$ under $a\in A$ gives $u(a)v+v(a)u=0$ in its linear part, and then $l(a)=0$. Put $\mathcal L=l+\langle u,v\rangle$ in the space of binary forms. On $W$ the binary four-linear form $D_4 F/8$ equals
$$
                                  \sum_{b\in\mathcal L} b^{\otimes4}.
                                                                    \tag{3}
$$
To verify this let $\chi_b=(-1)^b$. As integers,
$$
         2g=1-\tfrac12(\chi_l+\chi_{l+u}+\chi_{l+v}-\chi_{l+u+v}).
$$
The fourth difference of $\chi_b$ at zero is $16$ times the product of its four binary values of $b$. This proves (3). For a linear selector use $u=v=0$, $l=g$ in the character identity with its four indicated terms counted with multiplicity.

On the whole $Z$ the fourth difference divided by eight is binary multilinear since the fifth difference vanishes. Its scalar extension vanishes with first three arguments in the spaces corresponding to (2) by the preceding mixed projection argument. Take $x\in W_E\cap V_{R''}$ and use $x,\Phi^Jx,\Phi^{2J+\epsilon}x$ in the first three slots of (3). Thus
$$
                   \sum_{b\in\mathcal L} b_E(x)^{1+2^J+2^{2J+\epsilon}}\,
                                           b_E=0\qquad(\epsilon=0,1).
$$
For independent $l,u,v$ the sole relation up to scale among the four forms in $\mathcal L$ is their sum. If $l$ is in the span of $u,v$, one form is zero and the three others again have just their sum as a relation. Thus for each $\epsilon$ the nonzero forms have equal displayed powers of their evaluations. If any evaluation is zero, all evaluations of the nonzero forms are zero. Otherwise divide the equalities for $\epsilon=1$ by those for $\epsilon=0$. The exponent difference is $2^{2J}$, so the evaluations themselves are equal. In the case with a zero form the three nonzero forms also sum to zero, hence their common evaluation must be zero. In all cases
$$
                   u_E(x)=v_E(x)=0\qquad(x\in W_E\cap V_{R''}).       \tag{4}
$$
The same vanishing holds on $W_E\cap V_{R''+s}$ for every shift $s$ by Frobenius. The remaining linear term $l$ will be treated in Section 5.

## 4. A common second-order lift

The third difference on the whole $Z$ need not be trilinear modulo sixteen. We construct a simultaneous lift of the test vectors before using that difference.

Use the group algebra $\mathcal O_4[Z]$ of the additive group of $Z$, with element $[x]_{\rm g}$ for $x\in Z$. To avoid ambiguity, $[\lambda]$ without subscript continues to denote the multiplicative scalar lift in the coefficient ring. Write $I$ for the augmentation ideal, generated by $X_x=[x]_{\rm g}-1$. Let $I(W)$ be the augmentation ideal inside $\mathcal O_4[W]$. The identities for translation differences are identities of these elements. We have natural identifications
$$
                 I/I^2=Z_E,\qquad I^2/I^3=\operatorname{Sym}^2 Z_E .
                                                                    \tag{5}
$$
Indeed for a binary basis $(z_i)$ of $Z$ the square-free products of the $X_{z_i}$, including $1$, form a basis over $\mathcal O_4$ by triangular change from the group basis. In $I^p$ the coefficient of the product on a nonempty set $S$ ranges over the multiples of $2^{\max(p-|S|,0)}$ because $X_{z_i}^2=-2X_{z_i}$. This proves the two assertions with $X_x$ giving $x$ in degree one and multiplication giving the symmetric square in degree two. The analogous identifications hold for $W$ and are compatible with inclusion. Both quotients in (5) have coefficients in the residue field $E$.

For $j\in\mathbf Z/a$ define
$$
       P_j(x)=Q^{-1}\sum_{\lambda\in E^\times}[\lambda]^{-2^j}X_{\lambda x},
            \qquad \mathfrak J_S=(P_j(x):j\in S,\ x\in Z).
$$
The latter is the ideal generated in the group algebra. The images of the $P_j(x)$ span $V_j$ in $I/I^2$ since the defining sum is precisely the projector for that character there.

**Lift claim.** There is a subspace $D\subset W_E\cap V_R$, independent of the gates, of dimension at least $|R|\dim_E Z-c$, such that each $x\in D$ has a representative
$$
                       P\in I(W)\cap(\mathfrak J_{R'}+I^3)
                             \quad\text{with symbol }x\in I/I^2.       \tag{6}
$$
The same holds for $\Phi^s D$ with $R'+s$ in place of $R'$ for every shift $s$.

To prove this start with $x\in W_E\cap V_R$. Lift it once by $P\in I(W)$ and once by $Y$ in the $\mathcal O_4$-linear span of the $P_j(z)$ for $j\in R$. The difference is in $I^2$. Use its symbol in
$$
      \mathcal Q=\frac{\operatorname{Sym}^2 Z_E}
                   {\operatorname{Sym}^2 W_E+V_{R'}Z_E},
$$
where juxtaposition in the denominator means products inside the symmetric algebra. This defines an $E$-linear obstruction on $W_E\cap V_R$. A change of the first lift has degree-two symbol in $\operatorname{Sym}^2 W_E$ by (5). A change of the second lift with zero degree-one symbol splits into the individual characters $2^j$ for $j\in R$, each with zero degree-one symbol since those spaces are independent. In degree two the only way to obtain the character $2^j$ is to multiply two vectors from $V_{j-1}$. In fact $2^u+2^v\equiv2^j\bmod Q$ forces $u=v=j-1$ cyclically, by binary addition and $a>2$. These symbols lie in $V_{R'} Z_E$. Independence of choices and linearity now follow by adding lifts and multiplying them by lifted scalars.

The image in $\mathcal Q$ consists of classes of squares. For verification, use the $\mathcal O_4$-linear map with residue-field target
$$
             \Psi:I\longrightarrow Z_E\otimes Z_E,\qquad
                           X_z\longmapsto z\otimes z.
$$
The $X_z$ for nonzero $z$ form a basis of $I$ over $\mathcal O_4$. The map kills $I^3$ because the indicated quadratic function of $z$ has zero third and higher differences modulo two. On $I^2/I^3$ it sends $vw$ to $v\otimes w+w\otimes v$. Its kernel there is the subspace of squares, by expansion in a basis. The image of $P$ is in $W_E\otimes W_E$. The image of $Y$ lies in $V_{R'}\otimes V_{R'}$ by the same two-character calculation, since $\Psi$ respects the original scalar action. Project both factors modulo $V_{R'}$. The symmetrized image of the difference then belongs to the tensor square of the projected $W_E$. In a basis extending a basis of that projected subspace, all mixed coefficients involving any other basis vector are therefore zero. Modulo its symmetric square there are only square terms left. This proves the assertion about $\mathcal Q$.

Put $r_R=\dim_E((W_E+V_R)/W_E)$. The space of square classes in $\mathcal Q$ has dimension at most $\dim_E(Z_E/(W_E+V_{R'}))\le c-r_R$. Indeed squares of a basis modulo $W_E+V_{R'}$ suffice in characteristic two. The original intersection has dimension $|R|\dim_E Z-r_R$. Its kernel under the obstruction therefore has dimension at least $|R|\dim_E Z-c$. Take this kernel as $D$. When the obstruction is zero, the $\operatorname{Sym}^2 W_E$ part can be removed by adjusting $P$ in $I(W)^2$, and every product in $V_{R'}Z_E$ is realized by an element of $\mathfrak J_{R'}\cap I^2$ by multiplying a lifted first factor by an arbitrary lifted second factor. This proves (6).

The lift for a shifted index set follows by applying the coefficient Frobenius $s$ times, keeping the group basis fixed. It acts as $\Phi^s$ on first symbols and sends $P_j(z)$ to $P_{j+s}(z)$. The coefficient automorphism can be seen directly from the monic presentation in [Section 5 of the local relation proof](https://github.com/QingyunQian/OpenProblemHunter/blob/8d451c4ae4629064561a9f01ac19d64c5e5b88a2/problems/quantum-information/PC-090433-local-phase-obstruction/polynomial.md). Lift the squared residue of the polynomial generator to the unique root with this residue by successive binary corrections, using separability of the residue polynomial. Substitution defines an endomorphism invertible modulo two and hence invertible in the free module modulo sixteen. It carries multiplicative lifts to the lifts of their squares by uniqueness.

## 5. Recovering the linear term at arbitrary angles

Extend $F$ linearly to a functional on $\mathcal O_4[Z]$ by evaluation on group basis elements. This functional kills $I^5$ by the additive degree bound. It also kills
$$
                     \mathfrak J_{R'}\mathfrak J_{R'+J}\mathfrak J_{R'+2J}.
$$
Indeed triple products of the generating $P_j(z)$, times arbitrary products of the $X_v$, evaluate to the mixed projections of the corresponding differences from Section 3. Those projections are zero by (2) and $R'\subset R''$. The indicated multipliers, including the empty product, span the group algebra.

Take $x\in D$ and lift $x_s=\Phi^s x$ by (6) to $P_s\in I(W)$ with the corresponding ideal property, for $s\in\{0,J,2J\}$. Then
$$
                                F(P_0P_JP_{2J})=0 .
$$
The product of the three ideal terms is in the annihilated ideal product, and any term involving one of the $I^3$ errors is in $I^5$.

We check that the possible quadratic part of $g$ makes no contribution to this equation. For a binary-valued function $b$ on $W$ vanishing at zero let $s_b(P)$ be its $\mathcal O_4$-linear evaluation on $P\in I(W)$ using the integer values zero and one. If $b$ is linear, $s_b(P_s)\bmod2=b_E(x_s)$. We claim
$$
                           s_{uv}(P_s)=0\pmod2 .                    \tag{7}
$$
By (4) and its shifts, $u_E,v_E$ on $W_E$ can be extended to linear forms on $Z_E$ vanishing on $V_{R''+s}$. Pair their tensor with $\Psi(P_s)$. This gives exactly $s_{uv}(P_s)\bmod2$. The $I^3$ error maps to zero. For each generating $P_j(z)$ with $j\in R'+s$, the image under $\Psi$ lies in $V_{j-1}\otimes V_{j-1}$, hence in $V_{R''+s}\otimes V_{R''+s}$. Products of this generator with $I$ map to symmetrized tensors with one factor in $V_j\subset V_{R''+s}$ by (5). These terms account for the entire ideal, proving (7).

In the four-term character identity of Section 3 use the ordered list $\mathcal L=(l,l+u,l+v,l+u+v)$, with signs $\epsilon_b=(+1,+1,+1,-1)$ respectively. For linear $g$ take $u=v=0$ and keep the repetitions. Each character defines a multiplicative functional on the group algebra of $W$, and its evaluation on $I(W)$ is $-2s_b$. Hence
$$
          F(P_0P_JP_{2J})=4\sum_{b\in\mathcal L}
                                  \epsilon_b\prod_{s=0,J,2J}s_b(P_s)
                                      \pmod {16}.                  \tag{8}
$$
This identity uses no division in the coefficient ring. It follows on products of the $X_w$ by taking three differences of the integer character identity, and then by linearity in each input.

By (4), $s_b(P_s)-s_l(P_s)$ is even for every $b,s$. Also the exact integer identity $\sum_b\epsilon_b b=2g$ gives
$$
         \sum_b\epsilon_b(s_b(P_s)-s_l(P_s))
              =2(s_g(P_s)-s_l(P_s))=0\pmod4
$$
by (7), since $g-l=uv$ modulo two. Expand the products in (8) about the three $s_l(P_s)$ modulo four. Terms with two or more differences vanish, and the single-difference terms vanish after summing with signs. The remaining term in (8) is therefore $8\prod_{s=0,J,2J}l_E(x_s)$ in $\mathcal O_4$, using the additive identification of $E$ with $8\mathcal O_4$. As $F(P_0P_JP_{2J})=0$, we conclude
$$
                            l_E(x)^{1+2^J+2^{2J}}=0 .
$$
This holds for all $x\in D$. Combined with (4) it proves the common-kernel claim of Section 1 for $l,u,v$ for every address and establishes (1).

OpenAI Codex assisted with research, proof development and verification.
