# Reducing arbitrary supports and angles to independent linear labels

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Let $V$ be the original logical index space $Z/A$ over $E$ in [the multivariable phase theorem](differences.md), of **binary** dimension $K$. Suppose a subcode of dimension $2^k$ admits all individual logical T addresses in one encoding by the allowed diagonal products, with arbitrary angles. Its support in the original coset basis may be any set. Put $r=K-k$. Dimensions and logarithms below are binary unless specified otherwise. We use the separated projections and the quadratic estimate of [the rank lemma](rank.md).

**Reduction.** There are a binary subspace $W'\subseteq V$, a set $0\in S'\subseteq W'$ and at least $k-840000r$ independent binary linear forms $\ell_i$ on $W'$ such that
$$
         \operatorname{codim}_V W'\le840001r, \qquad
         |S'|\ge 2^{k-840000r},\qquad |S'|/|W'|\ge 2^{-840001r}.
                                                               \tag{1}
$$
For each retained index there is an exponent $F'_i:V\to\mathbf Z/16$ with $F'_i(0)=0$, additive degree at most four, and the same mixed-character vanishings as in Section 3 of [differences.md](differences.md). It is even on $W'$. There, $G'_i=F'_i/2\bmod8$ satisfies
$$
      G'_i\bmod2=\ell_i\quad\text{on }W',\qquad
      G'_i=\ell_i\quad\text{in }\mathbf Z/8\text{ on }S'.        \tag{2}
$$
Only the equality on the set uses the integer representatives zero and one of the linear forms. The [final argument](cubic.md) uses (1)–(2).

## 1. One representative per output

For each binary label $b\in\mathbf F_2^k$, take the corresponding joint eigenvector in the subcode and select one original logical coset in its support. The diagonal gates are constant with the prescribed eigenvalues on all physical strings having nonzero amplitude in this vector. A nonzero coefficient of an original coset state gives nonzero amplitude throughout that coset, by disjointness of cosets and the CSS form. The selected cosets are distinct since the eigenvalue tuples are distinct. Translate the inputs by a representative of the selected all-zero coset and divide each gate by its phase there. Each normalized product is one on $A$. This translation preserves the ranges of the local functions.

Choose an $E$-linear section $V\to Z$. Apply [the multivariable phase theorem](differences.md) and restrict its exponents to the section, giving $F_i:V\to\mathbf Z/16$ for $1\le i\le k$. The scalar projections still apply since the section is linear over $E$. For the translated set $S\subseteq V$ of the selected indices we have $0\in S$, $|S|=2^k$, and
$$
                         F_i(x_b)=2b_i \pmod {16}
                         \qquad(x_b\in S).
$$
In particular this step needs no invariance of the gates on unselected cosets.

Write $\Delta_h f(x)=f(x+h)-f(x)$. Since $\Delta_h^2=-2\Delta_h$ on a binary space and five differences of $F_i$ vanish, $8\Delta_h\Delta_uF_i=0$. Thus $F_i\bmod2$ is linear. Let $W\subseteq V$ be the common kernel of these linear forms, with $c=\operatorname{codim}_V W\le r$ because $S\subseteq W$. On $W$ set
$$
            G_i=F_i/2\bmod8,\qquad g_i=G_i\bmod2 .
$$
The identity $4\Delta_h\Delta_u\Delta_v G_i=0$ shows that $g_i$ is quadratic or lower. Put $H_i(h,u)=\Delta_h\Delta_u g_i(0)$, an alternating bilinear form on $W$. The map $g=(g_i)$ on $S$ is a bijection onto all $k$-bit labels. In particular, for uniform input in any nonempty subset of $S$, the entropy of the output equals the logarithm of that subset's size.

## 2. Four translates give a rank estimate for the signs

Fix $h,u\in W$, put $t=H(h,u)=(H_i(h,u))_i$ and define
$$
      S_{h,u}=S\cap(S+h)\cap(S+u)\cap(S+h+u),\qquad
      \beta=|S_{h,u}|/|W|.
$$
Assume first that $\beta>0$. For each $i$ with $t_i=1$ put $D_i(x)=\Delta_h\Delta_u G_i(x)$ modulo eight on $W$. This function has additive degree at most two and is odd everywhere. Its reduction modulo four is $1-2p_i(x)$ for a binary affine form $p_i$. Indeed its second differences are all multiples of four since its third differences vanish and $\Delta_y^2=-2\Delta_y$. On $S_{h,u}$ it equals the ordinary integer
$$
               g_i(x+h+u)-g_i(x+h)-g_i(x+u)+g_i(x)
$$
modulo eight. This integer belongs to $[-2,2]$ and is odd, so it is precisely $1-2p_i(x)$.

This gives a binary polynomial vanishing on $S_{h,u}$. It is defined by
$$
                   q_i(x)=\frac{D_i(x)-1+2p_i(x)}4\bmod2 .
$$
Use integer values zero and one for $p_i$ in this expression. Its numerator has additive degree at most two modulo eight, since an integer lift of an affine binary form has third differences divisible by four. Thus $q_i$ has degree at most two. Writing $p_i^0$ for the linear part, its binary polarization at $v,w\in W$ is
$$
           \frac{\Delta_h\Delta_u\Delta_v\Delta_w F_i(0)}8
                   +p_i^0(v)p_i^0(w).                           \tag{3}
$$
The fourfold difference of $F_i$ divided by eight is binary multilinear on all $V$. Its extension vanishes on the two separated projection spaces in the last two arguments, for arbitrary $h,u$, by [Section 3 of the difference theorem](differences.md). Indeed for a binary multilinear map the separate scalar character projections are its restrictions to the corresponding summands after extension of scalars. Division by eight here identifies $8\mathcal O_4$ additively with $E$.

We can therefore use the [rank lemma](rank.md) on $W$ with (3) and the common zero set $S_{h,u}$. For the joint rank $P$ of the $p_i^0$ with $t_i=1$ this gives
$$
                     P\le1500\log_2(1/\beta)+300c .              \tag{4}
$$
The empty family has $P=0$.

## 3. Entropy and the analytic rank of $H$

Keep a largest subset $Y\subseteq S_{h,u}$ with the values of all these $p_i$ fixed. It has size at least $\beta|W|2^{-P}$. For uniform $x\in Y$ consider the four random vectors
$$
                g(x),\quad g(x+h),\quad g(x+u),\quad g(x+h+u).
$$
Each separately has entropy $\log_2|Y|$, by the bijection on $S$. For a coordinate with $t_i=1$ the integer signed sum of its four bits is fixed at $+1$ or $-1$. Complement the two negatively signed bits. The resulting bits sum to three or one, respectively. Their marginal entropies therefore sum to at most $4h_2(1/4)$ by concavity of the binary entropy $h_2$. Complementation leaves each entropy unchanged. The other coordinates contribute at most four each. By subadditivity of entropy within each vector,
$$
     d_0 |t|\le k-\log_2|Y|\le\log_2(1/\beta)+P,\qquad
                  d_0=1-h_2(1/4).                               \tag{5}
$$
Here $|t|$ is Hamming weight, and $\dim W\ge k$ gives the last inequality. Set $\gamma=d_0/1501$. From (4)–(5), including now $\beta=0$,
$$
                  \beta\le 2^{300c/1501}\, 2^{-\gamma |H(h,u)|}.  \tag{6}
$$

Average over independent uniform $h,u\in W$. The left side has average at least $(|S|/|W|)^4\ge2^{-4r}$. Indeed, fixing $h$ and averaging over $u$ gives the squared density of $S\cap(S+h)$, and the average of these densities over $h$ is $(|S|/|W|)^2$.

For fixed $h$, the random value $H(h,u)$ is uniform on a binary subspace of dimension $t_h=\operatorname{rank} H(h,\cdot)$. Choose $t_h$ coordinates forming an information set. Their bits are independent uniform, so
$$
     \mathbf E_u 2^{-\gamma |H(h,u)|}
                 \le \left(\frac{1+2^{-\gamma}}2\right)^{t_h}
                 = 2^{-\eta t_h},\qquad
            \eta=-\log_2\left(\frac{1+2^{-\gamma}}2\right).
$$
By concavity of $z^\eta$ on $[0,1]$, the average over $h$ is at most $(\mathbf E_h 2^{-t_h})^\eta$. Thus the trilinear form
$$
                      T(h,u,b)= b\cdot H(h,u)
$$
has binary analytic rank
$$
   \operatorname{AR}_2(T)=-\log_2\Pr_{h,u}[H(h,u)=0]
      =-\log_2\mathbf E_h 2^{-t_h}
      \le\frac{4r+300c/1501}{\eta}\le70000r .                    \tag{7}
$$
For the numerical bound use $d_0=\tfrac34\log_2 3-1>3/16$ by $3^{12}>2^{19}$. The derivative of $-\log_2((1+2^{-z})/2)$ is $1/(1+2^z)>49/100$ for $0\le z\le 1/100$, which contains $[0,\gamma]$. Hence $\eta>(49/100)(3/16)/1501$, and $c\le r$ gives (7).

## 4. A binary trilinear rank estimate

For any binary trilinear form $T$ we use
$$
                       \operatorname{SR}_2(T)\le12\operatorname{AR}_2(T).
                                                                    \tag{8}
$$
Here the slice rank is the minimum number of summands each a linear form in one argument times a bilinear form in the other two, with all coefficients over the indicated field. Over a finite field of size $q$, the analytic rank is $-\log_q$ of the probability that two independent uniform arguments make the form zero for all values of the third. Equivalently it is $-\log_q\mathbf E_h q^{-s(h)}$, where $s(h)$ is the matrix rank in the last two slots after fixing the first argument.

The field restriction in [Cohen and Moshkovitz, *Structure vs. Randomness for Bilinear Maps*, Theorem 3.1, page 9](https://arxiv.org/pdf/2102.04657#page=9) matters here. Their first inequality gives $\operatorname{SR}_2\le3\operatorname{GR}$ over the perfect field $\mathbf F_2$. The geometric rank $\operatorname{GR}$ is computed over the algebraic closure, unchanged on extension to $\mathbf F_4$. Use [their Proposition 4.1 on page 12](https://arxiv.org/pdf/2102.04657#page=12) over $\mathbf F_4$, obtaining $\operatorname{GR}\le2\operatorname{AR}_4$.

To compare the analytic ranks, fix a binary basis $1,\omega$ of $\mathbf F_4$. For two independent uniform binary vectors $h,u$ the matrix at $h+\omega u$ has rank at most $s(h)+s(u)$ over $\mathbf F_4$. Thus
$$
           4^{-\operatorname{AR}_4(T)}
                   \ge (\mathbf E_h 4^{-s(h)})^2
                   \ge (\mathbf E_h 2^{-s(h)})^4
                   =2^{-4\operatorname{AR}_2(T)} .
$$
This proves (8), with the slice decomposition over the binary field.

## 5. The affine slice and the retained exponents

By (7)–(8), take a binary slice decomposition with at most $840000r$ summands. Say $s$ summands have their linear form in $h$ or $u$, and $t$ in $b$. Let $W'\subseteq W$ be the common kernel of the first $s$ linear forms, using the same subspace in both slots. Then $\operatorname{codim}_W W'\le s$. The restrictions of $H_i$ to $W'\times W'$ span a space of dimension at most $t$ by the remaining slices. Choose a set $J_0$ of at most $t$ indices giving a basis of this space.

Take a coset of $W'$ containing at least $2^{k-s}$ members of $S$. Among these members fix the values of $g_j$ for $j\in J_0$ by keeping a largest simultaneous fiber. Take one of its elements $x_0$ and translate the fiber by $x_0$, obtaining $S'\subseteq W'$ containing zero, of size at least $2^{k-s-t}$. This gives all of (1).

For each $i\notin J_0$ write the restricted $H_i$ as a binary combination of the restricted $H_j$, with coefficients $a_{ij}$ for $j\in J_0$. Use these coefficients as integers zero or one. On all $V$ define
$$
  F'_i(x)=(-1)^{g_i(x_0)}
     \left[F_i(x+x_0)-F_i(x_0)
        +\sum_{j\in J_0}a_{ij}\big(F_j(x+x_0)-F_j(x_0)\big)\right]
                                                      \pmod {16}.
$$
Translations preserve additive degree and the indicated mixed vanishings. Indeed each translated difference is the original one plus a difference with one extra argument fixed at $x_0$, and the other two separated arguments suffice in both terms. Each $F'_i$ is even on $W'$. By cancellation of the restricted polarizations, $G'_i\bmod2$ is a linear form $\ell_i$ there. On $S'$ all the terms with $j\in J_0$ are zero after subtraction. The chosen sign makes the remaining $G'_i$ equal to the bit $g_i(x+x_0)\mathbin{\oplus}g_i(x_0)$ as an integer modulo eight, proving (2).

Finally these tuples of $\ell_i$ are distinct for all $x\in S'$ because the original labels are distinct and all the deleted coordinates were fixed. The joint rank of the linear forms on $W'$ is at least $\log_2|S'|\ge k-840000r$. Retaining an independent set proves the reduction.

OpenAI Codex assisted with source review, proof development and verification.
