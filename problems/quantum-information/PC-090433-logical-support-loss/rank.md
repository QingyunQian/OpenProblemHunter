# A projection and rank estimate for arbitrary sets of labels


Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver


Let $V$ be the parent code's logical index space, of binary dimension $K$, over the field $E$ of order $2^a$. Use the tower and parameter assumptions of [the main statement](README.md). On the extension $V_E=V\otimes_{\mathbf F_2}E$, multiplication on the original space by $\lambda\in E^\times$ acts on the first factor. Denote its simultaneous eigenspace for the character $\lambda^{2^j}$ by $V_j$, with $j$ cyclic modulo $a$. For a set of indices $R$ put $V_R=\bigoplus_{j\in R}V_j$.

These $a$ eigenspaces split $V_E$ as a direct sum. In each $E$-coordinate the $a$ binary linear functions $x\mapsto x^{2^j}$ are independent over $E$ by the polynomial root bound. They diagonalize the action by pullback, giving the asserted primal decomposition as well. Coefficient Frobenius $\Phi$, fixing the binary vectors and squaring the extended scalars, sends $V_j$ to $V_{j+1}$. It preserves $W_E$ for each binary subspace $W$ and acts on evaluations of binary forms by squaring.

## 1. Two separated sets

There are a set $R$ and an integer $J$ with
$$
 \rho=\frac{|R|}{a}\ge\frac1{300},\qquad
 \operatorname{dist}_{m_i}(u,v)\ge \nu+3
 \quad\big(u\in R',\ v\in R'+J,\ 1\le i\le8\big),                \tag{1}
$$
where $R'=R\cup(R-1)$, $m_i=2\nu(M+2i)$ and distance is cyclic. For $J$ take $\nu$ times the least common multiple of the eight odd numbers $M+2i$. On each axis $J=m_i/2\bmod m_i$. Independently choose a uniform interval of $m_i/2-\nu-6$ consecutive residues on each axis. Let $R$ be the indices reducing into all eight intervals. The expected density is
$$
 \prod_i\left(\frac12-\frac{\nu+6}{m_i}\right)
 \ \ge\ \frac1{256}\left(1-\frac{8\cdot20}{2072}\right)>\frac1{300}
$$
using $\nu\ge4$ and $M\ge257$. The enlargement to $R'$ adds at most one step per interval, so (1) follows from the antipodal shift. Fix any such choice. The two-slot conclusion of [the difference theorem](differences.md) applies on these sets.

## 2. Restricting binary forms

Let $W\subseteq V$ have binary codimension $c$. For a list of binary linear forms $l_i$ on $W$ of joint rank $P$, put
$$
     C=W_E\cap V_R,\qquad C^*=\Phi^J C=W_E\cap V_{R+J}.
$$
Here the star denotes the shifted space only. The joint $E$-rank $p$ of the extended forms on $C$ satisfies
$$
                            p\ge \rho P-c .                       \tag{2}
$$
In fact extend the forms over the binary field to $V$. In an $E$-basis adapted to all $V_j$, choose $P$ independent columns of their evaluation matrix. The average number of chosen columns belonging to $V_{R+s}$ as $s$ runs through all shifts is $\rho P$. All the ranks on these shifted spaces are equal by coefficient Frobenius. Passing to $C$ costs at most $c$ dimensions. The same independent rows on $C$ remain independent on $C^*$.

For independent fair bits $b_i$ use the mixed matrix
$$
                  L_b=\left.\sum_i b_i l_i\otimes l_i\right|_{C\times C^*}.
$$
For any $u>0$ one has
$$
              \mathbf E_b 2^{-u\operatorname{rank}_E L_b}
                \le\left(\frac{1+2^{-u}}2\right)^p .              \tag{3}
$$
Choose $p$ row indices independent on $C$ and fix all other bits. Choose $p$ test vectors on $C$ dual to those rows and their $\Phi^J$ images on $C^*$. On the resulting submatrix the only randomness is the addition of a uniform binary diagonal to a fixed matrix. Reveal its leading principal squares sequentially. When adjoining a row and column the rank cannot decrease, and at most one of the two choices of the new bottom-right entry can fail to raise the rank. Indeed use any nonsingular minor of order the previous rank. Its extension by the new row and column has determinant affine in the new entry, with nonzero coefficient. This also works starting with the empty minor. Iterating the conditional bound gives (3). No symmetry of the fixed submatrix is required.

## 3. Quadratic common zeros

Suppose binary quadratic polynomials $q_i$ on $W$ vanish simultaneously on a set of relative size $\beta>0$ in $W$. Write $B_i(v,w)=\Delta_v\Delta_w q_i(0)$ for their polarizations. Assume
$$
             B_{i,E}|_{C\times C^*}=(l_i\otimes l_i)|_{C\times C^*}.
$$
Then
$$
                    P\le1500\log_2(1/\beta)+300c .                 \tag{4}
$$
Indeed the indicator of the common zero set is the average of $(-1)^{\sum b_i q_i}$ over the independent bits. The absolute bias of a binary quadratic is at most $2^{-\operatorname{rank} B/2}$. Squaring the bias and conditioning on the difference of two inputs leaves zero unless that difference is in the radical of $B$, by cancellation of a nonconstant linear character. The full binary rank equals the full rank over $E$, and dominates the mixed rank. Thus
$$
             \beta\le\mathbf E_b 2^{-\operatorname{rank} L_b/2}
               \le \left((1+2^{-1/2})/2\right)^p\le 2^{-p/5}.
$$
The last numerical inequality follows, for example, from $1/\sqrt2<5/7$ and $2\cdot 6^5<7^5$. Use (2) to obtain (4).

## 4. Application to physical T powers, with no support hypothesis

For a subspace of dimension $2^k$ with all individual T addresses, take one coset representative index for every one of the $2^k$ joint labels, as in [Section 1 of the entropy argument](entropy.md). Translate the zero label to the origin and use an $E$-linear section to evaluate the normalized gates. Suppose each gate uses physical T powers on bits or on bounded-range linear parities of bits. Then the resulting exponents $G_i:V\to\mathbf Z/8$ are integer sums of binary linear parities modulo eight, including possible sign changes from translation. Their additive degree is at most three since each extra difference of a parity adds a factor of two. Their lowest bits $l_i$ are independent linear forms because all label tuples occur on the selected set.

Put $q_i=(G_i-l_i)/2\bmod2$ using the bit values of $l_i$. These are binary quadratics, since third differences of integer parities are divisible by four. Their simultaneous zero set contains all selected indices. The contribution of $G_i$ to the polarization is $D_2 G_i/2\bmod2$, a bilinear form. Its mixed projection to $V_R\times V_{R+J}$ is zero by [Section 3 of the difference theorem](differences.md) applied to $F_i=2G_i$ modulo sixteen. In detail, $D_2 F_i$ is divisible by four, and after division by four and reduction modulo two the character projections become the two linear eigenspace projections. The term $-l_i$ contributes precisely $l_i\otimes l_i$ because the parity difference of order two is minus twice the product. Thus (4) with $W=V$ gives
$$
                  k\le1500(K-k),\qquad K-k\ge K/1501 .            \tag{5}
$$
This proof allows any subspace with any encoding. For physical angles beyond the stated T powers we instead use [the entropy reduction](entropy.md) and [a cubic polynomial estimate](cubic.md).
