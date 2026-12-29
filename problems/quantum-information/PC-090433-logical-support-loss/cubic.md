# Arbitrary diagonal angles on an arbitrary subspace


Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver


Use [the entropy reduction](entropy.md). The parent code has $K$ logical qubits. A subspace of dimension $2^k$ with all individual T addresses, using a common encoding, has cost $r=K-k$. We prove the field-independent inequality
$$
                              r\ \ge\ 10^{-12}K .                   \tag{1}
$$
No assumption is made on the shape of the subspace or the angles of the local diagonal factors. The constant in (1) is deliberately conservative. The stronger [affine-support](sixth.md) and [physical T](rank.md) bounds use their stated additional assumptions.

## 1. A cubic polynomial for a varying label

Write $W=W'$ and $S=S'$ for the final space and set in (1) of [the entropy reduction](entropy.md). Put
$$
            c=\operatorname{codim}_V W,\qquad s=\log_2(|W|/|S|).
$$
Both $c,s$ are at most $840001r$. Write $F_i,G_i,\ell_i$ for the final functions $F'_i,G'_i,\ell_i$ there, retaining $m\ge k-840000r$ independent linear labels. In particular $F_i$ is defined on all $V$ modulo sixteen, while $G_i=F_i/2$ modulo eight is only required on $W$.

For $h\in W$ put $S_h=S\cap(S+h)$, $\alpha_h=|S_h|/|W|$, and $I_h=\{i:\ell_i(h)=1\}$. For $i\in I_h$ define on $W$
$$
        p_i(x)=\frac{1-\Delta_h G_i(x)}2-\ell_i(x)
                                               \pmod4 .            \tag{2}
$$
The numerator is even since $G_i\bmod2=\ell_i$ everywhere on $W$. The linear form in (2) is evaluated as a bit. On $S_h$ the two integer values of $G_i$ in the difference can be taken to be $\ell_i(x+h)$ and $\ell_i(x)$, which are complementary. Thus $p_i=0$ on $S_h$. Each $p_i$ has additive degree at most three. This follows by taking four differences in (2), using the fifth-difference identity for $F_i$, and the divisibility of fourth differences of a binary parity by eight.

Use the two sets $R,R+J$ from [the projection lemma](rank.md), with $C=W_E\cap V_R$ and $C^*=\Phi^J C$. For fixed coefficients $b=(b_i)_{i\in I_h}$ modulo four, let $\bar b_i$ denote their reductions modulo two and write
$$
 P_b=\sum b_i p_i\bmod4,\quad
 B_b=\left.\sum \bar b_i\ell_i\otimes\ell_i\right|_{C\times C^*},
 \quad
 u_b=\left|\mathbf E_{x\in W}\ \mathrm i^{P_b(x)}\right| .
$$
The key estimate is
$$
                           u_b\le 2^{-\operatorname{rank}_E B_b/194}.
                                                                    \tag{3}
$$

## 2. From a biased cubic to a quadratic on a slice

Suppose $u_b>0$, and set $L=\log_2(1/u_b)$. The third differences of $P_b$ are constant and killed by two, since $\Delta_a^2=-2\Delta_a$. Write them as $2T_b$ where $T_b$ is binary trilinear. Additivity in each slot follows from $\Delta_{a+d}=\Delta_a+\Delta_d+\Delta_a\Delta_d$ and the degree bound. Three applications of Cauchy–Schwarz give
$$
              u_b^8\le\mathbf E_{a,d,e}(-1)^{T_b(a,d,e)}.
$$
Indeed the squared mean magnitude of any phase is the average of the means of its multiplicative differences over a uniform shift. At each subsequent squaring bound the square of the average by the average of squared magnitudes. The right side is $2^{-\operatorname{AR}_2(T_b)}$ by cancellation in one slot. By [the trilinear slice-rank bound (8)](entropy.md), there is a binary subspace $Y\subset W$ of codimension $t\le96L$ in $W$ on which $T_b$ vanishes in all three arguments. Use the common kernel of one linear factor from each slice.

There is a coset $x_0+Y$ on which the bias magnitude is at least $u_b$, by averaging. For $Q(y)=P_b(x_0+y)$ the second difference equals $2D(v,w)\bmod4$ with $D$ bilinear over the binary field. Indeed it is constant by the vanishing third difference, additive in each direction and therefore killed by two. Squaring the bias as in [the quadratic estimate](rank.md) again shows
$$
                              \operatorname{rank}D\le2L .
$$
This works for a possibly nonalternating $D$. The difference $Q(y+v)-Q(y)$ is its value at $y=0$ plus $2D(v,y)$, so the average cancels off the radical. Both $Y$ and $x_0$ may depend on $b$.

## 3. Recovering the mixed matrix on this slice

We claim that the extension of $D$ to $E$, restricted to
$$
                 (Y_E\cap V_R)\times(Y_E\cap V_{R+J}),
$$
is exactly the corresponding restriction of $B_b$. We give details because taking scalar projections of a lower difference of a cubic as if it were bilinear would not in general be valid.

Use the augmentation ideal $I$ of $\mathcal O_4[V]$ from [Section 4 of the support proof](support.md), now on $V$ instead of the space of cocycles. Here $\mathcal O_4$ has characteristic sixteen, $X_z$ is translation by $z$ minus identity, and $I(Y)$ denotes the analogous ideal on the binary subspace $Y$. Evaluate a group-algebra element on a function by acting with its translations and evaluating at the indicated base point. The [exact lifting lemma](lift.md) works for every binary $Y$ and every index set. For any $v\in Y_E\cap V_R$ and $w\in Y_E\cap V_{R+J}$ choose $A,B\in I(Y)$ of first symbols $v,w$ with
$$
             A\in\mathfrak J_{R'}+I^3,\qquad
             B\in\mathfrak J_{R'+J}+I^3,\qquad R'=R\cup(R-1).
$$
In this notation $\mathfrak J_T$ is the ideal generated by the character projections of $X_z$ of frequencies $2^j$, $j\in T$. Thus
$$
                       (AB X_h F_i)(x_0)=0\pmod {16}.
$$
In fact the product of the two projected parts times $X_h$ vanishes by [mixed projection vanishing](differences.md) and the separation in [the projection lemma, (1)](rank.md). Extra translations only add differences in unprojected arguments, and products of these translations span the algebra. Every term involving one $I^3$ error lies in $I^5$, since the other two factors each lie in $I$. This use of $F_i$ on all of $V$ avoids extending $G_i$ outside $W$.

On $W$ we have the identity
$$
                    4p_i=2-\Delta_h F_i-4\ell_i\pmod{16}.
$$
Apply $AB$ at $x_0$, sum with coefficients $b_i$ and identify $8\mathcal O_4$ with $E$ additively. On the left we obtain $D_E(v,w)$ since on the slice the third differences of $P_b$ vanish. On the right the preceding vanishing removes the $F_i$ term. For ordinary binary vectors $y,z$,
$$
     -4\Delta_y\Delta_z\ell_i(x_0)
                 =8\ell_i(y)\ell_i(z)\pmod {16},
$$
independent of the bit at the origin of the slice. Hence the right side gives $B_b(v,w)$ by the first symbols of $A,B$. This proves the claim.

Each restriction from $C$ or $C^*$ has codimension at most $t$. Matrix rank drops by at most this codimension on each side, so
$$
         \operatorname{rank}_E B_b\le 2t+\operatorname{rank}D
                                   \le194L.
$$
This proves (3), including zero bias by immediate comparison.

## 4. Averaging the estimates

Take the $b_i$ independently and uniformly modulo four. Their residues $\bar b_i$ in the matrix $B_b$ are independent fair bits. Orthogonality modulo four and the triangle inequality give
$$
 \alpha_h\le \Pr_x[\text{all }p_i(x)=0]
   \le\mathbf E_b 2^{-\operatorname{rank}_E B_b/194}
   \le 2^{-(|I_h|/300-c)/582} .                                  \tag{4}
$$
For the last step use (2)–(3) of [the projection lemma](rank.md) and independence of the $\ell_i$. For $0\le z\le1$,
$$
  -\log_2\big((1+2^{-z})/2\big)\ge z\log_2(4/3)> z/3
$$
for positive $z$, by concavity and $(4/3)^3>2$. This applies at $z=1/194$. Empty index sets in (4) cause no problem.

For uniform $h$ the $m$ bits $\ell_i(h)$ are independent. Using the same elementary inequality at $z=1/174600$ gives
$$
       2^{-2s}=\mathbf E_h\alpha_h
          \le 2^{c/582}\left(\frac{1+2^{-1/174600}}2\right)^m
          \le 2^{c/582-m/523800}.
$$
Consequently $m\le1047600s+900c$. Substituting $c,s\le840001r$ and $m\ge K-840001r$ yields
$$
                         K\le1048501\cdot840001\,r<10^{12}r
$$
for $r>0$. If $r=0$, the non-strict inequality gives $K=0$. This proves (1).
