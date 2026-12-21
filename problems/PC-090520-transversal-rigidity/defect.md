# How far from the transversal Singleton bound must a small alphabet be?

This supplement to [the equality proof](README.md) gives a field-size bound **at arbitrary defect**, a binary consequence and a separate near-equality bound for cubic forms. It uses [Prakash, Lemma 3.3 and Theorem 3.4](https://arxiv.org/pdf/2612.00424v1). The subsequent [solution #4506](https://github.com/OpenRSI-Foundation/physics-commons/issues/4506) classifies the equality pairs and diagonal forms. Here we allow a positive defect and do not require diagonalizability.

## 1. Results

Let $t\ge3$. Use the same weighted condition $(G_t)$ with every weight nonzero. Thus $W_0\subseteq H\subseteq\mathbb F_q^N$, and $W_0$ is contained in the radical $R$ of the form $\tau(x_1,\ldots,x_t)=\sum_j w_j\prod_a x_{a,j}$ on $H$. Write
$$
M=K_\tau=\dim H-\dim R>0,\quad r=d_Z-1\ge2,\quad
s=N-[(t-1)M+tr-(t-2)].
$$
Here $d_Z$ is the minimum weight in $W_0^\perp\setminus H^\perp$. Let $P_q(u)=(q^u-1)/(q-1)$.

**Field-size bound.** Every such code satisfies
$$
\boxed{(t-1)M+t+2\ \le\ P_q(2+\lfloor s/t\rfloor).} \tag{1}
$$
Thus if $(t-1)M+t+2>q+1$, even defects $1,\dots,t-1$ are excluded. For $q=7,t=3,M=2,r=2$, the baseline length is nine. Excluding equality alone would give ten. Equation (1) requires at least twelve. For $q=3,t=3,M=5,r=2$, the left side is fifteen, larger than $P_3(3)=13$, so at least six extra coordinates are necessary. These are exclusions, with no assertion of attainability.

**Binary bound.** For $q=2$,
$$
N\ge r-2+2^{t+1}-1. \tag{2}
$$
Attaining this length forces $M=1$. At $r=2$ the bound is sharp for every $t$. For context, [Dastbasteh et al.](https://arxiv.org/abs/2611.41321) relate minimal orthogonal codes to Reed–Muller supports and give sharper results for particular logical rotations. The argument here uses only the multilinear condition with positive magic rank.

**Cubic near-equality bound.** For $t=3$ set $D=2(M+r)$. Then
$$
s\ \ge\ \min\left\{3,\ \sum_{j=1}^{r-1}\left(\left\lceil D/q^j\right\rceil-1\right)\right\}. \tag{3}
$$
For example $q=11,M=2,r=10$ gives $D=24$ and $s\ge2$ even though (1) alone would allow zero.

## 2. Shorten on radical pivots and merge projective columns

We prove a lemma without any indecomposability assumption. Allow any pair $R\subset H$ with $R$ the radical of this form, $\rho=\dim R$, and suppose
$$
v\in R^\perp,\ \mathrm{wt}(v)\le r\quad\Longrightarrow\quad v\in H^\perp. \tag{4}
$$
This holds for the original code by $W_0\subseteq R$. Necessarily $\rho\ge r$. Otherwise the column relations obtained from $\rho$ pivots of $R$ and one further column enforce the same relations on $H$, forcing $H=R$.

Pick $r-2$ independent columns $J$ of a generator for $R$. In both spaces require zeros on $J$, then delete $J$, obtaining $H_1,R_1$. The map from $H_1$ to $H/R$ obtained by padding zeros and taking classes is onto since the $J$ values can be canceled by an element of $R$. Its kernel is $R_1$. The form on $H_1$ is the pullback of the induced form on $H/R$. Hence its radical is exactly $R_1$, its magic rank is still $M$, and $u=\dim R_1=\rho-r+2$.

Every relation on at most two columns of $R_1$ extends to one on $R$ by choosing coefficients on $J$. Indeed the relation viewed as a functional on $R$ vanishes on the kernel of restriction to $J$, so it factors through that restriction. The extension uses at most $r$ positions. By (4) the relation also holds on $H_1$.

It follows that columns vanishing on $R_1$ vanish on $H_1$, and proportional nonzero columns of $R_1$ are proportional on $H_1$ with the same multiplier. For each projective class $A$ pick a representative $a$ and write $h_j=\alpha_jh_a$ for $j\in A$, $h\in H_1$. Merge its coordinates with new weight
$$
w'_a=\sum_{j\in A} w_j\alpha_j^t .
$$
Discard classes with zero merged weight. Project $H_1,R_1$ onto the remaining representatives, obtaining $H_2,R_2$. The form on $H_1$ is **exactly** the pullback of the new weighted form on $H_2$ under a surjection. Therefore the full inverse image of the new radical is $R_1$, the new radical is $R_2$, and its codimension remains $M$. This also proves that some class survives. A relation on at most two columns of $R_2$ is a relation on the same representative positions in $R_1$ and so transfers to $H_2$. Thus $(H_2,R_2,w')$ has $d_Z\ge3$. Prakash's bound applied to this compressed triple yields
$$
(t-1)M+t+2\ \le\ \operatorname{length}(H_2)\ \le\
\min\{N-(r-2),P_q(\rho-r+2)\}. \tag{5}
$$

## 3. Accounting for all product blocks

Delete any coordinates identically zero on $H$ and decompose $Y=H^{*(t-1)}$ as a direct sum of indecomposable coordinate blocks, as in Prakash's proof. We only need this decomposition for $Y$. The code $H$ need not split. For each block $i$ of length $n_i$ take the projection $H_i$, its **own** weighted radical $R_i$, and write $\rho_i=\dim R_i$, $M_i=\dim H_i-\rho_i$.

The projection of $W_0$ lies in $R_i$ since every product-code word on that block extends by zeros in $Y$. A relation on $R_i$ of weight at most $r$ extends by zeros to a relation on $W_0$, hence on $H$. This proves (4) locally. The map $H\to\bigoplus_i H_i/R_i$ has kernel contained in $R$ by adding the local forms. Consequently $\sum_i M_i\ge M$.

Retain the $b\ge1$ active blocks where $M_i>0$. On each, $e_i=\rho_i-r\ge0$. Since the weighted radical is orthogonal after scaling to the local product, Lemma 3.3 gives
$$
n_i\ge\rho_i+\dim Y_i\ge(t-1)M_i+t\rho_i-(t-2).
$$
Summation gives
$$
s\ge t\sum_i e_i+(b-1)(tr-t+2)+(t-1)(\sum_i M_i-M).
$$
In particular $\lfloor s/t\rfloor\ge\sum_i e_i+b-1$. By (5) on each block,
$$
(t-1)M+t+2\le\sum_i P_q(2+e_i)
\le P_q(2+\sum_i e_i+b-1).
$$
For the last step use $P_q(a+2)+P_q(c+2)\le P_q(a+c+3)$ repeatedly. After multiplication by $q-1$, the inequality follows from $q^{-a-1}+q^{-c-1}\le1$ for $a,c\ge0$. This proves (1), including codes with inactive blocks.

## 4. Binary compression

Apply Section 2 to the original pair. Every surviving weight is one. The surviving columns of a generator for $R_1$ form a nonempty set $A$ of distinct nonzero points of $\mathbb F_2^u$. On $A$ every nonconstant squarefree monomial of degree at most $t$ sums to zero in $\mathbb F_2$. Indeed take the corresponding generator rows as arguments of the compressed form, repeating a factor as needed. Adjoin the origin if $|A|$ is odd. The resulting set $B$ has zero sum for **all** polynomials of degree at most $t$, including the constant.

A nonempty binary point set with these vanishing sums has size at least $2^{t+1}$. For degree zero this is evenness. For positive degree split it by any affine hyperplane meeting it on both sides. Multiplication by either side's indicator shows that both parts have vanishing sums up to degree $t-1$. Induction gives the claim and proves (2). At equality in (2), $|A|=2^{t+1}-1$ and $B$ includes the origin. Every nonconstant linear functional on its span is balanced on $B$, by the same splitting bound. Thus $B$ is its entire span, since all nontrivial Fourier coefficients of its indicator on that span vanish.

In coordinates on this $(t+1)$-space, $R_2$ consists of all linear forms on the nonzero points. Every word of $H_2$ is orthogonal to the monomials of degrees $1$ through $t-1$ by using the other $t-1$ slots of the form. These monomials are independent there, since they vanish at the origin and squarefree monomials are a basis on the binary cube by subset inversion. Their number is $2^{t+1}-(t+1)-2$. Hence $\dim H_2\le t+2$ and $M=1$. For sharpness at $r=2$ take all affine forms on the nonzero points of $\mathbb F_2^{t+1}$, with linear forms as $W_0$. Products with a linear factor and degree at most $t$ sum to zero. The all-ones word has odd weight. There is no one- or two-column relation on $W_0$, while the three distinct points $x,y,x+y$ give a relation failing on the constant.

## 5. A second obstruction for degree three

It suffices to consider $s\le2$. Section 3 forces a unique active block with $\rho_i=r$ and $M_i\ge M$. On that block (4) and the [restriction lemma](README.md) apply with no equality assumption. In detail, if the rank on a set of columns is below $r$, the pivot relations of $R_i$ transfer to $H_i$. A word of $H_i$ supported there is radical by replacing a second argument with a radical word agreeing on those columns. A nonzero such word forces rank loss on the complementary set as well. The two restriction identities then give $H_i=R_i$, impossible.

Consequently $H_i$ restricts injectively to the support of any nonzero $a\in R_i$. Its image there is totally isotropic for the nonsingular diagonal pairing with coefficients $w_j a_j$. Thus $d(R_i)\ge2\dim H_i\ge D$. In particular the active radical is an $[n_i,r]$ code of Singleton defect at most $s$.

For completeness, the Griesmer bound gives $n_i\ge\sum_{j=0}^{r-1}\lceil D/q^j\rceil$. To see this, delete the support of a minimum word of weight $d$. The kernel of this projection has dimension one since a second independent word would permit cancellation at a coordinate. For a nonzero projected word, average the weights of its $q$ lifts. Each has weight at least $d$, and on the deleted coordinates the mean is $d(1-1/q)$. Thus the new distance is at least $\lceil d/q\rceil$. Induction gives the bound. Subtracting $D+r-1$ from the lower bound for $N$ proves (3).

## Verification

Run **python3 defect_check.py** in this folder. It replays the equality controls, then verifies the entire contraction matrix before and after merging on six examples. They include a class that cancels, all 78 pairs of shortening positions on a length-thirteen example, two active blocks, and the sharp binary examples in degrees three and four. The script also rejects a false proportionality. [Outputs](verification_output.txt) and [execution record](trace/revision.jsonl) are provided. These are finite checks of the reduction. The arguments above establish the general bounds.
