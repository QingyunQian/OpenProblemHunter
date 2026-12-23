# PC-90520 · Rigidity at the transversal Singleton bound

**Both answers are yes.** Under the hypotheses of [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/3902), the outer code $H$ is a generalized Reed–Solomon code (allowing the point at infinity). Therefore $N\le q+1$. For $`N>q+1`$ the bound improves to $`2K_\tau+3(d_Z-1)\le N`$.

The step that makes the classification apply is to prove the MDS property of the **radical** first. A rank defect in a restriction of the radical would force the complementary restriction of the outer code to be injective. A word in the radical makes the same complement totally isotropic, giving the opposite dimension bound.

**Beyond equality.** The [field-size and defect bounds](defect.md) hold without diagonalizability. If $t\ge3$ and $`s=N-[(t-1)K_\tau+t(d_Z-1)-(t-2)]`$, then $`(t-1)K_\tau+t+2\le(q^{2+\lfloor s/t\rfloor}-1)/(q-1)`$. The supplement also gives the binary length obstruction, a sharp family and a cubic near-equality test.

## Equality data

Write $k=\dim H$, $`Y=H*H`$, $`r=d_Z-1\ge2`$, and

$$
R=\{a\in H:\ w*a\in Y^\perp\}.
$$

Use the original space $`W_0`$ in the distance definition throughout. We have $`W_0\subseteq R`$ and $`k-\dim R=K_\tau>0`$. The equality case in the proof of [Prakash, Theorem 3.4](https://arxiv.org/pdf/2612.00424v1) gives full support, indecomposable $Y$, and equality in the dimension chain. In detail, a zero coordinate could be deleted without decreasing distance. In the block argument in that proof, each extra block with positive logical rank loses at least $3r-1$, and coordinates in all other blocks also cost slack. Thus there is one block. With $\rho=\dim R$, the chain is

$$
r\le \rho\le N-\dim Y\le N-2(\rho+K_\tau)+1.
$$

The first inequality follows by choosing at most $\rho+1$ coordinates on which a word in $H\setminus R$ lies outside the restriction of $R$ (take pivot columns and one extra column). The last uses the dimension bound on an indecomposable product. Since $`2K_\tau+3r=N+1`$, we have

$$
\dim R=r,\quad N=2k+r-1,\quad Y=(w*R)^\perp.
$$

## A restriction lemma

For any set $B$ of coordinates, write $`H_B,R_B`$ for the images under restriction and $S$ for its complement. We prove

$$
\dim R_B<r\quad\Longrightarrow\quad H_B=R_B\quad\text{and}\quad\dim H_S=k. \tag{1}
$$

Choose a column basis of a generator of $R$ restricted to $B$. Express each remaining column in that basis. Each resulting relation uses at most $`\dim R_B+1\le r`$ positions. Padded with zeros, it lies in $`R^\perp\subseteq W_0^\perp`$. By the definition of $`d_Z`$ it lies in $H^\perp$. Consequently every word in $`H_B`$ obeys the same pivot rules as $`R_B`$, proving equality.

Every $h\in H$ supported in $B$ now belongs to $R$. Indeed, given $b,c\in H$, choose $b'\in R$ agreeing with $b$ on $B$. Then

$$
\tau_w(h,b,c)=\tau_w(h,b',c)=0.
$$

If such an $h$ is nonzero then $`\dim R_S<r`$. Applying the already proved first part on $S$ gives $`H_S=R_S`$. Every word in $H$ would then be a sum of a radical word and a word in $H$ supported in $B$, also radical. This contradicts $`K_\tau>0`$. Thus restriction to $S$ is injective, proving (1).

## From the radical to the outer code

For any $0\ne a\in R$, take $S=\operatorname{supp}a$. The omitted coordinates $B$ satisfy $`\dim R_B<r`$, so $`\dim H_S=k`$. For all $b,c\in H$,

$$
\sum_{i\in S}w_i a_i b_i c_i=0.
$$

The diagonal bilinear form on $`\mathbb F_q^S`$ is nonsingular. Hence $`H_S`$ lies in its orthogonal complement and $`|S|\ge 2k`$. This works also in characteristic two. The Singleton upper bound on $`d(R)`$ is $N-r+1=2k$. Thus $R$ is MDS.

Scaling by nonzero weights and taking the dual preserve the MDS property, so

$$
d(Y)=r+1=N-2k+2>2.
$$

This is precisely a Product-MDS pair $`(H,H)`$ with product distance above two. [Mirandola and Zémor, Proposition 5.4](https://arxiv.org/pdf/1501.06419) gives the asserted structure directly since $k\ge r+1\ge3$. The distinct evaluation points lie in the projective line over $`\mathbb F_q`$. Integrality gives the strict improvement beyond that length. This proves both claims.

## Extension to higher degrees

The same conclusion holds for every $t\ge3$ with Prakash's $`(G_t)`$, full nonzero weights, $`K_\tau>0`$, $`d_Z\ge3`$, and equality. Here powers mean spans of coordinatewise products. Set $m=t-1$, $`Y=H^{*m}`$ and use the radical of the $`t`$-linear form. The same equality argument gives $`N=m(k-1)+1+r`$, $\dim R=r$, and $`Y=(w*R)^\perp`$ indecomposable. The proof of (1) replaces just one of the other $t-1$ arguments.

Take a minimum-weight nonzero $a\in R$ with support $S$. The subspace of $R$ supported in $S$ is one-dimensional, since an independent word would allow cancellation of a coordinate. Hence $`Y_S=(H_S)^{*m}`$ is a single parity check code with all check coefficients nonzero, by duality between restriction and shortening. By (1), $`|S|\ge k\ge3`$. This parity check code is indecomposable since its dual has a single full-support generator. By [Prakash, Lemma 3.3](https://arxiv.org/pdf/2612.00424v1),

$$
|S|-1\ge m(k-1)+1.
$$

Thus $`d(R)\ge N-r+1`$ and $Y$ is again MDS. Successive product growth is at least $k-1$ at each step because every multiplier of a lower power also stabilizes $Y$. Total growth is exact, so $`\dim H^{*(m-1)}=(m-1)(k-1)+1`$. Apply the same Proposition 5.4 to $`(H,H^{*(m-1)})`$, whose product has distance $`r+1>2`$.

## Checks and limits

Run **python3 check.py** with Python 3.10 or later. It checks all coordinate subsets of two controls from the constructions in Prakash, Section 4. At length seven over the field of seven elements the degree-at-most-two evaluation code with linear radical gives distances $`(d_Z,d(R),d(H),d(Y))=(3,6,5,3)`$. For binary first-order Reed–Muller at length eight they are $`(2,8,4,2)`$. The second control shows why the strict product-distance threshold matters. These checks illustrate the proof. The proof covers every finite field and does not require the original stabilizer space to have been replaced.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
