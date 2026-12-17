# Exact tensorization for non-tracial generalized depolarization

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou)

## 1. Statement and strategy

Let $\sigma$ be a faithful state on $\mathbb C^d$, $d\ge3$, with eigenvalues $p_i$ and $s=\min_i p_i$. Use natural logarithms. Define
$$
 a=a(s)=\frac{\log((1-s)/s)}{1-2s},\qquad w_i=\sqrt{p_i}.
$$
In the normalization of [PC-90168](https://github.com/OpenRSI-Foundation/physics-commons/issues/1785) we prove for every $n\ge1$ that
$$
 \alpha_2(\mathcal L_\sigma^{(n)})=1/a.
$$

The argument adapts the block method in [Kun Fang, *Entanglement cost of quantum depolarization*, v2, Sections 3–4 and Appendix A](https://arxiv.org/abs/2610.00187v2). In particular we use Hermitian dilation, a left/right multiplication pencil and interpolation. A tracial estimate based on the sum of diagonal block norms alone would lose the dependence on the spectrum. The changes here are a weighted diagonal anchor, a pair of reciprocal interpolation factors that account for the two logarithmic charges, and a bound on the extra cost by a compact scalar inequality. The last inequality has a short rational computer-assisted proof in Section 6. No search over quantum states is used to certify it.

## 2. Reduction to a block estimate

For any rectangular matrix $Y$ put
$$
 \mathcal H(Y)=\operatorname{Tr}|Y|^2\log |Y|^2
       -\|Y\|_2^2\log\|Y\|_2^2,\qquad |Y|=(Y^\dagger Y)^{1/2}.
$$
Here $\|\cdot\|_2$ is Frobenius, $0\log0=0$, and this functional is homogeneous of degree two. For any matrix $X$ with a $d$ by $d$ array of blocks put $m_{ij}=\|X_{ij}\|_2$, $N=\|X\|_2$ and $T=\sum_i w_i m_{ii}$. Blocks can be complex, rectangular and singular. The needed estimate is
$$
 \mathcal H(X)-\sum_{ij}\mathcal H(X_{ij})
 -\sum_{ij}m_{ij}^2\log(w_iw_j)
 \ \le\ a(N^2-T^2). \tag{1}
$$

To see why it suffices, diagonalize $\sigma$, write $S=\sigma^{\otimes n}$, and take $M=S^{1/4}Y S^{1/4}$ for the positive operator $Y$ in the problem. At site $l$ let $C_lM$ be the sum of its diagonal blocks with coefficients $w_i$. The tensor product KMS norm becomes the Frobenius norm. The one-site averaging projection in these coordinates is $C_l^\dagger C_l$, since weighted tracing $Y$ against $\sigma$ becomes contraction of $M$ with $\sqrt{\sigma}$ and reinserting the identity becomes reinserting $\sqrt{\sigma}$. Consequently
$$
 \mathcal E_{2,\mathcal L_\sigma^{(n)}}(Y)
 =\sum_l(\|M\|_2^2-\|C_lM\|_2^2).
$$

Apply (1) successively, cutting the first site into blocks, then cutting every block at the next site, and so on. At a cut the triangle inequality gives $T\ge\|C_lX\|_2$. Earlier cuts commute with $C_l$ and squared norms sum over their blocks. The entropy terms telescope since $\mathcal H$ is zero on scalars. Each entry $M_{\mathbf i,\mathbf j}$ acquires the summed charge $\frac12(\log S_{\mathbf i\mathbf i}+\log S_{\mathbf j\mathbf j})$. By Hermiticity the total charge equals $\operatorname{Tr} M^2\log S$. We obtain
$$
 \operatorname{Ent}_{2,S}(Y)=\mathcal H(M)-\operatorname{Tr} M^2\log S
 \le a\,\mathcal E_{2,\mathcal L_\sigma^{(n)}}(Y).
$$
For equality take a one-site diagonal $Y$ equal to $(1-s)/s$ at one index of weight $s$ and one elsewhere, tensored with identities. Direct substitution gives the ratio $1/a$ (also the second equality case in Section 5). It is strictly positive and nonconstant.

## 3. Weighted anchor and trace expansion

Normalize $N=1$ by homogeneity. The zero matrix is immediate. If $T\le\sqrt s$, the first difference $\mathcal H(X)-\sum_{ij}\mathcal H(X_{ij})$ is nonpositive. Indeed $-\mathcal H$ is squared norm times the entropy of a normalized squared singular-value list. Measuring the row block first can only decrease this average entropy by concavity applied to the column reduced states. Measuring the column block next uses the same argument on the row states. Explicitly, $X^\dagger X$ is the sum of the positive Gram matrices of the separate block rows, and within a row $W$ one has $W W^\dagger=\sum_j X_{ij}X_{ij}^\dagger$. Zero outcomes contribute zero. Thus the left side of (1) is at most $\log(1/s)\le a(1-s)$, the latter inequality following from the binary inequality in Section 5 at a vector supported on the rare atom.

For $\sqrt s<T\le1$ put
$$
 c=\sqrt{(1-T^2)/(1-s)},\qquad b=T-\sqrt s\,c .
$$
Then $b>0$, $T=b+\sqrt s\,c$ and $1=b^2+2b\sqrt s\,c+c^2$. Choose $X_{ii}=m_{ii}Y_i$ with $\|Y_i\|_2=1$, arbitrarily if the block vanishes. Let
$$
 A=\bigoplus_i b w_i Y_i,\qquad R=X-A,\qquad r_{ij}=\|R_{ij}\|_2 .
$$
Now $\|R\|_2^2=1-2bT+b^2=c^2$. If $c=0$, the left side of (1) vanishes by the direct sum formula. Henceforth $c>0$.

For any $W$ define $\widehat W=\left(\begin{smallmatrix}0&W\\W^\dagger&0\end{smallmatrix}\right)$, and use the Hilbert–Schmidt inner product. Set
$$
 K_t(H)=(1-t)\widehat A H+t H\widehat X,\qquad 0<t<1 .
$$
This linear operator is self-adjoint on matrix space. For $g(x)=x^2\log x^2$ we have
$$
 \operatorname{Tr} g(\widehat X)=\operatorname{Tr}g(\widehat A)
 +\operatorname{Tr}(g'(\widehat A)\widehat R)
 +\int_0^1(1-t)\langle\widehat R,(6+2\log |K_t|^2)\widehat R\rangle\,dt. \tag{2}
$$
To justify the logarithm, take an eigenbasis of $\widehat A$ on the left and of $\widehat X$ on the right. For eigenvectors $u,v$ with eigenvalues $\alpha,\xi$, the entry of $\widehat R$ is $(\xi-\alpha)\langle u,v\rangle$. Apply the scalar integral Taylor formula along the segment from $\alpha$ to $\xi$, weighting by $|\langle u,v\rangle|^2$. The derivative $g'$ is locally absolutely continuous, with an integrable logarithmic singularity in $g''$. Identically zero segments have zero residual. Except for finitely many $t$, $\widehat R$ is therefore orthogonal to the kernel of $K_t$; ignore kernel coordinates there. This proves (2) even for rank-deficient blocks.

Set $h(k)=\int_0^1(1-t)\log(1+tk)\,dt$. We next prove the estimate
$$
 \mathcal H(X)-\sum_{ij}\mathcal H(X_{ij})
  -\sum_{ij}m_{ij}^2\log(w_iw_j)
 \le \log b^2+2b\sqrt s\,c+c^2\big[3+4h(k')\big], \tag{3}
$$
where
$$
 k=\frac{c}{b\sqrt s},\quad r=\sqrt{1/s-2}\ge1,\quad
 k'=k+\max\left\{0,\frac{(r-1)^2}{2r}
                    -\frac{k}{4}(1-r^{-2})\right\}.
$$

## 4. Interpolation with reciprocal weights

Fix a generic $t$ as above. Give both the row sector and the column sector numbered $i$ the same label $i$. Write
$$
 P_{ij}=(1-t)w_i+t w_j,\qquad
 D_{ij}=\sqrt{w_iw_j\,P_{ij}/P_{ji}} .
$$
Thus $D_{ij}D_{ji}=w_iw_j$. The two different weights are used in opposite directions of the dilation.

On the strip $0\le\Re z\le1$ define $Y(z)$ on every individual block $W$ of $\widehat R$ from label $j$ to label $i$. If $W=V|W|$ and $m=\|W\|_2>0$, use the block
$$
 mD_{ij}^{-z}V(|W|/m)^{1-z}.
$$
Use zero for an absent block, and zero on kernels in complex powers. In particular $Y(0)=\widehat R$. At $\Re z=0$ the block Frobenius norm is $m$, and at $\Re z=1$ the block operator norm is $m/D_{ij}$. The analytic family $|K_t|^zY(z)$ is bounded on the strip, and its left boundary norm is at most $\sqrt{2}\,c$.

### Right boundary

Write $Y=Y(1+i\tau)$. Group the two sectors of each label into one space. Put $q_{ij}^2=r_{ij}^2+r_{ji}^2$. The two constituent nonzero blocks in tile $(i,j)$ of $Y$ have squared operator norms summing to $q_{ij}^2/D_{ij}^2$. Since $\widehat A$ exchanges the two sectors at label $i$ by blocks of Frobenius norm $b w_i$, the Frobenius norm of tile $(i,j)$ of
$(1-t)\widehat A Y+t Y\widehat A$ is at most $bP_{ij}q_{ij}/D_{ij}$. This uses Schatten Hölder on each product and the triangle inequality on the tile. Also
$$
 \|Y\widehat R\|_2\le
 c\left(\sum_{ij}q_{ij}^2/D_{ij}^2\right)^{1/2}.
$$
Indeed, on the original $2d$ sectors the matrix of product block Frobenius norms is bounded entrywise by the product of the matrix of block operator norms of $Y$ and the matrix of block Frobenius norms of $\widehat R$. The latter scalar matrix is the Hermitian dilation of $(r_{ij})$ and has operator norm at most $c$. These two estimates are valid also when the row and column dimensions differ.

Average over ordered pairs with probabilities $q_{ij}^2/(2c^2)$, symmetric in $i,j$. Write $\mathbb E$ for this average. Using $\||K_t|Y\|_2=\|K_tY\|_2$ and $\widehat X=\widehat A+\widehat R$, we get
$$
 \frac{\||K_t|^{1+i\tau}Y\|_2}{\sqrt{2}c}
 \le b\sqrt{\mathbb E(P_{ij}^2/D_{ij}^2)}
       +tc\sqrt{\mathbb E D_{ij}^{-2}} . \tag{4}
$$

Let $R_{ij}^\circ=\max(w_i/w_j,w_j/w_i)$, abbreviated to $u$ in pairwise expressions. We have $1\le u\le r$, since $p_i\le1-(d-1)s\le1-2s$. Direct multiplication gives
$$
 P_{ij}^2/D_{ij}^2=1+t(1-t)(u-1)^2/u .
$$
By symmetry and $1/u\le P_{ij}/P_{ji}\le u$,
$$
 \tfrac{s}{2}(D_{ij}^{-2}+D_{ji}^{-2})
 \le \frac{s}{2w_iw_j}(u+1/u)\le(1+u^{-2})/2 .
$$
Use $\sqrt{1+x}\le1+x/2$ in both terms of (4) and $1-t\le1$. The right side is bounded by
$$
 b\left[1+t k+t\mathbb E\left(
   \frac{(u-1)^2}{2u}-\frac k4(1-u^{-2})\right)\right]\le b(1+t k').
$$
The last inequality follows by convexity in $u$ (second derivative $u^{-3}+3k/(2u^4)$), taking the larger endpoint value at $1$ or $r$.

### Differentiation

The three-lines theorem, by pairing with a fixed Hilbert–Schmidt unit vector, now yields for $0\le x\le1$
$$
 \||K_t|^xY(x)\|_2^2\le2c^2[b(1+t k')]^{2x}.
$$
At zero there is equality because $\widehat R\perp\ker K_t$. Take the right derivative at zero. Each original block $W$ of $\widehat R$ contributes $-\mathcal H(W)-\|W\|_2^2\log D_{ij}^2$ from the derivative of $Y$. The projection away from the kernel on this term can be dropped in its inner product with $\widehat R$. Combine the two copies of each residual block by $D_{ij}D_{ji}=w_iw_j$. We obtain
$$
 \tfrac12\langle\widehat R,\log|K_t|^2\,\widehat R\rangle
 \le\sum_{ij}\big[\mathcal H(R_{ij})+r_{ij}^2\log(w_iw_j)\big]
      +c^2\log[b^2(1+t k')^2]. \tag{5}
$$

For clarity, the constant and linear terms of (2), divided by two, are
$$
 \sum_i \left[(b w_i)^2(\log b^2+L_i)
     +2 b w_i(m_{ii}-b w_i)(1+\log b^2+L_i)\right],
 \qquad L_i=\log p_i+\mathcal H(Y_i).
$$
This follows by differentiating along the diagonal blocks, since $g'(\widehat A)$ preserves each label. Substituting (5) into (2) divided by two adds the residual diagonal squared coefficient $(m_{ii}-bw_i)^2 L_i$ and the off-diagonal charges and block entropies. The diagonal coefficients of $L_i$ therefore sum to $m_{ii}^2$. The coefficient of $\log b^2$ is $b^2+2b(T-b)+c^2=1$. The remaining terms are $2b(T-b)$, $3c^2$ and $4c^2 h(k')$, giving precisely (3).

## 5. The scalar step

We use the following two-point inequality, including its limiting case. For $u,v\ge0$ let $M=su^2+(1-s)v^2$. Then
$$
 su^2\log u^2+(1-s)v^2\log v^2-M\log M
 \le a s(1-s)(u-v)^2 . \tag{6}
$$
For completeness, by homogeneity set $v=1$ and subtract the left side from the right, calling the result $F(u)$. It has double zeros at $1$ and $(1-s)/s$ by substitution, $F''(1)=2s(1-s)(a-2)>0$, and
$$
 F'''(u)=\frac{4s(1-s)(su^2-(1-s))}{u(su^2+1-s)^2}.
$$
The inequality $a>2$ follows from $\operatorname{arctanh}(x)>x$ for $x=1-2s>0$. Since $F'''$ has just one positive zero, simple, Rolle's theorem counting multiplicities precludes any other positive zero of $F$ or a higher multiplicity at either zero. The sign is thus nonnegative throughout. Continuity supplies the axes.

If $k'=k$, the right side of (3) is exactly the left side of (6) for $u=b+c/\sqrt s$, $v=b$, $M=1$. This follows by scalar Taylor expansion of $g$ at $b$, or by evaluating $h$. The right side of (6) then equals $a(1-s)c^2=a(1-T^2)$, proving (1).

Suppose $k'>k$. This requires $r>1$ and $0<k<2r(r-1)/(r+1)$. The excess in (3) must be controlled without changing the sharp constant. Put
$$
 M=b^{-2}=1+s k(2+k),\qquad
 G(u)=\int_0^1\frac{1-t}{1+ut}\,dt .
$$
Since $M\log M-M+1=(M-1)^2G(M-1)$, dividing the right side of (3) by $c^2$ gives
$$
 2+4h(k')-s(2+k)^2G(sk(2+k)).
$$
We need this to be at most $(1-s)a$. Introduce
$$
 x=1/r,\qquad z=k/r,\qquad
 u=\frac{z(z+2x)}{1+2x^2},\qquad
 v=\frac{(1-x)^2}{2}+\frac{3+x^2}{4}z .
$$
Then $s=x^2/(1+2x^2)$, $k'=v/x$, and the required difference (right minus left of the desired scalar bound) becomes
$$
 \begin{aligned}
 B(x,z)={}&(1+x^2)\log(1+x^2)-2x^2\log x-2\\
 &+\frac{(z+2x)^2}{1+2x^2}G(u)
 -4\int_0^1(1-t)\log(x+tv)\,dt . \tag{7}
 \end{aligned}
$$
In particular the divergent $-2\log x$ terms have canceled. The domain lies in $0<x\le1$, $0\le z\le2(1-x)/(1+x)$. Section 6 verifies $B>0$ throughout. This finishes (1) and the tensorization proof.

## 6. Finite proof of the compact inequality

[verify.py](verify.py) uses exact integers and fractions. Run from this directory with Python 3.10 or later.

~~~sh
python3 -IS verify.py
~~~

Start with $[0,1]\times[0,2]$. For a rectangle $[l,h]\times[a_0,b_0]$, skip it only if $a_0(1+l)>2(1-l)$. Put
$$
 U=\frac{b_0(b_0+2h)}{1+2l^2},\qquad
 V=\frac{(1-l)^2}2+\frac{3+h^2}4b_0,\qquad
 I(h,V)=4\int_0^1(1-t)\log(h+tV)\,dt .
$$
Here $h>0$ denotes the right endpoint, unrelated to the scalar function in (3). A lower bound for (7) is
$$
 (1+l^2)\log(1+l^2)-2l^2\log h-2+
 \frac{(a_0+2l)^2}{1+2h^2}G(U)-I(h,V). \tag{8}
$$
Indeed $u\le U,v\le V$, $G$ is positive decreasing, and $-\log x\ge-\log h\ge0$. Thus even the rectangles meeting $x=0$ need no logarithm at zero.

For $U>0$, $G(U)=((1+U)\log(1+U)-U)/U^2$. For $0\le U<1/1000$ we use the lower bound $1/2-U/6$ from $1/(1+y)\ge1-y$. Also $I(h,0)=2\log h$, and for $V>0$ integration gives
$$
 I(h,V)=\frac{2(h+V)^2\log(h+V)-2h(h+2V)\log h-2hV-3V^2}{V^2}.
$$
Use lower or upper endpoints for each logarithm according to the sign of its coefficient. The code reduces arguments by powers of two to $1\le q\le2$. For $w=(q-1)/(q+1)$,
$$
 0\le\log q-2\sum_{j=0}^{13}\frac{w^{2j+1}}{2j+1}
 \le \frac{2w^{29}}{29(1-w^2)}.
$$
This follows by summing a geometric majorant for the omitted terms.

Accept a rectangle only on strict positivity of the resulting lower bound. Otherwise bisect both coordinates, covering the parent by the four closed children. The depth guard raises an error on failure. The completed tree has 1848 positive leaves and 184 outside leaves. The maximum depth of a positive leaf is 7 and the smallest certified lower bound exceeds $0.00019058$. Thus no limiting argument about mesh refinement is needed.

### Alternative certificate

[independent.py](independent.py) checks the same continuous domain with binary subdivisions. It avoids the two integral formulas in the first checker. Divide $[0,1]$ into eight equal intervals and integrate the weight $1-t$ and its first moment exactly on each one. Evaluation at the resulting weighted centroid bounds $G$ from below by convexity and $I$ from above by concavity. Logarithms on $[1,2]$ use 20 terms with remainder at most $2(1/3)^{41}/(41(1-1/9))<2^{-60}$. After scaling by $2^{60}$, a floor and an upper increment of two enclose each such logarithm. This check gives 1650 positive leaves. Either certificate suffices.

### Attribution and scope

The tracial block comparison, trace expansion technique and differentiation approach originate in [Fang, arXiv:2610.00187v2](https://arxiv.org/abs/2610.00187v2). The single-site constant and the normalization used in the [problem statement](https://github.com/OpenRSI-Foundation/physics-commons/issues/1785) are discussed by [Beigi, Datta and Rouzé](https://arxiv.org/abs/1804.10100) and [Dong, Gao, Ou, Yao and Zhou](https://arxiv.org/abs/2606.17729v3). The proof above supplies the estimates used here directly. It concerns the specified generalized depolarization and the 2-LSI constant. It makes no claim for arbitrary primitive generators.
