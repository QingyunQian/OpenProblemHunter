# Excluding asymmetric rank-five candidates by random compression of one coordinate pair

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result for PC-090449

Let $\rho$ be a positive operator on two qutrits, invariant under $D\otimes D$ for all diagonal sign matrices $D$. Equivalently it is block diagonal on the span of $|00\rangle,|11\rangle,|22\rangle$ and the three planes spanned by $|ij\rangle,|ji\rangle$. Write $C$ for its first block and $H_{ij}$ for the pair blocks. Put
$$m_{ij}=\langle ij|\rho|ji\rangle,\qquad M_{ii}=C_{ii},\qquad M_{ij}=m_{ij}\ (i\ne j).$$

**Theorem.** Suppose the three $H_{ij}$ have rank one and $m_{01}m_{12}m_{20}$ is strictly positive real. Every NPT member of this class is distillable. In particular, if $\operatorname{rank}C=2$, no such rank-five state achieves the requested minimum. The magnitudes of the two entries of each pair vector may be unequal with no consistency condition across the three pairs.

This applies the amplification idea of [Zeiss, Hexagon 2612.04883, Theorem 1 and Appendix H](https://hexagonmath.org/pdf/2612.04883v1) to a class that cannot in general be mapped to symmetric support by invertible local filters. Section 3 gives an explicit rank-five example in that difference. It passes every one-copy test but is distillable in at most 56 copies. This result does not decide the unrestricted minimum rank. In particular the nontrivial phase in the [Chen–Đoković construction, Eqs. (1) and (7)](https://arxiv.org/abs/1602.04416) is not removed by the theorem.

## 1. A two-vector amplification lemma

Let $W=\rho^{T_B}$ and let $x,y$ be vectors with $y$ product. Suppose
$$
f=\langle x|W|x\rangle,\qquad g=\langle y|W|y\rangle,\qquad
h=\langle x|W|y\rangle,\qquad |h|^2>fg,
$$
where $f,g\ge0$. Suppose further that $x=\sum_{i=1}^r a_i\otimes\bar b_i$ with
$$
\sum_{i,j}\langle a_i,b_j|\rho|a_i,b_j\rangle=f. \tag{1}
$$
Then any integer $N\ge1$ with $|h|^{2N}>2(fg)^N$ suffices for distillation.

Indeed, take the $N$-fold tensor columns $a_I,b_I$ indexed by strings $I$. Draw independent standard complex Gaussian scalars $z_I$ of unit second moment. With Alice and Bob grouped, define the product vector
$$u=\Big(\sum_I z_I a_I\Big)\otimes\overline{\Big(\sum_J z_J b_J\Big)}.$$
Its mean is $x^{\otimes N}$. The two complex Gaussian fourth-moment pairings give
$$
\mathbb E\langle u|W^{\otimes N}|u\rangle
=f^N+\left(\sum_{i,j}\langle a_i,b_j|\rho|a_i,b_j\rangle\right)^N=2f^N.
$$
The first pairing matches indices within each copy of $u$ in the quadratic form. The other matches bra and ket indices separately on each side, using $\langle a,\bar b|W|a,\bar b\rangle=\langle a,b|\rho|a,b\rangle$. Meanwhile
$$\mathbb E|\langle u|W^{\otimes N}|y^{\otimes N}\rangle|^2\ge |h|^{2N}$$
by the squared modulus of the mean. The expected determinant of the form on the two product columns $u,y^{\otimes N}$ is therefore negative. Some realization gives a negative vector in their span, of Schmidt rank at most two. This proves the lemma by the distillability criterion. The argument only needs (1) on one part of a negative direction.

## 2. Applying the lemma to the phase condition

By diagonal phases on Alice the three $m_{ij}$ can be taken positive real. Indeed the oriented cycle product is precisely the phase consistency condition. In $W$ the diagonal sector is now the real matrix $M$. Any nonpositive-semidefinite two-dimensional pair block of $W$ already supplies a one-copy negative Schmidt-rank-two test. Otherwise NPT requires a real vector $s$ with $s^TM s<0$. If any coordinate vanishes we again have a one-copy witness.

Two entries have the same sign. Multiply $s$ by $-1$ if necessary and relabel the entries as $s_i,s_j>0$ with third index $k$. Write
$$x=s_i|ii\rangle+s_j|jj\rangle,\qquad y=s_k|kk\rangle.$$
A negative $f$ is already sufficient. Otherwise the negativity on $x+y$ and $g\ge0$ imply $|h|^2>fg$.

Write $H_{ij}=\left(\begin{smallmatrix}p&m_{ij}\\m_{ij}&q\end{smallmatrix}\right)$ in the indicated order. Here $p,q>0$ and $pq=m_{ij}^2$. Factor $x$ as in the lemma with
$$a_l=\sqrt{s_l}\,t_l|l\rangle,\quad b_l=\sqrt{s_l}\,t_l^{-1}|l\rangle,\qquad
l=i,j,\quad (t_i/t_j)^2=\sqrt{q/p}.$$
The diagonal terms in (1) give $s_i^2 C_{ii}+s_j^2 C_{jj}$. The two remaining terms give $s_i s_j(p\sqrt{q/p}+q\sqrt{p/q})=2s_i s_j m_{ij}$. This is exactly $f$, proving (1) and the theorem. In fact only the rank-one condition on the selected pair was needed. The other pair blocks may be full rank if a same-sign pair of this kind is known.

## 3. An explicit rank-five example outside the symmetric-support orbit

Use the vectors
$$s_{ij}(t)=(\sqrt t|ij\rangle+|ji\rangle/\sqrt t)/\sqrt2,\quad d=(|00\rangle-|11\rangle)/\sqrt2,\quad
e=(|00\rangle+|11\rangle-2|22\rangle)/\sqrt6.$$
Write $[v]=|v\rangle\langle v|$, with no assumption on its norm. For $1<t\le6/5$ set
$$
T_t=\frac32\left([d]+[s_{01}(t)]+[s_{20}(t)]+[s_{12}(t)]\right)+[e].
$$
Normalize by the trace. At $t=1$ this would be the symmetric $x=1/7$ example of [Song, Chen and Wang](https://arxiv.org/abs/2509.21258) and [Lei et al.](https://arxiv.org/abs/2608.03710). The asymmetric change preserves $M$. For $x=|00\rangle+|11\rangle$ and $y=|22\rangle$ the unnormalized values are $f=10/3$, $g=2/3$, $h=3/2$. Thus $|h|^2/(fg)=81/80>1$, proving NPT, and $(81/80)^{56}>2$ proves the copy bound. The constants at the symmetric point agree with Zeiss.

**No invertible local symmetrization.** Identify vectors with matrices. If invertible local matrices sent the range into symmetric matrices, there would be an invertible $L$ such that $LX$ is symmetric for every coefficient matrix $X$ in the range. This follows by a common congruence canceling the right local multiplier. The range contains every traceless diagonal matrix, forcing $L$ diagonal by independently varying each pair of diagonal entries. Each oriented pair imposes $L_{jj}=tL_{ii}$, giving $t^3=1$, a contradiction. Orthogonality of the five spanning vectors gives rank five.

**One-copy undistillability.** We adapt the kernel minimization in [Titov, Sec. 2](https://github.com/DTitovAI/physics-commons-research/blob/335067c3a6b7ab07189a65a53ac236c01f34f243/pc-90449-separable-endpoints/proof.md). For a coefficient matrix $X=\left(\begin{smallmatrix}U&s\\p^T&y\end{smallmatrix}\right)$, $U$ of size two, direct partial transposition bounds the form below by
$$
a\|U\|_F^2+\beta(\|s\|^2+\|p\|^2)+c|\operatorname{Tr}U|^2+
r\Re(\overline y\operatorname{Tr}U)+2|y|^2/3,
\qquad a=1/7,\ \beta=1/6,\ c=3/4,\ r=3/2.
$$
Indeed the $01,10$ block dominates $I/7$ because $(3t/4-1/7)(3/(4t)-1/7)$ decreases on the interval and at $6/5$ exceeds $(7/12)^2$, the squared off-diagonal. Both mixed blocks have diagonal at least $1/2$ and off-diagonal $-1/3$. The diagonal sector has planar coefficient $1/6\ge a$ in addition to the trace term shown.

If $y=0$ this suffices. Otherwise scale to $y=1$. A nonzero right kernel vector exists when $\operatorname{rank}X\le2$ and has nonzero planar part. Conjugation by a block unitary on the plane preserves the lower bound. We can therefore take the kernel vector as $(1,0,\xi)^T$ and put $h_0=|\xi|^2$. Then $p_1=-\xi$, $U_{11}=-\xi s_1$ with internal indices $1,2$. The cost of the first diagonal entry is at least $(a+\beta/h_0)|U_{11}|^2$, with that entry zero if $h_0=0$. Dropping other unused positive costs and minimizing the diagonal quadratic yields
$$
L(h_0)=2/3+\beta h_0-\frac{r^2}{4}\frac{D(h_0)}{1+cD(h_0)},\qquad
D(h_0)=1/a+h_0/(a h_0+\beta).
$$
Indeed at fixed sum of the two diagonal entries, their weighted squared cost has minimum equal to the squared modulus of that sum divided by $D$. Completing the remaining scalar square gives $L$. Now $L(0)>0$ and
$$L'\ge\beta-\frac{r^2}{4\beta(1+c/a)^2}>0,$$
since $D'\le1/\beta$ and $D\ge1/a$. This proves the one-copy assertion.

**Comparison with imperfect symmetry.** At $t=6/5$, the sufficient observable test of Zeiss, Proposition 3, fails on the original operator. Put $\Delta=(3/4)(t+t^{-1}-2)=1/40$. The antisymmetric mass is $\eta=3\Delta/2$. For every Hermitian contraction $X$ with diagonal $d_X$, expansion gives
$$\operatorname{Tr} T_t(X\otimes X)\ge d_X^T M d_X+\Delta\sum_{i<j}(d_X)_i(d_X)_j.$$
Each omitted contribution is nonnegative since $|C_{ij}|\le 3/4=m_{ij}$, bounding the real part of the squared off-diagonal entry of $X$ by its squared modulus. Here $M\succeq-I/100$ by the two-dimensional symmetric block with diagonal $5/3,2/3$ and off-diagonal $3/(2\sqrt2)$, together with the remaining eigenvalue $1/6$. The pair sum is at least $-1$ on $[-1,1]^3$ by checking vertices of this multi-affine function. Thus the correlation is at least $-3/100-\Delta>-2\eta$, precluding the strict test. The argument in Sections 1–2 balances a single pair and keeps the exact cross term. We make no claim against arbitrary preprocessed versions of the earlier tests.
