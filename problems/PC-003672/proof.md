# Parallel product surgery can lose an unbounded factor in distance

**Answer to PC-3672.** The general claim is false even for three disjoint two-body logical $ZZ$ measurements with attachment weight two. There are distance-$\Theta(r^2)$ data codes with protected merged distance at most $8r-2$. For example $[[54018,18,55]]$ drops to at most 54. The large factor is an asymptotic statement.

I use the Definition 1 and Appendix E conventions of [QGPU, v2](https://arxiv.org/pdf/2603.05398). This leaves its conditional Theorem 16 and its listed finite examples intact. The data seeds below have the identity as their cyclic support pattern. The questions in Definition 1 and the posted card impose regular cyclic support but no connectedness or lower bound of two on its row weight.

## 1. Data patches

Take an integer $r\ge7$, and set
$$
 b=2r-1,\qquad t=r(r-1),\qquad u=-r^2.
$$
Take any odd $L>r^2(r^2+b-1)$ coprime to $b$, for instance $2br^4+1$. Work in $\mathbb F_2[x]/(1+x^L)$ with exponents modulo $L$. Write $D_c=1+x^c$, $\chi=\sum_{i=0}^{L-1}x^i$. Take
$$
 H_a=\mathrm{diag}(D_t,D_u,D_u),\qquad H_b=D_b I_3,
 \qquad A=H_a\otimes I_3,\quad B=I_3\otimes H_b .
$$
Both seeds have one nonzero binomial per row and column, with distinct exponents. The determinant of the second is coprime to $\chi$ since $\gcd(b,L)=1$ and $L$ is odd. Write $*$ for binary transpose, i.e. transpose with inversion of $x$. The checks are $H_X=(A\ B)$ and $H_Z^*=(B\ A)^{\mathsf T}$ where the latter notation just stacks $B$ above $A$.

The code splits as nine disjoint sectors $(i,j)$ with two $L$-site clusters each, called left and right. In one such sector, with $a=t$ or $u$, the $Z$ center equation is
$$
 D_a z_L +D_b z_R=0.
$$
Its stabilizers are $(D_b s,D_a s)$. The two cluster parities classify the logical $Z$ operators exactly. Indeed the space of solutions has dimension $L+1$ because $D_b$ maps onto the even subspace. Stabilizers have dimension $L-1$ since their kernel consists of constant strings. All stabilizers have zero parities, and the two full clusters give independent parities. The analogous $X$ equations swap the steps and reverse them, with the same conclusion. There are thus 18 logical qubits in $18L$ physical qubits.

## 2. Exact distance

Interpret a left bit at $i$ as the edge $i\to i+a$ of a cyclic graph, and a right bit as $i\to i+b$. A zero syndrome means even degree at every vertex. Orient each closed trail of an Euler decomposition along its traversal. Any nonzero total parity pair entails a trail with at least one odd edge count among the two types. Its signed step counts $m,n$ obey
$$
 ma+nb=0\bmod L,\qquad |m|+|n|\le\text{trail length}.
$$
The parity of the signed counts equals the parity of the unsigned counts. A trail of integer length shorter than $|a|+b$ has $|ma+nb|<L$, so equality holds over the integers. Since both $t,u$ are coprime to $b$, any nonzero solution has norm at least $|a|+b$. Conversely a walk with step counts $(b,-a)$ closes, and retaining edges of odd multiplicity keeps the odd left parity. This proves distance $|a|+b$ in that sector. The reversed, exchanged steps prove the identical $X$ bound. A general nontrivial Pauli has a nontrivial pure component of no greater weight. Consequently
$$
 d=t+b=r^2+r-1 .
$$

## 3. The actual measurement and the surviving qubit

Use $H'_a=(e_2+e_3)e_1^{\mathsf T}$ and $H'_b=0$ as the binary attachment seeds, with $C=H'_a\otimes I_3$. Thus $H'_X=(C\ 0)$ and $H_Z'^*$ stacks $0$ above $C$. Both mixed products $H_X H_Z'^*$ and $H'_X H_Z^*$ equal $BC=CB$. This verifies commutation of the stated triangular merge. There are only one or two extra bits in nonzero dressings and the check weights stay bounded.

The auxiliary is initialized in the positive $X$ product state as for a $Z$-type measurement. To cancel the auxiliary $Z$ part of a product of merge generators with coefficient $s$, require $H_Z^*s=0$. This says each component of $s$ is a multiple of $\chi$. Its data image $H_Z'^*s$ is therefore exactly the span of three right-cluster pairs
$$
 Z_{R,2j} Z_{R,3j}, \qquad j=1,2,3,
$$
where each letter denotes a full cluster. The $X$ rows are dressed data checks or pure auxiliary checks, so they read out no additional data logical. In particular the left cluster $(2,1)$ retains both full-cluster $X$ and $Z$ as data-only normalizers, since the attachments in the merged $Z$ checks touch right clusters only. Their overlap is odd. They give a surviving anticommuting logical pair.

## 4. An explicit small error

On auxiliary sector $(1,1)$ select the stabilizer coefficient
$$
 S=\sum_{i=0}^{r-1} x^{it}\sum_{j=0}^{r-1} x^{jb}.
$$
Use the auxiliary $Z$ pattern $v=(D_b S,D_t S)$, of weight at most $4r$ by telescoping along the two sides. On data sectors $(2,1)$ and $(3,1)$ put the same left $Z$ pattern
$$
 f=\sum_{i=0}^{r-2} x^{it+rb}
       +x^{(r-1)t+rb}\sum_{j=0}^{r-1}x^{ju}.
$$
All unspecified bits are zero. In particular $f(1)=1$, with weight at most $2r-1$. The displacement identities $rb+u=t$ and $(r-1)t+rb+ru=0$ give
$$
 D_u f = \sum_{i=0}^{r-1}(x^{it}+x^{it+rb})=D_b S.
$$
One can read this equality as joining the end of each of the first $r-1$ intervals to the beginning of the next by one $u$ step, and closing the last interval by $r$ steps.

The lower merged $X$ syndrome is zero because $v$ is an auxiliary stabilizer. The upper syndrome has precisely two contributions in each target sector, $D_u f$ and $D_b S$, which cancel. The error is pure $Z$, so the $Z$ checks are automatic. It anticommutes with the surviving data-only full left $X$ of sector $(2,1)$. Every auxiliary-only gauge operator and every stabilizer commutes with that witness. The error is therefore protected-data nontrivial, regardless of the auxiliary gauge choice in Appendix E.

Its weight is at most $4r+2(2r-1)=8r-2<r^2+r-1$ for $r\ge7$. Dividing by $d$ proves a vanishing ratio. In particular connectedness restrictions, if added, would define a separate question.

For $r=7$, $L=3001$ already satisfies the size and gcd conditions. The two sector distances are 55 and 62. See [the independent walk search and binary lift check](verify.py).
