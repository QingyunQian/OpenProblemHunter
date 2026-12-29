# A size–depth tradeoff for arbitrary Clifford encoders

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This strengthens the depth result of [the quadratic certificate](depth.md) by charging for the number of two-qubit gates. Use the same assumptions, counting two-qubit depth $D\ge1$ and two-qubit gate count $G$. Single-qubit Cliffords are free. Let $r$ be the positive root of $r^3=r^2+r+1$.

**Theorem.** There is an absolute $0<\alpha<1$ such that, with $\theta=kd^2/(n r^{2D})$ and $c=1-r^{-2}$,
$$
          \theta\le
          \left(\frac{2G}{Dk}\right)^\alpha
          +\frac{1-\theta}{cD}.
 \tag{1}
$$
For a family with $k,d=\Theta(n)$ it follows that

* if $D\le\log_r n+O(1)$, then $G=\Omega(n\log n)$,
* if $G=O(n)$, then $D\ge\log_r n+(\alpha/2)\log_r\log n-O(1)$.

No LDPC or CSS assumption is used. The additional term is a lower order correction and the question of simultaneous linear size and logarithmic depth remains open.

## 1. The equality directions in the quadratic estimate

We use the notation and the exact inequalities proved in Sections 1–3 of [depth.md](depth.md). In particular $V(q)=\max_\pi (\pi q)^TP(\pi q)$ and $P$ is positive definite. For a branching gate, order the wires and symbols as in (2) of that proof. Write $q_1,q_2$ for the two input triples, with their last coordinates receiving additions $b_1,b_2$ from the opposite wire. Thus $b_1$ is the sum of the first two coordinates of $q_2$, and conversely for $b_2$. Let $q'_i=q_i+b_i e_3$ in these coordinates. Set
$$
 U_i=V(q_i),\qquad R_i=r^{-2}V(q'_i),\qquad
 U=U_1+U_2,\quad R=R_1+R_2.
$$
We have $R\le U$. We claim that for one absolute finite constant $C\ge1$,
$$
                  (R_1-R_2)^2\le C U(U-R).
 \tag{2}
$$

Fix permutations attaining the two output maxima. On each input order its first two coordinates according to that output permutation, keeping its receiving symbol last. This preserves the two $b_i$. Use $a_i$ for the position of the receiving coordinate in the maximizing output order, and $U_{a_i}^{\rm perm}$ for the permutation matrix called $U_{a_i}$ in [the depth proof](depth.md). The scalar maximizing the completed square in that proof is
$$
          b_i^*=\frac{e_{a_i}^TP U_{a_i}^{\rm perm} q_i}{1-P_{a_i a_i}}.
$$
Keeping the square term when applying the two single-wire bounds gives
$$
 U-R\ge Q(q_1,q_2):=
      \sum_{i=1}^2\left(
        q_i^TW_{a_i}q_i+
        r^{-2}(1-P_{a_i a_i})(b_i-b_i^*)^2\right).
 \tag{3}
$$
The two port terms cancel exactly by the definition of $b_i$. In (3) we used only $V(q_i)\ge q_i^T P q_i$. The matrix $W_1$ is positive semidefinite with kernel precisely the line through $v=(r^2,r,1)^T$, by its positive definite leading block and $W_1v=0$. Each $W_a$ for $a=2,3$ is strictly positive on every nonzero nonnegative triple, by its positive definite leading block and strictly positive last column.

If either $a_i$ is 2 or 3, equality $Q=0$ on nonnegative inputs forces that $q_i=0$. It then forces $b_i=0$, so that the other input has zero first and second coordinates. The other $W$ term forces this input to vanish too. Therefore $Q$ is strictly positive on the compact part of the nonnegative orthant where $U=1$. It has a positive minimum there. Since $|R_1-R_2|\le U$, (2) follows for these permutations by homogeneity.

If both $a_i=1$, $Q$ is a positive semidefinite quadratic form even on the full real space. Its kernel is exactly the line through $(v,v)$. Indeed vanishing $W_1$ terms first give $q_i=t_i v$. For these triples $b_i^*=t_i(r^2+r)$ by the null-vector calculation of [the certificate](depth.md). The square terms then require $t_1=t_2$.

For these fixed output orders, $R_1-R_2$ is represented by a quadratic polynomial $z^T T z$ on $z=(q_1,q_2)$, with $T$ symmetric. That polynomial vanishes on the kernel of $Q$, since two identical multiples of $v$ give identical ordered outputs. Let $z_0$ be the orthogonal projection of $z$ onto that kernel. Then
$$
 |z^TTz|=|(z-z_0)^TT(z+z_0)|
   \le 2\|T\|\,\|z-z_0\|\,\|z\|.
$$
The positive eigenvalues of $Q$ bound $\|z-z_0\|^2$ by a constant times $Q(z)$, while positive definiteness of $P$ bounds $\|z\|^2$ by a constant times $U$. This proves (2) from (3). The finitely many output orders admit a common $C$, including at ties of the maximizing permutations.

## 2. A higher power of the same potential

Choose $0<\eta\le\min(1,1/(2C))$. We will use
$$
         R_1^{1+\eta}+R_2^{1+\eta}
               \le U_1^{1+\eta}+U_2^{1+\eta}.
 \tag{4}
$$
The right side is at least $2^{-\eta}U^{1+\eta}$. If $R\le U/2$, the left side is at most $R^{1+\eta}$, which suffices. Otherwise put $t=(R_1-R_2)/R$. Concavity gives $x^{1+\eta}\le(1-\eta)x+\eta x^2$ for $x\ge0$, by the tangent bound for $x^\eta$ at one. Applying it to $1+t,1-t$ yields
$$
 R_1^{1+\eta}+R_2^{1+\eta}
 \le 2^{-\eta}R^{1+\eta}(1+\eta t^2)
 \le 2^{-\eta}U^\eta\big(R+2\eta C(U-R)\big)
 \le 2^{-\eta}U^{1+\eta}.
$$
The second inequality uses (2) and $U/R<2$. This proves (4). A gate that permutes wires and symbols also satisfies (4) directly. Thus both the original and the higher power estimates hold at every two-qubit gate.

## 3. Counting occupied gate positions

Count the formal paths from all three symbols on every logical input as in [depth.md](depth.md). Put $K=V(1,1,1)$. Immediately after $j$ layers let
$$
         a_{ij}=\frac{V(q_{ij})}{K r^{2j}}
$$
for wire $i$, where $q_{ij}$ is its count triple. Initially $k$ of these numbers equal one, and the rest vanish. For every $0\le j\le D$,
$$
                  \sum_i a_{ij}\ge k\theta,\qquad
                  \sum_i a_{ij}^{1+\eta}\le k .
 \tag{5}
$$
The first sum is nonincreasing and its final value is at least $k\theta$ by the distance estimate in Section 3 of the depth proof. The second sum is nonincreasing by (4).

For $0\le j<D$ call $(i,j)$ active if wire $i$ meets a two-qubit gate in layer $j+1$. On every inactive position $a_{i,j+1}=r^{-2}a_{ij}$. Each active pair has nonincreasing sum. Telescoping the losses over all layers therefore gives
$$
             c\sum_{\rm inactive}a_{ij}\le k(1-\theta).
$$
There are exactly $2G$ active positions. Using (5) and Hölder's inequality on these positions,
$$
     Dk\theta-\frac{k(1-\theta)}{c}
      \le \sum_{\rm active} a_{ij}
      \le (2G)^{\eta/(1+\eta)}(Dk)^{1/(1+\eta)} .
$$
This is (1) with $\alpha=\eta/(1+\eta)$.

For $k,d=\Theta(n)$ and $D\le\log_r n+O(1)$, the depth proof gives $D=\Theta(\log n)$ and $\theta$ is bounded below by a positive constant. Hence $G=\Omega(Dk)$. If $G=O(n)$ then $\theta=O(D^{-\alpha})$ by (1). Taking logarithms and using $D=\Omega(\log n)$ gives the second assertion.

The only finite algebraic input is the [exact quadratic certificate](check_depth.py), with [recorded output](depth_checks.txt). The argument above uses positive definiteness and compactness to obtain an absolute exponent. It does not optimize that exponent.
