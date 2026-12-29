# A depth bound for Clifford encoding via Pauli propagation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result for [PC-90445](https://github.com/OpenRSI-Foundation/physics-commons/issues/3533).** Let $r=1.8392867552\ldots$ be the positive root of $r^3=r^2+r+1$. A unitary Clifford encoder of an $[[n,k,d]]$ stabilizer code on $n$ wires with $k>0$ has two-qubit depth

$$
 D\ \ge\ \log_r\!\left(d\sqrt{k/n}\right).
 \tag{1}
$$

Two-qubit layers may use arbitrary disjoint two-qubit Cliffords. Single-qubit Cliffords are free. In particular for constant rate and linear distance the coefficient of $\log_2 n$ in the lower bound is $1/\log_2 r$, about $1.137$. The usual doubling estimate gives coefficient one. The result holds without CSS or LDPC assumptions and without any bound on the total size. Section 5 locates a set of gates of nearly full logical rank in a linear-size encoder. The bounds permit logarithmic depth with a sufficiently large constant, leaving the existence question open.

## 1. Counting formal Pauli paths

Use the three formal single-qubit symbols of [the branching argument](branching.md). Substitute the image under every gate for each symbol separately. Record one path to each resulting nonidentity factor. Keep multiplicities as nonnegative **integers**, without reducing $X+Y+Z$ or cancelling any factors. A path ending at a wire witnesses a possible contribution there. For an individual input Pauli every wire occupied by its actual image must be reached by some path, because the product of the formal outputs is its actual output up to phase. We may also count paths for many input Paulis simultaneously by addition.

Here is the full list of nontrivial count transformations up to permuting symbols independently on the input and output wires and relabeling the two wires:

$$
 (x,y,z;u,v,w)\longmapsto(x,y,z+u+v;u,v,w+x+y).
 \tag{2}
$$

To see this, the image of either input's binary symplectic plane projects to the two output wires by two $2\times 2$ binary matrices. Their determinants sum to one, so the projections have ranks two and at most one, respectively. If the second projection is zero the other input's plane is on the other wire by symplectic orthogonality. The resulting map just permutes symbols and wires. Otherwise exactly one symbol $z$ stays on the first wire alone. All images from the other input commute with it, so their first-wire factors are identity or the image of $z$. The other input's second projection must have rank two and its first must then have rank one by orthogonality with the spreading symbols. Thus precisely two of its symbols contribute to the image of $z$. Interchange the roles of the wires for the remaining statement. This proves (2).

## 2. A quadratic bound for one receiving wire

We give a function $V$ symmetric in its three nonnegative arguments such that, for any $x,y,z,b\ge0$,

$$
 V(x,y,z+b)+(x+y)^2\ \le\ r^2 V(x,y,z)+b^2 .
 \tag{3}
$$

Using (3) on both wires with $b=u+v$ and $b=x+y$ will cancel the last terms. This cancellation in the estimate does not require any actual path cancellations.

Put
$$
 v=(r^2,r,1)^T,\qquad w=(r+1,r^2-1,1+1/r)^T.
$$
Let $P$ be the unique real symmetric matrix with diagonal $(55,47,40)/100$ and $Pv=w$. The three equations for the off-diagonal elements have determinant $-2v_1v_2v_3\ne0$. Write $P_{12}=D_0,P_{13}=E_0,P_{23}=F_0$. For reproducibility the entries are
$$
 D_0=\frac{v_1(w_1-P_{11}v_1)+v_2(w_2-P_{22}v_2)-w_3+P_{33}}{2 v_1v_2},
 \qquad E_0=w_1-P_{11}v_1-D_0v_2,
 \qquad F_0=w_2-P_{22}v_2-D_0 v_1 .
$$

For a vector $q$ of length three write $V(q)=\max_{\pi} (\pi q)^T P (\pi q)$ over all coordinate permutations. Here and below $q^T$ denotes transpose. To verify (3) choose a permutation attaining the maximum for the output, so that the receiving coordinate is at index $a$. Name the other two input coordinates $x,y$ in their output order, which is allowed because $V$ is symmetric. Write $q=(x,y,z)^T$ and let $U_a$ send $q$ to the output ordering before adding $b$. Thus $U_1 q=(z,x,y)^T$, $U_2q=(x,z,y)^T$, $U_3q=(x,y,z)^T$. Let $e_a$ be the coordinate unit vector and $c=(1,1,0)^T$.

The difference of the left side of (3) and $b^2$ is at most its unrestricted quadratic maximum over the scalar added at index $a$ in this fixed ordering. Since $P_{aa}<1$ this gives

$$
 (U_a q+b e_a)^TP(U_a q+b e_a)+(c^T q)^2-b^2
 \le r^2 q^T(P-W_a)q,
$$
$$
 W_a=P-r^{-2}\left[cc^T+U_a^T
 \left(P+\frac{P e_a e_a^T P}{1-P_{aa}}\right)U_a\right].
 \tag{4}
$$

The following rational inequalities and one null vector certify $q^T W_a q\ge0$ for $q\ge0$.

* $P_{11}>0$, $P_{11}P_{22}-P_{12}^2>0.09$, $\det P>0.02$. All entries of $P$ lie in $(0.16,0.56)$.
* For all $a$, $(W_a)_{11}>0.003$ and the determinant of the leading $2\times 2$ submatrix exceeds $0.00004$.
* $W_1 v=0$. For $a=2,3$ every entry of the last column of $W_a$ is greater than $0.02$.

Indeed for $a=1$ subtract $q_3 v$ from $q$ without changing the quadratic form. The last coordinate vanishes, so the positive leading submatrix suffices. For $a=2,3$ the terms involving $q_3$ are nonnegative. This proves (3).

Here are details for checking the certificate with rational arithmetic. The cubic gives $1/r=r^2-r-1$ and $1.83928675521<r<1.83928675522$, by direct substitution and monotonicity. Reduce products to degree at most two using $r^3=1+r+r^2$. Evaluate positive terms at the lower endpoint and negative ones at the upper endpoint for lower bounds. This gives $0.39857<D_0<0.39858$, $0.24556<E_0<0.24557$, $0.17015<F_0<0.17016$ and the stated bounds in (4) using the unrounded entries. For the null vector, $U_1 v+e_1(c^T v)=rv$ and $e_1^T P(rv)=c^T v$. The added scalar $c^T v$ is therefore a maximizer in (4), and $r^2w=c(c^Tv)+rU_1^T w$ gives $W_1 v=0$. The [exact verifier](check_depth.py) checks these signs and the null vector directly in the cubic field.

## 3. Total growth

Let $K=\mathbf 1^T P\mathbf 1$, where $\mathbf 1=(1,1,1)^T$. As $P$ is positive definite, $V$ is convex. Averaging the argument over the six permutations shows
$$
 V(q)\ge K\left(\frac{q_1+q_2+q_3}{3}\right)^2.
$$
Sum $V$ over wires. In each layer, (2) and two applications of (3) increase this total by a factor at most $r^2$. Local gates preserve it.

Initialize all three symbols once on each of the $k$ logical wires and no symbols on the others. The initial total is $kK$. The $3k$ actual propagated Paulis are all nontrivial logicals, so their path count, summed over all output wires and symbols, is at least $3kd$. By Cauchy–Schwarz over the $n$ wires the final total is at least $K k^2d^2/n$. This gives (1).

For the **formal** growth estimate, the base $r$ cannot be decreased even with a constant prefactor. On two wires with identical triples use (2), reordering both output triples by moving the receiving symbol to the first position. A Clifford giving (2) exists, for example a controlled-$Z$ with the appropriate labeling. Single-qubit Cliffords can perform any permutation of the three symbols. Thus the update is $(x,y,z)\mapsto(x+y+z,x,y)$ on each wire. Its positive eigenvector $v$ has eigenvalue $r$. The all-ones initial triple dominates $v/r^2$ coordinatewise, proving the growth claim even for integer initial counts. Actual Pauli weights in this example never exceed two. No sharpness claim for the true encoder depth follows.

## 4. How many large propagated Paulis can occur late?

Consider a suffix of $h$ layers on $n$ wires. For $i=1,\dots,3n$ let $a_i$ be the weight at the output of the actual Pauli starting at symbol $i$ of this suffix. Then
$$
 \sum_i a_i^2 \le C n r^{2h}
 \tag{5}
$$
for an absolute $C$. Indeed let $M$ be the nonnegative $3n\times 3n$ substitution matrix counting formal paths for that suffix. The total potential on nonnegative inputs is bounded above and below by constant multiples of the squared Euclidean norm, by positive definiteness and fixed dimension of the three-symbol form. The layer bound implies $\|Mx\|_2\le C_1r^h\|x\|_2$ first on nonnegative inputs and then on all real ones by $|Mx|\le M|x|$ entrywise. Each $a_i$ is at most the sum of column $i$ of $M$. Apply the same norm bound to $M^T\mathbf 1_{3n}$ to get (5).

If $\delta$ denotes minimum correction weight for a propagated Pauli, then $\delta\le a_i$. Count all single-wire symbols of correction weight greater than $t$ at layer boundaries with at most $h$ layers still to run. By (5) and a geometric sum there are at most $C_2 n r^{2h}/t^2$ of these symbols. Intermediate local Clifford permutations on a wire can be absorbed at the next two-qubit gate and create no additional branching relations.

## 5. Location of large triples in a linear-size encoder

Suppose now the family has constant rate, linear distance and linear gate count. Take $t=n/(\log n)^2$. A triple consists of a Pauli immediately before a two-qubit gate and its two nonidentity factors immediately after, all propagated to the end. Use the formal coefficient functionals on the $2k$-dimensional logical Pauli space in [the branching proof](branching.md), now computed modulo two. The triples with all three correction weights above $t$ carry functionals of rank $2k-o(n)$ by Section 5 of that proof.

Set $h=\lfloor\log_r(n/(\log n)^3)\rfloor$. At boundaries with at most $h$ layers remaining there are $O(n/(\log n)^2)$ occurrences of large symbols in total. Each triple at a gate starting at such a boundary uses its own input occurrence. Discarding their functionals loses at most this much rank. Thus the triples in the first $D-h$ layers already have rank $2k-o(n)$. In particular, if $D=\log_r n+o(\log n)$, this rank must occur within the first $o(\log n)$ layers. This locates a necessary feature of a hypothetical near-minimal-depth, linear-size solution.

## 6. Reproducible checks

Use Python 3.10 or newer with assertions enabled and run `python3 -B -Werror check_depth.py`. The [saved output](depth_checks.txt) records the cubic-field checks, classification of all 720 ordered binary symplectic bases on two qubits and the negative control for replacing $r$ by $1.8$ in the formal growth estimate. The test does not infer a code construction or a physical depth lower bound from the two-wire growth example.
