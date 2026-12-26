# The four-output classical EJM witness has maximum three

## Theorem

Assume independent sources and the four Bob outputs of PC-11625. The maximum of $S/3-T$ at $Z=0$ is exactly 3. In fact the upper bound $3+5Z$ holds whenever just the six Alice and Charlie one-body means vanish. No permutation invariance of the model or of its observed table is used.

## The two source distributions

Sample the responses to all three local settings on each end in advance, using the appropriate source and independent private coins. The resulting sign triples $a,c$ have independent laws $p,q$. Conditioned on these triples Bob has some probability law supported on
$$
 D=\{(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)\}.
$$
This reduction does not require Bob to have seen the private coins. Allowing him to maximize separately for each pair is an upper bound. Conversely the model with the sources sending whole triples is allowed.

For one unbiased end let $s_v=p(v)+p(-v)$ and $d_v=p(v)-p(-v)$ for $v\in D$. Then $\sum d_v v=0$, so all $d_v$ equal the same $d$ because the four columns sum to zero and have rank three. Peel off mass $4|d|$ of the uniform law on $D$ or $-D$ according to the sign of $d$. The remaining mass is distributed symmetrically on the antipodal pairs with weights $s_v-|d|$.

Mark a largest $s_v$ for Alice and a smallest one for Charlie. For the remaining weights write $w_v=\int_0^\infty {\bf1}_{w_v\ge t}\,dt$. Thus each source law is a convex mixture of just the following uniform laws:

* the two parity tetrahedra $D,-D$,
* the union of the antipodal pairs in a nonempty subset $J\subset D$, where for Alice $J$ contains her mark, and for Charlie $J$ excludes his mark or is the full set.

Indeed the nonempty superlevel sets have precisely these restrictions and an interval of thresholds of length $l$ contributes mixture weight $l|J|$. Ties present no problem. Each list has ten entries. The marks are fixed **before** decomposition. Independence makes the resulting joint law a convex combination of products of the two lists.

Multiply $a,b,c$ simultaneously by Alice's mark componentwise. This sends her mark to $(1,1,1)$, preserves $D$, preserves every term in $S,T$ because the three signs of the mark multiply to one, and preserves vanishing and absolute sizes of auxiliary correlators. Permute coordinates simultaneously. Charlie's mark can now be taken to be either $(1,1,1)$ (case 0) or $(1,-1,-1)$ (case 1). This is a single relabeling of a model. Averaging different relabelings could lose source independence.

## Two exact dual inequalities

Write
$$
 Y(a,b,c)=\sum_i b_i(c_i-a_i)-3\sum_{i,j,k\ {\rm distinct}}a_i b_j c_k .
$$
Its expectation is three times the witness. For case 0 take the correction
$$
 L_0={2\over9}\sum_i b_i\left[-a_i c_i+\sum_{j\ne i}(a_i c_j-2a_j c_i)\right].
$$
For case 1 take
$$
 \begin{aligned}
 L_1={}&b_1[-1+a_1(c_2+c_3)+(a_2+a_3)c_1]\\
 &+b_2[2-a_1 c_2+a_2 c_3+a_3 c_2]\\
 &+b_3[2-a_1 c_3+a_2 c_3+a_3 c_2].
 \end{aligned}
$$
Every monomial is auxiliary, since a three-party term has at least two equal indices. The sums of absolute coefficients are $14/3$ and $15$, respectively. For case $h$ define $U_h(a,c)=\max_{b\in D}(Y+L_h)$. For every pair $X,Y'$ of uniform supports on the lists above the finite certificate is
$$
 \sum_{a\in X,c\in Y'}U_h(a,c)\le9|X|\,|Y'|. \tag{*}
$$
Here are complete instructions to check the finite arithmetic. The [two output matrices](trace/check.txt) give the left side divided by the support sizes. Rows and columns start with $D,-D$, followed by admissible subsets in increasing size, lexicographically in the displayed order of $D$. The [verifier](verify.py) implements the following loops with exact integers and fractions.

~~~text
for h in 0,1
    for each of 64 pairs a,c in the sign cube
        form the three coefficients l_i of b_i in 9(Y+L_h)
        store max(l1+l2+l3, l1-l2-l3, -l1+l2-l3, -l1-l2+l3)
    for each of the 10 by 10 support pairs
        check that the sum of stored entries is at most 81 times the pair size
~~~

The verifier divides by nine earlier and computes the maximum by iterating the four allowed signs. Each matrix has largest entry 9. The corrections were found by linear programming, but (*) is a finite, rational certificate with no optimization assumption.

Apply (*) by bilinearity **after** taking the pointwise maximum. This bounds $\mathbb E(Y+L_h)$ by 9, while $|\mathbb E L_h|\le15Z$ in the original distribution. The individual vertex pairs need not satisfy the auxiliary equalities. Consequently $S/3-T\le3+5Z$ for unbiased ends, proving the requested upper bound.

## Attainment

Take the sources independently uniform on $D$. For each $a,c$, Bob draws uniformly among the four-output maximizers of $Y$ (that is, among those attaining the maximum within $D$). If $a=c$ the maximum is 6, otherwise it is 10, as follows by taking $a=(1,1,1)$ and $c$ the first or second representative. The mean is $(6+3\cdot10)/4=9$. The law is invariant under simultaneous even sign flips. They kill any monomial whose coordinate occurrence counts are not all of the same parity. Among the unwanted correlators this leaves only equal-index Alice-Charlie pairs, which vanish by independence and unbiasedness. The verifier also checks all 51 explicitly.

The four-term maximum is essential. Allowing arbitrary triples at Bob changes the optimization. The argument does not claim the off-slice coefficient 5 when the end marginals themselves are biased.
