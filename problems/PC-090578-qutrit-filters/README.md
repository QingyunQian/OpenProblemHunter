# A one-sided obstruction to beating one half on the antisymmetric qutrit

Consider $n$ copies in [PC-90578](https://github.com/OpenRSI-Foundation/physics-commons/issues/4155). At some stage suppose the cumulative instrument, refined to individual Kraus maps, has the form

$$
 A_t\otimes (B_{t1}\otimes\cdots\otimes B_{tn}),\qquad
 \sum_t A_t^*A_t\otimes\bigotimes_i B_{ti}^*B_{ti}=I .
$$

Alice's $A_t$ can already act **jointly** on all copies. On Bob's side the factors can depend on the whole transcript. Local isometries can be undone or included in the subsequent protocol. We allow arbitrary joint two-way LOCC after this stage, with all flags retained. We even allow either choice of the factored party separately at each leaf, exchanging the names of the parties in that leaf.

**Theorem.** If every $B_{ti}$ has rank at most two, the optimal vanishing-error rate in this class is exactly $1/2$. More generally, to achieve $1/2+\delta$ with such a factorization but no rank cap, the total weakest-direction weight defined below must satisfy $\liminf T/n\ge\delta^2/4$. The bound applies to mixed intermediate outputs. It does not limit the unrestricted rate to one half.

[Ximing Wang's single-copy theorem](https://github.com/vexpaer/justsomepaper/blob/d0d45586d5cf3d025c81f97ce212bde488a5684b/papers/antisymmetric-locc-fidelity-gap/paper.tex) treats exact pure successes. The [two-copy separable analysis](https://github.com/vexpaer/justsomepaper/blob/d0d45586d5cf3d025c81f97ce212bde488a5684b/papers/antisymmetric-two-copy-sep/paper.tex) illustrates the importance of joint maps. Here we use a swap budget with only one factored side, averaged over an explicit ensemble before the final distillation.

## 1. Weights

Suppress $t$ locally. Let $H=A^*A$, $K_j=B_j^*B_j$, and

$$
 G_j=\operatorname{Tr}_{B_j}[(I\otimes K_j)\alpha_j]
     =(\operatorname{Tr}(K_j)I-K_j)/6 .
$$

The partial trace subscript denotes the input party at that site. Define the positive matrix $H_i$ by

$$
 \operatorname{Tr}(H_i X)=\operatorname{Tr}[H(X_i\otimes\bigotimes_{j\ne i}G_j)] .
$$

Choose an eigenbasis $e_a$ of $K_i$ with eigenvalues $k_a$. For $a=1,2,3$ put

$$
 x_{tia}=k_a\langle e_a,H_i e_a\rangle/6,\qquad
 s_{ti}=\sum_a x_{tia},\quad z_{ti}=\min_a x_{tia},\qquad T=\sum_{t,i} z_{ti}.
$$

Any choice within degeneracies works. The total budget is

$$
 W=\sum_{t,i}s_{ti}=n/2.
$$

Indeed $s_{ti}$ is the contraction of the leaf effect with $F_i/6\otimes\bigotimes_{j\ne i}\alpha_j$ by the swap identity. This operator is unchanged by exchanging the parties. Summing the effects gives $I$, and $\operatorname{Tr}F_i=3$.

## 2. Pure ensemble estimate

Within a leaf expand each copy of $\alpha$ into its three normalized wedges in the chosen common basis on both sides, each with probability $1/3$. This decomposition may depend on the leaf because it is a decomposition of that leaf's unnormalized output. For a resulting pure vector the entanglement entropy is at most the sum of the individual entropies of Bob's outputs by subadditivity.

Fix site $i$ and first keep the other wedge choices fixed, including their prior weights in the vectors. The two terms of a wedge $a<b$ give an output vector of the form

$$
 \frac1{\sqrt6}\left(\sqrt{k_b}\,v_a\otimes f_b-
                  \sqrt{k_a}\,v_b\otimes f_a\right).
$$

Here $f_a,f_b$ are the orthogonal unit images under Bob's filter after normalization when nonzero, and $v_a,v_b$ contain Alice's joint map and all other Bob outputs. A term with zero coefficient may simply be dropped. For a rank-at-most-two marginal the entropy times the vector's squared norm is bounded by twice the square root of the determinant on the two-dimensional span, using $h_2(p)\le2\sqrt{p(1-p)}$. For instance write $p=(1-x)/2$ and compare derivatives: the derivative of $h_2((1-x)/2)-\sqrt{1-x^2}$ changes from negative to positive once because $\sqrt{1-x^2}\operatorname{atanh}(x)/x=u/\sinh u$ decreases for $x=\tanh u$. The endpoint differences are zero.

Thus the contribution is at most $2\sqrt{k_a k_b}\|v_a\|\|v_b\|/6$. Summing over other wedge choices gives at most $2\sqrt{x_{tia} x_{tib}}$ by Cauchy–Schwarz: the sum of $\|v_a\|^2$ is precisely the $a$ diagonal of $H_i$. No factorization on Alice was used.

Writing $s=s_{ti},z=z_{ti}$, the sum over pairs is at most

$$
 s-z+2\sqrt{2z(s-z)}.
$$

This uses the arithmetic mean on the two larger entries and Cauchy–Schwarz on their square roots. A second Cauchy–Schwarz over all $t,i$ bounds the total average entanglement by

$$
 W-T+2\sqrt{2T(W-T)}\le n/2+2\sqrt{nT}. \tag{1}
$$

## 3. Operational meaning

Refine the remaining LOCC on this virtual pure ensemble. Average entanglement cannot increase: for any single local instrument apply concavity of entropy to the unchanged other marginal on average, refining discarded environments as well. No one needs to know the virtual wedge labels. If the final output on $m$ qubit pairs has overlap $F$ with the desired Bell tensor power, a pure component of overlap $f$ has marginal within trace distance $\sqrt{1-f}$ of the maximally mixed state. Its entropy is at least $m(1-\sqrt{1-f})-1$, by coupling the marginal eigenvalue distribution to the uniform distribution and conditioning on disagreement. Averaging gives

$$
 m(1-\sqrt{1-F})-1\le n/2+2\sqrt{nT}.
$$

For vanishing error this proves the claimed necessary weight. Rank at most two forces $T=0$. The matched-plane protocol of the question is eligible, gives a singlet with probability $1/2$ independently per copy, and concentration with an explicit abort output attains all strictly smaller rates. This proves sharpness.

The general protocol can keep both sides coherent across copies or retain all three directions before joint processing. Thus this result rules out a class of improvements to the matched-plane rate, leaving the full value of $D$ open.

Run `python3 check.py` for the algebraic margins and trace normalizations. A related result for [PC-90045](https://github.com/OpenRSI-Foundation/physics-commons/issues/845) treats a distinct restriction, with both sides factored, and computes a strong-converse exponent.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
