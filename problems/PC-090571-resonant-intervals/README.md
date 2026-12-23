# Uniform instability of the entire ideal pulse family under radius-one perturbations

For [PC-90571](https://github.com/OpenRSI-Foundation/physics-commons/issues/4144), the perfect flip alone might suggest choosing the transverse pulses to be odd multiples of $\pi$, with arbitrarily strong longitudinal disorder. We rule out **all** such choices. More generally, there is a quantitative necessary detuning condition.

**Theorem.** Fix any $`0<\epsilon\le1`$. There are constants $`\kappa>0`$, $`n_*\in\mathbb N`$ and $`N_*`$ depending only on $\epsilon$. If $`N\ge N_*`$ and at most $\kappa N$ transverse fields have distance greater than $\epsilon/2$ from $\pi+2\pi\mathbb Z$, there is an allowed period-one perturbation of radius one and strength $\epsilon$ for which the signed, normalized autocorrelation at cycle $`n_*`$ is below $1/2$. This holds uniformly in all longitudinal fields and couplings in the question.

The cycle count can be extremely large but is independent of $N$. This excludes sequences whose detunings converge to zero in empirical probability even along a subsequence. [Huang's Conjecture 2](https://arxiv.org/abs/2309.05641) motivates the question. The mechanism here is a deliberately chosen local drive creating exact resonances, without either an infinite-time average or an assumption of generic perturbations. General detuned arrays remain open.

## 1. Disjoint intervals with equal boundary bonds

During the first half round each $`J_i`$ to a grid value within $\epsilon/2$ using the perturbation centered at $i$. Fix a finite grid covering $`[-20,20]`$ and let $M$ be its size. During the second half correct every close transverse field to the nearest odd multiple of $\pi$, costing at most $\epsilon/2$ at each site. Call the resulting base cycle $U$.

Partition the sites into full consecutive blocks of length $B=10M$ and a leftover. Discard each full block with a far-detuned site. In every other block color the $B-1$ internal bonds by their rounded couplings. Starting at the first available bond $a$, find the last remaining bond $b$ of that color. If $a=b$, skip just that bond. Otherwise retain the support $`[a,b+1]`$ with interior sites $a+1,\ldots,b$ and continue at bond $b+2$. The retained supports are disjoint. Each step eliminates a color forever and loses at most two bonds relative to the number of interior sites covered. Hence at least $B-1-2M$ interior sites are covered per good block.

Take $`\kappa=1/(20B)`$ and $`N_*=20B`$. At least $0.9N$ sites are in good blocks. The covered interiors therefore occupy at least $`0.9(1-1/B-2M/B)N>N/2`$ sites.

## 2. Exact local resonances

For a retained support write

$$
 D_j=Z_j Z_{j+1},\qquad P=(I-D_aD_b)/2,\qquad
 X_I=\prod_{a<j\le b} X_j,\qquad
 G=\prod_{j=a}^{b+1}\exp(i h_j^z Z_j/4).
$$

Use the traceless Hermitian generator $`H_I=G P X_I G^*`$. The two boundary bonds change sign together under $`X_I`$, so $P$ commutes with it. The Ising energy is unchanged on the range of $P$: the two equal boundary couplings multiply opposite signs. All other bonds are unchanged. Consequently $`H_I`$ commutes with the Ising layer even across the support endpoints.

Up to scalar phases the combined onsite operation on the support is $`G(\prod_{j=a}^{b+1}X_j)G^*`$, since $X e^{-ihZ/2}=e^{ihZ/4}X e^{-ihZ/4}$. The longitudinal and Ising operations commute, so the cycle can be written with that onsite operation after the Ising layer. The simultaneous flip preserves $P$ and commutes with $`X_I`$. Off-support onsite operations commute as well. Thus $`[H_I,U]=0`$ and $`U^{-1}Z_jU=-Z_j`$ for the covered sites.

## 3. Realizing a small angle with nearest-neighbor controls

We justify why a long string generator can be used with the **fixed** radius one. For any fixed segment length $s\le B$ and time budget $`a>0`$, words in one-site and nearest-neighbor Pauli rotations with total absolute angle less than $a$ contain a neighborhood of the identity in $`SU(2^s)`$.

For completeness the skew Pauli generators generate the full Lie algebra. Inductively, from the full algebra on the first $s-1$ sites and a coupling across the last edge, commutation on the first factor spans all traceless first-factor matrices coupled to the fixed last Pauli, by simplicity of $`\mathfrak{su}(2^{s-1})`$ (in Hermitian coordinates). Last-site rotations give the other Pauli directions. Together with the local algebras these span all traceless generators. For any $`\eta>0`$ the real span of $`\operatorname{Ad}_w X`$ over basic generators $X$ and words of cost less than $\eta$ contains every nested bracket, by taking mixed derivatives at zero of successive conjugations. The span is closed in finite dimension. Choose a basis of $d=4^s-1$ such conjugates with $`\eta<a/(4d)`$. The product of $`w_j\exp(t_j X_j)w_j^{-1}`$ has invertible derivative at zero. The inverse function theorem with $`\sum|t_j|<a/2`$ proves the neighborhood claim.

Use $a=\epsilon/4$ and choose one integer $`n_*`$ so large that every $`\exp[-i\pi H_I/(2n_*)]`$ belongs to the corresponding neighborhood. This is uniform because there are finitely many lengths and $`\|H_I\|\le1`$. Implement the words on disjoint supports in parallel during the second half with spare amplitude $\epsilon/2$. More explicitly, with $`S(t)`$ the corrected onsite evolution measured from the start of that half, an added control $`S(t)K(t)S(t)^*`$ realizes a right factor generated by $K$ in the interaction picture. To obtain the desired factor $W$ on the **left** of the completed onsite layer, implement $`S(1/2)^*WS(1/2)`$ on the right by conjugating the word by that onsite unitary. All these conjugations preserve norms and supports. Each support runs just one pulse at a time, assigned to a site on its edge or its single site. Its total duration fits in the half-period. The onsite correction and the pulse at each center cost at most $\epsilon$ together. Repeat this identical piecewise continuous schedule each period.

## 4. The observed correlation

The actual cycle is $WU$ with $`W=\prod_I\exp[-i\pi H_I/(2n_*)]`$. By commutation, after $`n_*`$ cycles each support contributes

$$
 \exp(-i\pi H_I/2)=G[(I-P)-iPX_I]G^*.
$$

For a covered site the conjugation flips $`Z_j`$ on $P$ and preserves it on $I-P$. These subspaces have equal dimension because $`D_aD_b`$ is a nonidentity Pauli even for consecutive bonds. Thus the normalized signed autocorrelation of every covered site is zero. Each other site contributes at most one by Hilbert–Schmidt Cauchy–Schwarz. The average is strictly below one half, and for every $`c>0`$ the fixed $`n_*`$ eventually lies in the proposed exponential window.

Run `python3 check.py` to audit packing on 52,451 color words and the energy and trace cancellation on all spin configurations through eleven interior sites. The local reachability proof is exact and does not use a finite-order pulse approximation.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
