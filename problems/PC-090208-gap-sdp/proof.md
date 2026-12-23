# Completeness of the nearest-neighbor LTI gap hierarchy for injective MPS ground states

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

**Theorem.** Under the assumptions of [PC-90208](https://github.com/OpenRSI-Foundation/physics-commons/issues/2181), the hierarchy of [Rai et al., Eq. (11)](https://arxiv.org/html/2411.03680v3) satisfies $`\lim_{n\to\infty}\gamma_n=\Delta`$.

The argument uses uniqueness of the infinite-chain ground state, in particular uniqueness among all infinite frustration-free states. No uniqueness or uniform gap for open chains is required. The key is a bound on the probability that an interval leaves the support of the infinite ground state, relative to the local energy. An absolute error at the ends of the interval would be inadequate because the dual energy density can be arbitrarily small.

## 1. The specified SDP and an interval second moment

Write $`H_{[m]}=\sum_{i=1}^{m-1}h_i`$ for the open sum. An $`n`$-site density matrix $\rho$ is LTI when tracing out its first site gives the same matrix as tracing out its last site under the natural identification. All translates of an interval observable inside it then have the same expectation. Write $`\rho(X)=\operatorname{tr}(\rho X)`$ and $`e=\rho(h_1)`$.

Let $`g_n(0)=h_1^2+\sum_{j=2}^{n-1}\{h_1,h_j\}`$ as in the question. One has

$$
 \gamma_n=\inf_{\rho\ {\rm LTI},\ e>0}\frac{\rho(g_n(0))}{e}. \tag{1}
$$

Indeed, the sum of the positive cone and the subspace of differences $I\otimes Y-Y\otimes I$ is closed. For a convergent sequence in the sum the positive parts have bounded trace since every difference is traceless, so they have a convergent subsequence. The dual cone consists of positive operators with equal end traces. Separation and normalization now give (1), since $e=0$ forces $`\rho(g_n(0))=0`$ by positivity of $`h_1`$ and Cauchy–Schwarz. The maximally mixed state has $`e>0`$.

For $2\le m\le n$,

$$
 \frac{\rho(H_{[m]}^2)}{(m-1)e}
 \le \frac{\rho(g_n(0))}{e}+\frac{2}{m-1}. \tag{2}
$$

In the left numerator divided by $m-1$, each anticommutator at separation $r\le m-2$ has coefficient $`1-r/(m-1)`$ by LTI. All terms at $r\ge2$ are positive semidefinite since the factors are disjoint and positive. The only possible loss is at $r=1$, where the absolute expectation is at most $2e$ by Cauchy–Schwarz and $h^2\le h$. The same comparison works for $m=2$.

Conversely, on a periodic ring of length $`L>2n`$, average a first positive energy eigenstate over translations and restrict to $n$ sites. Its ratio in (1) is at most the periodic gap $`\Delta_L`$. Indeed in the expectation of the periodic square divided by $L$ the forward and backward separations through $n-2$ supply exactly $`\rho(g_n(0))`$ and the remaining products are positive. Its energy per site is $`\Delta_L/L`$. Thus $`\gamma_n\le\Delta`$.

## 2. Virtual boundary coordinates

We give the transfer details to specify the normalization used in the gluing map. Use an injective tensor $A^x$ of bond dimension $D$ for the unique infinite-chain state. The state is translation invariant by uniqueness. In a unital gauge, with a diagonal faithful invariant density $\lambda$,

$$
 \mathcal E(X)=\sum_x A^x X A^{x*},\qquad
 \mathcal E(I)=I,\quad \mathcal E^*(\lambda)=\lambda,\quad
 \mathcal E^l(X)\longrightarrow I\operatorname{tr}(\lambda X).
$$

Here $`*`$ denotes adjoint. For completeness the spanning hypothesis makes some power of the transfer map strictly positivity improving, as is seen by testing each nonzero rank-one input against each nonzero vector. A positive definite Perron eigenmatrix follows by applying Brouwer to the trace-normalized map on density matrices and using that power. The denominator never vanishes there. Conjugating by the square root of the eigenmatrix and scaling gives the unital gauge. Its dual fixes a density by the same fixed point argument, faithful by strict positivity of the power. Diagonalize that density. Convergence follows by contraction of spectral oscillation on Hermitian inputs. For $`D>1`$ normalize a nonscalar input to minimum zero and maximum one. By compactness a fixed positivity-improving power sends every such input and its complement above a common positive multiple of the identity. The spectral width therefore shrinks by a uniform factor less than one, while the invariant mean remains fixed. The scalar case is immediate.

For strings $\mathbf x$ of length $l$ write $A^{\mathbf x}$ for the ordered product. Define

$$
 v_l(a,b)=\lambda_b^{-1/2}\sum_{\mathbf x}(A^{\mathbf x})_{ab}|\mathbf x\rangle,
 \qquad W_l|a,b\rangle=v_l(a,b).
$$

Then $`W_l^*W_l\to I`$ in norm by the transfer limit on matrix units. Let $`P_l`$ be the orthogonal projector onto $`\operatorname{ran}W_l`$. This is the support of the infinite MPS marginal, since the marginal is the sum of the projectors $`|v_l(a,b)\rangle\langle v_l(a,b)|`$ weighted by $`\lambda_a\lambda_b`$ (the vectors need not have norm one). In particular $`H_{[l]}P_l=0`$ by frustration freeness. The exact concatenation identity is

$$
 v_{u+v}(a,c)=\sum_b\sqrt{\lambda_b}\,v_u(a,b)\otimes v_v(b,c). \tag{3}
$$

Consequently the support on a larger interval is contained in the support on each subinterval tensored with the rest. Write $`p_l=\rho(I-P_l)`$ for any length-$`l`$ subinterval, well defined by LTI and nondecreasing in $l$.

## 3. Joining an interval to an arbitrarily large ring

Take $k$ large with $`\epsilon_k=\sup_{l\ge k}\|W_l^*W_l-I\|<1`$. Put

$$
 a_k=\frac{1-\epsilon_k}{(1+\epsilon_k)^2},\qquad
 b_k=\frac{1+\epsilon_k}{(1-\epsilon_k)^2}.
$$

Both tend to one. We claim that whenever $m\ge2$ and $m+2k\le n$,

$$
 \Delta a_k(p_m-2p_k)
 \le b_k\big((m-1)e+2p_{k+1}\big). \tag{4}
$$

Keep a central interval of $m$ sites and two adjacent buffers of $k$ sites each. The input order is left buffer, center, right buffer. For any $l\ge k$ define a linear map $T$ to a ring in the order center, length-$`l`$ segment, together with an auxiliary space of dimension $D^2$. On the two buffer supports set

$$
 T\big(v_k(a,b)\otimes x\otimes v_k(c,d)\big)
   =x\otimes v_l(c,b)\otimes|a,d\rangle .
$$

Set $T=0$ on the orthogonal complement of the product of the buffer supports. This is well defined by injectivity of $`W_k`$. It acts as the identity on the center up to reordering. For $P$ the product of the two buffer projectors (extended by the identity on the center),

$$
 a_k P\preceq T^*T\preceq b_k P. \tag{5}
$$

Indeed relative to the same coefficient array the input squared norm is between $`(1-\epsilon_k)^2`$ and $`(1+\epsilon_k)^2`$ times its squared Euclidean norm, and the output between $`1-\epsilon_k`$ and $`1+\epsilon_k`$ times that norm.

Write $`\sigma=T\rho_{m+2k}T^*`$ without normalization. The energy inside the center is at most $`b_k(m-1)e`$ by (5). The long segment has zero internal energy. At the seam from the long segment to the first center site, the pulled-back positive interaction annihilates the input support $`P_{k+1}`$ on the left buffer and first site, extended by the identity elsewhere. In fact, with a right buffer vector in its support, (3) replaces

$$
 \sum_b\sqrt{\lambda_b}\,v_k(a,b)\otimes v_1(b,f)
 \quad\text{by}\quad
 \sum_b\sqrt{\lambda_b}\,v_l(c,b)\otimes v_1(b,f)
 =v_{l+1}(c,f)
$$

in cyclic order, with the other factors carried along. The right buffer complement is killed. The other seam uses $`\sum_c\sqrt{\lambda_c}\,v_1(f,c)\otimes v_l(c,b)=v_{l+1}(f,b)`$ in the same way. Each pulled-back seam is bounded above by $`b_k(I-P_{k+1})`$ on its respective extended buffer by positivity, the kernel property and (5). Hence the right side of (4) bounds the entire output energy. Also

$$
 \operatorname{tr}\big(\sigma(I-P_m)\big)
 \ge a_k\,\rho\big(P(I-P_m)\big)\ge a_k(p_m-2p_k), \tag{6}
$$

since the center and buffer projectors commute.

For the periodic ground projector $`G_L`$ on $L=m+l$ sites and $`Q=I-P_m`$ on the fixed center, $`\|QG_L\|\to0`$ as $l\to\infty$. Indeed for all sufficiently large rings the periodic MPS vector is nonzero by injectivity of $`W_L`$ and is frustration free by (3) and cyclicity of trace. If the norm did not vanish, some sequence of normalized ground vectors would have a nonvanishing center defect. Compactness of density matrices on each fixed window about the center and a diagonal subsequence would give an infinite frustration-free state with that defect. This contradicts uniqueness. An infinite state annihilating each positive local term is a ground state by the local ground-state condition.

The same norm bound holds tensored with the auxiliary identity. Since $`\operatorname{tr}\sigma\le b_k`$,

$$
 \|Q\sigma^{1/2}\|_2\le
 \|(I-G_L)\sigma^{1/2}\|_2+\|QG_L\|\sqrt{b_k}
$$

in Hilbert–Schmidt norm. The output energy is at least $`\Delta_L\operatorname{tr}(\sigma(I-G_L))`$. Taking $l\to\infty$ at fixed input, $m,k$, and using (6) gives (4). This order of limits removes the absolute error before any division by the input energy. It also permits degenerate finite-ring ground spaces.

## 4. A relative estimate from infinite-volume uniqueness

Fix just one admissible buffer length $`k_0`$ and put $`s=k_0+1`$. We claim that for all sufficiently large $n$, uniformly over LTI inputs with $`e>0`$,

$$
 p_s\le C_0 e. \tag{7}
$$

Otherwise there are lengths tending to infinity and inputs with $`e/p_s\to0`$ and $`p_s>0`$. For each fixed $m\ge s$, (4) with $`k_0`$ gives

$$
 1\le p_m/p_s\le
 2+\frac{b_{k_0}}{\Delta a_{k_0}}\big((m-1)e/p_s+2\big)
$$

once the lengths are large enough. Choose $m\to\infty$ slowly along these inputs so $`m+2k_0\le n`$ and $`m e/p_s\to0`$. On the central $m$ sites consider the density matrix

$$
 \omega_m=(I-P_m)\rho_m(I-P_m)/p_m .
$$

Every internal bond has expectation $`e/p_m\to0`$ because it annihilates $`P_m`$. Meanwhile $`I-P_s`$ in the middle has expectation $`p_s/p_m`$ bounded away from zero by nesting of the supports. A local limit about this middle along a subsequence is an infinite frustration-free state with positive defect, again contradicting uniqueness. This proves (7). The conditioned states need not be translation invariant.

Use (4) once more with this fixed $`k_0`$, (7) and $`p_{k_0}\le p_s`$. We obtain a constant $`C_1`$ such that, for all sufficiently large $n$,

$$
 p_j\le C_1 j e,\qquad 2\le j\le n-2k_0 . \tag{8}
$$

This step keeps the constant independent of the variable buffer length used next.

## 5. Convergence, including a rate

The spectral-width contraction in Section 2 gives $`\epsilon_k\le C e^{-\alpha k}`$ for some $`\alpha>0`$ by finite dimensionality. Choose $`k=\lceil(2/\alpha)\log n\rceil`$ and $m=n-2k$. Then $`b_k/a_k=1+O(n^{-2})`$. Apply (4) with this new $k$ and (8) at lengths $k,k+1$. Uniformly over all LTI inputs of positive energy density,

$$
 \frac{p_m}{(m-1)e}\le
 \frac{b_k}{\Delta a_k}+
 \frac{2C_1 k}{m-1}+
 \frac{2b_k C_1(k+1)}{\Delta a_k(m-1)}
 \le \frac1{\Delta}+O\left(\frac{\log n}{n}\right).
$$

Finally $`H_{[m]}P_m=0`$ implies

$$
 ((m-1)e)^2=\rho\big((I-P_m)H_{[m]}\big)^2
 \le p_m\,\rho(H_{[m]}^2).
$$

Combining this with (2) and taking the infimum in (1) proves

$$
 \boxed{\displaystyle
 0\le\Delta-\gamma_n\le C\,\frac{\log n}{n}
 \quad\text{for all sufficiently large }n.}
$$

The constants depend on the interaction and the ground state. The compactness argument gives no effective uniform starting size over a class of interactions. Only the LTI dual constraints of the stated hierarchy have been used. No algebraicity assumption was needed.
