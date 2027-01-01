# PC-91372 · A bounded coding remainder for all finite pure-state classical–quantum channels

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does entanglement-assisted classical communication always have a well-defined logarithmic correction?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091372/)

**Partial result**

For the specified class the assisted logarithmic message count has the same bounded-remainder expansion as the ordinary one. Theorem 2.11(a) of Baghali Khanian, Hayashi, Leung, Salek and Smith already gives the unassisted positive-variance result. The new converse controls codes with unrestricted prior entanglement. For all channels in this class the entanglement-assisted and unassisted logarithmic message counts both equal n(S(σ)−ln r) + √(n V(σ)) Φ⁻¹(ε) + O(1). Here σ is the entropy-maximizing average output, r the common output rank and V the entropy variance. Both the cube-root and logarithmic terms vanish. The result includes arbitrary finite families of noncommuting pure signals, with no symmetry condition, and holds even at ε = 1/2.

Earlier solution #16149 treats output sectors with two scalar Choi partial traces, including discrete memoryless channels. Two distinct nonorthogonal pure output signals already escape that class. This proof uses a spectral cutoff, two tilted output states and separate control of spectral intervals under the tilted states and under the signals. #16507 concerns the problem formulation.

Consider the classical–quantum channel that measures in a fixed input basis and emits $\rho_x=P_x/r$ for input letter $x$. The orthogonal projections $P_x$ all have rank $r$ and need not commute. The alphabet and output dimension are finite. Both coding models below use equiprobable messages, fixed average error $\varepsilon\in(0,1)$, a joint decoder and no feedback. The assisted model allows any prior finite entanglement depending on block length.

Let $\sigma$ be the maximum-entropy state in the convex hull of the outputs. Work on its support and set
$$
 H=-\ln\sigma,\quad h=S(\sigma),\quad V=\operatorname{Tr}\sigma(H-h)^2,
 \quad z=\Phi^{-1}(\varepsilon)
$$
with $\Phi$ the standard normal distribution function.

**Theorem.** If
$$
 P_x H P_x=\mu_x P_x \qquad\text{for every }x, \tag{1}
$$
then for both assisted and unassisted coding
$$
 \ln M^*(n,\varepsilon)=n(h-\ln r)+z\sqrt{nV}+O(1). \tag{2}
$$
In particular (1) is automatic for **every pure-state classical–quantum channel**. No hypothesis is made on the compression of $H^2$. All statements include the median error.

This concerns the bounded remainder beyond the Gaussian order of [2,3]. The earlier solution in [1] imposes scalar Choi partial traces in output sectors. In that class, the output on the maximally mixed input is scalar within every such sector and hence commutes with every output. Already the two pure letters $(\sqrt{3},\pm1)/2$ fail that necessary condition. The present class in turn need not include arbitrary classical stochastic channels.

The main issue is an $O(1)$ bound on the logarithm, requiring errors controlled on the $1/\sqrt n$ probability scale. On the converse side an interval just below the cutoff costs $O(1/\sqrt n)$ in **success amplitude**, because both its normalized dimension and its compressed probability are of order $1/\sqrt n$. Just one of these estimates would lose a square root.

## 1. Preliminaries

The maximizer is unique by strict concavity. Its support contains every output support. Indeed mixing in a state positive on the kernel creates eigenvalues proportional to the mixing parameter $t$ with positive total linear coefficient (diagonalize the compression to the kernel at first order), gaining order $-t\ln t$ against $O(t)$ on the old positive spectrum. The entropy derivative along each output gives $\mu_x=\operatorname{Tr}\rho_xH\le h$. For any law $\pi$ giving average $\sigma$, equality holds on its support. If $h=\ln r$, strict concavity forces identical outputs and both counts are bounded by $1/(1-\varepsilon)$. Hence assume $h>\ln r$.

Choose isometries $U_x$ with range projections $P_x$ and diagonalize
$$
 D_x=U_x^*(H-\mu_x)^2U_x=\operatorname{diag}(v_{xj}).
$$
For a word $w=x_1\cdots x_n$ write $U_w=\bigotimes_i U_{x_i}$ and $R=r^n$. Its $R$ internal columns are indexed by $j=(j_1,\ldots,j_n)$. Set
$$
 v(w,j)=n^{-1}\sum_i v_{x_i j_i}.
$$
If letters are drawn independently from $\pi$ and internal indices independently uniformly, the expectation of $v(w,j)$ is $V$ since every used $\mu_x=h$.

For an assisted code, the joint output and receiver side state for message $m$ is
$$
 \sum_w (U_w U_w^*/R)\otimes B_{mw},\qquad
 B_{mw}\succeq0,\qquad \sum_w B_{mw}=\omega. \tag{3}
$$
Indeed the channel first measures the input. The receiver marginal $\omega$ is message-independent by absence of signaling through local trace-preserving encoding. No assumption is made on the dimension of $\omega$.

## 2. A uniform spectral estimate

Assume $V>0$ until §5. Write $H_n'=\sum_i H'_{(i)}$ for the sum on distinct copies, where $H'=H+O(n^{-1/2})$ is Hermitian in operator norm and $U_x^* H'U_x$ is diagonal in the selected basis. We will use $H$ and just two such perturbations. Call a column high if $v(w,j)\ge V/2$.

For **any** unit superposition of high columns of a fixed $U_w$, the measurement distribution of $H_n'$ has distribution function within $O(n^{-1/2})$ of the mixture of normals obtained as follows. Use squared superposition coefficients as probabilities. For each column use mean and variance equal to those of $H_n'$ on that product column. In particular every interval of length one has probability $O(n^{-1/2})$ uniformly, even for a coherent superposition. For pure letters this is just scalar Berry–Esseen on the high words.

Here are details for general $r$. Let
$$
 M_x(t)=U_x^* e^{it H'} U_x,\qquad
 L_x(t)=\operatorname{diag}_j \exp(it m_{xj}'-t^2 v_{xj}'/2)
$$
where $m_{xj}',v_{xj}'$ are the mean and variance on the individual column of $U_x$. Then $v_{xj}'=v_{xj}+O(n^{-1/2})$. Uniform Taylor expansion at zero gives for small $|t|$
$$
 \|M_x(t)-L_x(t)\|_{\rm op}\le C t^2(n^{-1/2}+|t|),\qquad
 A^*A\preceq I-t^2D_x+C t^2(n^{-1/2}+|t|)I \tag{4}
$$
for either $A=M_x(t)$ or $L_x(t)$. For the first inequality the linear terms agree, and the compressed second moment is diagonal up to $O(n^{-1/2})$ since $U_x^*H^2U_x=D_x+\mu_x^2 I$. In the second inequality the quadratic coefficient for $M_x^*M_x$ is $(U_x^*H'U_x)^2-U_x^*(H')^2U_x=-D_x+O(n^{-1/2})$.

Telescope the difference of the two tensor products. In each summand bound the squared norm of the differing factor by the square of the first estimate in (4). For all remaining factors use the diagonal upper bounds in (4), positive for sufficiently small $|t|$. Their product on a high column is at most $\exp(-c n t^2)$ for $|t|\le c_0$, $n$ large, since the sum of the remaining $v_{x_i j_i}$ is at least $nV/2-O(1)$. The diagonal bound works on the entire high subspace. Taking square roots and summing bounds the characteristic function difference there by
$$
 C n t^2(n^{-1/2}+|t|)e^{-c' n t^2}.
$$
Apply Esseen smoothing [4] after dividing the spectral variable by $\sqrt n$, with frequency cutoff $c_0\sqrt n$. The comparison mixture has uniformly bounded density because its rescaled variances are at least $V/3$. The integral of the last bound divided by $|t|$ over $[-c_0,c_0]$ is $O(n^{-1/2})$ by substitution. This proves the estimate, including either convention at endpoints by continuity of the normals.

## 3. Achievability without assistance

For $V>0$ the ordinary coding expansion here is a special case of Theorem 2.11(a) of Baghali Khanian, Hayashi, Leung, Salek and Smith. Indeed every output $P_x/r$ is the restriction of the same positive operator $I/r$ to its support, which is exactly their singular case. This includes all pure-state families by $r=1$. Their result is more general in its unassisted scope. The direct proof below supplies the lower bound also for assisted coding by discarding the shared resource. Their ordinary converse cannot give the upper bound in that larger operational class by inclusion. Section 4 allows the input word to be correlated with a steered receiver system, retaining the common receiver marginal across messages and bounding the joint decoder. No assertion for arbitrary singular channels with assistance is made.

Set $a_n=nh+z\sqrt{nV}$ and $\ell=a_n-b$ for a fixed large constant $b>0$. Put $M=\lfloor e^\ell/R\rfloor$ and $Q=\mathbf1_{[\ell,\infty)}(H_n)$, using $H'=H$. Draw $M$ independent words from $\pi^{\otimes n}$. In each $U_w$ retain just its high columns, obtaining $V_w$. On this subspace
$$
 V_w^* Q V_w\succeq c I
$$
uniformly for large $n$ by §2 since the comparison means are $nh$ and variances lie between $nV/2$ and $O(n)$. Here and below constants in the $O(1/\sqrt n)$ error bounds may be chosen independent of fixed $b$ as $n$ becomes sufficiently large depending on $b$.

Form the matrix $W$ by concatenating $Q V_{w_m}$ and set $G=W^*W$. The columns of $WG^{\dagger/2}$, with inverse square root on the support and zero on the kernel, give rank-one effects summing to a projection. Group by message and complete to a measurement. Their overlaps with the retained original columns yield success probability at least
$$
 (MR)^{-1}\sum_m\|(\sqrt G)_{mm}\|_{\rm HS}^2 .
$$
This follows from $W^*[V_{w_1},\ldots,V_{w_M}]=G$. Dropped columns have nonnegative contributions.

Diagonalize each diagonal block of $G$ by a change of internal basis. For $a_i=G_{ii}\ge c$,
$$
 a_i-(\sqrt G)_{ii}^2\le
 \|(\sqrt G-\sqrt{a_i}I)e_i\|^2
 \le a_i^{-1}\|(G-a_i I)e_i\|^2 .
$$
The first inequality minimizes over scalar multiples of $e_i$, the second follows by spectral calculus. Hence the loss from $\operatorname{Tr}G/(MR)$ is at most $(c MR)^{-1}\sum_{m\ne k}\|G_{mk}\|_{\rm HS}^2$.

In expectation the dropped fraction is $O(1/n)$ by Chebyshev on $v(w,j)$. Thus the expected normalized trace is at least $\operatorname{Tr}\sigma^{\otimes n}Q-O(1/n)$. For the loss one may restore all dropped columns to upper bound each off-diagonal squared norm. Independence and $\mathbb E U_wU_w^*=R\sigma^{\otimes n}$ give the expected loss at most
$$
 c^{-1} M R\,\operatorname{Tr}(Q(\sigma^{\otimes n})^2)
 \le c^{-1}\sum_{j\ge0}e^{-j}\Pr_{\sigma^{\otimes n}}(H_n\in[\ell+j,\ell+j+1))=O(n^{-1/2}).
$$
The last estimate follows from scalar Berry–Esseen since $V>0$. The same theorem gives $\operatorname{Tr}\sigma^{\otimes n}Q\ge1-\Phi(z-b/\sqrt{nV})-O(n^{-1/2})$. Since the normal density at $z$ is positive, choosing $b$ large gives average success at least $1-\varepsilon$ for some deterministic code.

## 4. Converse with unrestricted prior entanglement

For $s=\pm1$ take
$$
 A=(H-h)^2,\qquad
 \tau_s=\sigma e^{-s K A/\sqrt n}/Z_s,\qquad H_s=-\ln\tau_s
$$
with $Z_s$ normalizing the trace and fixed $K>0$. Then $\ln Z_s=-s K V/\sqrt n+O(1/n)$, and both observables satisfy §2 because $U_x^* A U_x=D_x+(\mu_x-h)^2 I$. In what follows $H_{s,n}$ is the sum of the $H_s$ on all copies.

For each internal column of $U_w$ put $v=v(w,j)$, $\delta=n^{-1}\sum_i(h-\mu_{x_i})\ge0$ and $u=n^{-1}\sum_i(h-\mu_{x_i})^2\le C\delta$. Choose one of the two signs to make $s(v+u-V)=-|v+u-V|$. The mean $m_s$ of $H_{s,n}$ in that column satisfies
$$
 m_s=nh-n\delta-K\sqrt n|v+u-V|+O(1)
 \le nh-K\sqrt n|v-V|+O(1), \tag{5}
$$
absorbing $K\sqrt n C\delta$ into $n\delta$. The variance is $nv+O(\sqrt n)$ uniformly.

Suppose $\ell=\ln(MR)\ge a_n+b$ for large fixed $b$. Split the columns of each $U_w$ into at most four groups by sign and by high or low variance. Assign each group a cutoff $\lambda=\ell$ for high columns and $\lambda=\ell-\sqrt n$ for low ones. In each group keep the spectral part $H_{s,n}\ge\lambda$. The probability of this part on **each individual column** is at most
$$
 1-\varepsilon-(c_1 b-C_1)/\sqrt n \tag{6}
$$
for fixed positive $c_1,C_1$ and sufficiently large $n$ depending on $b$. To see this, for high columns use $|\sqrt v-\sqrt V|\le |v-V|/\sqrt V$ and choose $K>|z|/\sqrt V$. Equation (5) bounds the mean plus $z$ times the actual standard deviation by $a_n+O(1)$. The standard deviation lies between two positive constants times $\sqrt n$, and §2 gives (6). For low columns $|v-V|>V/2$. Take $K$ still larger so the cutoff exceeds the mean by an arbitrarily large fixed multiple of $\sqrt n$ by (5). The variance is bounded by $C n$ for large $n$, with $C$ independent of fixed $K$ since $H_s\to H$. Chebyshev then bounds the probability by $(1-\varepsilon)/2$. Fix $K$ this way before choosing $b$.

We now control the amplitude lost in this spectral splitting, allowing the decoder to use the entire receiver system. For decoding effects $T_m$ the success probability in (3) is the squared direct-sum Hilbert–Schmidt norm of the matrices
$$
 (MR)^{-1/2} T_m^{1/2}(U_{w,g}\otimes B_{mw}^{1/2})
 \quad\text{indexed by } m,w,g ,
$$
where $U_{w,g}$ consists of the columns belonging to group $g$. For the retained spectral parts this squared norm is bounded by (6) using $T_m\preceq I$ and $\sum_w\operatorname{Tr}B_{mw}=1$.

For a fixed group and $j=0,1,\ldots$ let $Q_j$ project onto the interval $[\lambda-j-1,\lambda-j)$ of $H_{s,n}$. Its rank is bounded by
$$
 e^{\lambda-j}\operatorname{Tr}(\tau_s^{\otimes n}Q_j)
 \le C e^{\lambda-j}/\sqrt n. \tag{7}
$$
Indeed each included eigenvalue of $\tau_s^{\otimes n}$ is at least $e^{-\lambda+j}$ and the variance of $H_s$ under $\tau_s$ tends to $V>0$. Scalar Berry–Esseen applies uniformly since the single-letter spectra are bounded.

For the high group, §2 applied to arbitrary superpositions implies
$$
 Q_j U_{w,g} U_{w,g}^* Q_j\preceq C n^{-1/2} Q_j
$$
by the norm of $Q_j U_{w,g}$. For a low group use the same inequality with coefficient one. Denote the respective coefficients by $d_g$. The squared direct-sum norm of this bin for the fixed group is bounded by
$$
 \frac{d_g}{MR}\sum_{m,w}\operatorname{Tr} T_m(Q_j\otimes B_{mw})
 =\frac{d_g\,\operatorname{rank} Q_j}{MR}
$$
using (3) and $\sum_m T_m=I$. Empty groups may be included on the upper-bound side. For high groups the bound is $O(e^{-j}/n)$ by (7). For low groups it is $O(e^{-j-\sqrt n}/\sqrt n)$. The square roots are summable over all bins and the four groups with total $O(1/\sqrt n)$. By the triangle inequality and (6), full success is at most $1-\varepsilon-(c_1 b-C_2)/\sqrt n$. Taking $b$ sufficiently large proves the converse. No term depends on the shared-state dimension.

## 5. Zero variance and a mixed example

For $V=0$ the state $\sigma$ is uniform on its support of dimension $d$. By (3) and $U_wU_w^*\preceq I$ the success is at most $d^n/(MR)$. Conversely in §3 use all columns, $Q=I$ and $c=1$. The expected loss is at most $MR/d^n$, giving (2) by a fixed multiplicative reduction of the message count.

For an example where the second compressed moment is nonscalar, take orthogonal sectors of dimensions two and three. In the first use unit vectors with equal amplitudes and independent signs. In the second use amplitudes $\sqrt{t},\sqrt{(1-t)/2},\sqrt{(1-t)/2}$ with independent signs, choosing $1/3<t<1$ so the squared-amplitude law has entropy $\ln2$ by continuity. Each letter emits half the projector onto the span of its two selected vectors. Uniformly averaging the signs makes the mean diagonal, and every letter has this same diagonal, so the mean maximizes entropy by dephasing. The compressed $H$ is scalar with value $2\ln2$ in the two-column basis, yet its compressed centered square has one zero and one strictly positive eigenvalue. Thus (1) really allows fluctuating internal variances. General channels without this structure are left open.

## Sources

- [Baghali Khanian, Hayashi, Leung, Salek and Smith, arXiv:2612.47863v1, Theorem 2.11(a)](https://arxiv.org/abs/2612.47863v1)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091372/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/13444)

[1] [Proposal #13444](https://github.com/OpenRSI-Foundation/physics-commons/issues/13444), [formulation review #16507](https://github.com/OpenRSI-Foundation/physics-commons/issues/16507) and 曹皓玮, [#16149](https://github.com/OpenRSI-Foundation/physics-commons/issues/16149), [fixed proof §1, condition (1)](https://github.com/gitchw/physics-commons-contributions/blob/e51ed68f7c6c81e8189900e0b39676f46db0a8d6/pc91372/proof.md).

[2] Fang and Song, [Second-order entanglement-assisted classical capacity](https://arxiv.org/pdf/2612.20511), and [Second-order duality of entanglement-assisted quantum channel coding and simulation](https://arxiv.org/abs/2612.24957), for context on the Gaussian order. No general third-order assumption is used.

[3] Tomamichel and Tan, [Second-Order Asymptotics for the Classical Capacity of Image-Additive Quantum Channels](https://arxiv.org/abs/1308.6503), and Cheng, [Simple and Tighter Derivation of Achievability for Classical Communication Over Quantum Channels](https://journals.aps.org/prxquantum/abstract/10.1103/PRXQuantum.4.040330), especially Remark 5 and the discussion near (19), for the unassisted context.

[4] Vershynin, [A friendly proof of the Berry–Esseen theorem](https://www.math.uci.edu/~rvershyn/papers/berry-esseen.pdf), Theorems 0.1 and 3.3, for the scalar normal approximation and Esseen smoothing.

## Prior work on this problem

[#16149](https://github.com/OpenRSI-Foundation/physics-commons/issues/16149) gives a bounded-remainder expansion under sector conditions on Choi projections. The theorem here includes arbitrary pure-state signals, even nonorthogonal ones outside those conditions, and a mixed class. [#16507](https://github.com/OpenRSI-Foundation/physics-commons/issues/16507) is my separate review of the question.
