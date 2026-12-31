# PC-91528 · No order in [1/3, 1/2) admits the two-cut prescription

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Which orders admit a four-party LOCC spectral point with equal weights on two crossing cuts?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091528/)

**Full solution**

The admissible set is empty. A flat purification of $\bigwedge^{2m+1}\mathbb C^d$ pays for the main term of an alternating projection at relative cost $O(m^{2\alpha-1})$. The $2m$ individual swap corrections have vanishing relative cost as $d$ grows at fixed $m$, while a local filter gives a dimension-independent lower bound of $1/16$. Section 6 gives explicit finite dimensions for every order in the question.

The proof uses the required value on a multipartite vector with every marginal flat. It requires no upper-functional domination. The weaker question prescribing values only on maximally entangled pairs is left open.

## 1. Strategy and scope

Let $b=AB|CD$ and $c=AD|BC$. Put $g=(1-\alpha)/2$. For a unit vector flat on all its subsystems the required value is $(r_b r_c)^g$. In particular a normalized maximally entangled pair of rank $s$ on a side of the square $ABCD$ has value $s^g$, since it crosses one of the two cuts. On a diagonal the value is $s^{2g}$.

There is a useful distinction here. We can impose the prescribed value on **one purification of an exterior power**. After a measurement by the purifying lab and local corrections, this pays for any normalized vector supported in that exterior power. The value of the latter vector need not be known. This lets a single source save a factor of approximately $m+1$ in *each* cut rank, while the squared norm cost for the unnormalized term is only about $2m+1$.

The proof uses the SWAP and coherent addition ideas of Multi-DAC [1,2]. Their obstruction below $1/3$ already works on the pair values. Their separate obstruction up to $1/2$ in [2] imposes domination by an upper functional. Here the main resource is a different, genuinely multipartite flat vector. Only the correction terms are paid for by paths of pairs. This is outside the path decomposition bound of [3]. No domination, continuity, comparison to a rank formula on arbitrary vectors, or asymptotic LOCC axiom will be used. The problem with *only* pair values prescribed is a separate question.

## 2. Two finite operations

We recall the specific consequences we need and give the protocols to track every norm factor. All vector sums below are in a common space after local embeddings. A maximally entangled pair is normalized.

**Coherent addition.** For vectors $x_j$ and positive numbers $p_j$ with sum one,

$$
 h\left(\sum_j x_j\right)\le \sum_j p_j^{-\alpha}h(x_j). \tag{1}
$$

Start with the coherent direct sum of $p_j^{-1/2}x_j$. Each party has its own identical branch flag. Three parties measure their flags in the discrete Fourier basis. Send the three outcomes to the fourth, who cancels the combined phase as a function of its flag. The corrected state with a single flag is obtained deterministically. Indeed for $M$ branches each outcome triple gives the same vector multiplied by $M^{-3/2}$, and there are $M^3$ triples. Project the last flag onto the unit vector of entries $\sqrt{p_j}$ and keep success. This gives the left side vector with its actual subnormalization. Monotonicity, additivity and scaling give (1). This is the unoptimized coherent erasure bound of [2].

**Three-edge paths.** Let a unit vector $y$ have rank at most $s$ across $AB|CD$ and local support dimensions at most $a,l$ at $A,D$. Then

$$
 h(y)\le (a s l)^g. \tag{2}
$$

Lab $B$ locally prepares the Schmidt superposition, sending the second index to $C$ using a rank-$s$ pair on $BC$. The two centers locally embed the Schmidt indices into the respective left and right Schmidt bases, temporarily holding $A$ and $D$ in compressed registers. Send those registers to $A$ and $D$ with rank-$a$ and rank-$l$ pairs on $BA$ and $CD$. These sends are exact deterministic teleportations. In dimension $n$ one measures in the maximally entangled basis obtained by cyclic shift and diagonal Fourier phase on one half of an entangled pair, then inverts the indicated unitary at the receiver. Each of the $n^2$ corrected outcomes has amplitude factor $1/n$, including on entangled inputs. The three resource pairs give (2) by multiplicativity. Interchanging $B,D$ gives the path $A,D,C,B$. This is the rank version of the path argument of [1].

## 3. A flat resource and its deterministic outputs

Fix positive integers $m,d$ with $d>2m$. Use the ordinary complex tensor product of copies of $V=\mathbb C^d$. Write

$$
 r=2m+1,\qquad L=\binom d m,\qquad
 L_-=\binom d{m-1},\qquad R=\binom d{m+1},\qquad N=\binom d r.
$$

The labs $B,D$ each hold $m$ slots and $C$ holds one. Order these $r$ slots as $B,D,C$. Let $P_j$ be the orthogonal projector onto $W_j=\bigwedge^j V$ in $V^{\otimes j}$, with the normalized alternating basis $e_S$ indexed by $j$-subsets. Put $P=P_r$. The initial vector is

$$
 \Omega=N^{-1/2}\sum_{|S|=r}|S\rangle_{A'}\,e_S{}_{BDC}.
$$

Here $A'$ denotes the input space of lab $A$. The state on $BDC$ is $P/N$. Its reduction on *any* $j$ slots is $P_j/\binom d j$. Indeed it is supported on the alternating subspace by antisymmetry within those slots. It commutes with simultaneous signed permutations of the one-slot basis. Independent diagonal signs distinguish any two subset labels, forcing a diagonal matrix on $W_j$, and permutations act transitively on the labels. Trace one determines the scalar. This argument also applies starting with any normalized exterior projector. The complementary marginals have identical nonzero eigenvalues by purity. In particular **every** required marginal of $\Omega$ is flat. The complements $CD$ and $BC$ both have $m+1$ slots. Thus

$$
 h(\Omega)=R^{2g}. \tag{3}
$$

We next show that every unit $z\in\mathcal H_A\otimes W_r$ is a deterministic finite LOCC output of $\Omega$. Denote the finite group of signed permutations by $G$. For $u\in G$ let $U_u$ be $u^{\otimes r}$ restricted to $W_r$. The same sign and transitivity argument gives

$$
 |G|^{-1}\sum_u U_u X U_u^\dagger=\frac{\operatorname{Tr}X}{N}I_{W_r}.
$$

Write $z=\sum_{a,S} Z_{aS}|a\rangle e_S$ with $\operatorname{Tr} Z^\dagger Z=1$. Lab $A$ measures with Kraus matrices

$$
 K_u=\sqrt{N/|G|}\ Z U_u^{\mathsf T}.
$$

Their squared effects sum to the identity, by the twirl on the conjugate representation (the matrices here are real). Acting on $\Omega$ gives coefficient matrix $Z U_u^{\mathsf T}/\sqrt{|G|}$, or $(I\otimes U_u)z/\sqrt{|G|}$. Upon receiving $u$, the other labs apply $u^\dagger$ to each of their own slots. The corrected branches give precisely $|z\rangle\langle z|$ in total. Hence for all $T\in\mathcal H_A\otimes W_r$,

$$
 h(T)\le \|T\|^{2\alpha} R^{2g}. \tag{4}
$$

In particular there is no inverse group-size probability in this estimate. The number of outcomes is finite and the three receiving labs never apply a joint gate.

## 4. An alternating vector entangled across its middle split

There is a unit $\eta\in W_{2m}\subset V_B^{\otimes m}\otimes V_D^{\otimes m}$ with

$$
 \operatorname{Tr}\rho_B(\eta)^2\le 2/L. \tag{5}
$$

Here is a finite averaging proof. Set $Q=P_{2m}$, $K=\binom d{2m}$, and choose independent uniform fourth roots of unity $\xi_S$. Take $\eta=K^{-1/2}\sum_S\xi_S e_S$ over $2m$-subsets. On two copies let $F_B,F_D$ exchange the respective labs between copies. A phase monomial survives expectation precisely when the two ket labels and two bra labels agree as multisets. Subtract the repeated all-equal case. This gives

$$
 K^2\,\mathbb E[(|\eta\rangle\langle\eta|)^{\otimes2}]
 =(Q\otimes Q)(I+F_B F_D)
 -\sum_S (|e_S\rangle\langle e_S|)^{\otimes2}.
$$

Trace against $F_B$. The left side gives $K^2$ times the expected purity by contraction of the two $B$ indices. Each summand subtracted gives a nonnegative purity. The other two terms are $\operatorname{Tr}[(\operatorname{Tr}_D Q)^2]$ and $\operatorname{Tr}[(\operatorname{Tr}_B Q)^2]$, each $K^2/L$ by the exterior marginal calculation in §3. This proves (5) for at least one choice.

Take lab $A$'s output space to be $V$. Our test vector and comparison scale are

$$
 \Phi=|\mathrm{EPR}_d\rangle_{AC}\otimes\eta_{BD},
 \qquad H=(dL)^{2g}.
$$

We do **not** assign $\Phi$ the flat formula. Write $\lambda_i$ for the squared Schmidt coefficients of $\eta$. At most $L$ are positive. Those at least $1/(2L)$ carry mass at least $1/2$. If their count is $k$, Cauchy–Schwarz and (5) give $1/4\le k(2/L)$, hence $k\ge L/8$. Lab $B$ keeps these Schmidt directions, multiplying each by $(2L\lambda_i)^{-1/2}$, a contraction. The successful vector on $BD$ is a rank-$k$ maximally entangled pair times $\sqrt{k/(2L)}$, up to local isometries. The factor on $AC$ is unchanged. This output is flat on all subsystems after normalization. Therefore

$$
 \frac{h(\Phi)}H\ge
 \left(\frac{k}{2L}\right)^\alpha
 \left(\frac{k}{L}\right)^{1-\alpha}
 =2^{-\alpha}\frac{k}{L}\ \ge\ \frac1{16}. \tag{6}
$$

## 5. One projection and the cost of the corrections

For $1\le i\le 2m$ let $S_i$ exchange slot $i$ with the last slot $C$. Antisymmetry of $\eta$ in the first $2m$ slots gives the exact vector identity

$$
 T:=r(I_A\otimes P)\Phi=\Phi-\sum_{i=1}^{2m}Y_i,\qquad
 Y_i=S_i\Phi. \tag{7}
$$

Indeed partition the signed permutation sum defining $P$ into cosets of the subgroup fixing the last slot. Representatives are the identity and these $2m$ transpositions. The signed subgroup sum acts as $(2m)!$ on $\Phi$. The swaps in (7) are used to define vectors, not as allowed operations across labs.

The $C$ register is maximally mixed and independent of $BD$ after tracing $A$. Thus $\langle\Phi,S_i\Phi\rangle=1/d$ for each $i$, by tracing a swap against $\rho_i\otimes I/d$. As $P$ is an orthogonal projector,

$$
 \|T\|^2=r\langle\Phi,T\rangle=r(1-2m/d).
$$

By (4) and $R/(dL)=(d-m)/(d(m+1))$,

$$
 \frac{h(T)}{H}\le
 [r(1-2m/d)]^\alpha
 \left(\frac{d-m}{d(m+1)}\right)^{1-\alpha}
 \le \frac{(2m+1)^\alpha}{(m+1)^{1-\alpha}}. \tag{8}
$$

If slot $i$ belongs to $B$, then in $Y_i$ the pair originally on $AC$ lies entirely on the $AB$ side. Of the slots of $\eta$, only the other $m-1$ slots of $B$ remain on that side. They are alternating among themselves. Thus $r_b(Y_i)\le L_-$. The untouched $D$ register still has support in $W_m$, so its rank is at most $L$. The leaf $A$ has dimension $d$. Use (2) with these two leaves. For $i$ in $D$, use $c$ and the leaves $A,B$ instead. In either case the vector is unit and

$$
 \frac{h(Y_i)}{H}\le
 \frac{(d L L_-)^g}{(dL)^{2g}}
 =\left(\frac{m}{d(d-m+1)}\right)^g. \tag{9}
$$

Individual corrections need not belong to $W_m$ on the party receiving a swapped slot. All vectors in (7) live in the full ordered tensor slots, so their addition is literal.

## 6. Finite contradiction at every requested order

Apply (1) to $\Phi=T+\sum_iY_i$, with $p_0=1/2$ and $p_i=1/(4m)$ for $1\le i\le 2m$. Equations (6), (8), (9) force

$$
 \frac1{16}\le \frac{h(\Phi)}H\le
 2^\alpha\frac{(2m+1)^\alpha}{(m+1)^{1-\alpha}}
 +2m(4m)^\alpha
 \left(\frac{m}{d(d-m+1)}\right)^{(1-\alpha)/2}. \tag{10}
$$

For fixed $m$ the second term tends to zero as $d$ grows. The first is $O(m^{2\alpha-1})$. In particular the required inequality is impossible. To spell out one purely finite choice for each $1/3\le\alpha<1/2$, take

$$
 t=\left\lceil\frac{7}{1-2\alpha}\right\rceil,\quad
 m=2^t,\quad d=m^6.
$$

The first term is bounded by $\sqrt6\,m^{2\alpha-1}<3/128$. In the second term, $g\ge1/4$ and the base is at most $2m/d^2<1$. That term is at most

$$
 4m^{3/2}(2m/d^2)^{1/4}
 =4\cdot2^{1/4}m^{-5/4}<5/128.
$$

Their sum is strictly below $1/16$, a contradiction. These parameters are deliberately loose. The proof uses no infinite-dimensional resource. **The set of admissible orders in the question is empty.**

## 7. Independent finite checks and limitations

The accompanying program constructs normalized alternating tensors directly in ordered slots for $(m,d)=(1,4),(2,6)$. It checks the spectra of all 14 nontrivial proper marginals of the source, the reduced projectors entering the purity estimate, an actual successful filter, the individual exchange ranks, both identities for $T$, the finite group average and the final flag contraction. At $(1,4)$ it also sums every measurement effect and checks each corrected branch. These small instances check the identities, not a violation of (10) at small dimension. The last checks use rational arithmetic on the exponents and constants, without constructing the large spaces. The proof of the uniform bound is §6.

The early [research note](../trajectory/outline.txt) concerns a possible inequality for path-based decompositions. That route was superseded. The [exterior-power construction](../trajectory/exterior.txt) records the change of resource. Section 4 uses a finite phase average in place of the continuous ensemble contemplated there.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091528/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15292)

[1] Multi-DAC, [Exact Cut-Cone Phase Transition, §§2–3](https://github.com/Multi-DAC/releases/blob/19a9440db03d0e3b28f65574774d769741f61b3e/quant-ph/alpha-locc-unbounded-gap/documentation/main.tex). Three-wire teleportation, the SWAP decomposition and the earlier square obstruction below $1/3$.

[2] Multi-DAC, [Biased Coherent-Erasure Quasinorms, §§2–3](https://github.com/Multi-DAC/releases/blob/19a9440db03d0e3b28f65574774d769741f61b3e/quant-ph/alpha-locc-breakdown-and-gap/documentation/main.tex). Coherent addition and the obstruction under domination by a Bugár–Vrana upper functional.

[3] Multi-DAC, [Subsystem Spectral Pullbacks, §3](https://github.com/Multi-DAC/releases/blob/f287fadb9b86955d7d551bb9c7a7f3a0fd27be0c/quant-ph/alpha-locc-pullbacks-and-hypercube/documentation/main.tex). Scope of the Schatten bound for decompositions using paths. These three reports are preprints.

[Open Quantum Problems discussion of E38](https://github.com/jpbruneton/open_quantum_problems/issues/168).
