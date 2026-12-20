# Multiplet tests for local equilibration, and a locality constraint on anomalous corrections

[PC-5668](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5668) asks for a classification **under** representation-resolved ETH. ETH does not specify the reduced functions. We give a necessary and sufficient test using their values and first derivatives and two sets of initial-state moments. We also give a uniform test over preparations, a higher-rank anomalous channel at the same conditional level as the SU(2) argument, and a case where locality forces cancellation even without assuming smoothness across representation labels.

The starting points are [Murthy et al.](https://arxiv.org/abs/2206.05310), especially Eqs. (16)–(22) and Supplementary Note 5, and [Jindal and Hosur](https://arxiv.org/abs/2605.30798) on representation spaces and multiplicities. As discussed in [#2978](https://github.com/OpenRSI-Foundation/physics-commons/issues/2978), finite matching parameters need not exist on a face. Use means in the relative interior, or the maximum-entropy state on the feasible support on a face. In finite dimension one can restrict to the span of the supports of feasible density matrices, where a full-rank feasible mixture exists, and use the compressed constraints. This reference is stationary since time evolution preserves feasibility and the entropy maximizer is unique.

## 1. Specify the ETH data

Work with a fixed compact connected group, an invariant inner product on its Lie algebra, Hermitian charge conventions, and bounded on-site representations of fixed type. One can use the identity component and include additional discrete degeneracies explicitly. Write $\sigma$ for the matched Gibbs reference, $\rho$ for the initial state and $\bar A=\sum_E P_E A P_E$ for an observable averaged for infinite time. All statements can be applied to a fixed finite Hermitian basis on any few sites. Bounds uniform over locations require uniform ETH constants.

First take energies with only symmetry-enforced degeneracy. An energy block $b$ has highest weight $\Lambda_b$ (including any Abelian labels), representation space $V_b$, and energy $E_b$. Keep the **whole** block $\rho_b=P_b\rho P_b$, without normalizing it. In particular its magnetic coherences matter. Set

$$
x_b=(E_b/N,\Lambda_b/N),\quad e=\operatorname{Tr}(\rho H)/N,\quad
m_a=\operatorname{Tr}(\rho Q_a)/N,\quad x_*=(e,m^+),
$$

where $m^+$ is the dominant Cartan representative of the mean vector. For each tested $A$ assume the diagonal version of representation-resolved ETH,

$$
P_b A P_b=\sum_{\nu} f_\nu(x_b)T_{\nu b}+R_b. \tag{1}
$$

The $T$ are the Wigner–Eckart matrices for the fixed local tensor components, including a separate matrix for every outer multiplicity. Absorb the normalization convention in the corresponding reduced functions. Normalize the matrices to have norm at most one and use zero matrices for absent channels. One can use the Clebsch–Gordan intertwiners from isometric embeddings into the representation times a fixed tensor type, then take components. The channel count is bounded for fixed tensor types: each copy of $V$ in $V\otimes T$ contributes $\dim V$ dimensions. Choose a consistent multiplicity convention when specifying smoothness. An arbitrary rapidly rotating multiplicity basis need not preserve that hypothesis.

Assume bounded reduced functions with uniformly bounded first and second derivatives near $x_*$, using extensions from the allowed side, and weighted diagonal residual $\sum_b\operatorname{Tr}(\omega_b)\|R_b\|\le r_\omega$ for $\omega=\rho,\sigma$. The functions can depend on $N$. No random-sign cancellation is needed. Smoothness is on **highest weights**, a weaker geometric requirement than smoothness in Cartesian mean charges. Smoothness of a combined matrix can also be used in place of component bounds. We state where thermal concentration is needed.

## 2. A concentration estimate including walls

For either state let $p_b=\operatorname{Tr}\omega_b$. With $\rho_W$ the Weyl vector, the Casimir identity gives

$$
\sum_b p_b\big(\|\Lambda_b\|^2+2(\rho_W,\Lambda_b)\big)
=\sum_a\langle Q_a^2\rangle_\omega .
$$

The Abelian part contributes the squared labels only. Rotate the common mean to $m^+$. The generator in direction $m^+$ on block $b$ has largest eigenvalue $(m^+,\Lambda_b)$, by weight ordering, even when the mean lies on a wall. Consequently $\sum_b p_b(m^+,\Lambda_b)\ge N\|m^+\|^2$. Expansion of a square now gives

$$
\boxed{\ \sum_b p_b\|x_b-x_*\|^2\le
v_\omega=\frac{\operatorname{Var}_\omega H+\sum_a\operatorname{Var}_\omega Q_a}{N^2}.\ } \tag{2}
$$

This uses the full list of generators and retains the direction of the mean. Matching the quadratic Casimir alone would lose rank information. In particular $v_\rho=O(N^{-1})$.

## 3. Which states, and which leading term?

Form the following numbers from the preparation and the group matrices,

$$
M_{\nu}(\omega)=\sum_b\operatorname{Tr}(\omega_b T_{\nu b}),\qquad
D_{\nu}(\omega)=\sum_b(x_b-x_*)\operatorname{Tr}(\omega_b T_{\nu b}).
$$

For each observable set $\Delta M=M(\rho)-M(\sigma)$ and similarly for $D$. If both dispersions are $O(1/N)$, the local discrepancy is

$$
\boxed{\ \operatorname{Tr}(\rho\bar A)-\operatorname{Tr}(\sigma A)=
\underbrace{\sum_\nu f_\nu(x_*)\Delta M_\nu}_{L_0}
+\underbrace{\sum_\nu \nabla f_\nu(x_*)\cdot\Delta D_\nu}_{L_1}
+O(N^{-1}+r_\rho+r_\sigma).\ } \tag{3}
$$

Indeed Taylor's inequality and (2) bound each remainder. Outside a fixed smoothness neighborhood boundedness and Chebyshev suffice. Cauchy–Schwarz gives $D_\nu(\omega)=O(N^{-1/2})$. Thus with vanishing residuals **exactly** the preparations with $L_0=o(1)$ for every tested component thermalize. With residuals $O(N^{-1})$, the discrepancy is $O(N^{-1})$ exactly when $L_0+L_1=O(N^{-1})$ for each test. Any larger leading term is given by that same sum up to a smaller error. One must allow cancellations among channels. An intermediate scale of the mean charges need not be placed in either an extensive or zero-charge case.

If the thermal state is broad, apply Taylor only to the initial state and subtract the known number $\operatorname{Tr}(\sigma A)$ in place of both thermal contractions. The criterion for convergence becomes $\sum f_\nu(x_*)M_\nu(\rho)-\operatorname{Tr}(\sigma A)=o(1)$, with the initial first derivative term restored for the rate. This version uses only the dispersion assumption of the question. At order $1/N$ tails matter. With bounded third derivatives and third absolute central density moments $o(1/N)$ add
$\frac12\sum_\nu \nabla^2 f_\nu(x_*):\Delta D_\nu^{(2)}$, where $D^{(2)}$ uses the tensor square of the displacement. This gives the coefficient to $o(1/N)$ if the ETH residuals are also that small. Without those hypotheses use the exact remainder $f_\nu(x_b)-f_\nu(x_*)-\nabla f_\nu(x_*)\cdot(x_b-x_*)$ in each contraction, plus the signed residual traces. A bounded-variance hypothesis allows mass of order $1/N$ at a fixed density distance, so a universal local Hessian formula would be unjustified.

For additional equal-energy copies or degenerate inequivalent irreps, retain the off-block intertwiners in $P_E A P_E$. If their total operator norm is negligible they enter the residual. Otherwise apply (1) to full energy blocks, with smooth coefficients of both labels. More explicitly, write each channel as a bounded matrix $T_\nu$ on the sum of sectors with coefficients $f_\nu(x_b,x_{b'})$ on its $(b,b')$ entries. For a fixed tensor type each row or column of **irrep labels** has bounded degree, since the permitted highest-weight displacements belong to a fixed finite set (tensor weights and Weyl reflections in the shifted chamber). Group all equivalent copies at each energy and label and impose the operator norm ETH bound there. Apply the preceding expansion in both arguments around $(x_*,x_*)$. The two first moments insert the displacement on the left or right of $T_\nu$. For the remainder use $\|\omega_{b'b}\|_1\le\sqrt{p_bp_{b'}}\le(p_b+p_{b'})/2$ and $\|x_b-x_{b'}\|=O(1/N)$ on allowed pairs. Summing gives the same order in (2) plus $O(N^{-2})$. If ETH leaves a degenerate block unspecified its exact contraction must be retained.

## 4. A sharp uniform version

For fixed means let $Y=(H-Ne,Q-Nm)$ and $D=\sum_i Y_i^2/N$. On the feasible support the exact worst positive discrepancy over all states at those means with $\langle D\rangle\le K$ is

$$
\inf_{s\ge0,\ b\ {\rm real}}\left\{
sK+\lambda_{\max}(\bar A-\operatorname{Tr}(\sigma A)I-b\cdot Y-sD)\right\}. \tag{4}
$$

Take the larger answer for $A$ and $-A$ for the absolute discrepancy. This follows by finite-dimensional semidefinite duality: the state constraints give the displayed Lagrange multipliers, and an arbitrarily large free trace multiplier and positive $s$ make the dual strictly feasible. Compress $D$ itself on a restricted support. The test splits into energy blocks before compression, and the feasible support is stationary. Individual variance caps use separate nonnegative multipliers. Evaluating (4) with an operator-norm ETH approximation incurs at most its norm error. Hence a decay condition for **all** preparations at a specified cap can also be checked without knowing their magnetic density matrices.

A useful sufficient condition is an affine response in Cartesian conserved densities up to a quadratic form error bounded on both sides by $C(I+D)/N$. Its affine part cancels at matched means, giving the ordinary $O(1/N)$ law if $v_\sigma=O(1/N)$. Highest-weight smoothness alone does not encode this Cartesian condition.

## 5. A higher-rank channel for a larger correction

Take fundamental SU(3) sites, $N=m+3l$, $m\sim c\sqrt N$ with $c>0$, and a bulk energy multiplet of label $(m,0)$, represented on $\operatorname{Sym}^m\mathbb C^3$. Here $m$ denotes an integer, local to this section. With $u,v=(e_1\pm e_3)/\sqrt2$ and $w=e_2$ take the normalized superposition of their three $m$-fold powers. For $m>2$ one- and two-body expectations in this representation agree with the incoherent mixture. The mean of every traceless charge is zero, all variances are $O(m^2)=O(N)$, and energy is sharp. Let $J=|1\rangle\langle3|$, $Q_J=\sum_i J_i$, and use $A=(J_1J_2+\mathrm{h.c.})/2$ on the **physical** lattice. In the symmetric representation write $T=(Q_J^2+\mathrm{h.c.})/2$. Then $\langle T\rangle=m(m-1)/6$ by the product rule on the three powers.

The highest component is of type $(2,2)$, present once in $\operatorname{End}(\operatorname{Sym}^m)$: contracting upper and lower symmetric indices separates traceless tensors of types $(j,j)$ for $0\le j\le m$. Their dimensions $(j+1)^3$ sum to the full dimension. The tensor $Q_J^2$ is a nonzero highest vector of the required type. Thus this local response has one reduced coefficient in the normalization $T/m^2$. If along the specified multiplets that coefficient is $\kappa m/N+O(N^{-1})$, $\kappa\ne0$, the discrepancy is

$$
\frac{\kappa(m-1)}{6N}+O(N^{-1}),
$$

since the zero-mean thermal reference is invariant and has zero expectation of this weight component. A linear reduced response is smooth in the highest-weight density along this ray. In contrast, an invariant mixture on that same multiplet gives zero. This is a precise conditional $N^{-1/2}$ mechanism, at the level of the linear-response assumption used for SU(2) by Murthy et al. It is not evidence that any given local Hamiltonian realizes that coefficient. In fact the following test rules it out at an important energy under uniform energy ETH.

## 6. A locality theorem at the tracial energy

Consider fundamental SU($d$) sites with fixed $d$, and $H$ a sum of $O(N)$ bounded invariant terms of bounded support and bounded site incidence. Termwise invariance can be achieved by averaging each term over the group. Use normalized infinite-temperature trace $\tau$, take $\operatorname{Var}_\tau H\ge cN$ for fixed $c>0$, and set the matched means to $\tau H$ and zero charges. The thermal reference is the trace. Allow arbitrary nonsymmetric preparations satisfying the question's variance conditions.

Assume the energy-diagonal blocks in each isotypic space $V_\lambda\otimes M_\lambda$ admit a common operator-valued response $B_\lambda(E/N)$ on $V_\lambda$ times identity on the equal-energy multiplicities, with uniformly bounded value and first two energy-density derivatives near the tracial energy, and operator-norm error $O(1/N)$. Assume distinct irreps at one energy are uncoupled by $\bar A$ up to the same error. This follows, for example, from (1) with these uniform errors and no accidental degeneracies. **No regularity between different $\lambda$ is needed.** Then every fixed few-site $A$ satisfies

$$
|\operatorname{Tr}(\rho\bar A)-\tau A|=O(1/N). \tag{5}
$$

Here is a proof including the energy dependence. Let $\mathcal P$ average over all site permutations. By Schur–Weyl duality this traces out $M_\lambda$ with normalized trace on each isotypic block. Denote that conditional average by $P_\lambda$. It is scalar on invariant operators. Define $s=\sqrt{C_2(\lambda)}/N$, so every normalized generator restricted to $V_\lambda$ has norm $\le s$. All estimates below are uniform for $s$ small.

**Finite population estimates.** For a bounded fixed-support operator $A$,

$$
P_\lambda A=\tau A\,I+\sum_a c_a Q_a/N+O(s^2+N^{-1}).
$$

Expand in one-site identities and traceless generators. Averaging a word with distinct sites differs by $O(1/N)$ in operator norm from sampling sites independently with replacement. The latter gives the ordered product of normalized charges. For invariant $A$ the linear term vanishes because averaging its coefficient vector under the adjoint representation gives zero. Thus for $E_\lambda=P_\lambda H$,

$$
E_\lambda-\tau H=O(Ns^2+1).
$$

For a local $A$ and any local invariant term $h$ disjoint from it, the conditional covariance is $O((s+N^{-1})/N)$, improved to $O((s^2+N^{-1})/N)$ if both are invariant. To see this, independently permute the two supports. The average product equals the product of the two averages. With probability $1-O(1/N)$ they are disjoint, giving the disjoint average. The probability of exactly one overlap is $O(1/N)$ and of two or more is $O(N^{-2})$. For one overlap the trace of the product factorizes since the one-site partial trace of $h$ is scalar by irreducibility. Apply the preceding local expansion to the overlapping product and the two factors and solve for the disjoint covariance. For actual overlaps of the original terms apply that expansion directly to compare with trace covariance. Summing, with $v=\operatorname{Var}_\tau H/N$ and $\gamma_A=\tau[A(H-\tau H)]$, yields

$$
v_\lambda=P_\lambda[(H-E_\lambda)^2]/N=v+O(s^2+N^{-1}),\qquad
P_\lambda[A(H-E_\lambda)]=\gamma_A I+O(s+N^{-1}).
$$

In particular $v_\lambda$ is bounded away from zero for all sufficiently small $s$.

**Fourth moments.** Uniformly $P_\lambda[(H-E_\lambda)^4]=O(N^2)$. Center each local summand by its scalar conditional mean. For a tuple of four terms, group their original intersecting supports into $j$ connected components of which $l$ are singletons. There are $O(N^j)$ tuples for each overlap type by bounded incidence. Conditional averaging corresponds to placing these components by independent uniform injections conditioned on no cross-component collision. Expand that conditioning event by inclusion-exclusion on equalities of sites in distinct components. A singleton untouched by any equality makes the average zero, since the component is invariant with zero conditional average and untouched components can be factored after the original disjoint supports were grouped. More explicitly, write the original product as a product of the $j$ component words, then perform the independent placement in that fixed grouped order. Each component word preserves the isotypic space. Any surviving equality graph must touch all $l$ singletons, so its spanning forest has at least $\lceil l/2\rceil$ edges. These tree constraints cost $O(N^{-\lceil l/2\rceil})$ by exposing a new independently placed component at each step. Norms are bounded and the conditioning probability tends to one. Since $2j-l\le4$, the sum is $O(N^2)$ as claimed.

**Determining the slope.** Put $Y=H-E_\lambda$. Taylor expand the block ETH response at $E_\lambda/N$:

$$
\bar A=B_0+B_1Y/N+R,\qquad \|R(E)\|\le C(1/N+(E-E_\lambda)^2/N^2).
$$

The energy tails outside the smooth neighborhood obey the same estimate by boundedness. The identity $P_\lambda(\bar A H^j)=P_\lambda(A H^j)$ follows by tracing the energy multiplicity factor. Thus $B_0=P_\lambda A+O(1/N)$. Multiplying by $Y$ before averaging gives $v_\lambda B_1=\gamma_A I+O(s+N^{-1/2})$, since the third absolute moment is $O(N^{3/2})$ by the fourth moment estimate. In particular the energy slope is fixed to the accuracy required, even in sectors with very different outer multiplicities.

**Average in the preparation.** The Casimir gives $\langle s^2\rangle_\rho=O(1/N)$. Sectors with $s$ above a fixed small threshold have total weight $O(1/N)$ and can be omitted in bounded quantities. Also $\langle Y^2/N^2\rangle_\rho=O(1/N)$ by the energy variance and $(s^2+1/N)^2=O(s^2+N^{-2})$. In $B_0$ the linear charges average to zero up to the omitted tails. Replace $B_1$ by $(\gamma_A/v)I$ at cost $O(1/N)$ by Cauchy–Schwarz. Finally $\langle Y/N\rangle_\rho=O(1/N)$ by energy matching and the bound on $E_\lambda$. This proves (5).

Thus an anomaly requires specific response and state data. In particular the linear quadrupole assumption of Section 5 cannot simply be extrapolated to the matched tracial point under the hypotheses of Section 6. For other energies (3) and (4) give the tests without presupposing their outcome.
