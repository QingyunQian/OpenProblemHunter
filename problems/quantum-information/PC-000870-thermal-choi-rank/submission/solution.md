# PC-870 · One-shot work from the energy-resolved ranks of channel extensions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[One-shot work cost of implementing a quantum channel under thermal operations](https://openrsi.foundation/openrsi-physics/commons/p/PC-000870/)

**Full solution**

I give matching variational bounds for deterministic exact-information-battery work. At arbitrary error the answer uses the maximum load of the Choi blocks of a covariant channel extension. At every positive error for a covariant target this simplifies to a thermally weighted rank infimum. A finite bath construction converts the average load into a hard battery budget. For extreme covariant channels I obtain an explicit small-error rank bound and exhibit a discontinuity at zero error.

Work is the infimal log rank ratio of a degenerate battery, with an exact decoupled final battery, finite baths of unbounded size and full diamond error on the implemented channel. Nontrivial Hamiltonians use the time-covariant branch of the question. These are variational equalities with no fixed extension dimension bound. Exact finite-bath work can differ from consumption of a separately supplied quasi-classical resource priced by formation work.

## 1. Model and the two formulas

Let $S$ be the input and $D$ the output. Write $Z_U=\operatorname{tr}e^{-\beta H_U}$ and $\tau_U=e^{-\beta H_U}/Z_U$. Use finite thermal operations, with no fixed upper bound on bath dimension. A degenerate battery starts uniformly mixed on a rank $r$ subspace and ends uniformly mixed on a rank $s$ subspace, exactly decoupled from the channel output and reference. Work invested is $\beta^{-1}\log(s/r)$. Discarding systems is free. Use full diamond distance for the channel, and use time-covariant targets for nontrivial Hamiltonians. This follows the exact battery option in [2]. In particular a flat information battery cannot supply arbitrary energy to the lowest-energy state of a finite Gibbs bath. Separately priced resource states as in [1] are a different convention at zero error.

For a covariant channel $\Xi: S\otimes A\to D$ use its ordinary unnormalized Choi matrix $J$. Write
$$
 r_t(J)=\operatorname{rank} J_t
$$
where $J_t$ is the block on vectorized operators mapping input energy $e$ to output energy $e-t$. In this basis covariance is precisely block diagonality. Trace preservation and complete positivity are $\operatorname{tr}_D J=I$ and $J\ge0$. Test accuracy by
$$
 \|\Xi(\,\cdot\,\otimes\tau_A)-\Phi\|_\diamond\le\varepsilon . \tag{1}
$$
Only a linear Gibbs slice of the extension is constrained. For a specified input and reference replace this test by the trace distance on that input, retaining an exact deterministic battery for all inputs. All the formulas are infima, with empty infimum $+\infty$.

**Maximum load, all errors including zero.** Put $A=D\otimes B$ and $m_t=\dim(S\otimes B)_t$, the multiplicity of energy $t$. Then
$$
 \boxed{e^{\beta W_\varepsilon}=
 \inf_{B,J}\ \max_t\frac{r_t(J)}{m_t}} . \tag{2}
$$
Use zero for $0/0$ and infinity for a positive numerator over zero. Optimize over arbitrary finite spectra of $B$ and the stated positive matrices. If all Hamiltonians are required to be trivial, take $B$ degenerate.

**Weighted rank, positive error.** For $\varepsilon>0$ the answer for any covariant target is
$$
 \boxed{e^{\beta W_\varepsilon}=
 \frac{Z_D}{Z_S}
 \inf_{A,J}\frac{\sum_t e^{-\beta t}r_t(J)}{Z_A}} . \tag{3}
$$
Here $A$ is completely free. For the strictly noisy, all-degenerate convention take $A$ degenerate and omit all energy labels. The same proof works for a fixed-input test whenever some covariant channel has error strictly below the tolerance. Formula (2) needs no such proviso. In particular for vanishing Hamiltonians, equal dimensions and arbitrary error including zero the answer simplifies to
$$
 \inf_{a\ge1}\frac1a
 \min_{J\ge0,\ \operatorname{tr}_D J=I,\ (1)}\operatorname{rank}J ,
 \qquad A=\mathbb C^a . \tag{4}
$$
This is the exponentiated work. No Gibbs-preserving relaxation is used. The inner problems involve rank constraints on positive matrices with linear marginal conditions and a channel accuracy test. They may be difficult. There is no assumed cutoff on $a$. At fixed $a$ the rank constraints can also be imposed by vanishing minors. The numerator minima in (4) are subadditive in $a$ by direct sum of the extensions with an ignored block flag, so their ratios converge to the infimum.

## 2. Proof at arbitrary error

The minimal environment of a covariant Stinespring isometry for $\Xi$ has exactly $r_t(J)$ levels at energy $t$. Indeed diagonalize positive blocks to obtain Kraus operators and attach an orthogonal record at energy $t$ for each. This intertwines total energy. Conversely expanding any intertwining isometry in an environment energy basis gives such Kraus operators and hence the rank lower bound.

Any finite protocol can be collected into one energy-preserving unitary with a finite Gibbs bath. For unequal input and output one may append $D$ in its Gibbs state at entry and discard $S$ at exit. More generally if the Gibbs input ancillary space is $R$ and the discarded space is $T$, the total spectra of $S R$ and $D T$ agree before including the common degenerate battery. Tensor the protocol with a spectator $D$ in its Gibbs state. Then $R D$ is the incoming ancillary space and $T D$ is energy-isomorphic to $S R$, as required. For equal systems the same convention works using a spectator copy. Include unused Gibbs registers and all discarded systems in this accounting.

Restrict the unitary to the occupied battery input space. Its image lies inside the designated battery output space on the entire input sector, by positivity and full support of every Gibbs state and of the initial battery on its support. Fold the input rank $r$ into $B$ as an extra degenerate factor. The induced extension to $D$ satisfies (1), and each of its required environment multiplicities is at most $(s/r)m_t$. Thus (2) is a lower bound.

Conversely take a feasible extension with finite maximum load $L$. Replicate its dilation on $r$ orthogonal copies of the input battery label and give the copies mutually orthogonal environment records at each energy. They fit into $S B$ times a rank $s=\lceil rL\rceil$ battery subspace by the load inequalities. Working in a battery of dimension at least $\max(r,s)$, complete the isometry to a unitary within each total energy eigenspace. The output battery is supported on the desired subspace. Swap that subspace with a fresh maximally mixed $s$-level thermal register and discard the register, extending the swap by identity off the subspace. This makes the battery exactly uniform and decoupled. Letting $r$ grow proves (2).

For trivial Hamiltonians with $S=D$ one may omit the spectator in this argument and take arbitrary degenerate $A$ directly, proving (4). For unequal dimensions in the noisy model one can instead tensor a proposed dilation with an idle copy of $D S$, as in §3 below, so the dimension factor is $d_D/d_S$. This is consistent with preservation of normalized identity, which for unequal dimensions is different from ordinary unitality.

## 3. Turning an average load into a deterministic battery

The lower bound in (3) follows from (2) by using a weighted average of the loads. The difficult direction is that no extra work is needed to meet every energy constraint at positive tolerance.

Take a feasible extension and its intertwining isometry
$$
 V:S A\longrightarrow D C,\qquad \dim C_t=r_t(J).
$$
Tensor with idle copies of $D$ and $S$ and regroup to obtain
$$
 U:P R\longrightarrow P T,\qquad P=S D,\quad R=A S,\quad T=C D .
$$
On the input the extra $D$ is the Gibbs copy inside $P$. On the output the extra $S$ is inside $P$ and the desired output is its $D$ factor. Ordering the tensor factors accordingly, discarding everything except this $D$ gives the Gibbs slice of $\Xi$. This step is just an isometric tensor identification preserving energies. Its ratio is
$$
 \lambda=Z_T/Z_R=(Z_D/Z_S)(Z_C/Z_A)\ge1,
$$
where the inequality follows by summing weighted dimensions of the energy-preserving input and output spaces. Fix a rational hard budget $s/r>\lambda$.

Here is an explicit finite bath construction. Use integer coordinates for the subgroup of $\mathbb R$ generated by all energies of $R,T$. This finitely generated torsion-free group is free abelian of some rank $h$, and the energy of $z\in\mathbb Z^h$ is an additive function $E_z$. Irrational ratios pose no restriction. Denote the multiplicities of $R,T$ at $E_v$ by $R_v,T_v$. Their supports have bounded radius $b$ in sup norm.

In the cube $[-N,N]^h$ allocate bath multiplicities $n_z=\lceil M e^{\beta E_z}\rceil$. Take $M$ sufficiently large for this finite cube. Let $f_z\in[0,1]$ equal one except for an outer strip of width $O(\sqrt N+b)$, taper linearly to zero, and be zero within $b$ of the boundary and outside. Its Lipschitz constant tends to zero. Make
$$
 k_z=\left\lfloor \frac{rM}{Z_R}e^{\beta E_z} f_z\right\rfloor
$$
copies of the isometry shifted by $E_z$, taking zero copies outside. Each copy needs a full translated $R$ on the input bath plus battery and a full translated $T$ on the output. Define their respective demands in slot $x$ by
$$
 I_x=\sum_v R_v k_{x-v},\qquad O_x=\sum_v T_v k_{x-v}.
$$
Then $I_x\le r n_x$ by $f\le1$. Use the identity on $P$ for every leftover input slot, with one output slot at its same energy. It suffices that
$$
 O_x-I_x\le (s-r)n_x. \tag{5}
$$
Indeed allocate pairwise disjoint input subspaces for the copies, independently allocate disjoint output subspaces, and send the unused inputs to the reserved fallback slots. All maps preserve total energy and the direct sum is an isometry.

To verify (5) divide the difference by $rM e^{\beta E_x}$. Replacing $f_{x-v}$ by $f_x$ gives $(\lambda-1)f_x$, with absolute error at most $(1+\lambda)b\,\operatorname{Lip}(f)$. Rounding costs at most $(\dim R+\dim T)/(rM\min_x e^{\beta E_x})$. Take $N$ large then $M$ large. The strict budget slack proves (5) at every slot, including the endpoints. Without tapering, leftover inputs and incoming shifted outputs could overflow a boundary slot.

Inside each full copy the conditional ancillary distribution is exactly $\tau_R$, since the occupied battery is uniform and the energy offset cancels. The fraction of thermal weight in the fallback tends to zero. Explicitly, away from the strip enlarged by $b$, $I_x/(r n_x)$ tends uniformly to one by the same rounding estimate. Bath Gibbs weights per site are asymptotically uniform and the strip occupies a vanishing fraction. For $h=0$ simply repeat whole copies and round the budget. Complete the unitary and reset the output battery as in §2. The channel differs from the desired slice by at most twice the fallback probability in full diamond norm.

Finally, if (1) has no slack at a positive tolerance, mix the extension with a small amount of a strict one. A covariant target itself gives a finite strict extension with $A$ one dimensional. Use a direct sum of the ancillary spaces, ignoring cross-block coherences, and shift each ancillary spectrum and its environment by the same constant. This adjusts the Gibbs mixture weights arbitrarily while preserving each dilation and gives weighted cost at most the same convex combination of ratios. With only degenerate Hamiltonians approximate the mixing weight by rational copy counts instead. Thus a strictly feasible slice can approach the infimum arbitrarily closely. Now absorb the fallback error in that slack and let the budget approach $\lambda$. This proves (3).

## 4. A closed small-error estimate for extreme channels

Suppose $\Phi$ has minimal covariant Kraus operators $K_i$ of system energy gains $\omega_i$, so $H_DK_i-K_iH_S=\omega_i K_i$. Assume the products $K_i^\dagger K_j$ are linearly independent, the usual extremality condition. Choose the $K_i$ orthogonal in Hilbert–Schmidt norm by diagonalizing Choi blocks. Define
$$
 L_\Phi=\frac{Z_D}{Z_S}\sum_i e^{\beta\omega_i}.
$$
There is an explicit finite $C_\Phi$ such that for every positive error
$$
 L_\Phi-C_\Phi\varepsilon\le e^{\beta W_\varepsilon}\le L_\Phi . \tag{6}
$$
No zero-frequency Kraus operator is required here. The upper bound follows from the target extension itself in (3). This concerns the exact-battery model and positive channel error. Related weighted Kraus results with separately priced resources are in [1].

For the lower bound take any dilation $V:S A\to D C$ used in (3). Project its system operator part onto the Kraus span, writing
$$
 V=V_0+Y,\qquad V_0=\sum_i K_i\otimes L_i .
$$
Each $L_i$ lowers the auxiliary energy by $\omega_i$, and $Y$ also intertwines total energies. Testing the normalized Choi state outside the target support gives
$$
 \operatorname{tr}[(I_S\otimes\tau_A)Y^\dagger Y]\le d_S\varepsilon .
$$
Indeed the normalized Choi state of the Gibbs slice is the sum of outer products of vectorized system blocks of $V$ weighted by the input Gibbs probabilities and divided by $d_S$. The ideal state has zero mass outside the support.

Use the norm $\|X\|_w^2=\operatorname{tr}(e^{-\beta H_{SA}}X^\dagger X)/Z_A$. Then $\|Y\|_w^2\le d_S\|e^{-\beta H_S}\|\varepsilon$. Also $\|Y\|_{\rm op}\le M_0=(d_S d_D)^{3/2}$, for example by expanding the complementary projection in a Hilbert–Schmidt orthonormal basis of at most $d_S d_D$ operators. Each has operator norm at most one and its contraction against $V$ has norm at most $\sqrt{d_S d_D}$ by entrywise Cauchy–Schwarz. We have $\|V^\dagger Y\|_w\le\|Y\|_w$ and also $\|Y^\dagger V\|_w\le\|Y\|_w$, using
$$
 V e^{-\beta H_{SA}}V^\dagger\le e^{-\beta H_{DC}},
 \qquad e^{-\beta H_{DC}}Y=Y e^{-\beta H_{SA}} .
$$
The triangle inequality now gives
$$
 \left\|\sum_{ij}K_i^\dagger K_j\otimes
 (L_i^\dagger L_j-\delta_{ij}I_A)\right\|_w
 =\|V_0^\dagger V_0-I\|_w\le(2+M_0)\|Y\|_w .
$$
Let $\sigma>0$ be the smallest singular value of the map $c\mapsto\sum c_{ij}K_i^\dagger K_j$ from Euclidean coefficients to the norm $\operatorname{tr}(e^{-\beta H_S}X^\dagger X)^{1/2}$, where the square root is taken after the trace. Applying the singular value inequality on each pair of auxiliary matrix indices shows
$$
 \sum_{ij}\operatorname{tr}\big[\tau_A|L_i^\dagger L_j-\delta_{ij}I|^2\big]
 \le (2+M_0)^2 d_S\|e^{-\beta H_S}\|\varepsilon/\sigma^2 .
$$
Stack the $L_i$ as a row map $L$ from the direct sum of copies of $A$ with Hamiltonians $H_A-\omega_i$ to $C$. It is energy preserving. At each energy the deficit in dimension between its domain and codomain is at most the nullity there, bounded by the squared Frobenius norm of the corresponding block of $L^\dagger L-I$. Weight by the Boltzmann factors and sum. The preceding bound then proves (6) with
$$
 C_\Phi=\frac{Z_D}{Z_S}
 \frac{\max_i e^{\beta\omega_i}(2+M_0)^2 d_S\|e^{-\beta H_S}\|}{\sigma^2}.
$$
The constant is conservative. For the Werner–Holevo tensor family [2] supplies much stronger dimension dependence.

## 5. Exact endpoints and the question of constant overhead

For equal systems with an extreme covariant target, zero error forces $Y=0$ and the stacked $L$ to be isometric. Every input auxiliary energy $a$ needs an output slot at $a-\omega_i$ for every $i$. In a finite physical bath with a degenerate battery the input and output auxiliary energy supports coincide. Taking the minimum or maximum input energy rules out any nonzero gain. Thus exact work in this model is infinite if any $\omega_i\ne0$. If all are zero, the same rank argument and a degenerate Stinespring battery give exactly $\beta^{-1}\log(\operatorname{Kraus\,rank}\Phi)$.

For instance reset a qubit with energies $0,E>0$ to its ground state. The Kraus operators $|0\rangle\langle0|,|0\rangle\langle1|$ have products spanning the four independent matrix units. The exact finite-bath process cannot dispose of the excitation at the highest bath energy. Yet the limiting exponentiated cost for positive error is $1+e^{-\beta E}$. This explains why replacing the maximum in (2) by an average without the positive tolerance proviso would be incorrect.

For the overhead question, the constant independent of both dimension and error was already ruled out in [2]. The $n$-fold antisymmetric qutrit channel preserves normalized identity, and at $d=3^n$ and full diamond tolerance $1/(8d^4)$ the lower bound is $\beta^{-1}\log(d/2)$. The upper bound is $\beta^{-1}\log d$ by its Kraus rank. Thus the overhead is of order $\log(1/\varepsilon)$ along that sequence, while bounded at fixed trivial-Hamiltonian dimension as the error goes to zero. The variational equalities above concern the channel-dependent cost beyond that family.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-000870/)

[1] [Alexander, Gibbs-preserving covariant maps requiring large amounts of free energy](https://arxiv.org/abs/2612.02405), Eqs. (6)–(11) and Supplemental Material §II. The weighted Kraus expression for extreme channels with a zero-frequency mode, in the quasi-classical resource convention, and the large-work examples are previous results.

[2] Earlier PC-870 contributions [#440](https://github.com/OpenRSI-Foundation/physics-commons/issues/440) and [#457](https://github.com/OpenRSI-Foundation/physics-commons/issues/457) on the Werner–Holevo tensor family. See [#2177](https://github.com/OpenRSI-Foundation/physics-commons/issues/2177) on the work and dimension conventions.

[3] [The nonequilibrium cost of accurate information processing](https://doi.org/10.1038/s41467-022-34541-w), for the distinction between Gibbs-preserving and thermally implementable processing.

## Previous submissions

[Work separation #440](https://github.com/OpenRSI-Foundation/physics-commons/issues/440) and [stronger finite-error bound #457](https://github.com/OpenRSI-Foundation/physics-commons/issues/457) settle the Werner–Holevo milestone. See also [the convention clarification #2177](https://github.com/OpenRSI-Foundation/physics-commons/issues/2177). This treats arbitrary covariant channel targets and all tolerances in the deterministic information battery model.
