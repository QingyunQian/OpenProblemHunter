# PC-90587 | A five-rotor obstruction at exponent one quarter

Consider the chain in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/4169) with its nondegeneracy hypothesis. Write $\pi_T\propto e^{-H/T}$ for the Gibbs probability when both baths have temperature $T$.

**Result.** At equal temperatures, for $\pi_T$-almost every fixed initial point $x$, along a deterministic sequence $t_j\to\infty$,

$$
 \|P^{t_j}(x,\cdot)-\pi_T\|_{\rm TV}\ \ge\ \exp(-C t_j^{1/4})
$$

for all sufficiently large $j$. In particular no pointwise stretched-exponential upper estimate with larger exponent and finite prefactor at every point can hold there. The high-momentum persistence estimate below works for **arbitrary** positive bath temperatures. We also give uniqueness conditional on existence. We do not establish nonequilibrium existence or an upper rate.

For comparison see [Cuneo and Poquet, Theorem 1.1](https://arxiv.org/pdf/1604.03408) for the two-rotor lower bound, [Cuneo and Eckmann, Remark 5.3](https://arxiv.org/pdf/1504.04964) for longer chains, and [Cuneo, Eckmann and Wayne](https://arxiv.org/pdf/1702.06464) for canonical averaging in dissipative rotor chains. We give the finite-order calculations needed for the stochastic problem.

## 1. Two high-momentum calculations

Use either the middle of the five-chain as fast site or the unthermostatted end of a two-chain with a single bath. Subtract the means from the bond potentials. Write the fast pair as $(\theta,I)$ in transformed coordinates and all other variables as $z=(q,y)$. Set $d=4$ in the five-chain and $d=2$ in the two-chain. In this section $O_j$ denotes bounds $C(1+|y|)^C |I|^{-j}$, also after any of the finitely many differentiations used below, with an extra inverse power per $I$ derivative. Expansions can be taken on $|y|\le |I|^\delta$ for sufficiently small $\delta>0$, with either sign of the fast momentum. The orders are formal inverse powers, retaining the indicated polynomial factors.

We claim that there is a smooth corrected momentum $J=I+O_{d+1}$ with $I=p_{\rm fast}+O_1$ such that for the original generator $\mathcal L$ and bath derivatives $X_b=\partial_{p_b}$,

$$
 \mathcal LJ=- I^{1-2d}\sum_b\gamma_b\overline{a_b^2}+O_{2d},
 \qquad X_b J=I^{-d}a_b+O_{d+1}. \tag{1}
$$

The bar averages $\theta$ at fixed $I,z$. The $a_b$ are bounded smooth functions of the angles only. In the two-chain $\overline{a_b^2}$ is the strictly positive mean square of its centered bond potential.

### Canonical coordinates

The Hamiltonian starts as $I^2/2+H_s(z)+U(\theta,q)$ with $H_s$ the Hamiltonian after removing the fast site and incident bonds, and $U$ the sum of those bonds. In particular $\bar U=0$. Successively remove the mean-zero coefficients of orders $0,1,\ldots,2d+1$ by Hamiltonian time-one maps generated at step $j$ by $I^{-j-1}S_{j+1}(\theta,z)$. Use the mean-zero angular primitive, with sign chosen to cancel that coefficient against the bracket with $I^2/2$. Indeed the fast bracket of orders $i,j$ has order $i+j+1$ and the slow bracket has order $i+j$. Thus only the displayed homological equation enters at each step. We obtain

$$
 H=I^2/2+H_s+\sum_{j=1}^{2d+1}I^{-j}H_j(z)+O_{2d+2}.
$$

These finite expansions have smooth angular and polynomial slow-momentum coefficients. For explicit remainder justification, expand pullbacks by Taylor's formula along each time-one flow with integral remainder of iterated brackets. After the first bracket with the quadratic fast term every further bracket gains at least one order. For each generator the vector field displaces angles and slow momenta by at most $C(1+|y|)^C/|I|$ and the fast action by the same bound. On the slightly enlarged sector these displacements are small by decreasing $\delta$. The differentiated flow equations then give bounded first derivatives and the same polynomial estimates for higher derivatives by induction, with each derivative of a coefficient in $I$ gaining a power. Equivalently rescale $I$ by the reference momentum on each dyadic sector before differentiating. This also justifies the inverse transformations. Only finitely many orders and derivatives are required.

Here the order of the **bath angle** in the inverse coordinate map is important. Write the original bath angle as $Q_b=q_b+O_d$ with its near-identity lift. We detail the bookkeeping.

* $S_1$ is the angular primitive of $U$ up to sign. It is independent of all slow momenta. $S_2$ comes from the slow transport of $S_1$ and is linear in the neighboring momenta only. For a bath at distance one the coefficient of its momentum in $S_2$ has angular derivative equal up to sign to $\partial_{q_b}S_1$, hence to the centered bond potential up to sign. This gives the stated two-chain coefficient.
* In the five-chain $S_1,S_2$ do not involve either bath. The order-two coefficient before the third step can involve a bath only through differentiating the slow bond potential against $\partial_y S_2$. Indeed the fast brackets with $U$ and $S_1$ contain no bath, and slow transport of $S_2$ uses only neighboring momenta. The bath-dependent part of $S_3$ therefore involves **positions alone**. It has no bath momentum.
* At order three a bath momentum can first occur by slow transport of that position-dependent part of $S_3$. To check this directly, in any iterated slow bracket the original bath kinetic energy can enter through a position derivative of a preceding generator only if that generator involves a bath. The first such generator is of order three. Other order-three terms involving the bath potential cannot create a bath momentum. Thus $\partial_{y_b}S_4$ depends only on angles. Earlier maps leave the bath angle unchanged, so the order-four coefficient of $Q_b-q_b$ likewise depends only on angles.

In canonical coordinates $X_b$ is the Hamiltonian field of $-Q_b$. Hence $X_b=\partial_{y_b}+O_d$ coefficientwise and $X_b I=\partial_\theta Q_b=I^{-d}a_b+O_{d+1}$ has **exact zero mean**. These equalities use only derivatives of the lifted angle and are globally periodic.

### Thermostats and a second averaging

The generator is the Hamiltonian transport plus

$$
 \sum_b\gamma_b\{T_b X_b^2-(X_b H)X_b\}.
$$

All coefficients of $X_bH$ through order $d-2$ are independent of $\theta$ and the first possible oscillating part is $I X_b I+O_d$. Also $\overline{X_b^2 I}=O_{2d}$, since $\partial_{y_b}$ applied to $X_bI$ has zero mean. The Hamiltonian drift of $I$ is $O_{2d+2}$. Therefore the mean of $\mathcal L I$ is exactly the first expression in (1) to the order shown. Its oscillatory part starts at order $d$.

Remove the oscillatory terms from order $d$ through $2d-1$ by adding to $I$ the corresponding negative mean-zero angular primitives divided by $I$, one order at a time. This works because the leading transport is $I\partial_\theta$. No removed term changes the mean through order $2d-1$. In fact the generator minus that leading transport has angle-independent coefficients through order $d-2$, and the oscillatory coefficients starting at order $d-1$ acting on any of the new terms of order at least $d+1$ cost $O_{2d}$. The same reasoning applies to the second derivatives. This proves (1).

## 2. Controlling the four other momenta

We include the localization argument because persistence up to order $P^8$ cannot be inferred by assuming the neighbors remain bounded.

For one isolated two-chain write its fast momentum as $p$, its bath momentum as $y$, and its Hamiltonian as $H_s^{(2)}$. There is a smooth function $V_2\ge c\exp(\beta(p^2+y^2)/2)$ with derivatives through second order bounded by a polynomial in the momenta times $V_2$ and

$$
 \mathcal L_2 V_2\le C-c(1+p^2+y^2)^{-1}V_2. \tag{2}
$$

To see this take $\beta>0$ sufficiently small and add to $e^{\beta H_s^{(2)}}$ the term $\chi J^4 e^{\beta J^2/2}$ using the two-chain correction in (1). Here $\chi$ cuts off small $|p|$, equals one at large $|p|$ with $|y|\le |p|^\delta/2$ and vanishes for $|y|\ge |p|^\delta$. In the inner sector $J^2-p^2=O(1)$ uniformly, since the first correction is bounded times $p^{-1}$ and the later ones are polynomial times $p^{-2}$ or smaller. From (1), decreasing $\delta$ so all higher orders are negligible, we have

$$
 J\mathcal L_2J\le -c/p^2,\qquad \gamma T(XJ)^2\le C/p^4 .
$$

Applying the scalar chain rule to $J^4e^{\beta J^2/2}$ gives relative drift at most $-c'\beta/p^2$ for small fixed $\beta$. The other term has relative drift $\gamma\beta[T-(1-\beta T)y^2]$. Where this latter expression is not sufficiently negative, $y$ is bounded and the added term wins by its fourth power. In the transition region all polynomial costs from differentiating the cutoff and the added term are dominated by $e^{\beta H_s^{(2)}}$ due to $e^{-\beta y^2/2}$. This proves (2) and the derivative statement.

Use the sum $V$ of the two such functions on the transformed side pairs of the five-chain. On $P/2\le |I|\le 2P$ and $|y|\le P^\epsilon$ the true generator on a side function differs from its isolated generator by terms of order $O_1$ times its first and second derivatives. This follows from the normalized Hamiltonian, $X_b=\partial_{y_b}+O_4$ and $X_bH=y_b+O_1$. Thus (2) implies $\mathcal LV\le C$ there for $\epsilon>0$ sufficiently small, since $P^{-1}(1+P^\epsilon)^C=o(P^{-2\epsilon})$. We take $\epsilon$ small enough also for the errors in (1) to be bounded by $C P^{-7}$ in the drift and $C P^{-4}$ in the noise.

## 3. Persistence and a fixed-point lower bound

Start with $P\le |p_3|\le P+1$ and all other momenta of Euclidean norm at most $\log P$. Stop at the edge of the sector in §2. Dynkin's formula for $V$ bounds the probability of a side exit by time $c_0P^8$ before a fast exit by

$$
 C\big(e^{C\log^2 P}+P^8\big)e^{-cP^{2\epsilon}} .
$$

The initial coordinate displacement is $o(1)$. Up to this stop the change in $J$ has drift of absolute value at most $C P^{-7}$ and quadratic variation rate at most $C P^{-8}$. Taking $c_0$ small fixes the integrated drift below $P/8$. The stopped martingale maximal inequality bounds the probability of a change due to noise exceeding $P/8$ by $O(P^{-2})$. Since $J-I=o(1)$, these estimates imply

$$
 \mathbb P_x\{|p_3(c_0 P^8)|\le P/3\}=O(P^{-2}) . \tag{3}
$$

Constants here may depend on the two different bath parameters.

At common temperature $T$, the Gibbs density is invariant by the Hamiltonian and OU parts separately, and the adjoint semigroup is obtained by reversing all momenta. Put $B_P=\{P\le |p_3|\le P+1\}$ and $C_P=\{|p_3|\le P/3\}$. These events are reversal invariant. The Gibbs momenta are independent Gaussians, so (3) implies

$$
 \int_{C_P}\frac{P^{c_0P^8}(x,B_P)}{\pi_T(B_P)}\,d\pi_T(x)
 =\mathbb P_{\pi_T(\cdot\mid B_P)}(X_{c_0P^8}\in C_P)
 \le C P^{-2}+C e^{-c\log^2 P}.
$$

Sum over integer $P$. Since every fixed point belongs to $C_P$ eventually, the ratio tends to zero for almost every starting point. Testing total variation on $B_P$ gives at least $\pi_T(B_P)/2\ge e^{-C' P^2}$ eventually. This proves the claimed lower bound.

## 4. Uniqueness

The bracket condition follows along the chain. The constant noise derivatives give their position derivatives by commuting with the drift and subtracting friction. Repeated position differentiation of the drift then supplies the next momentum direction by bond nondegeneracy, modulo directions already generated. This argument uses local smooth linear combinations and inducts along the chain. The diffusion is nonexplosive by bounded forces and linear friction. Hörmander's theorem gives strong Feller transition operators. At equal temperature any invariant event modulo the Gibbs law has a continuous indicator version by applying the semigroup. Full support and connectedness make it trivial, giving ergodicity. Any invariant measure is absolutely continuous with respect to the Gibbs law since transition probabilities of Gibbs-null sets vanish everywhere by continuity. Hence there is uniqueness.

For completeness, any nonempty open set is accessible from every point at some positive time at equal temperatures. Its eventual positive-transition set is open, has full Gibbs measure by ergodicity and therefore is entered at a fixed positive time almost surely from every point by absolute continuity. One may take a countable union over rational transition times by continuity on open sets from below. Changing temperatures preserves open-set accessibility at fixed times, since the additive driving paths have full support on the same continuous path space and the solution map is continuous by the Lipschitz drift. Thus any invariant probability at unequal temperatures has full support, and the same strong Feller invariant-event argument gives uniqueness if it exists.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
