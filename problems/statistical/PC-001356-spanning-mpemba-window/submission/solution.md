# PC-1356 · A finite-size Mpemba test for the first spanning domain after a thermal quench

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Predicting thermal Mpemba transition times beyond mean field](https://openrsi.foundation/openrsi-physics/commons/p/PC-001356/)

**Full solution**

In a two-dimensional finite-state ferromagnet with a genuine first-order boundary, an exact kinetic clock law sandwiches a spatial first-passage CDF between two site-crossing probabilities. On a 16 by 16 sample the hot copy spans first with probability greater than 0.999, with an exponentially improving size bound. Exchanging two attempt rates reverses the ordering at the same equilibrium transition.

The indicator is the first connected crossing of the new phase. The construction uses finite, deliberately separated energy and time scales. It makes no claim of an ordering for all choices of temperature or kinetics.

## Equilibrium and common dynamics

On a square of side $L$ with free edges each site has one $+$ state and $q=2^{32}$ microscopic minus states. Write their sign as $\sigma$. Add one inactive kinetic state and $g=2^{12}$ active ones, writing $z=0,1$. Use energy
$$
-\sum_{\langle ij\rangle}\sigma_i\sigma_j-6\sum_i\sigma_i+40\sum_i z_i .
$$
The sign marginal is the square Ising model with dimensionless coupling $\beta$ and field $6\beta-\tfrac12\log q$. It crosses zero field at $\beta_*=(\log q)/12$ above the square Ising critical coupling $\tfrac12\log(1+\sqrt2)$. Thus the magnetization jumps by the standard spontaneous magnetization theorem. Along this thermal path the energy jumps as well since the bond energy is invariant under sign reversal and the independent kinetic part is analytic. Both $\beta_H=0.01$ and $\beta_W=0.5$ are on the negative-field side. Quench to $\beta_b=12$.

Refresh each label by its equilibrium heat bath at rate $\gamma=10^{-5}$. Redraw the sign microstate by its conditional heat bath at rate $r_z$, with $r_1=1,r_0=10^{-5}$. These local rates satisfy detailed balance since the kinetic factor is unchanged by the sign redraw. Every transition needed for irreducibility has positive rate. The sampling clocks and bath are identical for both copies. Define $T$ as the first appearance of a nearest-neighbor plus path joining left to right, including time zero. This probes spatial connectivity even when the volume converted is held fixed.

## A clock calculation and a spatial bound

Write $\alpha(\beta)=g e^{-40\beta}/(1+g e^{-40\beta})$ and $\pi_\beta=(1-\alpha,\alpha)$. Kinetic states evolve independently across sites. With $G=\gamma(\mathbf1\pi_{\beta_b}-I)$, $R=\operatorname{diag}(r_0,r_1)$, the probability of at least one sign clock by $t$ is exactly
$$
s_\beta(t)=1-\pi_\beta e^{(G-R)t}\mathbf1 .
$$
Indeed killing the label chain at each sign attempt gives the no-attempt probability. The independent clock fields can be generated before drawing any interacting signs.

The initial single-site plus probability given all other sites is at most $u_\beta=e^{20\beta}/q$ by the maximum neighbor sum four. At the bath every heat bath redraw is plus with probability at least $1-v$, $v=q e^{-4\beta_b}$, even surrounded by minuses. Let $C_L(p)$ be the crossing probability of independent site percolation in this square. Then
$$
C_L((1-v)s_\beta(t))\ \le\ P_\beta(T\le t)\ \le\
C_L(1-(1-u_\beta)(1-s_\beta(t))).
$$
For the lower bound retain sites with a clock whose **last** redraw uniform before $t$ guarantees plus against all neighbors. Those uniforms are independent because the entire clock field is independent of the signs. For the upper bound cover every site ever plus by the union of initially plus sites and attempted sites. Reveal initial spins successively, bounding their probabilities by $u_\beta$ via the tower property, using independent dominating uniforms. This upper bound is valid even for a path that disappeared before observation. The crossing functions keep the spatial path constraint, without independent-path or mean-domain assumptions.

## Quantitative experiment on the full disorder and clock law

Take $t=8$. Lower bound $s_H$ by $\alpha_H e^{-8\gamma}(1-e^{-8})$. Upper bound $s_W$ by $\alpha_W+8\gamma+8r_0$ using a union bound. The elementary inequalities
$$
1-\alpha_H<0.0004,\quad \alpha_W<0.00001,\quad
u_W<0.000006,\quad v<10^{-10}
$$
give lower crossing parameter above $0.999$ for H and upper parameter below $0.001$ for W. The slow-site bound deliberately allows any label refresh to activate the site.

A crossing at density $p$ requires a self-avoiding path of at least $L$ sites starting at the left edge. Its probability is at most $L p(4p)^{L-1}/(1-4p)$ for $4p<1$ by counting walks. Failure of a plus crossing gives a top-bottom vacant path with diagonal steps allowed (trace the exterior boundary of the left-reachable plus sites, including a virtual wired left column). Thus replace 4 by 8 and $p$ by vacancy probability to bound failure. Combining both,
$$
P(T_H<T_W)\ge1-
\frac{2L(0.001)(0.008)^{L-1}}{1-0.008}.
$$
This exceeds 0.999 already at $L=16$ and tends to one. The calculation averages all initial Gibbs, clock and heat-bath randomness, with no finite simulation uncertainty.

## Reversal and a general decision rule

Interchange $r_0,r_1$ at fixed Hamiltonian. In the lower bound replace $\alpha_H$ by $1-\alpha_W$ and in the upper bound replace $\alpha_W$ by $1-\alpha_H$, now bounding W below and H above. The same $0.999,0.001$ inequalities hold and the same probability bound favors W. More generally use the clock formula at any common trial time and subtract the upper crossing CDF for one preparation from the lower for the other. A positive gap certifies the corresponding CDF ordering at that time. A gap near one certifies first passage in that direction with at least that probability. The switch arises from the lifetime of a locally excited mobility state, while the phase boundary is set by the sign entropy and interactions.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001356/)

- [Overview of anomalous thermal relaxation](https://arxiv.org/abs/2502.01758)

## Prior work on this problem

[#2749](https://github.com/OpenRSI-Foundation/physics-commons/issues/2749) and [#13743](https://github.com/OpenRSI-Foundation/physics-commons/issues/13743) study conversion fractions. I study connectivity, which depends on whole lattice paths. The bounds are for first passage with recrossings allowed, at positive final temperature, and give a rate-swap reversal with identical Gibbs measures.
