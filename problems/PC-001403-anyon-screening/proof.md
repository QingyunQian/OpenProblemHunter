# A screened lifetime bound and a norm distinction for local bosonic mediators

[PC-1403](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1403) does not specify a bath law, a lifetime statistic or a norm for perturbations. These choices affect the answer. We give a local mediator with an explicit solution for one reversible thermal dynamics. We prove a uniform upper bound on **logical** relaxation for a mass perturbation and exponential protection for a finite ball of spatially nonuniform bounded local perturbations of the mediator, even allowing noncommuting oscillator terms. The two results are consistent: a small coefficient multiplying an unbounded quadratic pinning term is outside that ball.

The starting mechanism and its instability are known. See [Pedrocchi et al.](https://arxiv.org/abs/1309.0621), [Landon-Cardinal et al.](https://preskill.caltech.edu/pubs/preskill-2015-instability.pdf), and [Brown et al.](https://arxiv.org/abs/1411.6643). Our contributions here are a finite-slab calculation, a logical path bound with no positive power of size in the prefactor, and a multiscale displacement estimate controlling a perturbation class.

## 1. Specify the memory

Use the square toric code of side $L\ge3$, with two independent copies of a 3D quantum oscillator field, one coupled to stars and the other to plaquettes. Take periodic horizontal coordinates and layers $-L+1,\ldots,L-1$ with zero Dirichlet conditions at $\pm L$. This pins the otherwise problematic zero mode. Put each stabilizer at a site of the central plane of its own field. The two families commute. In a syndrome sector write $s_i=\pm1$ for one family. The corresponding part of the Hamiltonian, in unit oscillator mass and lattice spacing, is

$$
{\cal H}_s=\tfrac12 p^Tp+\tfrac12 q^TK q-g\sum_i s_i q_{i,0}
-J\sum_i s_i + V,\quad
K=\kappa(-\Delta_{\rm lat})+\mu I ,
$$

with positive $J,\kappa,g$, $\mu\ge0$, and $V$ a mediator perturbation independent of $s$. Here $-\Delta_{\rm lat}$ has diagonal six and entries minus one on nearest neighbors. Each oscillator coordinate is unbounded. All microscopic terms have bounded range. The construction deliberately retains the large oscillator displacement and nonextensive source energy characteristic of the idealized mechanism.

Assume rapid conditional equilibration of the mediator, and use an **effective** continuous-time Pauli error chain. On the appropriate primal or dual torus an error set $e$ of edges has $s_i=(-1)^{(\partial e)_i}$. Toggle each physical edge at Metropolis rate

$$
r(e,e')=\nu\min\{1,\exp[-\beta(F(s')-F(s))]\},\qquad
F(s)=-\beta^{-1}\log\operatorname{Tr} e^{-\beta {\cal H}_s}.
$$

Here $\beta>0$ is fixed. This is a specified detailed-balance model for single-edge flips with an equilibrated field, not a derivation of Markovian dynamics from an arbitrary system-bath Hamiltonian. The two sectors have independent flips. Stabilizer measurements need not be made during storage.

Use the logical relaxation time $\tau$ equal to the reciprocal lowest eigenvalue of minus this generator in a nontrivial logical character sector. Functions there obey $f(e\oplus c)=\chi(c)f(e)$ for every closed cycle, with $\chi$ trivial on contractible cycles and negative on a chosen winding. These are logical signs dressed by arbitrary syndrome functions. Equivalently $\tau$ is the maximal integrated normalized equilibrium autocorrelation time in this sector, by the spectral theorem. We also give a direct initialized-memory survival bound. Neither statistic is implicitly equated to the time to reach a specified optimal recovery error for every microscopic bath.

## 2. Exact crossover without $V$

Write $G=K^{-1}$ and use plane indices when both arguments are in the plane. Completing the square by a unitary displacement gives exactly

$$
F_0(s)=\mathrm{const}-J\sum_i s_i-\tfrac12 g^2\sum_{ij}s_i G_{ij}s_j .
$$

The positive Green function follows from the killed-walk expansion of the inverse. For a uniform plane source its row sum is

$$
S_L=\sum_{j\text{ in plane}}G_{ij}
=\frac{\tanh(\alpha L)}{2\kappa\sinh\alpha},\qquad
\cosh\alpha=1+\frac{\mu}{2\kappa}.
$$

Indeed only lateral momentum zero survives. The response at depth $z$ is proportional to $\sinh[\alpha(L-|z|)]$, with a unit source at zero fixing the coefficient. The continuous limit at $\mu=0$ is $L/(2\kappa)$. Thus the screening scale is $\xi=1/\alpha\sim\sqrt{\kappa/\mu}$ for small positive $\mu$. The infinite-volume long-distance continuum approximation to the interaction uses $e^{-r\sqrt{\mu/\kappa}}/(4\pi\kappa r)$. The discrete proof uses only the exact row sum.

Flipping two distinct signs costs in absolute value at most

$$
B_L=4J+4g^2 S_L .
$$

Only interactions with one changed endpoint contribute. From the all-plus state the exact cost at separation $r$ is $B_L-4g^2(G_{00}+G_{0r})$. Write $\Delta_L$ for the nearest-neighbor value. The attraction and chemical potential thus have separate roles. The two subtracted terms are uniformly $O(1/\kappa)$ by the diagonal estimate below and Cauchy–Schwarz. In particular their short-distance variation cannot supply a diverging barrier when $S_L$ is bounded.

## 3. A lifetime sandwich

For $V=0$,

$$
\boxed{\quad
\frac{\exp(\beta\Delta_L)}{2\nu L^2}
\ \le\ \tau\ \le\
\frac{\exp(\beta B_L)}{2\nu}.
\quad} \tag{1}
$$

For the lower bound, choose the character on closed configurations, extended by zero on nonzero syndromes. In the equilibrium Dirichlet quotient the probability of the all-plus sector cancels. Its outgoing rate is $2\nu L^2 e^{-\beta\Delta_L}$. Also, starting from a clean encoded state with both species present, the probability of no physical error by time $t$ is $\exp(-4\nu L^2 e^{-\beta\Delta_L}t)$. This alone lower bounds ideal-recovery entanglement fidelity.

For the upper bound, let $\pi$ be the Gibbs distribution on error sets. Choose $L$ edge-disjoint translated straight loops of length $L$ with negative character. For each loop, telescope the change from $f(e)$ to $-f(e)$ along its successive edge toggles. The squared change is at most $L$ times the sum of squared increments. At any step both intermediate configurations $u,u'$ differ from $e$ by a path with at most two endpoints. Therefore

$$
\pi(e)\le e^{\beta B_L}\min(\pi(u),\pi(u'))
=\nu^{-1}e^{\beta B_L}\pi(u)r(u,u').
$$

For each step the prefix map $e\mapsto u$ is a bijection. Sum with $\pi(e)$ and **average over the translated loops**. The length factor cancels the number of loops. Each directed edge transition is counted at most once, so

$$
4\|f\|_\pi^2\le (2/\nu)e^{\beta B_L}\mathcal E(f,f),
$$

where $\mathcal E$ includes the standard factor $1/2$. This proves (1), including the possibility of arbitrary pre-existing defects. An activation cost on a single path alone would not prove this lifetime upper bound.

In particular $\log(2\nu\tau)$ differs from $\beta B_L$ by at most $2\log L+O(\beta g^2/\kappa)$. For $L\ll\xi$ the leading size-dependent activation exponent is $2\beta g^2 L/\kappa$. For any fixed $\mu>0$ the lifetime has the **size-independent ceiling**

$$
(2\nu)^{-1}\exp\left[\beta\left(4J+\frac{2g^2}{\kappa\sinh\alpha}\right)\right].
$$

A fraction $1-\delta$ of the limiting interaction part of the exponent is reached at $L\ge\xi\,\operatorname{atanh}(1-\delta)$. The bounds determine the crossover of the barrier and the leading log lifetime when the barrier dominates $\log L$. They allow an earlier optimum or a later decline of the actual finite-size lifetime. They do not assert a universal maximizing integer size.

## 4. An open ball of bounded mediator perturbations

Now let $V=\sum_X V_X$ be arbitrary bounded self-adjoint local oscillator terms with $\sup_z\sum_{X\ni z}\|V_X\|\le\epsilon$. They can break translation invariance or a displacement symmetry and need not commute with each other or the unperturbed Hamiltonian. They act only on the mediator. No restriction of the oscillator Hilbert space is imposed.

For a fixed source, including sources with continuously varied $s_i\in[-1,1]$, let $\bar q$ be the thermal mean with $V$ and $q^0=gG s$ the mean without it (extend $s$ by zero). Put $w=\bar q-q^0$. For any real displacement $\zeta$ supported on $M$ sites, translating the Gibbs state by $t\zeta$ preserves entropy. The variational principle gives

$$
0\le t\zeta^TKw+\tfrac12t^2\zeta^TK\zeta+2\epsilon M .
$$

Only terms meeting the support can change. Optimizing over real $t$ yields

$$
|\zeta^TKw|\le2\sqrt{\epsilon M\,\zeta^TK\zeta}. \tag{2}
$$

This works for quantum oscillators by Weyl displacement. Each finite slab is confining and bounded perturbations preserve finite partition functions and finite coordinate moments.

**Massless case.** We claim uniformly at each source site $x$,

$$
|w_x|\le C L\sqrt{\epsilon/\kappa}, \tag{3}
$$

with an absolute constant independent of the syndrome, temperature and size. Applying (2) just once to a full Green column would lose a factor $\sqrt L$. Instead, let $u_R$ be the column at $x$ of the inverse on a Dirichlet cube of radius $R$ (interior coordinates $-R+1,\ldots,R-1$), extended by zero. Use radii $1,2,4,\ldots$ up to the largest power of two at most $L/4$, then the full slab column $u$. Small sizes can be covered by increasing the constant. For nested domains $A\subset B$,

$$
(u_B-u_A)^TK(u_B-u_A)=u_B(x)-u_A(x)
$$

by testing the larger equation against the smaller column. This difference is at most $C'/(\kappa R)$ when $A$ is the radius-$R$ cube, as shown below. The increment occupies $O(R^3)$ sites, also at the final step since the last cube radius is comparable to $L$. In (2) each difference thus contributes at most $C''R\sqrt{\epsilon/\kappa}$. The first column is bounded the same way at $R=1$. Telescope to $u^TKw=w_x$ and sum the geometric series to prove (3).

**Diagonal estimate.** At zero mass the diagonal of either inverse, multiplied by $\kappa$, is a midpoint average of

$$
a(k)=\left(4\sum_{i=1}^3\sin^2(k_i/2)\right)^{-1}.
$$

For the cube use $(j+1/2)\pi/R$ on each axis, $0\le j<R$, from the odd sine modes nonvanishing at the center. For the slab use $2\pi j/L$ in the two periodic directions and $(j+1/2)\pi/L$ vertically. The horizontal cells are centered periodically. Both normalized integrals are equal by evenness and periodicity. At mesh scale $h$ the cells within $O(h)$ of zero contribute $O(h)$ to both sum and integral, since $a=O(|k|^{-2})$ and sampled vertical momenta stay at least a constant times $h$ from zero. On dyadic shells of radius $r\gtrsim h$, the midpoint error is $O(h^2 r^3 r^{-4})$ by the second derivative bound. Summing gives $O(h)$. This proves the claimed diagonal difference and $G_{00}=O(1/\kappa)$, the latter for positive mass as well by operator monotonicity of inversion.

**Source cost.** Differentiate the sector free energy in a real source component. The derivative of $F-F_0$ is $-g w_x$ by differentiation of the Gibbs trace. The linear source is infinitesimally form bounded against the finite-volume harmonic Hamiltonian, so this derivative is well defined. To flip two signs the total source-label variation is four. Hence every such free energy change differs from the ideal by at most

$$
D_L=4 C g L\sqrt{\epsilon/\kappa}.
$$

Replace $\Delta_L$ by $\Delta_L-D_L$ in the lower bound of (1) for sufficiently large sizes with positive resulting cost, and $B_L$ by $B_L+D_L$ in the upper bound. The same replacements apply to the initialized no-error guarantee as inequalities. At $\mu=0$ the linear coefficient of $\Delta_L$ is $2g^2/\kappa$, so every $\epsilon<g^2/(4 C^2\kappa)$ leaves an exponentially growing lifetime at fixed positive temperature. This is a nonzero perturbation interval independent of $L$.

## 5. Interpretation

If small quadratic onsite coefficients count as allowed weak perturbations, every neighborhood of the massless model includes a positive mass and the uniform ceiling above. If strength means local operator norm on the mediator, (3) protects an entire ball. The term $\mu q^2/2$ has infinite operator norm for every $\mu>0$. Locality alone therefore gives no perturbation-independent yes or no. The existence example requires unbounded oscillator degrees of freedom, a stabilizer source and the stated thermal dynamics. It gives no claim of robustness to arbitrary qubit perturbations or a self-correcting bounded-spin material.
