# An explosion before the first observation

## Which process?

Use the displayed equations in [PC-3499](https://openrsi.foundation/openrsi-physics/commons/p/PC-003499/) literally. The noise is independent standard white noise in each field at each site. The corresponding Itô and Stratonovich equations agree. Put $N=L^2$, impose periodic boundaries and write $q=\rho$, $\tau=\tau_D$. With $A,C$ independent Brownian motions scaled respectively by $0.1$ and $0.1/\tau$ (the minus sign is absorbed), we have
$$
 d q_i=[(R_i-5)q_i+1.5 q_i^2-q_i^3+\sum_{j\sim i}q_j+10^{-7}]dt+dA_i,
 \qquad dR_i=(.004-R_i q_i/\tau)dt+dC_i.
$$
These locally Lipschitz equations have a unique maximal solution of lifetime $\xi_N$. Both variables are real. In [Sun et al.](https://arxiv.org/pdf/2409.16394) the equations appear as (1)–(2), but **both fields are cut off at zero** in their Euler simulation (Methods VI.A). That changes the dynamics. A nonnegative solution of the displayed SDE without a regulating term cannot enforce this constraint, as is already seen from the independent additive noises at a boundary. See also the [motivation](https://arxiv.org/abs/2604.21071).

**Result.** For each fixed $0<\tau<\infty$ there is no invariant probability on the finite real state space (i.e. finite-valued configurations on a finite torus). For each $T>0$,
$$
                     \Pr(\xi_N>T)\longrightarrow 0 .
$$
For this limit it suffices that, with probability tending to one, initial absolute values are at most $C_0\sqrt{\log N}$ and at least $c_0N$ sites have $|q_i(0)|\le K$, $r\le R_i(0)\le K$ for fixed positive $r,c_0,K$. Initial conditions are independent of the driving noises. These hypotheses include a constant positive resource start with bounded activity and i.i.d. nonsingular Gaussian starts of fixed mean and covariance, by Gaussian tails and the law of large numbers.

The mechanism uses the **sign** of the memory feedback. Negative activity amplifies positive resource and the latter amplifies negative activity, even in the presence of cubic saturation. The main issue is to control interference from the rest of the lattice. A single-site explosion path or an event requiring all sites to fluctuate together would not establish the limit.

## 1. A one-sided bound before explosion

Fix $T$. Write $B=C_*\sqrt{\log N}$ with sufficiently large constant. Except on an event of probability tending to zero, the preceding initial bounds hold with maximum at most $B$, and every $A_i,C_i$ has Hölder seminorm of order $.49$ at most $B$ on $[0,T]$. Indeed on dyadic subintervals of length $T2^{-k}$ bound each increment by $b2^{-.49k}$. Summing the Gaussian tails gives at most $\sum_{k\ge0}2^{k+1}\exp(-c b^2 2^{.02k})\le C\exp(-c'b^2)$ per path for large $b$. Summing geometric tails of dyadic approximations to endpoints converts this to the seminorm estimate with a fixed multiplier. Take a union bound. Constants below may depend on $T,\tau$ and the fixed initial bounds.

On this event, before $T$ and before explosion,
$$
                      q_i < M=B^{1.10} \quad\text{for all }i.                 \tag{1}
$$
Argue up to a first hit of $M$. Put $V_i=R_i-C_i$ and $H=B^{2.10}$. On an excursion $V_i>H$, we have $R_i\ge H/2$. While $-1\le q_i\le-1/2$, the drift of $q_i$ is at most $-H/8$ for large $B$, using the upper bounds on the four neighbors. An upcrossing of that strip within the excursion is impossible. Over any duration $s$ the increase across the strip is at most
$$
 B s^{.49}-Hs/8 \le C(B/H^{.49})^{1/.51}=o(1).
$$
Consequently at any time in this excursion with $q_i>0$, the entire excursion so far has had $q_i>-1$ (otherwise there would be such an upcrossing). There $V_i'\le .004+(V_i+O(B))/\tau$, whence $R_i\le C H$ at that time. This last upper bound holds also off the excursion.

On $M/2\le q_i\le M$ the drift is now negative, since $H=o(M^2)$ and neighboring values are at most $M$. The noise oscillation is at most $BT^{.49}=o(M)$. This precludes a first hit and proves (1). No lower bound on activity elsewhere is required.

## 2. One site can force divergence

At any of the $c_0N$ favorable sites let $u=-q$ and prescribe just its two noise paths. On $[0,T]$ request that $-A$ and $C$ stay within $e<\min(1/4,r/4)$ of
$$
            B^{1.13}\min(t,l),\qquad B^{1.15}\min(t,l),
 \qquad l=B^{-.40}.
$$
Subtract the two noise **residuals** from $u,R$ to get $x,y$. Thus $|x-u|,|y-R|\le e$ and almost everywhere
$$
 x'=(R-5)u-1.5u^2-u^3-\sum_{j\sim i}q_j-10^{-7}+B^{1.13}\mathbf1_{t<l},
 \qquad y'=.004+Ru/\tau+B^{1.15}\mathbf1_{t<l}.
$$
Assume survival to $T$ and (1). Set $Z=B^{.37}$. If $x$ starts below 2, until it gets there it stays above $-K-1$ and $r\le y\le O(1+B^{.75})$. Indeed up to exit from this bounded $x$ strip the upper estimate follows by Gronwall and the lower barrier has positive derivative. Then $x'\ge B^{1.13}/2$ in the strip for large $B$, excluding the lower exit. It reaches 2 in $O(B^{-1.13})$. From $x\ge2$ the boundary 2 cannot be recrossed during the ramp, and $y'\ge B^{1.15}$. Throughout $2\le x\le 2Z$ we have
$$
 x'\ge B^{1.13}-O(Z^3+M+1)\ge B^{1.13}/2
$$
since $R$ is positive. The travel time $O(B^{.37-1.13})$ is $o(l)$. Thus $x(l)\ge 2Z$ and $y(l)\ge B^{.75}/2>4Z^2$.

Thereafter compare with $z(l)=Z$, $z'=z^2/(4\tau)$. The barriers $x\ge z$, $y\ge4z^2$ persist. At $x=z$ the lower bound on $x'$ is
$$
 (4z^2-e-5)(z-e)-1.5(z+e)^2-(z+e)^3-4M-10^{-7}
    >z^2/(4\tau)
$$
uniformly for $z\ge Z$ since $Z^3/M\to\infty$. At $y=4z^2$ the lower bound on $y'$ is $.004+(4z^2-e)(z-e)/\tau>8zz'$. These strict inward inequalities apply to the absolutely continuous noise-subtracted variables, by first contact. The blow-up time $l+4\tau/Z$ is less than $T$ for large $B$, a contradiction.

## 3. Probability and interpretation

The probability of the requested two tubes at one site is at least
$$
           p_B=c_e\exp[-C l(B^{2.26}+B^{2.30})].
$$
For each motion of variance rate $v$, tilting to constant drift $d$ up to $l$ costs the factor $\exp(-d^2 l/(2v))$ times an exponential linear in the residual at $l$. This follows from the Gaussian increment density ratio, with conditional bridges unchanged. On the centered symmetric tube the conditional mean of the linear term is zero, so Jensen gives the lower bound times the positive probability of the centered tube. The two tube events at different sites are independent given initial data. We do **not** condition these events on the global Hölder bound. By a union bound the survival probability is at most
$$
       o(1)+(1-p_B)^{\lfloor c_0N\rfloor}\to0 ,
$$
because $B^{1.90}=o(\log N)$. This also bounds the chance that a record censored at explosion reaches any prescribed positive time.

For a fixed finite torus and any finite initial configuration, prescribe smooth paths in all coordinates into the strict interior of the final barriers at every site by $T/2$. The additive noise controls realizing them are the paths minus their initial values and integrated drifts. On a compact tube continuous dependence follows by Gronwall, and Brownian paths have positive probability in each such tube (approximate by polygons and use the bridge argument). Demand small noise increments thereafter. The same lower barriers now work simultaneously, with nonnegative contributions from all neighboring $u_j$, and $Z$ chosen large enough for explosion before $T$. Thus the transition kernel killed at explosion loses positive mass from every starting point. Integrating proves nonexistence of an invariant probability on finite configurations.

In particular there is no stationary avalanche law, and even a fixed positive observation interval for the whole lattice becomes unavailable with probability tending to one. At any fixed temporal resolution, a duration range growing in lattice units cannot be recorded this way. This is the alternative failure in the question, independent of threshold and cluster convention. Conditioning on survival, restarting, reflecting or projecting at zero changes the problem. The proof gives no experimentally useful crossover size and makes no claim against finite-size evidence in the clipped model.
