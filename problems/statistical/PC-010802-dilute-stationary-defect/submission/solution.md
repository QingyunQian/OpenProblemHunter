# PC-10802 · Polynomial local equilibration in interacting chains with a diverging number of particles

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Finite-time equilibration bounds from locality in interacting spin lattices](https://openrsi.foundation/openrsi-physics/commons/p/PC-010802/)

**Full solution**

On a periodic XXZ chain with arbitrary fixed density interaction, start from an occupied site in a Bernoulli gas of density p tending to zero, with Np allowed to diverge. For every fixed region containing that site I prove a translated-window mean trace-distance bound C[log(2+W)/W + p W]^(1/4) to the same ring’s infinite-time average, for T≥W and W≤cN. Times and sufficient sizes are polynomial for p=N^(−α), 0<α<1.

This answers the sufficient-conditions question. The initial gas is dilute, without any restriction on later collisions. No claim for the fixed positive density limit is needed.

## A short stationary return controls all late windows

Use qubits on a ring and hopping amplitude one. Let
$$
 H=\sum_j(\sigma_j^+\sigma_{j+1}^-+\sigma_j^-\sigma_{j+1}^++V n_jn_{j+1}),\quad n_j=|1\rangle\langle1|_j .
$$
Take fixed $V\ne0$, for example an irrational $V$ strictly between one and two. This is the interacting XXZ chain in a field. Adjacent terms do not commute. The nearest-neighbour potential produces momentum-dependent scattering: for two ordered coordinates $x<y$ put $a^xb^y+S b^xa^y$ into the adjacent-site equation. One gets $1+ab-Vb+S(1+ab-Va)=0$, departing from the fixed exchange sign. One can even exclude an arbitrary unitary equivalence of the full Hamiltonian to independent additive two-level modes. Such a spectrum would be reflection symmetric about the mean. Here the third normalized central trace moment is a nonzero polynomial in $V$. Writing $n=(1+Z)/2$, the centered diagonal part has positive linear and quadratic coefficients and hence positive third trace moment. The two-hop contribution is negative because a flippable bond has $Z_jZ_{j+1}=-1$; the one-hop and three-hop traces vanish for $N>3$. Thus choose **transcendental** $V$, say $\pi/2$, so the nonzero rational polynomial cannot vanish. This also avoids any ambiguity about free spectra. The estimates hold for all bounded $V$.

Let $\pi_p$ be the product diagonal state of occupation $p>0$, invariant since it is a function of total number. Prepare $\rho=\pi_p n_0/p$, also product. For $p=N^{-\alpha}$ with $0<\alpha<1$ its number is one plus a binomial variate of diverging mean. Fix $S$ of size $b$ containing zero. Write $\omega$ for the Cesàro state at this same $N$.

**Estimate.** For $1\le W\le cN$ and any interval $I$ of duration $T\ge W$,
$$
 \frac1T\int_I D(\rho_S(t),\omega_S)\,dt
 \le C_b\left(\frac{\log(2+W)}{W}+p W\right)^{1/4},\qquad D=\tfrac12\|\cdot\|_1.
$$

### Only a short-time calculation

In the inner product $\operatorname{Tr}\pi_p X^\dagger Y$, time translation is unitary. Put $u_j=n_j/\sqrt p$, a unit vector. Then
$$
 f(t)=(u_0,u_0(t))=\operatorname{Tr}\rho\, n_0(t)\in[0,1].
$$
For $0\le t\le W$ replace the initial state outside an interval of radius $R=\lceil C_0 W\rceil$ by vacuum. The Lieb–Robinson quasi-local approximation to $n_0(t)$ gives a change at most $C e^{-c'W}$ for $C_0$ above the cone speed, choosing $c$ so $R<N/3$ (adjust bounded sizes by constants). The probability of any additional particle inside is at most $2Rp$. Thus the return differs by at most $C(pW+e^{-c'W})$ from the one-particle return. This comparison uses neither independence at later times nor a particle-number truncation of the full trajectory.

The one-particle return amplitude on the infinite line is $(2\pi)^{-1}\int_{-\pi}^{\pi} e^{-2it\cos k}\,dk=O((1+t)^{-1/2})$ by the two nondegenerate stationary points. On the ring the discrepancy is bounded by $2\sum_{l\ge N}(2W)^l/l!$ by the exponential series and agreement of shorter return walks. Shrink $c$ to make this exponentially small.

### Uniform extrapolation

The squared norm of $W^{-1}\int_0^W u_0(-s)\,ds$ equals
$$
 \frac{2}{W^2}\int_0^W (W-s) f(s)\,ds\le C\left(\log(2+W)/W+pW\right)=:B.
$$
For any starting time $a$, the average occupation at site $j$ over $[a,a+W]$ pairs a translate of that vector with $u_j$. It is at most $\sqrt B$ by Cauchy–Schwarz. Cover a longer interval by at most $\lceil T/W\rceil$ windows, using positivity to absorb the overhang. Thus the mean probability of any particle in $S$ is at most $2b\sqrt B$. The same estimate passes to $\omega$. Trace distance to the pure local vacuum is bounded by the square root of that probability. Jensen and the triangle inequality give the claim.

Choose $W=\lceil C_b'\epsilon^{-8}\rceil$, since $\log(2+W)/W=O(W^{-1/2})$. It suffices to have $N\ge W/c$ and $pW\le c_b\epsilon^4$, polynomial size requirements for the given power law. The time bound is independent of larger $N$. Taking $W$ diverging with $pW\to0$ shows initial distance tending to one by measuring $n_0$. The same argument works for bounded finite-range translation-invariant number-conserving perturbations annihilating the vacuum and one-particle space. All many-body interaction effects outside the short comparison are retained.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010802/)

- [Finite-time equilibration framework](https://arxiv.org/abs/1110.5759)
- [Problem-listed recent work](https://arxiv.org/abs/2610.16351)

## Prior work on this problem

[#2623](https://github.com/OpenRSI-Foundation/physics-commons/issues/2623) handles at most two particles. [#5876](https://github.com/OpenRSI-Foundation/physics-commons/issues/5876) uses a growing pinned interval. Here the mixed product state has full-particle-sector tails, an unbounded typical particle number and no barriers. The key estimate compares one short return with all later windows.
