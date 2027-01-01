# PC-1360 · A two-dimensional canonical energy crossing uniform down to exact magnetization balance

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physical origin of the zero-magnetization constraint in ferromagnetic Ising and Potts Mpemba crossings](https://openrsi.foundation/openrsi-physics/commons/p/PC-001360/)

**Partial result**

I prove an order-one energy reversal in a two-dimensional Ising ferromagnet for every initial symmetric magnetization window, including no restriction and exact balance, for all sufficiently large even sizes. An explicit defect polynomial and kinetic clock control the reversal, and the same Gibbs preparations with ungated clocks do not reverse over the test interval.

This mechanism uses local rate variation on a decorated lattice. It does not explain the particular simple-cubic or square-lattice coarsening simulations with uniform attempt rates, or predict their late-time crossings.

## Model with no field or temperature-dependent Hamiltonian

Take an even $L\times L$ periodic square backbone with ferromagnetic coupling $J_0=0.01$. In each of $N=L^2$ cells attach three gate leaves and 64 ordinary leaves to its backbone spin with unit ferromagnetic bonds. The geometry and coordination are fixed as $L$ grows. Summing over leaves multiplies the partition function by a spin-independent factor. The ordering transition is consequently at $\beta_c=\log(1+\sqrt2)/(2J_0)$. In the canonical preparation each leaf disagrees with its parent independently with probability
$$
p(\beta)=1/(1+e^{2\beta}),
$$
independently also of all backbone signs. Choose hot and warm inverse temperatures giving $p_H=0.49,p_W=0.25$. Both are on the disordered side. Use the same final bath $\beta_b=100$.

Use single-spin heat-bath attempts. Backbone and gate clocks have rate $\delta=10^{-5}$. Ordinary leaves attempt at rate one if at least one gate disagrees with the parent, otherwise at rate $\delta$. The rate is independent of the spin being redrawn, so detailed balance holds at every bath temperature. All rates are strictly positive.

## Temperature and time criterion

Measure the energy above the aligned value divided by $2N$, i.e. the mean number of defective unit bonds per cell plus the weighted backbone term. At time $t$ compare with an auxiliary process with frozen parent and gates and perfect alignment at ordinary attempts. Its canonical expected leaf energy is
$$
F_t(p)=3p+64p[(1-p)^3 e^{-\delta t}+(1-(1-p)^3)e^{-t}].
$$
The factor $(1-p)^3$ is the probability of a slow environment. Thus at times $1\ll t\ll1/\delta$ the ordering is set by the sign of the difference of $3p+64p(1-p)^3$, up to the explicit time errors. This provides a temperature scan without fitting a domain length.

For **every** initial distribution the mean leaf energy error per cell is bounded by
$$
E_t=67(4\delta t)+64t e^{-2\beta_b}.
$$
Couple until any gate or parent clock rings in that cell. Their combined rate is $4\delta$ independent of all neighbors. Otherwise the only error is a failed alignment on an ordinary redraw, with rates at most one. The backbone contribution always lies between zero and $2J_0$. Hence the two-ensemble comparison costs at most $2E_t+2J_0$ plus preparation-window errors below.

Initially the hot minus warm leaf gap is $67(0.49-0.25)$. At $t=8$,
$$
F_8(0.49)-F_8(0.25)<-1.8,
\qquad 2E_8+2J_0<0.07.
$$
For example the slow part of the difference before multiplying by $64e^{-8\delta}$ is $0.49(0.51)^3-0.25(0.75)^3<-0.040$ and the fast correction is below $64e^{-8}/2$. These strict signs imply a canonical crossing by continuity. With ungated unit-rate ordinary clocks the ideal gap is $(3+64e^{-t})0.24$, greater than the same error throughout $[0,8]$.

## Why even exact balance preserves this example

Let $M$ be the sum of the $68N$ spins. For any window $|M|\le W$ use its probability $P_W$ under the relevant preparation. The auxiliary conditional mean at fixed initial data is the average of independent cell functions of the defect bits under the canonical law, each between 0 and 67. Hoeffding's exponential moment bound and conditioning give
$$
|\mathbb E(F^{\rm aux}\mid |M|\le W)-F_t(p)|
\le67\sqrt{\frac{\log(1/P_W)}{2N}} .
$$
Indeed Jensen on the conditioning event bounds either signed deviation by $\log(1/P_W)/s+67^2s/(8N)$ for $s>0$. Use this error once per preparation. It vanishes for no conditioning and gives a size-dependent criterion for any window.

Here is a uniform lower bound on $P_W$. Put $a=4\tanh(\beta J_0)<1$. Backbone magnetization has variance at most $N/(1-a)$. To see this, the high-temperature even-subgraph expansion of the denominator and two-odd-vertex expansion of the numerator bound a two-spin function by the sum of path weights $\tanh(\beta J_0)^{\rm length}$: remove a simple connecting path and bound the remaining even subgraphs by the whole denominator. Counting walks suffices. Conditioning on the backbone thus gives
$$
\operatorname{Var}M\le C N,\qquad C=67+68^2/(1-a).
$$
The mean is zero. At least half the mass has $|M|\le\sqrt{2CN}$. Each such configuration can be made exactly balanced by flipping at most $k=\lceil\sqrt{2CN}/2\rceil$ majority spins. A flip costs at most $B=2(67+4J_0)$ in energy and each balanced image has at most $\sum_{j=0}^{\min(k,68N)}\binom{68N}{j}$ preimages under any fixed deterministic choice. Therefore
$$
P_W\ge P_0\ge\left(2e^{\beta Bk}\sum_{j=0}^{\min(k,68N)}\binom{68N}{j}\right)^{-1}.
$$
The log loss is $O(\sqrt N\log N)$. Thus the preparation errors vanish uniformly even for windows shrinking to zero. The finite-temperature crossing and its ungated control survive for all sufficiently large sizes. This shows one mechanism by which the kinetic environment, not just dimensionality or balance, determines whether an unrestricted preparation can cross.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001360/)

- [Mpemba background](https://arxiv.org/abs/2502.01758)
- [Ordering dynamics](https://arxiv.org/abs/2605.13564)

## Prior work on this problem

[#7974](https://github.com/OpenRSI-Foundation/physics-commons/issues/7974) obtains a window correction for nearest-neighbor Ising tori, conditional on a canonical gap or crossing. Here the sign reversal itself is proved in a different zero-field Ising dynamics with fixed positive rates.
