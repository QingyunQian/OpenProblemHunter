# PC-4964 · Absolute relaxation time and threshold density from two interacting rearrangements

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Predicting the threshold excitation density and barrier entropy setting the absolute activation energy in supercooled liquids](https://openrsi.foundation/openrsi-physics/commons/p/PC-004964/)

**Full solution**

For the specified-reversible-model alternative, a disordered system of coupled pairs yields an exact finite-temperature density and relaxation quadrature. At low temperature its active fraction tends to $\sqrt{1-e^{-1}}$ per site and $t_0/t_{\rm vib}=e^{-\gamma}/(4\sqrt{ab})$ for passage multiplicities $a,b$. The barrier includes a temperature-dependent quantile correction from fast returns and a common shift of transition energies. A separate field-removal response calculation reproduces the path prediction at every temperature.

The model is a discrete reversible energy landscape with a mean-field contribution to transition energies. Independent relaxation is measured through the model’s exact ensemble response to field removal. No numerical or experimental measurement on the original liquid is claimed. The barrier and entropy use an explicit threshold and 1/e response convention.

## Scope and predictions

I use the specified-reversible-model option. The measurement is an exact ensemble measurement by a separate field-removal experiment in the model. No external liquid data are fitted.

Each two-site cage has to complete two different moves to change its structural sign. The lower saddle can be visited many times before a successful crossing. Write $\beta=1/(k_BT)$ and fix the $1/e$ convention for the normalized structural response. Set
$$
p=1-e^{-1},\quad u_*=\sqrt p,\qquad
h_\beta=J\int_0^1\frac{ds}{1+\exp(-\beta D s^2)} .
$$
Define $\epsilon=e^{-\beta Ds^2}$, $P_d=(1+\epsilon)^{-1}$, and
$$
q_\beta=\frac{\mathbb E_s[P_d(1-P_d)]}{\mathbb E_s[P_d]},\qquad
u_\beta^2+2q_\beta u_\beta(1-u_\beta)=p,\quad 0<u_\beta<1,\qquad b_\beta=L+Wu_\beta.
$$
This root is unique since $0<q_\beta\le1/2$. For the model below, in the thermodynamic limit followed by cooling, I obtain
$$
\begin{aligned}
E_a(T)&=b_\beta+h_\beta+O(\beta^{-3/2}),\\
\rho_*(T)&=u_\beta+O(\beta^{-3/2})\quad\text{per site},\\
t_0&=\frac{e^{-\gamma}}{4\sqrt{ab}}\,t_{\rm vib},\qquad
S_a=k_B[\gamma+\log(4\sqrt{ab})],
\end{aligned}
\tag{1}
$$
where $\gamma$ is Euler's constant. All energy parameters are fixed in this limit. The shift $J-h_\beta$ is of order $\beta^{-1/2}$ by substituting $v=\sqrt{\beta D}s$. Neglecting the shift would give an exponentially large relative error in the time. The square root in the limiting $\rho_*\to u_*$ comes from the requirement of two accessible saddles. The factor $e^{-\gamma}$ comes from measuring an average response with a continuous barrier distribution.

I give exact finite-temperature formulas as well. I define the barrier and prefactor separation by requiring $\tau e^{-\beta(b_\beta+h_\beta)}\to t_0$ and using $E_a=\beta^{-1}\log(\tau/t_0)$. Without a convention a term proportional to temperature could be moved between them.

## Landscape and clock

Take $N$ cages, each with two signs $\sigma_1,\sigma_2=\pm1$. Each configuration is a minimum in a discrete energy landscape. Independently per cage draw two intrinsic saddle heights $x,y$ uniformly and independently on $[L,L+W]$ and a mismatch cost $d=Ds^2$ for independent uniform $s\in[0,1]$. Assume $L>D>0,\ W>0,\ J>0$. The Hamiltonian is the sum of $d\,1_{\sigma_1\ne\sigma_2}$. A one-site flip passes through a saddle of energy $x$ or $y$ above the aligned pair, plus $J$ times the fraction of **other** cages aligned, plus the unchanged energy of those cages. This is a mean-field interaction at the transition state. There are respectively $a,b$ parallel passages through the two types of saddle, with $a,b$ positive integers. Each passage has microscopic attempt rate $1/t_{\rm vib}$ and Boltzmann factor for saddle height above the starting minimum. All costs are strictly positive. A passage has the same absolute saddle in both directions, so the process satisfies detailed balance.

For fixed temperature the other-cage term tends to $h_\beta$ under equilibrium. This replacement also holds for fixed finite time intervals in the tagged dynamics. At each time the Gibbs law is product and the expected absolute discrepancy is $O(N^{-1/2})$ including disorder. Up to the first disagreement in a common marked Poisson clock coupling of a tagged cage to one with constant shift, the rate discrepancy is bounded by a fixed multiple of the shift discrepancy. Its time integral has expectation $O_\beta(t/\sqrt N)$. This proves the required convergence in the stated order of limits.

Put $\epsilon=\exp(-\beta d)$, $P_d=1/(1+\epsilon)$, and let $F$ be the uniform CDF on $[L,L+W]$, extended by 0 and 1. Count distinct final minima reached by single flips per site. Multiple parallel passages to the same minimum count once. Direct equilibrium enumeration gives
$$
H_\beta(E)=\int_0^E N_T(v)\,dv
 =\mathbb E_d[P_d F(E-h_\beta)+(1-P_d)F(E-h_\beta+d)] .
\tag{2}
$$
Hence $\rho_*=H_\beta(E_a)$ at all temperatures. The task is to predict the absolute cutoff independently of (2).

## Path prediction

Use time units $t_{\rm vib}$. Put $A=a\exp[-\beta(x+h_\beta)]$, $B=b\exp[-\beta(y+h_\beta)]$, $r=A+B$. The observable $X=(\sigma_1+\sigma_2)/2$ vanishes during a mismatch. Starting aligned, the waiting time to an attempt is exponential of rate $r$. The mismatch then lasts an independent exponential time of rate $r/\epsilon$. Its exit flips the other site with net probability $2AB/r^2$ after averaging over the first move. Thus the mean sign multiplier in a completed excursion is $m=1-4AB/r^2$. Durations are independent of that multiplier.

Write $g(t)$ for the signed expectation starting at $X=1$. Before the first attempt it contributes $\exp(-rt)$, during the first mismatch it contributes zero, and after the first return it contributes $m$ times the renewed expectation. Consequently its Laplace transform is
$$
\widetilde g(z)=\frac{z+r/\epsilon}{(z+r)(z+r/\epsilon)-(A-B)^2/\epsilon}.
\tag{3}
$$
Use
$$
C(t)=\frac{\mathbb E[P_d g(t)]}{\mathbb E[P_d]},\qquad
\tau=t_{\rm vib}\,C^{-1}(\exp(-1)).
\tag{4}
$$
Equations (2)–(4) and the fixed $t_0$ in (1) give a finite-temperature quadrature with one monotone root and no measured relaxation input.

## Independent response measurement

Prepare a small static field coupled to a tagged $X$ and remove it at time zero. The normalized decay of the induced mean can be obtained without counting any excursions. The initial means of $X$ and $Y=(\sigma_1-\sigma_2)/2$ per unit dimensionless field are $P_d$ and 0. For finite $N$ this linear response can equivalently be measured by weighting initial equilibrium states by $X$, a bounded observable, so the preceding coupling still applies. Summing the flip rates on the four states gives
$$
\frac{d}{dt}
\begin{pmatrix}\langle X\rangle\\ \langle Y\rangle\end{pmatrix}
=
\begin{pmatrix}-r&(B-A)/\epsilon\\ B-A&-r/\epsilon\end{pmatrix}
\begin{pmatrix}\langle X\rangle\\ \langle Y\rangle\end{pmatrix}.
$$
The matrix has decay rates $\lambda_-\le\lambda_+$ of sum $r(1+1/\epsilon)$ and product $4AB/\epsilon$. The exact normalized signal of one type is
$$
(1-w)\exp(-\lambda_-t)+w\exp(-\lambda_+t),\qquad
w=\frac{r-\lambda_-}{\lambda_+-\lambda_-}.
\tag{5}
$$
Use its continuous limit at coincidence. Both weights are nonnegative since $\lambda_-\le r\le\lambda_+$. The average with weights $P_d$ is strictly decreasing from one to zero. Its transform agrees with (3)–(4) identically. This gives the independent dynamical comparison at all temperatures, including finite-temperature reversals.

### What is measured separately

In fact the comparison can use a **finite preparation**, without differentiating a small signal. Use independent replicas with the same disorder law, drawing the tagged cage's equilibrium signs conditional on alignment with $X=+1$. Sample its disorder with the equilibrium alignment bias, for example by drawing an ordinary equilibrium replica and retaining it precisely if the tagged sign is $+1$. The retention probability is $\mathbb E P_d/2$. The remaining cages have their unconditioned product law. Turn off the preparation at zero, read the sign at time $t$, and include the zero readings. The rate calculation in (5) gives the ensemble mean of this readout, since each retained type starts with means $(1,0)$. This protocol measures a population difference. It requires neither a microscopic path count nor a classification of reversals.

The observed crossing time from this second experiment, divided by $t_{\rm vib}$, therefore equals the unique root in (4) for every $\beta$. For a check of observability, at each of two times bracketing that root at positive signal distance at least $\eta$ from $1/e$, $m$ independent retained replicas at each time give the two proper signs of the difference with probability at least $1-2/(m\eta^2)$ by the variance bound and a union bound. Taking the ensemble limit first gives arbitrarily close brackets at fixed temperature. The following asymptotics compare the absolute scale of this observable to the prediction based on the saddles. All values here are analytic ensemble predictions for the model.

## Extracting an absolute prefactor

It is important to control the response to better than order $1/\beta$. An $o(1)$ estimate would establish only a limiting energy. Fast returns of cages with $d$ close to zero affect even the temperature dependence of that energy.

Write $M=\max(x,y)$, $m_0=\min(x,y)$, $\delta=M-m_0$, and let $c=a$ or $b$ according as the larger intrinsic saddle is $x$ or $y$. Conditional on the ordering, the joint density of $M,\delta$ is constant $2/W^2$ on $0\le\delta\le M-L$, $M\le L+W$. For $t=z\exp[\beta(b_\beta+h_\beta)]$, uniformly for $z$ in compact subsets of $(0,\infty)$, I claim
$$
C(t)=(1-q_\beta)\mathbb E_{M,c}\!\left[\exp(-4cz\, e^{\beta(b_\beta-M)})\right]
 +q_\beta\,\mathbb P(m_0>b_\beta)+O(\beta^{-3/2}).
\tag{6}
$$

Here are detailed error estimates. Put $S=\lambda_-+\lambda_+$. Replacing $w$ in (5) by $w_0=r/S=\epsilon/(1+\epsilon)$ costs at most
$$
|w-w_0|=\frac{\lambda_-}{S}\frac{|S-2r|}{\lambda_+-\lambda_-}
 \le\frac{\lambda_-}{S}\le C_1\epsilon e^{-\beta\delta}.
$$
Indeed the eigenvalue gap is at least the absolute diagonal difference and $\lambda_-\le4AB/r$ by $\lambda_+\ge r/\epsilon$. Exceptional coincidences have zero measure. The expected error is $O(\beta^{-3/2})$ since $\mathbb E\epsilon=O(\beta^{-1/2})$ and $\mathbb E\exp(-\beta\delta)=O(\beta^{-1})$.

For the slow exponential,
$$
\left|\log\frac{\lambda_-}{4c\exp[-\beta(M+h_\beta)]}\right|
\le \epsilon+C_2\exp(-\beta\delta).
$$
In fact $\lambda_-/(4AB/r)$ lies in $[1/(1+\epsilon),1]$, and factoring out the larger single rate from $r$ gives the other term. For fixed $\delta,d,c$ this log error is independent of $M$. The decreasing function $G(v)=\exp(-\exp v)$ has total variation one, so integrating the difference of two translates in absolute value over the whole line gives their separation. Integrating over $M$ thus gains a factor $1/\beta$ against the log error and gives $O(\beta^{-3/2})$ after averaging.

For the fast exponential, $\log(t\lambda_+)=\beta(b_\beta-m_0)+\beta d+O(1)$ since $r/\epsilon\le\lambda_+\le 2r/\epsilon$. At fixed $\delta,d,c$ the remainder is independent of $m_0$. The $L^1$ distance of $G$ to $1_{v<0}$ is finite by its tails. Thus the integrated fast error is at most $C_3 w_0(1+\beta d)/\beta$ after the weight replacement. This averages to $O(\beta^{-3/2})$ by $d=Ds^2$. Normalizing by $\mathbb E P_d\ge1/2$ preserves all orders. This proves (6).

The CDFs of $M,m_0$ at $L+Wu$ are respectively $u^2$ and $2u-u^2$. Their mixture gives exactly the equation defining $u_\beta$, with $q_\beta=O(\beta^{-1/2})$. For each $c$ the first expectation in (6) differs from $\mathbb P(M>b_\beta)$ by
$$
\frac{2u_\beta}{W\beta}[-\gamma-\log(4cz)]+O(\beta^{-2}).
$$
To see this, change variables to $v=\beta(b_\beta-M)$ and integrate $G(v+\log(4cz))-1_{v<0}$. This function has finite first absolute moment, the density of $M$ is linear and $b_\beta$ stays away from both endpoints. The integral is $\mathbb E[\log U]-\log(4cz)$ by the signed tail formula for $U$ exponential of mean one, with $\mathbb E\log U=\Gamma'(1)=-\gamma$.

Both orderings have probability $1/2$, hence
$$
C(t)=e^{-1}+\frac{2(1-q_\beta)u_\beta}{W\beta}
 [-\gamma-\log(4z\sqrt{ab})]+O(\beta^{-3/2}).
$$
Bracketing the unique root by multiplying $e^{-\gamma}/(4\sqrt{ab})$ by $\exp(\pm K/\sqrt\beta)$ for sufficiently large fixed $K$ proves the first and third lines of (1). Finally $F$ is $1/W$-Lipschitz and $\mathbb E[(1-P_d)d]=O(\beta^{-3/2})$, so (2) proves the second line.

The entropy and density test different microscopic information. Changing the passage counts $a,b$ leaves the instantaneous spectrum (2) invariant and changes the limiting prefactor by a predictable factor. In this model the full spectrum of distinct rearrangement energies alone therefore cannot fix the absolute clock.

## Relation to earlier work

[The excitation study](https://arxiv.org/abs/2405.00788) motivates comparing the shift of the low barrier spectrum with that of the structural barrier. The [earlier Commons submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/6538) audits a numerical archive. This result derives a clock and a density in a specified reversible interacting landscape. The field experiment here is evaluated analytically. The model does not determine either parameter for the original polydisperse liquid.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004964/)

[PC-004964](https://openrsi.foundation/openrsi-physics/commons/p/PC-004964/) · [Earlier audit, issue 6538](https://github.com/OpenRSI-Foundation/physics-commons/issues/6538) · [Excitation measurements, arXiv:2405.00788](https://arxiv.org/abs/2405.00788) · [Local excitation review, arXiv:2603.05209](https://arxiv.org/abs/2603.05209) · [Discriminating tests, arXiv:2610.36071](https://arxiv.org/abs/2610.36071)

## Prior work on this problem

[Earlier numerical archive #6538](https://github.com/OpenRSI-Foundation/physics-commons/issues/6538) reports an audit. I use no numerical inputs from that archive. The present result derives the threshold and clock and compares them with a separate relaxation observable in a specified reversible model.
