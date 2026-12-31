# PC-4967 · Stretched persistence and a twelvefold diffusion–relaxation product increase in a reversible thermal elastoplastic model

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Generating fragile-liquid stretched relaxation and strong Stokes-Einstein breakdown in thermal elasto-plastic models](https://openrsi.foundation/openrsi-physics/commons/p/PC-004967/)

**Full solution**

Yes for a construction with correlated barriers. In a three-dimensional thermal model with interacting plastic wells, elastic stress transfer, broad slip-line and private pathway barriers and actual tracer exchanges, I prove $0.667<\widehat\beta<0.733$ for a specified structural persistence fit and $12<(D\tau_\alpha)_c/(D\tau_\alpha)_h<21$ over approximately six decades of slowing. A variational bound controls backtracking in the changing environment. The endpoint fractional exponent is $0.8\pm0.018$, compared with about 0.7 for stretching and 0.81 for diffusion in the Kob–Andersen study by Das and Sastry. Disorder and barrier scaling are phenomenological inputs.

The construction question allows changes to the kinetic architecture. Chen’s #8132 found modest hopping-product growth in models with annealed disorder. This answer uses different, spatially correlated barriers and proves a strong long-time transport effect. It makes no claim to explain the origin of the barrier law in an atomistic liquid.

## Answer and scope

Yes, as an existence question. Here is a quiescent, reversible three-dimensional model with local two-state plastic transformations, elastic stress redistribution, broad barriers correlated along slip lines and actual tracer exchanges. It gives a persistence fit between 0.667 and 0.733 and more than twelvefold growth of $D\tau_\alpha$ over approximately six decades of structural slowing. All bounds below are analytic and uniform in the periodic cell size. The price of solvability is strong quenched spatial correlation in the bare kinetics. I compare two dimensionless signatures with the Kob–Andersen liquid. The construction does not identify the microscopic origin of its disorder in that liquid.

## Plastic wells and thermal kinetics

Use a periodic cubic array with side $L\ge 5$, lattice spacing one and $V=L^3$ cells. A block $i=(x,d)$ sits on the bond from $x$ to $x+e_d$, with $d=1,2,3$. Its plastic shear coordinate has two wells $s_i=\pm1$. Here is one finite-range, screened elastic energy. Write $s_d(x)=s_{x,d}$ and $\nabla_a$ for a forward lattice difference. Take

$$
E(s)=\frac{g}{2}\left[\sum_{x,d}\sum_{a<b}(\nabla_a\nabla_b s_d(x))^2+
\sum_x\sum_{a<b}(s_a(x)-s_b(x))^2\right].
$$

The mixed differences are a local penalty for incompatible shear, inexpensive for parallel bands. They give a sign-changing stress transfer with opposite signs for axial and face-diagonal neighbors. The last penalty couples families of bands. In $E=s^\top K s/2$ each mixed difference contributes diagonal $4g$, four axial entries $-2g$ and four diagonal-neighbor entries $g$ in its plane. There are three planes and two further off-diagonal entries $-g$ at the cell. Thus the absolute off-diagonal row sum is at most $38g$. The resolved stress is $-Ks$, so a plastic change $\Delta s_i=-2s_i$ changes the stress on $j$ by $2K_{ji}s_i$. No external work is applied.

Set $k_B=1$, $T_c=1/\sqrt{10}$, $T_h=1/2$, $T_c\le T\le T_h$, and $38g=0.06T_c$. Here $c,h$ simply mark the cold and hot endpoints. A flip $s\to s^i$ occurs at rate

$$
r_i(s)=a_i(T)\exp[-(E(s^i)-E(s))/(2T)].
$$

Thus a neighbor changes the activation barrier by an elastic work term. Write $\delta=0.06$. The rate multiplier lies between $e^{-\delta}$ and $e^\delta$ since the energy difference divided by two is $-s_i\sum_{j\ne i} K_{ij}s_j$. The kinetic disorder is independent of the signs. At fixed disorder the unique equilibrium is $\pi(s)\propto e^{-E(s)/T}$ by detailed balance.

At each event independently toss a fair coin. On heads the material labels of the two endpoint cells exchange, on tails they stay. This allows local transformations both with and without a net cage exchange. Follow a uniform tagged label, counting displacements across periodic boundaries without wrapping. Thus it can leave a fast region, return, or immediately backtrack. The joint chain on signs and wrapped tag position has reversible law $\pi/V$ and is irreducible because no-exchange flips can reset any sign. Define $D$ by the long-time mean squared displacement divided by $6t$, then average over quenched disorder. For $P(t)$ take the equilibrium and disorder mean fraction of blocks that have not flipped. Both observables refer to the same event process.

## Bare rates from pathways

A shared population of easy paths along possible shear bands models correlated low barriers. A smaller independent population allows local variation. To specify a broad population with a lower barrier floor, put

$$
b=7/10,\qquad A=10^{-1/T^2},\qquad R=A^{-2/3}.
$$

Use independent Poisson point sets on $y>0$ with intensity $w\, b y^{-1-b}dy/\Gamma(1-b)$. Give each periodic straight bond line one such set with $w=0.95$, and each block an additional set with $w=0.05$. For each block superpose its line and private sets and take

$$
a_i=A\sum_y\min(y,R).
$$

Keep all marks fixed through cooling. The law represents a scale-free range of pathway prefactors, or an exponential tail in activation entropy $\log y$. The imposed cooperative barrier in units of $T$ is $B=(\log 10)/T^2$ and a pathway barrier is $\max(B-\log y,B/3)$ before elastic work. The floor leaves a core cost even on easy paths. Each pathway therefore slows on cooling. Super-Arrhenius slowing and the entropy tail are phenomenological inputs. We will derive the effect of the distribution and its spatial organization on tracer motion. Neither the barrier floor nor the input exponent is inferred independently from the liquid.

For unit total weight, integration gives the finite mean
$$
m=\mathbb E a_i=\frac{A R^{1-b}}{(1-b)\Gamma(1-b)}=\frac{A^{0.8}}{\Gamma(2-b)}.
$$
The sum of positive marks is finite almost surely since it has finite expectation, and is strictly positive since the intensity diverges at zero. For $q>0$ write $\mathbb E\exp(-qa_i/A)=\exp[-\Psi(q)]$. The Poisson product formula follows first for simple functions by independent Poisson counts and then by monotone approximation. It gives
$$
0\le q^b-\Psi(q)=
\frac b{\Gamma(1-b)}\int_R^\infty (e^{-qR}-e^{-qy})y^{-1-b}dy
\le R^{-b}e^{-qR}/\Gamma(1-b).
$$
Here the uncapped integral of $1-e^{-qy}$ equals $q^b$ after normalization by integration by parts. This illustrates why the upper tail can affect transport strongly while having little effect on the persistence fit.

## Persistence and fit

At any time prior to the first flip the conditional hazard lies between $a_i e^{-\delta}$ and $a_i e^\delta$. Integration, then averaging, gives
$$
\Psi(At e^{-\delta})\le -\log P(t)\le \Psi(At e^\delta).
$$
This uses no independence in time. For $q\ge 0.1$, $R\ge 10^{8/3}>400$ makes the last integral error less than $e^{-40}$, using $\Gamma(0.3)\ge e^{-1}/0.3>1$. Thus $|\log\Psi(q)-b\log q|<10^{-12}$. Persistence decreases continuously and strictly from one to zero by positivity of the conditional rate bounds and dominated convergence. At $t=A^{-1}e^{\pm0.061}$ the estimates straddle $e^{-1}$. Consequently
$$
\theta=\log(A\tau_\alpha),\qquad |\theta|\le 0.061,\qquad P(\tau_\alpha)=e^{-1}.
$$

Use the fixed-intercept least-squares KWW fit in the standard linearized variables $x=\log(t/\tau_\alpha)$ and $Y=\log[-\log P(t)]$, uniformly weighted in $-2\le x\le 2$. Throughout, the smallest argument $At e^{-\delta}$ exceeds $e^{-2.121}>0.1$. It follows that
$$
|Y-b(x+\theta)|<0.043,\qquad
\widehat\beta=\frac{\int_{-2}^{2}xY\,dx}{\int_{-2}^{2}x^2\,dx},
\qquad |\widehat\beta-0.7|\le 0.043\cdot 3/4<0.033.
$$
The constant term integrates out. The root-mean-square residual in $Y$ is below $0.086$ by testing slope $b$. The corresponding RMS persistence error is below $0.032$ by the derivative bound $1/e$ for $\exp(-e^Y)$. This controls the fit quality over a factor $e^4$ in time including the main structural decay.

## Long-time diffusion including returns

Denote by $D_1$ the diffusivity along axis one for a fixed sample. On the finite wrapped state space write $z=(u,s)$, $\rho(z)=\pi(s)/V$, $k(z,z')$ for transition rates and $d(z,z')$ for unwrapped signed first-axis tag increments. Then
$$
D_1=\min_\phi \frac12\sum_{z,z'}\rho(z)k(z,z')
[d(z,z')+\phi(z')-\phi(z)]^2.
$$
Indeed the minimizer has zero corrected drift at every state by differentiating and using reversibility. It exists since the quadratic part is positive definite modulo constants. Corrected displacement is a martingale with stationary mean bracket rate twice the minimum. The bounded endpoint correction drops out after division of the second moment by time by Cauchy–Schwarz.

For bond $i=(u,1)$ with forward endpoint $v$, write $p=1/2$, $c_s=\sqrt{\pi(s)\pi(s^i)}$. The exchange contribution for that bond is
$$
\frac{a_i}{V}\sum_s c_s p F_s^2,\qquad F_s=1+\phi(v,s^i)-\phi(u,s).
$$
This counts the two directions together by detailed balance. Since $\sum c_s\le1$, taking $\phi=0$ gives $D_1\le p\sum_{i\parallel1}a_i/V$.

For a lower bound retain additionally the no-exchange flips of this same bond with tag at $v$, of contribution
$$
\frac{a_i}{V}\sum_s c_s\frac{1-p}2 G_s^2,\qquad G_s=\phi(v,s^i)-\phi(v,s).
$$
These transitions are distinct for each bond. Write $\bar\phi(u)=\sum_s\pi(s)\phi(u,s)$. Since $G_{s^i}=-G_s$,
$$
1+\bar\phi(v)-\bar\phi(u)=
\sum_s \left[\pi(s)F_s-\frac{\pi(s)-\pi(s^i)}{2}G_s\right].
$$
Cauchy–Schwarz bounds its square by $\sum_s c_s[pF_s^2+(1-p)G_s^2/2]$ times at most
$$
C=\frac{e^\delta}{p}+\frac{2\sinh^2\delta}{1-p}.
$$
Indeed $\pi(s)/c_s\le e^\delta$, $|\pi(s)-\pi(s^i)|/(2c_s)\le\sinh\delta$, and $\sum c_s\le1$. This step handles changes of environment caused by the hop itself.

Keep just the nonnegative shared part of $a_i$ in the lower bound. Along every periodic line this part is constant. The sum of $[1+\bar\phi(v)-\bar\phi(u)]^2$ over the line is at least $L$ since the gradient telescopes. Summing, averaging the shared part, and applying the same argument to all axes gives
$$
0.87\,p m <\frac{0.95}{C}m\le D\le p m .
$$
For the first strict inequality $pC=e^{0.06}+2\sinh^2(0.06)<1.08$ suffices, directly by the exponential series. The role of the slip lines is now explicit. Uncorrelated fast blocks alone need not provide the same transport lower bound.

## Typical large samples

One can also keep the disorder fixed in the thermal averages. For each fixed temperature, almost surely along increasing cell sizes the sample mean over bonds in any direction approaches $m$, and the corresponding mean of the shared part approaches $0.95m$. Indeed a capped sum has finite variance by integrating the squared capped mark against its intensity. There are $L^2$ independent parallel lines in each direction. Their averages, including any independent private contributions, have uniformly bounded second moment by Jensen's inequality. Thus the variances of the spatial means are $O(L^{-2})$, summable over sizes. Chebyshev and Borel–Cantelli prove both assertions.

The same argument applies to the averages of $\exp(-t a_i e^{\pm\delta})$ at all rational times simultaneously. Monotonicity and continuity of the limiting envelopes give uniform convergence on each bounded time interval by a finite mesh. The hazard bounds hold sample by sample. Hence the same bracketing of the persistence and its fit holds up to vanishing errors, since the two tests for $\tau_\alpha$ have strict margins and the fit window stays away from both survival endpoints. The variational bounds give the corresponding diffusion inequalities in the limit inferior and limit superior. Thus the strict numerical ranges below hold eventually almost surely at the two endpoint temperatures. This argument only requires bounds and leaves convergence to a unique infinite-volume diffusion coefficient aside.

## Magnitudes and comparison

Subscripts $c,h$ below mean evaluation at the two endpoints. Since $A_h/A_c=10^6$, one gets
$$
\frac{\tau_{\alpha,c}}{\tau_{\alpha,h}}=10^6 e^{\theta_c-\theta_h},\qquad
0.87 e^{-0.122}10^{1.2}
\le\frac{D_c\tau_{\alpha,c}}{D_h\tau_{\alpha,h}}
\le \frac{e^{0.122}}{0.87}10^{1.2}.
$$
The product ratio lies between 12 and 21, using $1.58<10^{1/5}<1.59$ by fifth powers and $e^{0.122}\le 1/(1-0.122)$. Equivalently the endpoint slope $\xi=-\Delta\log D/\Delta\log\tau_\alpha$ differs from 0.8 by less than 0.018, since the numerator of that difference in absolute value is at most $-\log(0.87)+0.8(0.122)$ and the denominator at least $6\log 10-0.122$. At intermediate temperatures the same pointwise bounds on $D/(p m)$ and $\theta$ hold.

Compare the three-dimensional Kob–Andersen binary mixture in [Das and Sastry](https://arxiv.org/pdf/2204.04411), Figs. 1, 2 and 7. In their supercooled range down to $T=0.365$, the authors describe stretching exponents around 0.7 for most temperatures after the initial decrease. They use structural overlap and self scattering at $k=7.25$. Their fit below $T=0.8$ gives $\xi=0.81$ for long-time self diffusion versus structural time, hence $D\tau_\alpha$ growing as $\tau_\alpha^{0.19}$. On the common scale of a six-decade time increase that fitted law implies a factor $10^{1.14}$, about 14. This is a conversion of a reported slope. I have not extracted new endpoint measurements.

The comparison uses tag diffusion in both systems and a structural decorrelation clock after microscopic motion. More explicitly, a zero-mean, unit-variance local cage marker independently refreshed on every block rearrangement has equilibrium autocorrelation exactly $P(t)$, by conditioning on whether it refreshed. This models a normalized overlap with complete loss of local memory on rearrangement. Atomistic overlap can include returns and vibrations and its fitted plateau can differ from one. Hence this is a comparison of structural shapes and growth exponents, without identifying absolute temperatures, times or exact microscopic correlators.

[Chen's earlier submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/8132) found stretching with modest hopping-product growth in two-dimensional models. Here a specific correlated barrier architecture makes a broad fast tail available for long-distance transport. The product increase survives elastic feedback and backtracking. The example leaves open whether comparable decoupling emerges with independent bare barriers or much stronger elasticity, or in the particular models of that earlier study.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004967/)

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004967/) · [Pica Ciamarra, Dyre, Lerner and Wyart, review](https://arxiv.org/abs/2603.05209) · [Chen, #8132](https://github.com/OpenRSI-Foundation/physics-commons/issues/8132) · [Das and Sastry, Figs. 1, 2, 7 and accompanying text](https://arxiv.org/pdf/2204.04411) · [Sengupta et al., Table I and Fig. 5, earlier 3DKA fractionality](https://arxiv.org/pdf/1211.0686)

## Prior work on this problem

[Yixiong Chen, #8132](https://github.com/OpenRSI-Foundation/physics-commons/issues/8132) studied two-dimensional models with modest hopping-product growth. Here a different three-dimensional model gives strong decoupling with long-time tag diffusion controlled in the presence of returns.
