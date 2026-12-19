# A fixed-strain boundary law and a preparation counterexample

A universal answer does not follow from the elastic power law. I give a finite-dimensional stochastic rearrangement model with a sharp transient asymptotic, and preparations both with and without a pure power. This specifies the additional physical hypotheses needed to use the prediction. It does not assert independent events in an arbitrary atomistic glass.

## Spatial input

Take the thermodynamic limit before the small-margin limit. Use strain as time, in a pre-yield interval with isolated event centers forming a marked Poisson process of intensity $\lambda\,dt\,d^dr$ ($d=2$ or $3$). This is a quenched random schedule when generated in advance. The tested regions sample the resulting common stress field. In this independent-source approximation secondary events at a probe reset it but do not change the imposed source statistics. There is no thermal time or steady-flow assumption.

An elastic point transformation changes the local stress by $a(\Omega)/r^d$ with bounded marks of sign-symmetric angular ensemble. Radial change of variables gives the one-site Lévy measure $C\,dz/|z|^2$ on each side, $C=\lambda\int{\mathbb E}|a(\Omega)|d\Omega/(2d)$. Use symmetric compensation at infinity in space. The variance of the far-field remainder tends to zero as the outer radius grows. The point-source idealization extends the kernel down to zero distance, giving rare large kicks. At a fixed site on a bounded strain interval the nearest event is at positive distance almost surely. The characteristic exponent is $\sigma|k|$ with $\sigma=\pi C$ by integrating $1-\cos(kz)$. Different sites need not have independent kicks.

Between resets the margin is $x_0-vt+\sigma Z_t$, $v>0$, $Z$ standard symmetric Cauchy. On exiting the positive half-line draw a fresh independent positive margin. Use initial and reset densities $f,g$ positive continuous on the open half-line, bounded and vanishing at least linearly at zero, e.g. $x e^{-x}$. The same threshold test is used in every preparation.

## Transient proof

Let $K_t f$ denote the surviving density with no reset. Its dual is the killed process $Y$ with drift **plus** $v$ and the same Cauchy scale, by reversing the increment kernels on the positive half-line. Hence $K_t f(x)={\mathbb E}_x[f(Y_t);\,\tau>t]$. Put
$$\rho=\Pr(Y_1>0\mid Y_0=0)=1/2+\pi^{-1}\arctan(v/\sigma),\qquad
\theta=1-\rho.$$
Use the stable half-line Doob transform with descending ladder renewal function $h(x)=x^{1-\rho}$ up to normalization. Here are details of the input. $Y$ is strictly one-stable including its drift, oscillates, and is regular on both sides since each positivity probability is constant strictly between zero and one. The stable descending ladder index follows from the Wiener–Hopf scaling formula: the log ratio of descending ladder Laplace exponents at $s$ and 1 is
$$\int_0^\infty {\mathbb E}[(e^{-t|Y_1|}-e^{-st|Y_1|}){\bf1}_{Y_1<0}]\,dt/t=(1-\rho)\log s.$$
Thus the reciprocal exponent is proportional to $s^{-\theta}$ and the cumulative renewal function to $x^\theta$. The killed semigroup transform and its entrance at zero are those of [Chaumont and Doney, Theorem 2](https://arxiv.org/abs/math/0502012). In particular
$$x^{-\theta}K_t f(x)={\mathbb E}^{\uparrow}_x[(f/h)(Y_t)]\longrightarrow
{\mathbb E}^{\uparrow}_0[(f/h)(Y_t)]\in(0,\infty)$$
at each fixed $t>0$, since $f/h$ is bounded continuous, vanishes at zero, and the entrance process is positive then.

With $U$ the expected measure of reset times, the full density is $K_t f+\int_{(0,t)}K_{t-s}g\,U(ds)$. This is the last-reset decomposition. $U$ is finite on compact intervals since post-reset lifetimes are independent positive copies with Laplace transform strictly below one at any positive argument (sum the geometric bound). There is no fixed-time exit atom by stochastic continuity, absence of fixed-time jumps and the continuous marginal. The transform bound $\|g/h\|_\infty$ permits dominated convergence through the whole integral. Thus $P_t(x)\sim c_t x^\theta$ at **every** positive strain of the model. No steady balance at the boundary has been assumed.

## Preparations

Changing $f,g$ alone preserves the exponent. Changing the active event intensity or stress marks relative to loading changes it. For example $\sigma/v=1$ gives $1/4$ and $\sqrt3$ gives $1/3$. To see why existence itself needs an assumption, allow persistent local response amplitudes on marked probes, choosing $\theta_j=1/4+1/(10j)$ with probabilities $2^{-j}$, $j\ge1$, by setting $\sigma_j/v=\tan(\pi\theta_j)$. Keep $f=g=xe^{-x}$. The transformed bounds are uniform on this compact parameter interval. So are the renewal bounds, since there is a common positive probability of starting above two and moving less than one over a sufficiently short interval by stable scaling with bounded coefficients. The mixture divided by $x^{1/4}$ tends to zero by dominated convergence, while divided by $x^{1/4+\delta}$ it diverges for every $\delta>0$ by a single sufficiently large $j$. There is no pure power with finite positive coefficient, although a logarithmic slope in the sense $\log P/\log x$ exists.

This extends the known Cauchy drift mechanism of [Lin and Wyart](https://arxiv.org/abs/1506.03639) to the finite-age question under explicit statistical hypotheses. Spatial correlations in event generation, a resolved core and time-dependent activity require separate control. Fitted pre-yield powers alone cannot determine which preparation parameter changed. The script checks the stable characteristic factor and the harmonic boundary equation $\sigma\cot(\pi\theta)=v$.

## Relation to previous exponents and a quantitative mixture bound

With $A=C$ for the one-sided kick coefficient above, $\sigma=\pi A$. Thus $\theta=\arctan(\sigma/v)/\pi$ equals [Lin and Wyart, Eq. (19)](https://arxiv.org/abs/1506.03639). Their Eq. (20) already predicts a strain-dependent transient exponent using the stress–strain response. No novelty is claimed for the exponent or for considering transient loading. The result here is a fixed-positive-strain limit with a finite nonzero coefficient under the stated independent marked-source law, including arbitrary numbers of probe resets, and an example with no pure power after mixing.

For the discrete mixture, the uniform transformed and renewal bounds above give $P_{t,j}(x)\le C_t x^{\theta_j}$. Write $y=\log(1/x)>0$. Then
$$
 \frac{P_t^{\rm mix}(x)}{x^{1/4}}
 \le C_t \sum_{j\ge1}\exp[-j\log 2-y/(10j)]
 \le \frac{C_t}{\sqrt2-1}\exp[-\sqrt{y\log 2/5}].
$$
Indeed reserve half the geometric weight for summation and apply the arithmetic-geometric mean bound to the other two terms. Since any one component gives a positive lower bound of order $x^{1/4+1/(10j)}$ for sufficiently small $x$, the correction vanishes faster than every inverse power of $\log(1/x)$ yet more slowly than every positive power of $x$. No rate uniform in strain is implied. The event intensity and marks are inputs, not the output of an interacting elastoplastic dynamics. Whether real coupled rearrangements obey these assumptions or retain a pure power remains open.
