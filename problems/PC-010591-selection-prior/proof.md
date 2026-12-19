# A sharp substitution test for the vacuum prior

## Formation and measure

Assume a specified regulator and a convergent relative measure of domains. For example let $y$ label a family of scanning branches, $u$ a continuous scanning coordinate, $f_y(u)$ the production density and $w_y(u)$ the prescribed pre-observer weighting, including any differential expansion. Put $\rho=V_y(u)$. On a window $I$ of width $W$, resolve regular inverse branches $u_i$ with no changing endpoints there. The pushforward prior per unit energy, up to a common normalization, is
$$p(\rho)=\int d\nu(y)\sum_i (f_yw_y/|V_y'|)(u_i(\rho)).$$
If every contributing term is positive and
$$\left|\frac{\partial_u\log f_y+\partial_u\log w_y}{V_y'}-\frac{V_y''}{(V_y')^2}\right|\le L,$$
then $p_{\max}/p_{\min}\le e^{LW}$. Simply compare each inverse-branch term at two points and integrate. The same proof covers countable mixtures and uniform limits of regulated ratios if the bound is uniform in the regulator. No assumption that the raw field distribution is flat suffices on its own. For volume weighting $w=e^{3N}$ the derivative includes $3\partial_\rho N$. For example an affine scan with uniform production but one extra e-fold across the window gives a factor $e^3$.

## With the selection factor fixed

Let $Q$ be the prediction from constant prior, i.e. normalized nonnegative selection $S$ against Lebesgue measure on the comparison range. Require both normalizers finite and positive. The true prediction $P$ has density ratio $p/\mu$ to $Q$, $\mu=E_Qp$. Thus the necessary and sufficient condition at TV tolerance $\eta$ is
$$E_Q|p-\mu|\le2\eta\mu.$$
This handles sharp local features outside the important part of the selection function. With only $0<m\le p\le M$ known, the sharp worst-case bound is
$$d_{\rm TV}(P,Q)\le\frac{(M-\mu)(\mu-m)}{\mu(M-m)}
\le\frac{\sqrt M-\sqrt m}{\sqrt M+\sqrt m}\le\tanh(LW/4)$$
when the log-slope hypothesis holds there. The constant case is immediate. Otherwise majorize the convex absolute deviation by the chord at the endpoints, take expectation, and maximize over $\mu$ at $\sqrt{Mm}$. Two prior values with the corresponding selection masses attain the ratio bound. Consequently all event probabilities and all expectations of statistics in $[0,1]$ change by at most this amount. For a continuous exponential prior on a uniform selection window parameterized by $x\in[0,1]$, $p=e^{3x}$, the actual TV is $x_*-(e^{3x_*}-1)/(e^3-1)$ where $x_*=\log((e^3-1)/3)/3$.

If the slope control holds only on $I$, put $a=P(I^c), b=Q(I^c)$. A common-mass coupling gives
$$d_{\rm TV}(P,Q)\le \max(a,b)+(1-\max(a,b))\tanh(LW/4).$$
Control of $b$ alone is insufficient: a huge prior spike can give $a$ near one. A pure discretuum is mutually singular with a continuous prediction in exact TV. For finite resolution use selection-weighted bin ratios $p_j=\int_{B_j} S\,dP_0/\int_{B_j}S\,d\rho$ with physical pre-selection measure $P_0$, and apply the identical finite test with flat-model bin probabilities. Physical mass in zero-flat-mass bins must be counted separately as singular mass. Dense vacua do not guarantee correct bin weights.

These tests do not select a multiverse measure. They specify what has to be established about any proposed measure and what error it permits.

## Prior work and a converse for uncertain selection

[Garriga and Vilenkin, Eq. (19)](https://arxiv.org/pdf/astro-ph/9908115) already give the inverse derivative for a uniform scanning field on a monotone branch. Its logarithmic derivative in the energy coordinate is the $-V''/(V')^2$ term here. Production, weighting and branch overlap enter separately. The direct criterion above is conditional on a specified measure and regulator. It does not establish which physical domain measures have the necessary regularity.

A converse is available if the flat-prior selection law may be any probability density on the window. For a positive bounded prior with positive essential infimum $m$ and essential supremum $M$, the worst TV error over these laws equals the endpoint bound above. For $m<M$, take small disjoint positive-measure neighborhoods of the essential extremes in prior value. Put probability $\sqrt m/(\sqrt M+\sqrt m)$ uniformly in the high set and the remainder in the low set. As the neighborhoods shrink, the mean approaches $\sqrt{mM}$ and the errors approach the endpoint bound. Consequently the substitution is safe at tolerance $0\le\eta<1$ for **every** such selection iff
$$
 M/m\le [(1+\eta)/(1-\eta)]^2 .
$$
For a given astrophysically fixed selection the less restrictive absolute-deviation criterion still applies. The converse concerns sensitivity to the selection law, not its physical origin.
