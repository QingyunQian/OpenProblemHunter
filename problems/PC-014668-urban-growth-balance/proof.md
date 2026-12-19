# A stationary migration model with superlinear output and equal log growth

Use constant boundaries and real output in one price convention. The apparent conflict is between a **level** regression and a regression of a **change** on an initial level. I construct an exact stationary-deviation example and a way to reject its feedbacks. This is a proposed explanation, not an empirical identification from two slopes.

## Structural relations

Let $x_i=\log N_i$, $y_i=\log Y_i$, $w_i=y_i-x_i$ the log output per resident, with wage proportional to output per person. Cities have persistent log capacity $s_i$ with variance $S>0$. For common trends $n_t,g_t$ write $x_i=n_t+s_i+u_i$. Suppose local production at normal employment uses an agglomeration exponent $\beta>1$ in effective capacity, with a short-run employment elasticity $\theta$:
$$y_i=g_t+\beta s_i+\theta u_i+v_i.$$
For example a fixed local stock of jobs paying a total bill proportional to capacity to power $\beta$ gives $\theta=0$ while a larger number of residents share the jobs. A small positive elasticity allows job creation with arrivals. Here $v_i$ is a transitory log productivity premium. Specify real log cost
$$c_i=c_t+(\beta-1)s_i+\kappa u_i+\rho v_i.$$
Persistent productivity rents are capitalized into local costs. Let migration respond to net earnings relative to the common outside option, with rate $\mu>0$. After removing common growth the law is
$$u_{t+1}=a u_t+b v_t+\xi_{t+1},\qquad
a=1-\mu(1+\kappa-\theta),\quad b=\mu(1-\rho),\qquad
v_{t+1}=d v_t+\zeta_{t+1}.$$
This follows by substituting $w-c$ and subtracting the common term $g_t-n_t-c_t$. Use a large ensemble with independent cities drawing from a common external population pool. Assume $|a|,|d|<1$, independent centered Gaussian innovations and Gaussian capacities independent of deviations. Initialize in stationarity. The restoring condition requires cost growth plus dilution to exceed marginal short-run productivity.

## Simultaneous predictions

Write $U=\mathrm{Var}(u)$, $V=\mathrm{Var}(v)$, $C=\mathrm{Cov}(u,v)$. Then
$$V=\sigma_\zeta^2/(1-d^2),\quad C=bdV/(1-ad),\quad
U=(b^2V+2abC+\sigma_\xi^2)/(1-a^2).$$
The cross-sectional slope of $y$ on $x$ is
$$B=(\beta S+\theta U+C)/(S+U).$$
Consequently expected output per person rises with size when $(\beta-1)S>(1-\theta)U-C$. The same sign holds for the log of conditional mean output per resident by constant Gaussian conditional variance.

At horizon $h$ set $J_h=\sum_{j=0}^{h-1}a^{h-1-j}d^j$. Iteration gives the slope of log output growth on initial log population
$$D_h=\frac{\theta(a^h-1)U+[\theta bJ_h+d^h-1]C}{S+U}.$$
Joint normality makes this the actual conditional-mean slope, so arbitrary size bins differ by $D_h$ times their mean log-size difference. The common growth component is $g_{t+h}-g_t$. The formulas are projection identities without Gaussianity.

For an exact case set $\theta=d=0$ with $0<\rho<1$. Positive productivity shocks bring migrants next period, costs offset part of the attraction and persistent crowding removes the population excess. Current productivity innovations are independent of current population. Hence $D_h=0$ for **every** horizon, while $B>1$ if $(\beta-1)S>U$. This does not require identical city output or zero movement. An open neighborhood gives approximate equality at any fixed set of horizons by continuity. For nonnegative $a,d,b,\theta$ and $C$, at long horizons the slope approaches $-(\theta U+C)/(S+U)$. Persistent unexplained productivity can therefore break the balance even if current levels fit the same scaling law.

## Discrimination

Estimate persistent capacity from independent infrastructure, supported employment and pre-period city data, not current output. Estimate $\theta$ from exogenous resident changes at fixed capacity, the cost response from housing and consumption costs, and $a,b,d$ from lagged population deviations and productivity innovations. Test the restrictions on $a,b$ independently of $B,D_h$. The exact example predicts positive migration after an unexpected productivity premium, transitory population dilution of per-resident pay, and no persistent output gain from population innovations. Estimate $S,U,C$ with independent population-error controls. For bin separation $l$ in log size and tolerance $\delta$ in log growth require $|D_h|l\le\delta$ together with the level inequality. Noncapitalized permanent rents, common regional shocks correlated with size and boundary changes call for new estimates.

## A case where the migration and cost coefficients matter

In the original $\theta=d=0$ case the growth cancellation holds for *any* stable migration rule of the specified form. This is an independence assumption on the productivity innovation. Here is a different cancellation in which both elasticities enter. Take $\theta>0,U>0,b>0$. Under the stated stability conditions,
$$
 D_h=0\text{ for every positive integer }h
 \quad\Longleftrightarrow\quad C=-\theta U,\qquad a=d+\theta b .
$$
Indeed taking $h\to\infty$ gives the first equality, then $h=1$ gives the second. Conversely the row vector $(\theta,1)$ is a left eigenvector of the transition matrix with eigenvalue $a$. Future output deviations therefore have covariance $a^h(\theta U+C)$ with $u_t$, proving sufficiency. Since $C=bdV/(1-ad)$ this mechanism requires negatively autocorrelated productivity shocks for $V>0$.

Take $\mu=1,\rho=1/2,\kappa=3/4,\theta=1/2,d=-1/2$ and innovation variances $\sigma_\zeta^2=3/4,\sigma_\xi^2=3/14$. Then $a=-1/4,b=1/2,V=1,C=-2/7,U=4/7$. For $\beta=5/4,S=4$ the level slope is $35/32$ while every growth slope vanishes. At fixed shock parameters changing the crowding cost changes $a$ but not $d+\theta b$, hence breaks exact all-horizon equality. This is a testable restriction, not a generic consequence of migration.

[Bettencourt (2020)](https://doi.org/10.1126/sciadv.aat8812) already connects stochastic growth and preservation of scaling through income and cost balancing. Here the increment is an explicit horizon-by-horizon conditional projection, including an if-and-only-if cancellation test for the two-state dynamics. Superlinear capacity productivity, capitalization of persistent rents, fixed capacities and the common trend are all assumed. Neither the origin of the common trend nor the empirical validity of the negative shock persistence is established here.
