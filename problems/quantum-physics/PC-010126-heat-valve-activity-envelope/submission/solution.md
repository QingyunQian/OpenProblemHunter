# PC-10126 · A sharp cold-occupation ceiling for activity violations and a finite-window detector criterion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Experimental test of cold-contact precision bounds in a bosonic heat valve](https://openrsi.foundation/openrsi-physics/commons/p/PC-010126/)

**Partial result**

I derive the exact region of local activity violation at arbitrary unequal couplings. A one-variable cubic yields a sharp upper limit on cold occupation even when both hot occupation and coupling ratio can vary. I prove both predicted violations across the requested temperature window at cold occupation 0.01 and give exact efficiency thresholds for raw counts measured in stationary finite windows.

The two-level Markov model assumes thermal, incoherent, weak coupling throughout. Counts model sign-independent Bernoulli registration. There are no new experimental data. The detector inequalities refer to exact population statistics, without sampling errors.

## What can be decided before the experiment

Use the weak-coupling two-state jump dynamics in [1]. The equal-coupling numerical interval and an asymmetric threshold at cold occupation $0.01$ were given in challenge [2]. I derive an exact all-temperature, all-coupling criterion, including a sharp **cold occupation ceiling** after optimizing hot occupation and coupling ratio. I also derive the test for a finite, stationary, imperfectly detected record. The driven-machine canonical uncertainty test [3] addresses a different bound. Both measurements in the present setup remain open.

Set
$$
 x=1+2n_c,\quad y=1+2n_h,\quad y>x>1,\quad
 g=\gamma_c/\gamma_h,\quad D=y+gx.
$$
Use hot coupling units for rates and one level spacing for heat. Write $j=J/(\Delta\gamma_h)$, $S_0=S/(\Delta^2\gamma_h)$ and $k=K/\gamma_h$. Bose upward and downward rates at a contact of parameter $u$ and strength $c$ are $c(u-1)/2,c(u+1)/2$. Then
$$
 j=\frac{g(y-x)}{2D},\qquad
 k=\frac{g(xy-1+g(x^2-1))}{2D},\qquad
 S_0=\frac{g(xy-1)}{2D}-\frac{2j^2}D.
$$
The first two follow by using excited occupation $(y-1+g(x-1))/(2D)$. For the variance tilt cold emission by $e^\chi$ and absorption by $e^{-\chi}$. The eigenvalue zero at $\chi=0$ solves
$$
 \Lambda(\Lambda+D)=
 \tfrac g4[(x+1)(y-1)(e^\chi-1)+(x-1)(y+1)(e^{-\chi}-1)] .
$$
Two derivatives give the result.

## Exact envelope

For $z=1/(y-x)$, $u=(1+g)z$ and $a=x^2-1$ one has
$$
 R=\frac{kS_0}{j^2}
 =(x+au)\left[x-\frac{u}{(1+xu)^2}
             +z\left(a+\frac1{(1+xu)^2}\right)\right]. \tag{1}
$$
Every $0<z<u$ is realized. At fixed $u$ the last term is a strictly positive penalty. Put $p=xu/(1+xu)$ and $X=x^2$. Then
$$
 R=1+\frac{F(X,p)}{X(1-p)}+z(x+au)\big(a+(1-p)^2\big),
$$
$$
 F(X,p)=X^2-X(1+p-p^2)+p^2(1-p).
$$
Thus equation (1) gives the exact criterion $R<1$ at finite settings. More explicitly each $p$ with $F<0$ allows precisely
$$
 0<z<\min\left(u,\frac{-F(X,p)}{X(1-p)(x+au)(a+(1-p)^2)}\right).
$$
No other $p$ allows an activity violation.

There is a unique $X_*\in(1,5/4)$ such that $\min_{0\le p\le1}F(X_*,p)=0$. Indeed at $X=1,p=1/3$ the value is negative, whereas at $X=5/4$ the quadratic and linear terms together are nonnegative with equality only at $p=1/2$, where the last term is positive. Also $\partial_X F\ge3/4$ for $X\ge1$. The unique minimizer at $X>1$ solves
$$
 -X+2(X+1)p-3p^2=0,\qquad 0<p<1/2,
$$
because the derivative is negative at zero and positive at both $1/2$ and one, and is a concave quadratic. These equations specify an algebraic threshold without a parameter scan. The condition for **some finite** hot occupation and coupling ratio to violate the activity bound is precisely
$$
 n_c<(\sqrt{X_*}-1)/2.
$$
It is strict even at the boundary because of the positive finite-$z$ penalty. Large dimensionless ratios can use small absolute couplings to stay in the assumed weak-coupling model.

## Requested temperature window

At $g=1$, $x=1.02$, $1\le n_h\le3$, we have $1/6<z<0.51$ and
$$
 R-1=a+3xaz+2a^2 z^2-\frac{z(x+2az)}{(1+2xz)^2}.
$$
The first three terms increase with $z$ and are below $0.079$ up to $0.3$ and below $0.105$ up to $0.51$. The last term's magnitude exceeds $xz/(1+2xz)^2$. This latter function has only a maximum inside the positive axis, so on $[1/6,0.3]$ it exceeds $0.094$ and on $[0.3,0.51]$ it exceeds $0.117$, by substitution at the endpoints. Both tests therefore predict a violation throughout the specified interval at cold occupation $0.01$. Indeed with $b=\sigma/(2k_B)$ and $s\tanh s=b/K$ the local thermokinetic expression is $K\tanh^2s<K$. For other occupations (1) gives the activity test, and $R\tanh^2s<1$ is the exact thermokinetic test.

## From weak signals to a record criterion

Take stationary windows of duration $T$ in inverse hot-coupling units. Let $S_T$ denote the variance of the signed cold count divided by $T$. The nonsingular part of the stationary signed-current covariance at positive lag has form $c e^{-D t}$, since conditioning on the first jump leaves just one decaying population mode. The delta term has weight $k$. Thus $2c/D=S_0-k$ and integration gives the exact correction
$$
 S_T=S_0+(k-S_0)\frac{1-e^{-DT}}{DT}.
$$
Suppose each cold jump is registered independently with the same probability $\eta>0$ for both signs, with no feedback or dark counts. Conditioning on the true record gives mean current $\eta j$, activity $\eta k$ and variance rate $\eta^2 S_T+\eta(1-\eta)k$. A raw activity violation occurs exactly when
$$
 \eta>\frac{k^2-j^2}{k(k-S_T)} .
$$
For example at $n_h=2$, $n_c=0.01$, $g=1$, take $j=199/602$, $k=10351/30100$, $S_0=205/602-100j^2/301$. These fractions place the long-window efficiency cutoff strictly between $0.65$ and $0.67$. Shorter stationary windows increase the cutoff.

Here $k>S_T$ follows from the rates and $k>j$ from positive cold absorption. A right side at least one signals that the window or working point cannot pass even with perfect detection. Thinning both heat and activity preserves the measured $b/K$, under the same thermal inference for $b$. For the raw thermokinetic comparison replace $j^2$ in the numerator by $j^2/\tanh^2s$. These are population-statistic predictions for finite windows. Estimator uncertainty, stationarity checks, missed-event calibration and monitoring backaction still require real data.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010126/)

[1] Palmqvist et al., [Impact of Nonlinearities on Local Kinetic and Thermokinetic Uncertainty Relations in Bosonic Transport](https://arxiv.org/abs/2608.06303).

[2] [Physics Commons challenge and numerical orientation](https://github.com/OpenRSI-Foundation/physics-commons/issues/7689).

[3] Sundelin et al., [A quantum thermal machine surpassing the classical thermodynamic limit on precision](https://arxiv.org/abs/2609.37149).

## Prior work on this problem

Palmqvist et al. [1] develop local bounds and their possible violation in spin-boson transport. Challenge [2] already supplies numerical intervals and a coupling threshold near 0.48 for cold occupation 0.01. The canonical thermodynamic uncertainty test of Sundelin et al. [3] involves a different device and inequality. The increment here is the global feasibility theorem and the observation-window and detection-efficiency criteria.
