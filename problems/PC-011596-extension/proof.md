# Long-record optimal precision reverses the short-window ranking

[PC-11596](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11596) · [Prior result #3056](https://github.com/OpenRSI-Foundation/physics-commons/issues/3056) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/blob/f28eb76da35c0cdd08e5e5b218b892e2d86541dd/problems/PC-011596-finite-inversion-laser/proof.md)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

In the linear Gaussian phase model of #3056, the optimal unbiased long-record variance for the scaled shift is asymptotic to $(4+R)/T$ for each fixed stable setting. This favors the remote setting and explains why the specified finite-window comparison cannot be extrapolated to optimal time averaging.

## Argument

Use the model from switch-on, fixed initial point, $0<R<1$, $C=1-R$,
$$d\phi=(\theta+Rz)dt+dA,\quad dz=(\theta-Cz)dt+dA-dB,\quad dY=\phi dt+dM,$$
where A,B are independent with variance rates $q_a=(8+R)/2,q_b=1/(2R)$ and M has rate $1/4$, covariance rates $-1/4,0$ with A,B. Put $Q=q_a+R^2 q_b=4+R$. The target is the linearized model, with the large-photon limit taken first.

For achievability use the final unit increment of Y divided by its exact unit-signal mean, $T/C+O_R(1)$, since the unit phase slope is $f(t)=(1-Re^{-Ct})/C$. Indeed $C\phi=\theta t+A-RB-Rz$ from the two equations with zero initial phases. The fluctuation of z is uniformly bounded in mean square. Thus the final increment has variance $TQ/C^2+O_R(\sqrt T)$ by Cauchy–Schwarz.

For the converse simulate a unit signal by shifts of the input Brownian means in the zero-signal model. Give A and B rates a,b. Use the conditional shift of M of rate $-a/(4q_a)$ by leaving its residual independent Brownian motion unchanged. Take a continuously differentiable, piecewise smooth a with $a(0)=0$, $a'(0)=-4q_a$ and $a(t)=q_a/Q$ for $t\ge1$ (a cubic Hermite splice suffices at C1 regularity). If g is the true mean phase at unit signal, prescribe the simulated phase $p=g+a/(4q_a)$ and simulated difference $z_*=(p'-a)/R$. Both start at zero. Set $b=a-Cz_*-z_*'$, piecewise bounded. The simulated output has exactly the desired drift and unchanged covariance. Asymptotically $a-Rb\to1$ and $b\to-Rq_b/Q$ with exponentially decaying deviations. Hence the Gaussian input score has variance
$$\int_0^T(a^2/q_a+b^2/q_b)dt=T/Q+O_R(1).$$
This follows directly from the deterministic Gaussian shift likelihood. Its conditional expectation given Y is the output score, so information cannot increase. Cauchy–Schwarz with the score gives the claimed local unbiased lower bound. The short-window calculation is also addressed independently in [review #3337](https://github.com/OpenRSI-Foundation/physics-commons/issues/3337). A fixed discarded initial interval does not affect the leading achievable performance. This is not uniform as R approaches one with T.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
