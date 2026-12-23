# PC-90596 | The finite-time bound up to the inverse squared drive

Consider the steady ring diffusion of [PC-90596](https://github.com/OpenRSI-Foundation/physics-commons/issues/4225), with fixed $m,\gamma,T>0$, any smooth periodic $V$ and any fixed smooth periodic weight $w$ of nonzero spatial average.

**Result.** There exist $f_0,c>0$ depending on these data such that the proposed first-order current bound holds for

$$
 0<|f|<f_0,\qquad 0<\tau\le c/f^2 .
$$

For a nonconstant potential it is strict there. Moreover for every sufficiently small nonzero force, validity at **all** finite times is equivalent to validity in the long-time limit at that force. No spatial reflection symmetry of the potential or the weight is imposed. The sign in the long-time problem for general potentials and forces remains open here.

The main estimate is a strict finite-time inequality at equilibrium for the variance itself, with a positive additive correction that survives at arbitrarily long times. The original cross-multiplied inequality degenerates to zero on both sides at equilibrium.

## Units and analytic inputs

Use units $m=\gamma=T=1$, rescaling time by $m/\gamma$, velocity by $\sqrt{T/m}$, length by $\sqrt{mT}/\gamma$ and potential by $T$. The dimensionless force is $f\sqrt{m/T}/\gamma$. The ring can have any period. We reuse the letters $f,V,w$ in these units and write $t$ for duration. Normalize $w$ to spatial average one, so $w=1+b'$ with $b$ periodic. With $j=wv$,

$$
 Y(t)=\int_0^t v_s\,ds+b(x_t)-b(x_0),\qquad
 \langle j\rangle_f=U(f)=\langle v\rangle_f .
$$

For zero spatial average the mean vanishes identically. Set $M(f)=U(f)/f$ and $K(t)=2(t-1+e^{-t})$. Once $M(f)>0$, the desired statement is exactly

$$
 \operatorname{Var}_f Y(t)\ge M(f)K(t). \tag{1}
$$

Write $D(f)$ for the asymptotic variance rate of integrated velocity divided by two. The bounded endpoint correction gives the same rate for $Y$ by Cauchy–Schwarz.

We use [*Langevin dynamics with space-time periodic nonequilibrium forcing*](https://arxiv.org/pdf/1403.1883), Propositions 1 and 7, in their autonomous specialization with constant forcing. Uniqueness makes the periodic law and centered correctors time independent. In particular centered smooth observables of polynomial growth have exponentially decaying stationary correlations uniformly for $|f|\le1$, and smooth Poisson solutions with polynomial bounds on derivatives for smooth polynomially bounded data and derivatives. In the weighted semigroup estimate the initial polynomial weight is integrable against any additional polynomial here. Indeed the stationary velocity is an OU convolution plus an integral of bounded drift, giving uniform moments of every order (start at time $-s$ and let $s\to\infty$). These facts justify the integrations and Poisson identities below.

## A strict equilibrium margin

Write $\langle\ ,\ \rangle$ for the real $L^2$ product in the Gibbs law proportional to $e^{-V(x)-v^2/2}$. The equilibrium generator $L=A-S$ has

$$
 A=v\partial_x-V'\partial_v,\qquad S=v\partial_v-\partial_v^2.
$$

$A$ is skew, $S$ symmetric nonnegative, and its restriction to odd functions of $v$ has spectrum at least one by Gaussian Poincaré. Let $-L\phi=v$ with zero mean, and write $\phi=\psi+\chi$ in odd and even parts. Then

$$
 S\chi=A\psi,\quad S\psi-A\chi=v,\qquad
 D=D(0)=\langle v,\phi\rangle=\|S^{1/2}\psi\|^2+\|S^{1/2}\chi\|^2 .
$$

The expression for $D$ follows by integrating the stationary covariance. Also $\langle j,\psi\rangle=D$ because $\langle Ab,\psi\rangle=-\langle b,S\chi\rangle=0$. We have $D>0$ since a corrector independent of velocity would have spatial derivative $-1$. For a nonconstant $V$,

$$
 \delta=D-\|\psi\|^2>0 .
$$

Indeed equality in Gaussian Poincaré would force $\psi=a(x)v$ and $\chi$ independent of velocity, so $0=A\psi=a'v^2-aV'$ implies $a=0$, contradicting $D>0$.

Let $h(s)=\int_0^{t-s} e^{rL}j\,dr$, so $-(\partial_s+L)h=j$ and $h(t)=0$. Itô's formula and orthogonality to the centered initial value give

$$
 \operatorname{Var}_0 Y(t)=\|h(0)\|^2+2\int_0^t\|S^{1/2}h(s)\|^2\,ds .
$$

Here $h$ is smooth with polynomial growth on a fixed finite time interval, also directly by differentiation of the flow with bounded drift derivatives. Test the backward equation against $k(s)\psi$ for a scalar smooth $k$. Integration by parts gives

$$
 D\int_0^t k=\langle k(0)\psi,h(0)\rangle+
 \int_0^t\langle k'\psi+kS\psi+kS\chi,h\rangle\,ds .
$$

All three terms in the integrand's first argument have zero conditional velocity mean. By Cauchy–Schwarz the square of the left side is bounded by $\operatorname{Var}_0 Y(t)$ times

$$
 \begin{aligned}
 B&=k(0)^2\|\psi\|^2+\tfrac12\int_0^t\|S^{-1/2}(k'\psi+kS\psi+kS\chi)\|^2\,ds\\
 &=\tfrac12\left((k(0)^2+k(t)^2)\|\psi\|^2+
 \int_0^t\big((k')^2\|S^{-1/2}\psi\|^2+k^2D\big)\,ds\right).
 \end{aligned}
$$

Here parity removes the even-odd terms and the cross term $kk'$ gives the boundary contribution. Choose

$$
 k(s)=\int_0^t e^{-|s-r|}\,dr=2-e^{-s}-e^{s-t}.
$$

Then $\int k=K(t)$, $-k''+k=2$, $k'(0)=k(0)$ and $k'(t)=-k(t)$. Thus $\int((k')^2+k^2)+k(0)^2+k(t)^2=2K(t)$. Since $\|S^{-1/2}\psi\|^2\le D$ we get $B\le DK(t)-\delta(1-e^{-t})^2$. Dividing and using $a^2/(a-b)\ge a+b$ for $0\le b<a$ yields

$$
 \boxed{\operatorname{Var}_0Y(t)\ge DK(t)+\delta(1-e^{-t})^2.} \tag{2}
$$

Positivity of $B$ follows already from $D\int k>0$.

## Cancellation for a tilted potential

We need $M(f)\to D$ and $D(f)-M(f)=O(f^2)$, including for asymmetric $V$. For clarity we give the calculation underlying the first coefficients of [*Corrections to Einstein's relation for Brownian motion in a tilted periodic potential*, Proposition 3.1](https://arxiv.org/pdf/1208.2150).

Let $R_f g$ solve $-L_f R_fg=g-\langle g\rangle_f$, centered in the invariant law, with $L_f=L+f\partial_v$. Put $R=R_0$, $B_1=\partial_v$. Invariance gives

$$
 \langle g\rangle_f=\langle g\rangle_0+f\langle B_1 Rg\rangle_f,\qquad
 R_f g=Rg+fR_f B_1Rg\quad\text{modulo constants}.
$$

The second follows by applying $-L_f$. These identities may be iterated on the indicated smooth data with uniform polynomial remainders by the quoted bounds. Gaussian integration by parts gives $\langle B_1g\rangle_0=\langle v,g\rangle$. With $\phi_1=RB_1\phi$,

$$
 M(f)=\langle B_1\phi\rangle_f=D+f\langle v,\phi_1\rangle+O(f^2).
$$

In $D(f)=\langle(v-U(f))R_f v\rangle_f$, use $\phi+f\phi_1$ modulo constants to first order. The centering product contributes $O(f^2)$ since $\phi$ has equilibrium mean zero. Thus

$$
 D(f)-M(f)=f\langle v,R(v\phi)\rangle+O(f^2).
$$

For $Jg(x,v)=g(x,-v)$ we have $L^*=JLJ$ and $R^*v=-J\phi$. The integrand $-v\phi J\phi$ is odd, proving the cancellation.

## Uniform passage to nonzero force

Let $C_f(s)$ be the stationary covariance of $j$ at lag $s$. It is jointly continuous in force and bounded time. Indeed invariant laws converge by tightness, finite-time continuity of the diffusion and uniqueness, and the uniform moment bounds allow truncation. Uniform exponential decay gives $\int C_f=D(f)$ and

$$
 \operatorname{Var}_fY(t)=2tD(f)+H_f(t),\qquad
 H_f(t)=-2\int_0^\infty\min(s,t)C_f(s)\,ds.
$$

In particular $\sup_{t>0}|H_f(t)-H_0(t)|\to0$ by dominated convergence with weight $s$.

For $0<t\le1$, divide (1) by $t^2$. The variance quotient is $2\int_0^1(1-r)C_f(tr)\,dr$, continuous also at zero. The margin in (2) divided by $t^2$ has a strictly positive lower bound. Hence (1) is strict uniformly on this interval for small $|f|$. For $t\ge1$, (2) and uniform convergence imply

$$
 \operatorname{Var}_fY(t)-M(f)K(t)
 =2t(D(f)-M(f))+H_f(t)+2M(f)(1-e^{-t})
 \ge 2t(D(f)-M(f))+\tfrac12\delta(1-e^{-1})^2.
$$

This proves the asserted range by choosing $c$ sufficiently small, and covers every time whenever $D(f)\ge M(f)$. Necessity follows by division by $2t$ at infinity. For constant $V$, the free case follows directly by conditioning on the velocity path and averaging the uniform independent initial position as in the proposal. This completes the proof.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
