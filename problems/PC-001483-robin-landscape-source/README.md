# PC-1483 | Two source boundary laws with the same outgoing condition

There are two decisions even after demanding no return from terminal vacua. One needs a boundary law at zero volume and a normalization of the source over the microscopic patch sector. Here are explicit prescriptions, including their relative normalization between vacua. They give opposite exponents with **the same source strength**. Consequently the hypotheses of the local measure do not select one sign. This is a prescription and non-identifiability result at the semiclassical matching level of the question.

## Matching model

Use a closed round cap for the creation channel of each positive vacuum, with $q=a^2$, $ds^2=-N^2dt^2/q+q\,d\Omega_3^2$, $\lambda=\Lambda/3$, $C=3\pi/(4G)$. The Einstein action with fixed final geometry reduces, after integration by parts, to

$$
C\int dt\,[-\dot q^2/(4N)+N(1-\lambda q)].
$$

Thus $p=-C\dot q/(2N)$ and the lapse constraint in flat $dq$ ordering reads

$$
H\psi=C^{-1}[\hbar^2\partial_q^2+C^2(\lambda q-1)]\psi=0,\qquad q>0.
$$

Use $S=\pi/(\hbar G\lambda)$. The half-line models the preparation of a patch. Count the expanding flux once, beyond the turning point, into the finite patch space. One need not include the entire half-line as states of that space. Assume no extra exponentially selective transmission at this matching step. The label of a channel can be vector valued, with $D_i$ patch labels for vacuum $i$.

Impose a real self-adjoint boundary parameter $b_i$ on the unsourced problem and force it by

$$
(\partial_q-b_i)\psi_i(0)=c_i,\qquad \|c_i\|^2=c^2.
$$

In the weak equation with test functions obeying the homogeneous law, integration by parts gives a surface term $-\hbar^2\bar f(0)c_i/C$ in the bulk pairing, equivalently a source $+\hbar^2 c_i\delta_0/C$ in the adjoint pairing. This fixes what is held constant as $b$ changes. One may average the direction of $c_i$ isotropically, so its covariance is $c^2 I/D_i$. This law is basis independent. Multiplying by $D_i$ again would double count.

## Exact outgoing Green function

Write $A=(C/\hbar\lambda)^{2/3}$, $x=A(1-\lambda q)$, $d=\lambda A$, $B(q)=\mathrm{Bi}(x)$, $F(q)=\mathrm{Ai}(x)$. Use $u=B-iF$ at large $q$. Its phase decreases as $q$ increases, giving the expanding branch for our momentum convention. In the following, primes on $F,B,u$ mean **$q$ derivatives**. The Airy Wronskian gives $BF'-B'F=d/\pi$. Hence the unique emitted wave and rate are

$$
\psi=u\,c_i/[u'(0)-bu(0)],\qquad
J_i=-\frac{\hbar}{C}\operatorname{Im}(\psi^\dagger\partial_q\psi)
=\frac{\hbar d\, c^2}{\pi C[(B'-bB)^2+(F'-bF)^2]_{q=0}} .
$$

A common factor in the current is conventional. Its derivative vanishes throughout the channel. The denominator is strictly positive for every real $b$. In particular this solution does not require an incoming wave at the outer end.

1. **Neumann injection.** Set $b=0$ for all vacua. With $\kappa=C/\hbar=d\sqrt A$ and $4A^{3/2}/3=S$, the large positive argument Airy expansions give $B(0)^2=e^S/(\pi\sqrt A)(1+O(S^{-1}))$, $F(0)/B(0)=e^{-S}(1+O(S^{-1}))/2$, $B'/B=-\kappa(1+O(S^{-1}))$, $F'/F=\kappa(1+O(S^{-1}))$. Thus

$$
J_i=c^2\kappa^{-2} e^{-S_i}(1+O(S_i^{-1})).
$$

2. **Real standing-wave impedance.** Set $b=B'(0)/B(0)$ in each channel, i.e. match the real cosine standing solution at the inner boundary, still imposing the same *outgoing* law at the outer end. Then $F'-bF=d/(\pi B)$ and

$$
J_i=c^2\pi B(0)^2/(\kappa d)
=c^2\kappa^{-2}e^{S_i}(1+O(S_i^{-1})).
$$

For two vacua the ratios are therefore $\exp[\mp(S_1-S_2)]$ to relative errors $O(S_1^{-1}+S_2^{-1})$. These are weights of the tunneling and Hartle–Hawking types respectively. This identification concerns the rate exponent only. The unsourced real no-boundary state alone carries zero net current.

One can resolve the fine tuning exactly. Put $\delta=b-B'/B$, $\epsilon=d/(\pi B^2)$, $r=F/B$ at the origin. The second rate is multiplied by

$$
[ (\delta/\epsilon)^2+(1-r\delta/\epsilon)^2]^{-1}.
$$

The width in $b$ is $\kappa e^{-S}(1+O(S^{-1}))$. Merely substituting the leading WKB logarithmic derivative generally destroys the enhancement. Any polynomially separated, polynomially bounded detuning retains the suppressed exponent. An independent choice of equal microscopic strength instead of equal total strength would multiply either rate by $D_i$.

## Why stationarity cannot make this choice

Keep the entire decay network fixed. In column convention $-M$ generates substochastic transport. For a finite network in which every sector can reach a drain, a positive fraction leaves in a fixed time uniformly over initial sectors. Iteration gives exponential contraction, so $p=\int_0^\infty e^{-Mt}J\,dt$ exists and is nonnegative for **both** laws. Column sums give total outgoing terminal flux $\sum_i J_i$ in either case. Detailed balance on internal edges adds no equation on the injection vector. An overall normalization of $p$ can change $c^2$ only by a common factor. More generally, the linear source problem permits specifying the norm of each independent source component, already excluding any universal ratio from the stated data.

A microscopic path integral that fixes the boundary law, fluctuation measure and patch matching could select between these prescriptions. The calculation gives no claim that such an ultraviolet completion must realize the resonant law or that the round cap controls all landscape saddles.

The sourced measure is from [the local landscape proposal](https://arxiv.org/abs/2205.09772) and the competing creation laws are discussed in [the landscape applications](https://arxiv.org/abs/2411.11944). For the boundary-condition and fixed-contour distinctions see [tunneling wave functions](https://arxiv.org/abs/1808.02032) and [Lorentzian resummation](https://arxiv.org/abs/2402.09981). The comparison here varies the microscopic homogeneous boundary impedance at fixed inhomogeneous forcing.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
