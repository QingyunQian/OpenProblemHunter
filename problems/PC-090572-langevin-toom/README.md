# A smooth two-register Langevin realization of stable period doubling

**The answer to [PC-90572](https://github.com/OpenRSI-Foundation/physics-commons/issues/4145) is yes.** We give a fixed potential and schedule and prove the stated bound, allowing the entire time-dependent perturbation class. The construction addresses existence. It does not require the numerical parameters or the particular interpolation used in earlier simulations.

[Machado, Zhuang, Yao and Zaletel](https://arxiv.org/pdf/2110.00585) introduced the two-register mechanism and identified the problem of controlling correlated errors. We prove an exponential bound for every prescribed finite set of potential faults. Our external stability input is the eroder theorem in [Gács, Section 5, (5.1) and Theorem 2](https://arxiv.org/pdf/2306.13226). Its hypothesis allows spatial and temporal correlations and does not require a Markov law.

## 1. Parameters

Set $\gamma=2$, $k=1$ and give each of the four stages duration 20. Thus $P=80$. Set $\delta=1/64$. Define

$$
h(u)=\begin{cases}
\exp[-1/(1-4u^2)]& |u|<1/2,\\
0& |u|\ge1/2,
\end{cases}\qquad
g(x)=\frac{\int_0^x h(u)\,du}{\int_0^{1/2}h(u)\,du},
\quad W(x)=x^2/2-\int_0^x g(u)\,du .
$$

Then $g$ is smooth, odd, bounded by one, and equals the sign on $`|x|\ge1/2`$. Its derivative is bounded by $`4 e^{1/3}<8`$ using the denominator integral up to $1/4$. Concavity on $`[0,1/2]`$ gives $`g(x)\ge2x`$ there. Thus $W$ is confining with its two minima at $\pm1$ and a maximum between them. Use

$$
M(x,y,z)=(u+v+w-uvw)/2,\qquad (u,v,w)=(g(x),g(y),g(z)).
$$

This multiaffine interpolation in $u,v,w$ is bounded by one and equals a common saturated sign as soon as any two inputs have it. Each derivative with respect to an original coordinate has modulus at most eight, and is zero whenever **that coordinate alone** is saturated.

Use the stages of the question literally. In particular every input feels the full derivative of each coupling square. On each finite torus the unperturbed piecewise smooth drift is locally Lipschitz with at most linear growth since the derivatives of $M$ are bounded and all spring forces grow at most linearly. Bounded perturbations preserve the growth estimate. Standard localization gives nonexplosion and strong uniqueness under the stated local Lipschitz condition (with the usual locally uniform bounds). Even if local Lipschitz constants are not uniform in time, well-posedness in law on every finite horizon follows by Girsanov from the unperturbed dynamics, since the bounded perturbation acts only in the directly forced momenta and $`T>0`$. The exponential martingale condition holds on each finite torus and finite horizon by the deterministic bound on its quadratic variation. The inverse change of measure gives uniqueness in law. All path estimates below use the driving Brownian motions under the actual perturbed dynamics.

## 2. A stable pair of coordinates

Write $s=q+p$ for each oscillator. The dynamics reduces to

$$
dq=(-q+s)\,dt,\qquad ds=(-s+u+f)\,dt+2\sqrt T\,dW_t.
$$

On a pin stage $`u=g(q)`$. On a write stage the output has $u=\pm M$, while the input has $`u=g(q)`$ plus the sum of backreaction forces $`(q_{\rm out}\mp M)\partial(\pm M)`$ from the three squares containing it.

Use the maximum norm on $`(q,s)`$. Over time $t$ the homogeneous propagator is $`e^{-t}\left(\begin{smallmatrix}1&t\\0&1\end{smallmatrix}\right)`$ of norm $`(1+t)e^{-t}\le1`$, at stage end at most $r=10^{-6}$. The convolution of a bounded drift in the second coordinate costs at most its supremum in either coordinate, since the two kernels are $e^{-t}$ and $te^{-t}$.

Number **half-periods** $j=0,1,\ldots$, each a pin and the following write. For site $x$ let $`B_{xj}`$ be the maximum absolute Brownian increment measured from the start of its own stage over the two registers and both stages of this half-period, taking the supremum within each stage. Define $`w_{xj}=4\sqrt T B_{xj}`$. Integration by parts gives

$$
\left|\int_0^t e^{-(t-v)}\,dW_v\right|\le 2\sup_{v\le20}|W_v-W_0|
$$

in stage coordinates. The first coordinate only adds convolution with $e^{-t}$. Thus either noise contribution costs at most $`w_{xj}`$ on either stage. These envelopes are independent over distinct site and half-period pairs and obey

$$
\Pr(B_{xj}>b)\le16e^{-b^2/40},\qquad \mathbb E e^{B_{xj}^2/80}\le17
$$

by reflection, union bound and tail integration.

## 3. Unbounded memories and the joint fault bound

Write $`R_j(x)`$ for the maximum of $`|q|,|s|`$ over both registers at the start of half-period $j$. Initially $`R_0=1`$. For nonnegative lattice arrays use

$$
K f(x)=f(x)+f(x-e_1)+f(x-e_2).
$$

Both row and column sums are three, even on small tori when multiplicities are retained. At the end of pinning each oscillator is bounded by $`rR_j+2+w_j`$. During the write, every output oscillator is bounded throughout by $`rR_j+4+2w_j`$. Therefore each coupling contributes at most $`8(rR_j(y)+5+2w_j(y))`$ to any incident input force, where $y$ is that output site. Using the unit supremum bound on the propagator in the write gives, for both registers together,

$$
R_{j+1}\le128\,\mathbf1+32K(rR_j+w_j). \tag{1}
$$

In particular there is no assumption that a failed oscillator stays in a compact set.

Put $D=32rK$ and $`Jf(x)=f(x)+f(x+e_1)+f(x+e_2)`$. Iterating (1) with $`96r<1`$ gives

$$
rR_j\le129 r\,\mathbf1+\sum_{i<j}D^{j-i}w_i.
$$

Define the fault envelope

$$
Z_j=Jw_j+\sum_{i<j}D^{j-i}w_i,\qquad
\mathcal F=\{(x,j):Z_j(x)\ge \delta\}.
$$

At a nonfault all three current local noise envelopes are below $\delta$ and $`rR_j(x)<1`$.

The nonnegative space-time matrix $H$ sending $w$ to $Z$ has **both** row and column sums at most $`3+96r/(1-96r)<4`$. For any prescribed finite set $S$ of $m$ output updates write $`u_i=\sum_{\alpha\in S} H_{\alpha i}`$, with $i$ a space-time noise index. Then $`u_i\le4`$, $`\sum_i u_i\le4m`$. On $S\subseteq\mathcal F$, weighted Cauchy–Schwarz yields

$$
m\delta^2\le\sum_{\alpha\in S}Z_\alpha^2\le4\sum_i u_i w_i^2=64 T\sum_i u_i B_i^2.
$$

By independence and the concavity bound for powers $`u_i/4\le1`$,

$$
\mathbb E\exp\left(\sum_i u_i B_i^2/320\right)
\le\prod_i17^{u_i/4}\le 17^m.
$$

Consequently

$$
\Pr(S\subseteq\mathcal F)\le
\left(17e^{-\delta^2/(20480T)}\right)^m. \tag{2}
$$

The column estimate is what permits the same earlier large excursion to enter many distinct update tests. This bound is uniform in the volume, initial sign, time and perturbation.

## 4. A nonfault implements the required update

Call a register correct for sign $\sigma$ if both $q$ and $s$ lie within $1/8$ of $\sigma$. The expected sign of the input in half-period $j$ is $`\sigma_j=b(-1)^{\lfloor j/2\rfloor}`$. The expected output sign is $`\sigma_{j+1}`$, since the first write preserves the sign and the second reverses it.

Suppose at least two of the three inputs for a nonfault update are correct at the start of pinning. Each such input remains in its saturated interval on both stages. Indeed up to the first exit the force apart from perturbation is that of the stable linear system centered at $`\sigma_j`$, including during the write since the relevant derivatives vanish. The deviation is bounded by $`1/8+4\delta<1/2`$ over the two stages, contradicting a first exit. The third input is unrestricted. The commanded output is therefore exactly $`\sigma_{j+1}`$ throughout the write. Its starting norm after the pin is at most $1+1+2\delta$ from $`rR_j(x)<1`$. Its final deviation from the commanded equilibrium is at most $`r(3+2\delta)+2\delta<1/8`$.

Thus the indicators of **incorrectness** at successive active registers are dominated, path by path, by the binary process started at zero that takes north-east-self majority of its three previous bits and then forces a one at each point of $\mathcal F$. This comparison only needs two good inputs. We never equate an ambiguous analog value with a valid Boolean bit.

## 5. Thermodynamic limit and all times

North-east-self majority is a monotone binary eroder. Indeed for a finite island of ones neither minimum coordinate can decrease, and the maximum of the coordinate sum decreases by at least one each step while the island survives. The dominating process violates its deterministic rule only on a subset of $\mathcal F$. Choose $`T_0>0`$ so small that the bound (2) is an $`\epsilon`$-perturbation in the sense of Gács (5.1) with stability error at most $1/4$ by Theorem 2. The existence statement needs no numerical critical tolerance.

Fix an integer $n$. For all sufficiently large $L$ the backward dependency cone of a single dominating bit at time $2n$ embeds into the infinite lattice without identifications. Keep just the fault indicators in this cone, put zero faults everywhere else on the infinite lattice, and run the binary process there. Its selected bit has exactly the same value as on the torus. The finite-set estimate (2) is inherited under this restriction, regardless of any dependence of the retained faults on earlier noise outside the cone. Thus the stability error bound is uniform over $x,b,f$ for each sufficiently large torus at this fixed $n$.

At time $nP$ the active register is $A$. Correctness implies the required sign. In the worst case incorrectness contributes $-1$ to the signed observable. Hence

$$
\inf_{n\ge0}\liminf_{L\to\infty}\inf_{x,b,f}
b(-1)^n\,\mathbb E\operatorname{sgn}q^A_x(nP)
\ \ge\ 1-2(1/4)=1/2.
$$

The case $n=0$ is immediate. The order of limits is essential to the cone argument.

## Reproduction

Run `python3 check.py` (Python 3.10+) to audit the deterministic margins, the row and column counts with periodic coincidences, and exponential-moment scaling. The proof uses no Monte Carlo approximation.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
