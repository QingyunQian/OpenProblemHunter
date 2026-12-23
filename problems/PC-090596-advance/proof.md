# Uniformity over all spatial weights in the weak-drive current inequality

[PC-90596](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90596) · [Prior result #4977](https://github.com/OpenRSI-Foundation/physics-commons/issues/4977) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/24bc9340e2ef84f1819690bbad2bfe3cbc2969c1/problems/PC-090596-kinetic-uncertainty)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For each fixed smooth nonconstant potential, the small-force threshold and c in the 0<t≤c/f² bound of #4977 can be chosen simultaneously for every smooth weight. In that same force neighborhood the long-time inequality implies all finite times for all weights, including force- and time-dependent choices. The sign of the unrestricted long-time inequality remains open here.

## Argument

Use dimensionless units and notation of [#4977](https://github.com/OpenRSI-Foundation/physics-commons/issues/4977), and normalize the spatial mean of w to one, since zero mean has zero current. Put $w=1+b'$ with b periodic of zero Lebesgue mean. Let $X_t=\int_0^t v_s ds$, $Y=X_t+b(x_t)-b(x_0)$, $M(f)=\mathbb E_f v/f$, $D(f)$ the diffusivity, $D=D(0)$ and $K(t)=2(t-1+e^{-t})$. We prove
$$
 \operatorname{Var}_fY-M(f)K(t)\ge
 \begin{cases}
 c_1 t^2&0<t\le1,\\
 2t(D(f)-M(f))+c_2&t\ge1
 \end{cases}
$$
for positive constants independent of b at all sufficiently small nonzero forces. The small-drive expansions $M(f)\to D>0$, $D(f)-M(f)=O(f^2)$ of #4977 then give the claim. Unlike a fixed-weight continuity argument this permits weights whose derivatives or amplitudes grow arbitrarily. The amplitude of the potential is fixed. No claim of uniformity as the potential goes to zero is intended, cf. [#5105](https://github.com/OpenRSI-Foundation/physics-commons/issues/5105).

### Density facts

Write $\rho_f$ for stationary phase-space densities. Use the uniform polynomial-weight exponential ergodicity and smooth corrector estimates cited in #4977 from [Joubaud, Pavliotis and Stoltz](https://arxiv.org/abs/1403.1883), with autonomous force. Moments of all polynomial orders are uniform by the OU representation. We detail the changes of measure needed below.

On a fixed time interval starting from a fixed point the density relative to free OU motion is a Girsanov exponential with uniformly bounded integrand for $|f|\le1$. It and its reciprocal have bounded moments of every finite order under the free law. Conditional Jensen gives the same bounds for the endpoint density ratio relative to the free endpoint. For fixed positive time the latter free density is a periodized nondegenerate Gaussian, with position marginal bounded independently of the start. Thus all stationary position densities are uniformly bounded in every finite $L^p$ by conditioning on the start and using Jensen. On compact sets of starts and endpoints the transition densities are also uniformly bounded below. Indeed condition the logarithm of the exponential on the free endpoint and use Jensen. The stochastic integral of $(f-V')dW$ in that logarithm can be integrated by parts using $\sqrt2 dW=dv+v\,dt$ under the free law, leaving endpoint terms and an integral bounded by a constant times $1+v^2$. Conditional second moments are bounded on these compacts by Gaussian regression, summing the winding translates against Gaussian weights.

The stationary laws converge in total variation to equilibrium. For fixed time the transition laws vary in total variation by the constant force change in Girsanov. For the unperturbed process the transition depends continuously in total variation on the start. This follows also by using the same free path, noting the Girsanov factors converge in $L^1$ and the free endpoints differ by deterministic translations, which are continuous on densities. Weak convergence of the stationary starts from #4977 therefore suffices after a fixed transition, by tightness and finite continuous approximation on compacts.

Moreover $\rho_0/\rho_f\to1$ in $L^2(\rho_0)$. To see uniform integrability, mix only over initial velocities in a fixed bounded interval carrying uniformly positive stationary mass. For any such start y take a fixed large time s. The free endpoint density $g_y$ has velocity variance $1-e^{-2s}$ and a conditional periodized position Gaussian bounded below uniformly in its mean. Thus $\rho_0/g_y$ has bounded sixth moment under $g_y$ for s sufficiently large, uniformly in y. If $p_y$ denotes the perturbed transition density then
$$
 \int \rho_0(\rho_0/p_y)^2\,(\rho_0/p_y)
 =\int g_y(\rho_0/g_y)^4(g_y/p_y)^3
$$
is bounded by Hölder (exponents $3/2,3$). Jensen over the restricted starts gives a uniform third moment of the stationary ratio. Total variation convergence gives convergence in $\rho_0$ probability and hence the assertion. On a stationary path of length at most one the inverse likelihood $R=d\mathbb P_0/d\mathbb P_f$ likewise satisfies $\|R-1\|_{L^2(\mathbb P_0)}=o(1)$ uniformly, since the extra factor is a constant-integrand exponential in the Brownian increments independent of the initial state.

### Short times by a common dual variable

At equilibrium write $L=A-S$ as in #4977, with $S=v\partial_v-\partial_v^2$ and A Hamiltonian. Let $\psi,\chi$ be the odd and even parts of the centered solution to $-L(\psi+\chi)=v$. For $k(s)=2-e^{-s}-e^{s-t}$ define
$$
 Z=k(0)\psi(x_0,v_0)+2^{-1/2}\int_0^t
 \partial_v S^{-1}(k'\psi+kS\psi+kS\chi)(x_s,v_s)\,dW_s.
$$
Here the inverse acts at zero Gaussian velocity mean. The variable is centered and independent of the choice of weight in its definition. Its variance is exactly the dual cost B of #4977 by Itô isometry. The backward-equation test there gives $\mathbb E_0 ZY=DK(t)$, since the martingale integrand of Y is $\sqrt2\partial_v h$ with $h=\int_0^{t-s}e^{rL}(wv)dr$. Integration by parts in velocity gives the same dual pairing. In particular $B\le DK(t)-\delta(1-e^{-t})^2$ for $\delta=D-\|\psi\|^2>0$ by parity and Gaussian Poincaré as in #4977.

For $t\le1$, $\|Z\|_4\le Ct$ since k and its first derivative are $O(t)$ and the stochastic integrand has polynomial growth after dividing by t. For the inverse term this follows by integrating the one-dimensional Gaussian divergence equation from the nearer tail, using zero conditional mean. Apply the fourth moment martingale inequality and stationarity. Thus
$$
 (DK(t))^2\le\operatorname{Var}_fY\,\mathbb E_0[R Z^2],
 \qquad \mathbb E_0[R Z^2]\le B+o(1)t^2
$$
uniformly in t. Here we have subtracted the perturbed mean of Y using $\mathbb E_0 Z=0$. Since $(1-e^{-t})^2$ and K are comparable to $t^2$, this proves the first line.

### Long times as a quadratic optimization

For $t\ge1$ write $B_b=b(x_t)-b(x_0)$. The equilibrium estimate of #4977 gives for every smooth b
$$
 H_0(t)+2D(1-e^{-t})+2\operatorname{Cov}_0(X_t,B_b)+\mathbb E_0 B_b^2
 \ge\delta(1-e^{-1})^2,\quad
 H_f(t)=\operatorname{Var}_f X_t-2tD(f).
$$
The H functions converge uniformly by #4977 applied just to velocity. We justify passing to the **infimum** in b.

The endpoint pair law dominates a fixed positive multiple of uniform position product measure for every $t\ge1$. Start with bounded velocities, with stationary density bounded below there by the compact transition bound. At time $t-1$ velocity is in a larger compact with probability at least half uniformly over these starts by the OU moment estimate. Apply the one-unit lower bound. Thus $\mathbb E_f B_b^2\ge c\|b\|_{L^2(dx)}^2$.

The linear functionals $\operatorname{Cov}_f(X_t,B_b)$ on position $L^2(dx)$ converge in norm along every $f\to0,\ t\to t_*\in[1,\infty]$ to the corresponding equilibrium functional (at infinity use its limit). Indeed integrate the two stationary correlations of centered velocity with b in the two time orders from zero to t. Their norms decay exponentially. To see this, the two-time phase-space law differs from the independent product by exponentially little in total variation by the weighted ergodic estimate integrated over starts. Truncate the observable product using Hölder, since its $L^{4/3}$ norm on either law is bounded by a constant times $\|b\|_2$ by velocity moments and the uniform position density bounds (use b in $L^{3/2}$ of the position law and velocity in $L^{12}$). The same argument at fixed lags gives norm convergence by total variation continuity. Integrate by domination.

The endpoint pair laws also converge in total variation along these sequences, to independent equilibrium positions at infinity by mixing, and at finite times by the fixed-time argument above and path continuity followed by a final fixed smoothing interval. At finite varying times one can couple the varying starts and the states just before that interval by weak convergence, then use total variation continuity of the final transition. If $b_j$ converge weakly in position $L^2$ to b, the endpoint quadratic forms are lower semicontinuous in this joint limit. Test with any bounded function g of the two positions using $B_{b_j}^2\ge2gB_{b_j}-g^2$. The coefficient densities of the linear terms converge in $L^1$ by total variation and are uniformly bounded in $L^3$ by the marginal bounds, hence converge in $L^2$. Take the supremum over g.

Coercivity and the bounded linear terms force any potentially violating sequence to have bounded $L^2$ norm. Extract a weak subsequence and a time limit. The equilibrium inequality extends to $L^2$ by density since equilibrium position marginals are bounded, and to infinity by the preceding convergence. Lower semicontinuity now gives the same positive lower limit. Taking half that margin proves the second line, completing the uniform statement.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
