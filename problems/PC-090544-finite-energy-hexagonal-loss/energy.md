# Energy scaling for optimal recovery of the hexagonal packets

Use the isometries and notation of [the original construction](README.md), with $A=\pi/\sqrt3$. Vary the damping $\delta=1-t^2$ along any path with $0<\delta\le C_0g$ as $g\downarrow0$, where $C_0$ is fixed. Write $h=g+(1-g)\delta$, $s=1-\delta/h$, and define
$$
 q=e^{-(1-h)A/(2h)},\quad
 D=\frac{(1-\sqrt{s})A}{(1+\sqrt{s})h},\quad
 C=\frac{2\sqrt{s}A}{(1-s)h}.
$$
Set
$$
 J=\int_{\mathbb R}\frac{e^{-C(1-\cos(x\log s))}+e^{-C(1+\cos(x\log s))}}{\cosh(\pi x)}\,dx.
$$

**Theorem.** For these finite-energy encoders, the actual entanglement infidelity under optimal recovery satisfies
$$
 1-F_e^{\rm opt}=(3/2+o(1))\,q^2 e^{-D}J.
$$
The energy is $O(1/\delta)$. In particular

* If $\delta/g\to c\in[0,\infty)$, the limit of $-g\log(1-F_e^{\rm opt})$ is $2A/(1+c+\sqrt{1+c})$. Choosing $\delta=g/\log(1/g)$ retains exponent $A$ at energy $O(\log(1/g)/g)$. For fixed $c>0$ the choice $\delta=cg$ costs $O(1/g)$ energy.
* If $\delta/g^2\to\lambda\in[0,\infty)$, dividing the infidelity by $\exp[-(1-g)A/g]$ gives the limit
$$
 \frac32 e^{3A\lambda/4}\int_{\mathbb R}\frac{e^{-A\lambda x^2}}{\cosh(\pi x)}\,dx.
$$
In particular $\delta=g^2/\log(1/g)$ preserves even the original prefactor. The weaker condition $\delta=o(g)$ guarantees the exponent alone.

This is a family-specific theorem. It does not bound the performance of arbitrary encoders from above. [Zheng et al., Eqs. (21)–(22)](https://arxiv.org/pdf/2412.06715v1) give a finite-energy approximation and an infinite-energy result for near-optimal recovery. Here we control both sides for optimal recovery in a joint limit. The proof includes the small size of the leading metric term itself, which can be exponentially small.

## 1. A bounded test for the thermal state

The normalization and energy argument in the original construction is valid for every $\delta\to0$. With $\omega=I/2\otimes\tau$ and $S$ the six-term operator there, the exact complementary-channel identity gives
$$
 \rho=\omega+q\sqrt\omega S\sqrt\omega+\sqrt\omega R\sqrt\omega,\qquad
 \|R\|=O(q^3+e^{-(2-\delta)A/(2\delta)}).
$$
Indeed the next squared lattice length is $3A$, and the second summand in the norm bound follows from the exact Gaussian series for the reference filter. The bounds are uniform for small $g$.

Define $O$ by multiplying the matrix elements of $S$ in an eigenbasis of $\omega$ by $2\sqrt{p_i p_j}/(p_i+p_j)$, with $p_i$ the corresponding eigenvalues. Then
$$
 L_\omega(O):=(\omega O+O\omega)/2=\sqrt\omega S\sqrt\omega,\qquad
 b=\operatorname{Tr}\omega O^2=\operatorname{Tr}\sqrt\omega S\sqrt\omega O.
$$
In fact $O$ averages $S$ conjugated by $I\otimes\exp(i x\log s\,\hat n)$ with density $1/\cosh(\pi x)$. This follows from $\int_{\mathbb R}e^{iux}/\cosh(\pi x)\,dx=1/\cosh(u/2)$, obtained by substituting $y=e^{2\pi x}$ in Euler's beta integral. In particular $\|O\|\le6$ and $\operatorname{Tr}_{\rm ref} O=0$.

We claim $b=6e^{-D}J$. Among the six nearest displacements each Pauli label appears on one opposite pair, with identical Hermitian matrices on that pair. Different pairs have trace-orthogonal labels. For $\alpha,\beta$ in the displacement plane,
$$
\operatorname{Tr}\sqrt\tau D(\alpha)\sqrt\tau D(\beta)
=\exp\left[-\frac{1+s}{2(1-s)}(|\alpha|^2+|\beta|^2)
-\frac{2\sqrt{s}}{1-s}\Re(\alpha\overline\beta)\right].
$$
For example, insert the Bargmann kernels of $s^{\hat n/2}D(\alpha)$ and $s^{\hat n/2}D(\beta)$, take the Gaussian kernel trace and multiply by $1-s$. Explicitly, the composition acts on an entire function $f(z)$ by
$$
 e^{-(|\alpha|^2+|\beta|^2)/2-\sqrt s\,\beta\bar\alpha
 +(\sqrt s\alpha+s\beta)z}
 f(sz-\sqrt s\bar\alpha-\bar\beta).
$$
Taking the trace adds $(\sqrt s\alpha+s\beta)(-\sqrt s\bar\alpha-\bar\beta)/(1-s)$ to the exponent and a factor $1/(1-s)$. This gives the displayed identity. Each rotation therefore contributes six terms of each sign in $J$.

Here $s$ stays bounded away from zero, $J\le2$, and $J\ge c_1\sqrt g$ for some $c_1>0$. Indeed $C(\log s)^2=O(\delta/h^2)=O(1/g)$, so integrate the first positive term over $|x|\le\sqrt g$. Consequently
$$\|R\|=o(q\sqrt b).$$
To see the exponential margins, the negative logarithm of $qe^{-D/2}$ is $A/[h(1+\sqrt s)]-A/2$. The negative logarithm of the filter error is $A/[h(1-s)]-A/2$, greater by $A\sqrt{s}/[h(1-s)]$. For $q^3$ the difference is $A(3/2-1/(1+\sqrt{s}))/h-A$, also positive of order at least $1/h$. These margins absorb the polynomial loss in the lower bound for $J$.

## 2. Control of the Bures distance without a spectral cutoff

Write $d_B$ for the infimum of distances between unit purifications, so $d_B^2=2(1-\sqrt F)$ with squared fidelity $F$. Put $\Delta=\rho-\omega$ and $\epsilon=\|qS+R\|=o(1)$. For every bounded self-adjoint $X$,
$$
 |\operatorname{Tr}\Delta X|
 \le(q\sqrt b+\|R\|)\sqrt{\operatorname{Tr}\omega X^2}.
$$
This is Cauchy–Schwarz for the symmetrized inner product using $L_\omega(O)$, and Hilbert–Schmidt Cauchy–Schwarz for the remainder.

For clarity, if the bound on the right has coefficient $M$ and $\rho\ge(1-\epsilon)\omega$, then
$$d_B(\rho,\omega)\le M/(2\sqrt{1-\epsilon}).$$
First prove this for faithful finite matrices. Along $W_u=\omega+u\Delta$ solve $L_{W_u}(Y_u)=\Delta$ for the Hermitian $Y_u$. The displayed functional bound with $X=Y_u$ implies $\operatorname{Tr} W_u Y_u^2\le M^2/(1-\epsilon)$. Lift the path to purifications by $\dot V_u=Y_u V_u/2$, $V_0=\sqrt\omega$. Uniqueness of the linear equation for $V_u V_u^\dagger$ gives $V_u V_u^\dagger=W_u$. The Hilbert–Schmidt speed is at most $M/(2\sqrt{1-\epsilon})$. Integrating proves the assertion.

In infinite dimension compress on the first finitely many thermal levels with a separate one-dimensional tail outcome carrying the missing trace. The compressed functional bound persists because a block-diagonal test lifts by a scalar on the tail, preserving its square. Off-block entries have no effect on the numerator and can only increase the quadratic denominator. Order is preserved as well. Embed the two compressed states in the original space with one extra flag. Both converge in trace norm to the respective originals, so continuity of purification distance proves the same bound.

Take the recovery comparison state $I/2\otimes\tau=\omega$ in the purification formula of the original note. We have shown distance at most $(1+o(1))q\sqrt b/2$.

## 3. Matching converse and limits

For any nearly optimal purifications $a$ of $\rho$ and $a'$ of $I/2\otimes\xi$ choose the distance within $o(q\sqrt b)$ of its infimum. Their distance is $O(q\sqrt b)$. The expectation of $O$ in $a'$ vanishes for every $\xi$, whereas in $a$ it is $qb+O(\|R\|\sqrt b)=(1+o(1))qb$. The order sandwich $(1-\epsilon)\omega\le\rho\le(1+\epsilon)\omega$ gives $\|Oa\|=(1+o(1))\sqrt b$. Boundedness of $O$ gives the same estimate for $a'$ by the distance just proved. Thus
$$
 (1+o(1))qb\le\|a-a'\|(\|Oa\|+\|Oa'\|).
$$
This proves equality to leading order in the distance bound, hence optimal infidelity $(1+o(1))q^2 b/4$.

Finally $g\log J\to0$ and $g[-\log(q^2)+D]=2Ag/[h(1+\sqrt s)]-Ag$, proving the first limit. In the second regime, $1/g-1/h\to\lambda$, $D\to A\lambda/4$ and $C(\log s)^2/2\to A\lambda$. The integrand for $J$ converges pointwise to $e^{-A\lambda x^2}/\cosh(\pi x)$ and is bounded by $2/\cosh(\pi x)$. Dominated convergence gives the prefactor.

Run `python3 crossover.py` with NumPy for finite-dimensional regression checks of the filtered observable and the overlap identity, and numerical examples of the two limits. The proof has no finite-dimensional truncation assumption.
