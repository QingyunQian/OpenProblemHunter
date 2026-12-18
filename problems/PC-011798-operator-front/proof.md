# A noisy conservation law and the two front exponents in Haar brickwork

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

## Result and meaning of the scaling statements

Consider PC-11798 in the [reviewed list](https://github.com/OpenRSI-Foundation/openrsi-physics/commit/2dc91a23b1ada28ac88a9923064caac698288a3b). Use one staggered layer as one time unit and a site spacing of one. Let $q\ge2$ be fixed, and put
$$
 p=(1+q^2)^{-1},\quad r=1-p,\quad a=pr,\quad v=r-p,\quad
 \kappa=4a,\quad D=\kappa/2 .
$$
Use any fixed traceless, normalized one-site operator, including non-Hermitian operators. Write $X_t$ for the centre of its right-endpoint weights $\rho_t$.

**Theorem.** The following hold for Haar brickwork.

1. At the staggered gate centres there is an exact conservative evolution driven by a bounded, conditionally centred random velocity. Its values are uncorrelated at distinct space-time gates. The velocity is a function of the fresh local Haar gate and the incoming reduced operator amplitudes. In diffusive coordinates the weak evolution is drift-diffusion with a conservative velocity-noise term. Section 5 controls the approximation through the first random order. Section 6 proves that the noise has nonvanishing intensity on that scale.
2. Almost surely over the gates, the measures $\sum_x \rho_t(x)\delta_{(x-X_t)/\sqrt t}$ converge to the centred Gaussian of variance $\kappa$, with convergence of every fixed polynomial moment. In particular the internal standard deviation is $(\sqrt\kappa+o(1))\sqrt t$ almost surely.
3. For all sufficiently large $t$,
$$
 c_q t^{1/4}\le \big(\operatorname{Var}X_t\big)^{1/2}
       \le C_q t^{1/4},\qquad 0<c_q\le C_q<\infty .
$$

This gives the Gaussian coarse profile and the two-sided fluctuation exponent in [Nahum, Vijay and Haah (NVH), §II.B, Eqs. (29)–(30)](https://doi.org/10.1103/PhysRevX.8.021014). We use the orientation in the Commons statement, with the front moving right. We take the requested proportionality as a scaling law, i.e. bounds by positive constant multiples. We do not extract a limiting amplitude for the centre fluctuations. The uncorrelated noise formulation is important. No closure assumption that the microscopic splitting fractions are identically distributed or independent of the past is made. We give both a lattice version and a macroscopic weak formulation, with explicit control of the intensity. We do not posit a pointwise product of continuum distributions.

## 1. Exact local noise

Use a product orthonormal operator basis with identity as its first local element and all other elements traceless, in normalized Hilbert–Schmidt inner product. Work in the finite light cone. Expose layers in the order of operator propagation. Write $z$ for the midpoint of a gate about to act, and $\mu_s(z)$ for the total weight whose right end is one of its sites, after $s$ layers. The initial mass is one at $z_0=\pm1/2$. Let $A_s(z)$ be the part on its left site.

Project the vector of operator amplitudes onto identity strictly to the right of this gate and the traceless two-site subspace on this gate. Trace the outer product over all sites to the left. Denote the resulting positive matrix by $R_{s,z}$, of dimension $q^4-1$ and trace $\mu_s(z)$. With $Q$ the rank-$(q^2-1)$ projection onto traceless-left times identity-right, $A_s(z)=\operatorname{Tr}(QR_{s,z})$. Gates to the left preserve this partial trace, and gates to the right preserve the distinction between identity and traceless. Thus the outgoing left weight is exactly
$$
 L_s(z)=\operatorname{Tr}\big(Q\,\mathrm{Ad}_{g} R_{s,z}\mathrm{Ad}_{g}^*\big),
$$
where $\mathrm{Ad}_g$ denotes the unitary action by conjugation on pair operators. No string probabilities have been treated as incoherent inside a gate. Irreducibility on traceless complex matrices gives $E_s L_s=p\mu_s$, with $E_s$ conditional on all preceding layers. For example an invariant complex subspace is closed under commutators by differentiation, hence is an ideal of the simple Lie algebra $\mathfrak{sl}_{q^2}$. This is the local twirl underlying the NVH averaged walk.

Define $J_s(z)=L_s(z)-p\mu_s(z)$ and $\eta_s(z)=-2J_s(z)/\mu_s(z)$, setting the latter to zero on zero mass. Both have mean zero conditionally and are conditionally independent across gates in that layer. In particular distinct values of $\eta$ are orthogonal in $L^2$, including at different times. The exact gate-centre update is
$$
 \mu_{s+1}(z+1)\ \gets\ r\mu_s(z)-J_s(z),\qquad
 \mu_{s+1}(z-1)\ \gets\ p\mu_s(z)+J_s(z),                     \tag{1}
$$
where arrows mean contributions to be added. In particular the random velocity at $z$ is $v+\eta_s(z)$. The outgoing sites themselves have displacements $\pm1/2$ instead of $\pm1$. The next gate centres are at distance $1/2$ from these sites, so there is a coupling between the actual endpoint and the gate-centre law with error at most $1/2$ at every time.

Two bounds on $b_s(z)=E_s J_s(z)^2$ will be used throughout:
$$
 c(A_s(z)-p\mu_s(z))^2\ \le\ b_s(z)\ \le\ (a-\delta)\mu_s(z)^2
 \quad(c,\delta>0\text{ depending only on }q).                \tag{2}
$$
For the lower bound evaluate the function of the fresh gate $J_s(z)$ at the identity. All such functions lie in one fixed finite-dimensional space of continuous functions on $U(q^2)$. Evaluation there is bounded in Haar $L^2$ by equivalence of norms and full support. In fact Cauchy–Schwarz in an orthonormal basis gives the squared norm of evaluation at most the dimension on the translation-invariant span of all these matrix coefficients and constants.

For the upper bound, normalize the incident trace to one. The outgoing fraction $l$ is in $[0,1]$ with mean $p$. Thus $a-\operatorname{Var}l=E[l(1-l)]$. Equality to zero forces a continuous function taking only values zero and one everywhere, impossible by connectedness and $0<p<1$. Compactness of the trace-one positive matrices makes the gap uniform. One may decrease $\delta$ to ensure $0<\delta<a$. This is where simply knowing the averaged walk would be inadequate.

## 2. The contact estimate

Let $P$ shift mass by $+1,-1$ with probabilities $r,p$. Put $h_j=P^j\delta_0$ and
$$
 S_s=E\sum_z\mu_s(z)^2,\quad B_s=\sum_z E b_s(z),\quad
 u_j=\|h_j\|_2^2,\quad K_j=\|h_j(\cdot+1)-h_j(\cdot-1)\|_2^2 .
$$
The means follow the biased walk. Iterating (1) and using the orthogonality of every different current increment gives
$$
 S_s=u_s+\sum_{i<s}K_{s-1-i}B_i,\qquad
 K_j=(u_j-u_{j+1})/a .                                        \tag{3}
$$
The second formula is the squared norm of a two-term convex combination. In Fourier variables $|\widehat h_j|^2=(1-4a\sin^2\theta)^j$. Consequently $u_j\lesssim(j+1)^{-1/2}$ and $K_j\lesssim(j+1)^{-3/2}$ by integrating near the zeros of $\sin\theta$ and using an exponential bound elsewhere. In particular $\sum K_j=1/a$. By (2), $B_i\le(a-\delta)S_i$, so the feedback kernel has total mass **strictly below one**.

It follows that
$$
                         S_s\lesssim(s+1)^{-1/2}.              \tag{4}
$$
For details choose $0<\lambda<1$ so small that $(1-\delta/a)/\sqrt{1-\lambda}<1$. In the recurrence, terms with $s-i\le\lambda(s+1)$ use induction $S_i\le C/\sqrt{i+1}$ and cost at most this strict fraction of $C/\sqrt{s+1}$. The older terms use $S_i\le1$ and the tail of $K$, costing $O_\lambda((s+1)^{-1/2})$. Increase $C$ to close the induction. The same bound holds conditionally when restarting at any layer and any incoming operator configuration, since the deterministic contribution from a probability vector $\nu$ is $\|h_s*\nu\|_2^2\le u_s$.

A lower bound of the same order for $B_s$ follows from the other side of (2). For $s\ge1$ the expected left-site weight at the next pair, indexed by its centre $z$, is $r h_{s-1}(z-1-z_0)$. The expected right-site weight is $p h_{s-1}(z+1-z_0)$. Hence
$$
 \sum_z E(A_s(z)-p\mu_s(z))=r-p=v>0 .
$$
Outside $|z-z_0-vs|\le M\sqrt s$ the absolute sum is at most the binomial tail, bounded by $\kappa/M^2$. Take fixed $M$ making this less than $v/2$. Jensen and Cauchy–Schwarz on the $O_q(\sqrt s)$ remaining centres in (2) give
$$
                    B_s\asymp_q (s+1)^{-1/2}\qquad(s\ge1).    \tag{5}
$$

## 3. The random centre

If $Y_s=\sum z\mu_s(z)$, (1) gives $Y_{s+1}=Y_s+v-2\sum_z J_s(z)$. The centred process is a martingale with
$$
 \operatorname{Var}Y_t=4\sum_{s<t}B_s .
$$
For the actual site centre $X_t$ the last increment is halved, giving the exact identity $\operatorname{Var}X_t=4\sum_{s<t-1}B_s+B_{t-1}$ for $t\ge1$. This proves the asserted centre exponent by (5). In particular the distinction between the two widths requires no fitted power law.


## 4. Almost-sure profile in one sample

Here are details to pass from averaged estimates to typical realizations. Put $H_s=\sum_z\mu_s(z)^2$. From the conditional restart in (4), for any interval of $m$ layers beginning at $i$ and fixed positive integer $k$,
$$
             E_i\left(\sum_{j=i}^{i+m-1}H_j\right)^k
                  \le k!(C\sqrt m)^k.                          \tag{6}
$$
Expand and order the indices, with ties allowed. Given the history at the penultimate index, the sum over the final index is bounded by $C\sqrt m$ in conditional expectation. Repeat, including the known term at lag zero.

For deterministic real coefficients $d_{s,z}$ bounded by $b$ on such an interval the martingale sum obeys
$$
 E_i\left|\sum_{s,z}d_{s,z}J_s(z)\right|^{2k}
                 \lesssim_k b^{2k}m^{k/2}.                    \tag{7}
$$
One proof is to expose gates separately. The sum of actual squared increments is bounded by $b^2\sum H_s$. For a scalar martingale starting from zero with terminal value $F$, maximum absolute value $F^*$ and squared increment sum $Q$, expand successive even powers. The linear terms average to zero. All higher terms together are bounded in expectation by $C_k E[(F^*)^{2k-2}Q]$, since each increment is at most $2F^*$. Hölder and the $L^{2k}$ maximal inequality give $E|F|^{2k}\lesssim_k E Q^k$. The maximal inequality follows by stopping at level $u$, using $u\Pr(F^*\ge u)\le E[|F|\mathbf1_{F^*\ge u}]$ and integrating. Apply this conditionally and use (6).

Test $\mu_t$ with $f((z-z_0-vt)/\sqrt t)$ for a Lipschitz function $f$. Subtract its mean and telescope (1) against the test propagated backwards by the averaged walk. The coefficients of $J$ are differences of two translates of the averaged test, hence bounded by $2\operatorname{Lip}(f)/\sqrt t$. Equation (7) yields a $2k$-th moment at most $C_k\operatorname{Lip}(f)^{2k}t^{-k/2}$. With $k>2$ this is summable. Apply Borel–Cantelli to a countable convergence-determining class and use the ordinary binomial central limit theorem.

For the moment of order $j\ge1$ clip the argument at $\pm\log(t+2)$ before taking its power. The polylogarithmic Lipschitz factor is harmless. The expected omitted absolute moment is summable by the bounded-step Gaussian tail of the averaged walk (also obtained by the exponential Markov inequality). Thus the omitted absolute moment tends to zero almost surely. This gives simultaneous convergence for all integer moments, and hence all fixed absolute moments by truncation. The site coupling costs at most $1/(2\sqrt t)$ in rescaled displacement. The first moment convergence permits recentering at $X_t$ and the second yields the internal width.

These summable bounds use only the law at each final time. Thus they work also if the convention for $U(t)^\dagger\mathcal O U(t)$ exposes the last laboratory layer first, so the order in successive finite cones need not be nested. For the dynamical equations the time coordinate always follows operator propagation. “Almost surely” is essential, since deterministic measure-zero choices such as identity gates need not spread.

## 5. Coarse-grained equation including its random order

The following makes precise the drift-diffusion interpretation beyond a central limit theorem. Let $N$ be a large layer count, $u=s/N$, $y=(z-z_0-vs)/\sqrt N$, and $\nu_N(u)=\sum_z\mu_s(z)\delta_y$ at the grid times, with piecewise constant interpolation. Denote the centred heat kernel of variance $\kappa u$ by $g_u$, with $g_0=\delta_0$. For a smooth compactly supported space-time test $F$, put
$$
 W_N(F;T)=N^{-1/4}\sum_{s<\lfloor NT\rfloor,z}
             \mu_s(z)\eta_s(z) F(u,y).
$$
Its predictable quadratic variation tested with $F^2$ is the integral of $F^2$ up to the grid endpoint against
$$
 \Lambda_N=\frac4{\sqrt N}\sum_{s,z} b_s(z)\delta_{(u,y)} .
$$
In particular disjoint space-time tests have zero covariance. Taylor expansion at the centred steps $(1-v)/\sqrt N,(-1-v)/\sqrt N$ in (1) gives, with $T_N=\lfloor NT\rfloor/N$,
$$
 \begin{aligned}
 \langle \nu_N(T),F(T_N)\rangle-F(0,0)
 &=\frac1N\sum_{s<\lfloor NT\rfloor}
     \langle\nu_N(s/N),(\partial_u+D\partial_{yy})F(s/N)\rangle\\
 &\quad +N^{-1/4} W_N(\partial_y F;T)+O_{L^2,F,T}(N^{-1/2}).
 \end{aligned}                                                   \tag{8}
$$
Indeed the deterministic one-step remainder is $O(N^{-3/2})$. The centred remainder has coefficients $O(N^{-1})$ against $J$, hence second norm $O(N^{-3/4})$ after summation by (7). The same estimates hold uniformly up to a bounded time by the martingale maximal inequality. This calculation explains the diffusion constant in discrete time: it is half the **centred** step variance. Testing the true sites instead of the paired law changes the weak endpoint values by $O(N^{-1/2})$ for smooth tests, and the same applies to their time integrals.

Thus in the frame moving with $v$, the diffusion term and the fluctuating current retained in (8) have a smaller remainder than the random scale $N^{-1/4}$. Restoring translation gives $\partial_t\rho+\partial_x[(v+\eta)\rho-D\partial_x\rho]=0$ in this coarse-grained sense. In particular the noise in (8) is exactly the incoming mass times the random velocity from the local Haar update. Its uncorrelatedness does not rely on treating strings as independent.

## 6. Local intensity at the fluctuation scale

We show that (8) retains nondegenerate noise on **every** fixed diffusive space-time window in the interior. In particular the estimate for the centre is not due to one special projection of a smoother noise. The following argument also bounds the predictable intensities of possible macroscopic limits.

For nonnegative smooth compactly supported $\phi$ on $(0,T)\times\mathbb R$, define the contact measure
$$
 C_N=\frac1{\sqrt N}\sum_{s,z}(a\mu_s(z)^2-b_s(z))\,\delta_{(u,y)} .
$$
We claim
$$
             C_N(\phi)\ \longrightarrow\
               2a\int_0^T\!\int \phi(u,y)g_u(y)^2\,dy\,du          \tag{9}
$$
in probability and in $L^1$. For this purpose test $\nu_N(u)^{\otimes 2}$ against
$$
 G(u,x,y)=|x-y|\,\phi(u,(x+y)/2).
$$
Given the history, the next product law in expectation uses independent averaged steps off the diagonal, by independence of the fresh gates. At equal sites the conditional probability of splitting into either **specified** ordering of two different steps, multiplied by the incoming squared mass, is $E_s L_s(z)(\mu_s(z)-L_s(z))=a\mu_s(z)^2-b_s(z)$. In each ordering the new separation is $2/\sqrt N$, giving $4 C_N(\phi)$ upon summation, up to $o_{L^1}(1)$ from moving the test argument by $O(N^{-1/2})$ and (4).

Off the diagonal, different centres at a given time have spacing at least $2/\sqrt N$. They cannot strictly cross in one step. Taylor expansion therefore uses the smooth branch on the starting side, even if the step ends at equality. The ordinary contribution is the time integral against the product laws of
$$
 |x-y|\left(\phi_u+\tfrac D2\phi_{yy}\right)(u,(x+y)/2),
$$
where $\phi_{yy}$ denotes its second spatial derivative. The derivative of the sign branch contracted with the midpoint gradient cancels between the two coordinates. The total Taylor error is $O_{L^1}(N^{-1/2})$ by the bounded averaged first moments. The ordinary integrand vanishes on the diagonal.

The centred errors in this product-law calculation vanish in $L^2$. In fact, conditional on the history, resampling the gate at $z$ moves at most $\mu_s(z)$ between two outputs at distance $2/\sqrt N$. Changing one factor of the product at a time, the change in the observable is bounded by
$$
 C N^{-1/2}\mu_s(z)(1+|y_z|+m_1),\quad
 m_1=\int |x|\,d\nu_N(u)(x),
$$
where $y_z$ is its centred coordinate. Independent resampling bounds conditional variance by the sum of the squared bounds (expose one gate at a time). By Cauchy–Schwarz, $\mu_s^2\le\mu_s$ at each site and bounded averaged fourth moments, the expected sum without the factor $C/N$ is $O((E H_s)^{1/2})$. Sum over layers and use (4) and orthogonality.

By Section 4 the ordinary contribution converges in $L^1$ to its heat-kernel counterpart, using uniform integrability from the averaged moments and integration in time. The telescoped endpoints vanish. For the heat-kernel pair the distributional generator $\partial_u+D(\partial_{xx}+\partial_{yy})$ acting on $G$ has exactly the additional term $4D\phi(u,x)\delta(x-y)$, since the second derivative of absolute value is twice the point mass. This identity can equally be obtained by smoothing absolute value. Comparison gives $4C_N(\phi)\to4D\int\phi g_u^2$, which proves (9).

For the upper bound (2) now gives $\Lambda_N\le4(a-\delta)C_N/\delta$. For the lower bound put $d_{s,z}=A_s(z)-p\mu_s(z)$. Weakly in probability
$$
 \frac1N\sum_{s,z}d_{s,z}\delta_{(u,y)}
                     \longrightarrow v\,g_u(y)\,du\,dy .
$$
Indeed left-site weights are last layer's right exits. The deterministic part gives $r g_u$ by Section 4 up to a one-step displacement and the centred part vanishes by (7). Subtract the $p\mu_s$ contribution. For any smooth test $h$ supported away from time zero, complete the square to get
$$
 \frac1{\sqrt N}\sum\phi\,d_{s,z}^2
 \ge \frac2N\sum\phi\,h\,d_{s,z}
        -\frac1{N^{3/2}}\sum_{\text{whole staggered grid}}\phi\,h^2.
$$
The last term tends to $\tfrac12\int\phi h^2$ by the spacing of the centres. Choose $h=2v g_u$ on the support of $\phi$. Consequently every limiting predictable measure is bounded, in the sense of nonnegative tests, by
$$
 8c v^2\,g_u(y)^2\,du\,dy
 \ \le\ \Lambda\ \le\
 \frac{8a(a-\delta)}{\delta}\,g_u(y)^2\,du\,dy .                 \tag{10}
$$
The bounds mean that violations with any fixed positive slack have probability tending to zero. Tightness of the measures on compact windows follows already from (4). The same bounds apply to limits of the mean measures, by (6). There is no atom at time zero since the expected mass up to time $\epsilon$ is $O(\sqrt\epsilon+N^{-1/2})$.

In particular for every nonzero smooth test $F$ in such a window the variance of $W_N(F;T)$ is bounded above and below asymptotically by positive constants times $\int F^2 g_u^2$. This is the space-time uncorrelated velocity-noise scaling in the question, including the density-squared factor. It does not assume Gaussianity of individual gate currents.


## 7. Continuum interpretation of the noise

For precision we describe also what any subsequential weak noise limit does. This step is not needed for the two exponents. Write $P^D_u$ for the continuum heat semigroup with generator $D\partial_{yy}$. On every bounded time horizon the current tests $W_N(F;\cdot)$ admit joint subsequential limits, and in those limits
$$
 W(F;T)=\int_0^T\!\int F(u,y)\,g_u(y)\,\beta(u,y)\,\mathcal W(du\,dy),
 \qquad 0<c_q'\le\beta\le C_q'<\infty .                       \tag{11}
$$
Here $\mathcal W$ is space-time white noise in a filtration in which $\beta$ is predictable. Thus the velocity noise can be written as white innovations with a bounded, potentially history-dependent intensity. We do not claim a unique constant renormalized noise strength.

Here are details of the limit argument. First use a countable dense linear class of smooth tests on compact windows and include their pairwise products for the bracket tests. Equation (7) bounds the $2k$-th moment of increments of $W_N$ on grid intervals by $C_{k,F}|u'-u|^{k/2}$. Linear interpolation preserves this estimate by splitting at the nearest grid points. With $k>2$ it gives tightness in continuous paths, and the difference from the original step paths goes to zero in probability. Similarly (6) with $b_s(z)\le a\mu_s(z)^2$ gives the analogous tightness for predictable covariations with moment order $k$. The dyadic proof is to bound the probability that any mesh-$2^{-j}$ increment exceeds $2^{-\gamma j}$ by $C2^{-j(k/2-1-2k\gamma)}$ and sum for small $\gamma>0$. Use a diagonal subsequence, including the locally finite measures, which are tight by (4). Equation (10) identifies the limit of the bracket processes as integration of the tests against a measure with density $g_u^2\beta^2$ and excludes fixed-time atoms. Indeed (10) on a countable dense set implies the measure inequalities almost surely, and the initial strip has vanishing expected mass as its length goes to zero.

The martingale identities for $W_N$ and for products minus predictable cross-brackets pass to the joint limit. To see this, test increments against bounded continuous functions of finitely many earlier values of both processes, use grid floors, and use the higher moments for uniform integrability. Thus the limiting current is a continuous orthogonal martingale measure with the claimed bracket. More explicitly the isometry for deterministic tests extends to bounded predictable step integrands by multiplying increments by variables measurable at the left endpoints and polarizing the martingale identities. Complete in the resulting mean-square norm. A predictable version of the bracket density is obtained by differentiating the measure over shrinking backward time intervals and spatial intervals with the same radius, using one-sided Lebesgue differentiation. The interval masses up to time $t$ are continuous adapted processes by the density bounds. On compact windows away from zero divide by $g_u\beta$ in the isometry. The resulting martingales have deterministic cross-brackets equal to ordinary space-time inner products of their tests. They are Gaussian white innovations: for any real linear combination with deterministic bracket $V$, the conditional characteristic function of an increment is $\exp(-\lambda^2\Delta V/2)$ by the continuous martingale exponential formula (the compensated exponential is bounded on finite windows). Exhaust the windows by isometry to obtain (11).

In particular for a fixed smooth compactly supported spatial test $f$ and $T>0$, along the same extraction the centred profile at fluctuation scale has the mild form
$$
 N^{1/4}\left[\langle\nu_N(T),f\rangle-\langle g_T,f\rangle\right]
 \ \Longrightarrow\ W(\partial_y P^D_{T-u}f;T) .              \tag{12}
$$
Use (8) with the backward heat test, for which the ordinary integrand vanishes. Spatial truncation in the current is justified by uniform decay of the test derivative and the bounded expected total bracket on finite horizons. For (8) itself only bounded derivatives are needed. Endpoint rounding and replacing paired centres by actual sites cost $O(N^{-1/2})$ before multiplication. Finite families of such tests and times work jointly. This is the linear fluctuation equation about the heat profile obtained from the noisy conservative drift, with all current normalizations coming from the microscopic rule (1). It leaves open finer questions of uniqueness in law of the fluctuation field.

## Source

A. Nahum, S. Vijay and J. Haah, [Operator Spreading in Random Unitary Circuits](https://arxiv.org/abs/1705.08975), Phys. Rev. X **8**, 021014 (2018), especially §II.B, Eqs. (23), (26), (29)–(30) and Appendix C. The biased walk and the noisy-drift conjecture with the proposed exponents are theirs. The conditional contact argument, single-realization estimates and noise bounds above derive those scaling predictions without a large-$q$ limit.

