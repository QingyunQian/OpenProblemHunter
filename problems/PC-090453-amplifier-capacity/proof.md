# A sharper sufficient condition for thermal optimality at gain at least one

Common proof for PC-90453 and PC-90320. We use two preprints with different channel decompositions.

* [P] [S. Pirandola, Exact quantum capacities of low-noise bosonic Gaussian channels, v1](https://arxiv.org/pdf/2612.25094v1), especially (B3), Lemma 2, (G2b) and Appendix H.
* [Z] [Q. Zhuang, Near-optimality and exact optimality of thermal encoding over bosonic thermal-loss channels, v1](https://arxiv.org/pdf/2612.27473v1), particularly Appendix F.3–F.7.

[P] covers both channels here with the constant 2 below. [Z] obtains the golden ratio for thermal **attenuation**. We combine the general environmental identity of [P] with the two separate receiver estimates of [Z]. Applying the thermal-loss capacity theorem as a black box would be unjustified for gain at least one. We check the reversed cascade, the required smoothing and the extension to unrestricted joint test operators explicitly.

## 1. Statement

Write $\tau\ge1$ for the intensity gain and $v>\tau-1$ for the output photon number on vacuum. The gauge-covariant channel adds covariance $(2v+1-\tau)I$ in vacuum units after scaling by $\tau$. Let $\delta=1-\tau+v$, $\phi=(1+\sqrt5)/2$, and

$$h=1+(v+\phi\delta)/\tau,\quad
 z_N=\sqrt v+\sqrt{\delta(1+1/N)},\quad
 B_N=\frac{z_N^2}{\tau}\frac{N(2h-1)+h^2}{N+1}.$$

**Theorem.** If $N>0$ and $B_N\le1$, the product of thermal states of mean $N$ maximizes coherent information for every block length under total energy at most $nN$. The unassisted energy-constrained capacity in qubits per use equals

$$J(N)=g(y)-g(u)-g(w),\quad y=\tau N+v,\quad
 D=\sqrt{(N+y+1)^2-4\tau N(N+1)},\quad
 u,w=(D-1\ \pm (N-y))/2,$$

where $g(x)=(x+1)\log_2(x+1)-x\log_2 x$. In particular if
$$ B_\infty=\frac{(\sqrt v+\sqrt\delta)^2}{\tau}(2h-1)\le1 $$
then the unconstrained capacity equals $\lim_{N\to\infty}J(N)$. Each fixed block length has this same per-use supremum over finite energies.

The two factors in $B_N$ decrease with $N$, since the second numerator divided by $N+1$ equals $2h-1+(h-1)^2/(N+1)$. With $\phi$ replaced by 2, $\tau h=2-\tau+3v$ recovers [P, (3)] and [P, (5)]. Both tests improve strictly at positive $\delta$.

## 2. Environment measurement and needed variance

Let $\theta_N$ be the thermal input and denote its receiver and full complementary outputs by $\sigma_B,\sigma_Z$. Suppress tensor powers of isometries and references. Write
$Q(X|\sigma)=\|\sigma^{-1/4} X\sigma^{-1/4}\|_2^2$
with the Hilbert–Schmidt norm, on the reference support. For $s\ge1$ let $M_s^N(T)$ be the squared $L^2$ norm of the likelihood of heterodyne measurement of $T$ followed by independent circular Gaussian noise of complex variance $s-1$, relative to the same law for the thermal product. Thus the reference variance is $N+s$. The definition applies to subnormalized operators and is [Z, F.2]. Adding classical noise decreases this quantity by conditional Jensen.

Use the complement $\Psi$ of the channel. For finite Fock support $T\ge0$, [P, Lemma 2, (C4), (G2b)] gives
$$ Q(\Psi(T)|\sigma_Z)= M_{s_*}^N(T),\qquad
 b^4=\frac{(N+1)z_N^2}{\tau+Nz_N^2},\qquad
 s_*=(N+1)/b^2-N.$$
In fact [P] applies an Ornstein–Uhlenbeck operator of correlation $b$ to the standardized heterodyne likelihood. Scaling a variance $N+1$ sample to unit variance, applying the Gaussian correlation and scaling back to variance $(N+1)/b^2$ exactly adds noise of variance $s_*-1$. The identity is independent of the choice of pure dilation because a change of minimal dilation is isometric on the environment support and preserves $Q$. This also follows by taking the common minimal dilation of the two cascades below.

The condition $s_*\ge h$ is $b^2\le(N+1)/(N+h)$. Squaring, clearing positive factors and cancelling yields
$$ z_N^2[(N+h)^2-N(N+1)]\le\tau(N+1), $$
precisely $B_N\le1$. This ensures $0<b<1$ as required by [P]. We conclude $Q(\Psi(T)|\sigma_Z)\le M_h^N(T)$.

## 3. Reversing the optical cascade

Since $h>1$, the test implies $v<\tau$ and hence $0<\delta<1$. Instead of the loss-then-gain cascade of [P, (B1)], take
$$ a=\tau-v=1-\delta,\qquad G=\tau/a>1,\qquad V=(J_a\otimes I_F) A_G. $$
Here $A_G$ is a quantum-limited amplifier isometry with outputs $Y,F$ and $J_a$ a vacuum splitter isometry from $Y$ to $B,C$. Its receiver annihilator is
$\sqrt\tau\,a_{\rm in}+\sqrt v\,f^\dagger+\sqrt\delta\,c_0$
with independent vacuum modes $f,c_0$. The gain and both noise contributions give exactly the specified channel. At $\tau=1$ the noise quadratures commute and realize the circular displacement law of variance $v$.

The intermediate thermal number and the measurement parameter are
$$ e=G(N+1)-1,\qquad h'=2+G(h-2). $$
Here $ae=y$ and, crucially,
$$a(h'-1)=\tau(h-1)-v=\phi\delta=\phi(1-a)>0.$$

Let $\Omega\ge0$ have finite joint photon support on $BCF$, without requiring support in the image of $V$. Set
$\omega=(J_a^\dagger\otimes I_F)\Omega(J_a\otimes I_F)$ and $T=A_G^\dagger\omega A_G$.
The splitter preserves total number and the amplifier preserves signal minus idler number, so the two compressions have finite support. We now have

$$ M_h^N(T)\ \le\ M_{h'}^e(\omega_Y)
 =M_{h'}^e(J_a^\dagger\Omega_{BC} J_a)
 \ \le\ Q(\Omega_B|\sigma_B). $$

For clarity, the hypotheses of these steps are as follows.

* The first bound is the filtered amplifier interpolation in [Z, (F.12)]. In that proof the amplifier gain is an arbitrary $G>1$, with reference energy along the path $\exp(t)(N+1)-1$ and measurement parameter $2+\exp(t)(h-2)$ for $0\le t\le\ln G$. Both endpoint parameters exceed one, so the entire path is admissible. The proof decomposes the finite joint input into vectors obtained by a finite receiver filter on the two-mode squeezed vacuum, using its positive Schmidt coefficients. The integrated derivative on p. 37 of [Z] is nonnegative by pointwise Cauchy–Schwarz. This step requires no restriction on the net gain $aG$.
* The last bound is [Z, (F.10)] with input thermal number $e>0$, output number $ae$, and $W=a(h'-1)=\phi(1-a)$. This is exactly the limiting allowed equality in the vacuum splitter lemma. Only this last splitter must be attenuating.

Combined with §2 this proves $Q(\Psi(V^\dagger\Omega V)|\sigma_Z)\le Q(\Omega_B|\sigma_B)$. Allow general positive trace-class $\Omega$ by cutting off the receiver in the photon basis and the environment on increasing photon sectors. The new marginal is bounded by the receiver compression of $\Omega_B$, hence its weighted norm cannot exceed the original one by positivity and commutation of the receiver cutoff with $\sigma_B$. Trace-norm convergence and lower semicontinuity of the nonnegative series defining the left side suffice. Equivalently take first the environment cutoff to infinity with fixed receiver cutoff, as in [Z, F.6].

## 4. Entropy and capacity

For precision, fix an arbitrary finite-energy block input $\rho$ and denote by $S_X,C_X$ the output entropy and negative log-reference expectation at $X=B,Z$, so $D_X=C_X-S_X$. All are finite by [P, Appendix B]. Repeat the block independently $m$ times. As in [Z, F.7], on each side let $R_X$ be the spectral typical projector of the actual state at $S_X$ and $T_X$ the spectral projector of the product reference at $C_X$, each with width $\epsilon$ in bits per block. Their probabilities tend to one by the law of large numbers, using the diagonal law in the reference basis for the latter.

Filter the repeated joint output on the receiver by $T_B R_B$ to get $\Omega$. Gentle measurement gives vanishing trace distance from the original, without assuming commuting projections. Its receiver marginal is at most $2^{-m(S_B-\epsilon)}T_B$. Consequently its $Q$ is at most $2^{m(D_B+2\epsilon)}$ by the lower spectral bound of the reference on $T_B$ and $\mathrm{Tr}\,\Omega\le1$. The state obtained by compression with the repeated isometry and applying the repeated complement is close to the repeated environmental output. The effect $T_ZR_ZT_Z$ succeeds with probability $1-o(1)$ on it and has reference expectation at most $2^{-m(D_Z-2\epsilon)}$ by the rank bound on $R_Z$. Weighted Cauchy–Schwarz, $|\mathrm{Tr}(UX)|^2\le Q(X|\sigma)\mathrm{Tr}(U\sigma)$ for effects $U$, and §3 imply
$$(1-o(1))^2\le 2^{m(D_B-D_Z+4\epsilon)}.$$
Taking limits gives $D_Z\le D_B$.

By [P, (B3)] coherent information is at most $nJ(N)+J'(N)(T_\rho-nN)$ with $T_\rho$ total photon number. Displacing the thermal product preserves coherent information and increases energy, so $J'(N)\ge0$. Thus the thermal product attains the constrained supremum. The coding and finite-input truncation arguments of [P, Appendix H, (H6)] identify the capacities with the corresponding suprema. When $B_\infty<1$, all large enough $N$ pass, giving the unconstrained assertion. For equality, hold $\tau$ fixed and take $v'$ increasing to $v$ from above $\tau-1$. Each smaller $v'$ passes strictly in the limit, and adding Gaussian displacement of variance $v-v'$ simulates the target. Data processing gives the upper bound by the continuous thermal-limit formulas below. The thermal lower bound holds directly. This step requires no continuity assumption on the unknown capacity.

## 5. Specializations

For amplification use $\tau=\kappa$, $v=(\kappa-1)(1+b)$ and $\delta=(\kappa-1)b$. With $d=1-1/\kappa$ the limiting test reads

$$ d+[2+2(1+\phi)b]d^2\le(\sqrt{1+b}-\sqrt b)^2. $$

Here $u\to b$ and $w/N\to\kappa-1$. Thus $Q=-\log_2 d-g(b)$. For additive noise put $\tau=1$, $v=\delta=\xi=\sigma^2$. The limiting test becomes

$$4\xi[1+2(1+\phi)\xi]\le1.$$

Now $u,w\sim\sqrt{\xi N}$ and the answer is $Q=-\log_2(\mathrm e\,\xi)$ by $g(x)=\log_2(\mathrm e x)+o(1)$. The two assertions address different channels using this same argument. Neither test is claimed necessary.
