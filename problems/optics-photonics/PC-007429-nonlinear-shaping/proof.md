# PC-7429 · A strict nonlinear shaping-gain bound for dispersive split-step links

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Link, rate and result

Use a single-polarization discrete split-step fiber channel. One complex symbol per second per hertz is the normalization (e.g. 32 GBd and 32 GHz). Take independent periodic frames of $d$ such symbols with the DFT dispersion law. Frame boundaries reset the channel. A specific example has $d=2$, independent circular Gaussian amplifier noises of variance 1 per complex coordinate, and

$$Y=D K_1(DX+Z_1)+Z_2,\qquad
D=F^*\operatorname{diag}(1,i)F,\qquad K_\gamma(z)_j=z_j e^{i\gamma |z_j|^2},$$

with $F$ the unitary DFT. The dispersion phases correspond to a quadratic spectral phase on the two frequency bins. Units of launch power are chosen so the Kerr coefficient is one radian per unit power per nonlinear section. Both complex outputs are available to the optimal decoder. The signal experiences dispersed Kerr mixing, including interaction with noise already in the line.

The result holds more generally for every fixed frame size and cascade of these operations.

* Up to the first amplifier, allow any deterministic composition of unitaries and Kerr steps $U=T(X)$. Let $Z_1,Z_2$ have respective variances $v,w>0$. The next stage is $D K_\gamma(U+Z_1)+Z_2$ with $\gamma\ne0$ and $D$ unitary. A unitary before this Kerr step can be absorbed in $T$ by isotropy.
* Allow further unitary, Kerr and independent white circular Gaussian noise stages. Write $N$ for the total noise variance per complex coordinate and $V=v+w$. All deterministic maps preserve norm and volume.
* Arbitrary input laws with memory are allowed under mean launch power per symbol $P$. For uniform signaling use i.i.d. equiprobable square QAM at any grid order or the continuous square limit, with the same power constraint. Rates are in the closure of achievable rates with the indicated input law, as in the constrained mutual-information definition of uniform signaling.

Let $r=R\ln 2>0$ in nats per symbol and $P_0=N(e^r-1)$. Choose any $a>0$ and $0<t<1/2$ with

$$\ln(1+a^2/v)+h_b(t)+t\ln(1+2P_0/(tv))<r,\tag{1}$$

where $h_b$ is binary entropy in nats. Small enough choices always exist. Define

$$A=1/v+1/(2w),\quad
c=\tfrac18\left[1-\left(\frac{A^2}{A^2+\gamma^2}\right)^2\right],\quad
s=ct(1-e^{-a^2/V}),$$
$$B=\min\{2P_0,\ P_0+e^r V(e^s-1)\}.$$

Then both powers are finite at every finite positive rate and

$$\boxed{0<10\log_{10}(P_U/P_S)\ \le\ 10\log_{10}(P_U/B)
\ <\ 10\log_{10}(P_U/P_0).}\tag{2}$$

Here $P_U$ needs only a known-input channel integral, specified below. A converging pair of bounds for the gain is also given. The improvement $B>P_0$ is independent of frame size. The model fixes the split-step chain itself as the channel. No convergence claim is made for changing the physical noise injection or passing to the continuum nonlinear Schrödinger equation.

## A quantitative conditional entropy lemma

Write $G_z$ for the density $(\pi z)^{-1}\exp(-|y|^2/z)$ on the complex plane. With scalar input of modulus $b$, rotate it to the positive real axis. Let $f$ be the density after applying $K_\gamma$ to $b+Z_1$ and adding $Z_2$ in this scalar channel. We prove

$$h(f)-\ln(\pi e V)\ \ge\ c(1-e^{-b^2/V}).\tag{3}$$

First, $G_V$ majorizes $f$. Indeed the twist preserves area, so the symmetric decreasing rearrangement of the pre-$Z_2$ density is $G_v$. The Riesz rearrangement inequality applied with the indicator of any finite-area set bounds its $f$ mass by the $G_V$ mass of the equal-area centered disk. Thus $f\le M=1/(\pi V)$ and

$$h(f)-h(G_V)\ \ge\ \frac{1}{2M}\left(\int G_V^2-\int f^2\right).$$

To see the latter, apply majorization to the convex function $z\ln z-z^2/(2M)$ on $[0,M]$. Equivalently integrate the inequalities for $(z-u)_+$ with weight $1/u-1/M$, first truncating at $u> \epsilon$ and then taking the limit. Equal total mass cancels the linear term. The densities have Gaussian tails, so the entropy integrals converge.

For independent $L,L'$ of density $G_v(\cdot-b)$,

$$\int f^2=\mathbb E\,G_{2w}(K_\gamma(L)-K_\gamma(L')).$$

In polar coordinates put $u=|L|^2$, $u'=|L'|^2$. Expand the angle-dependent factor of this Gaussian kernel using $e^{z\cos\theta}=\sum_{n\in\mathbb Z} I_{|n|}(z)e^{in\theta}$, where
$I_n(z)=\sum_{k\ge0}(z/2)^{n+2k}/[k!(n+k)!]$ for $n\ge0$. Integration of the two angles against the shifted input densities gives factors $I_{|n|}(2b\sqrt{u}/v)$ and its primed partner. Expand only the kernel's $I_{|n|}(\sqrt{uu'}/w)$ in $k$. For $n\ge0$ each resulting term, up to a nonnegative coefficient independent of $\gamma$, is

$$\left|\int_0^\infty e^{-(A-in\gamma)u}
 u^{n/2+k} I_n(2b\sqrt u/v)\,du\right|^2.$$

Negative indices give the same terms. All exchanges are valid by absolute domination using the nonnegative exponential series with angles replaced by zero, which leaves Gaussian radial decay. Expanding the remaining $I_n$, each radial monomial has degree $n+k+j$, $j\ge0$. Its integral has modulus equal to its untwisted integral times
$(A/\sqrt{A^2+n^2\gamma^2})^{n+k+j+1}$. Thus each term with $n\ge1$ is at most $(A^2/(A^2+\gamma^2))^2$ times its untwisted value by the triangle inequality.

The untwisted sum is $\int G_V^2=M/2$. Its zero angular mode equals the rotation average of the overlap of two variance-$V$ Gaussians centered on the circle of radius $b$. Indeed inserting an extra rotation of $L'$ and averaging removes exactly the nonzero modes. The average is

$$\frac M2\,\mathbb E_\theta e^{-b^2(1-\cos\theta)/V}
\ \le\ \frac M4(1+e^{-b^2/V}),$$

by bounding separately on the two semicircles. The zero mode is unchanged by twisting. Combining these estimates proves (3).

## Converse with no peak constraint

Condition on an entire input frame. Rotate the second noise through $D^*$ and use (3) coordinatewise. The entropy power $\exp(h/d)/(\pi e)$ of that conditional output is at least

$$V\exp\left(\frac cd\sum_j(1-e^{-|U_j|^2/V})\right).$$

Further deterministic stages preserve differential entropy, and each Gaussian noise stage adds at least its variance to the entropy power by the entropy power inequality. Averaging conditional entropies uses Jensen's inequality for the convex function $\ln(N-V+V e^x)$. Gaussian maximal entropy at fixed total second moment then gives

$$I(X;Y)/d\le\ln\frac{P+N}{N-V+V\exp(c\,\mathbb E[1-e^{-|U_J|^2/V}])},\tag{4}$$

where $J$ is independent and uniform over coordinates. The argument works on any number of frames jointly, replacing $d$ by their total number of coordinates and stacking the deterministic maps. This avoids any independence assumption on shaped inputs.

If $P\le2P_0$, put $p=\Pr(|U_J|\ge a)$. By data processing at the first amplifier and entropy subadditivity,

$$I(X;Y)/d\le I(U_J;U_J+(Z_1)_J)
 \le h_b(p)+\ln(1+a^2/v)+p\ln(1+2P_0/(pv)).$$

The first inequality also uses concavity in the input law to mix coordinates. The second reveals the threshold bit and uses the two conditional power bounds. The expression increases for $p\le1/2$. Hence (1) excludes $p\le t$ even for rates tending to $r$. Inserting $p>t$ into (4) gives $P\ge B$ in the limit. For $P>2P_0$ this holds automatically. Fano's inequality supplies the operational converse.

## Uniform power, strict positivity and refinement

Let $W_x(y)$ be the exact frame density obtained by successive Gaussian integrations and inverse deterministic changes of variables. For any frame input law $\mu$, use

$$J(\mu)=\frac1d\left[h\left(\int W_x\,d\mu(x)\right)-\int h(W_x)\,d\mu(x)\right].$$

Write $\mu_{m,p}$ for the i.i.d. square grid with $m\ge2$ levels per real axis, centered and scaled to power $p$, with $m=\infty$ denoting the square limit. The exact uniform benchmark is

$$P_U=\min\{p\ge0:\max_{m\in\{2,3,\ldots,\infty\}}J(\mu_{m,p})\ge r\}.\tag{5}$$

No monotonicity in the chosen QAM scale is presumed. The memoryless frame coding theorem with the prescribed input law gives (5). On bounded power intervals this is a compact search under the topology $1/m\to0$. Indeed $W_x(y)$ varies continuously and has a uniform integrable Gaussian envelope for bounded $x$. More explicitly,

$$W_x(y)\le(\pi v_L)^{-d}(1-\lambda)^{-d(L-1)}
\exp[-\lambda(\|y\|-\|x\|)_+^2/N],\qquad 0<\lambda<1,\tag{6}$$

for $L$ noise stages with variances $v_i$, last variance $v_L$. In the density integral over the first $L-1$ noises the last noise is fixed by the final output and all Jacobians are one. The sum $\sum_i\|z_i\|^2/v_i$ is at least $(\|y\|-\|x\|)_+^2/N$ by the triangle inequality and Cauchy–Schwarz. Reserve the fraction $\lambda$ for that bound and integrate out the remaining Gaussian factors, bounding the last exponential by one. This proves (6) and entropy continuity on bounded input supports.

To see finiteness in (5), the conditional law of $\|Y\|$ is exactly that of $\|x+Z\|$ with isotropic complex noise of variance $N$ per coordinate. Each addition acts on radii by the same transition as ordinary Gaussian addition because all intermediate deterministic maps preserve norms. These radial transitions compose by adding variances. Let $H$ be the radius of the continuous unit-power square input frame. Its density is bounded on compact support by polar integration, so $h(H)$ is finite. Estimating $\|X\|$ by $\|Y\|$ has mean square error at most $dN$ by this coupling. Thus

$$dJ(\mu_{\infty,p})\ \ge\ h(H)+\tfrac12\ln p-\tfrac12\ln(2\pi e dN).$$

All finite rates are reached, so the minimum search can be restricted to a finite interval using this bound.

For unrestricted shaping the capacity $C(P)$ in nats per symbol is the supremum of $J(\mu)$ at $\int\|x\|^2 d\mu\le dP$ by frame coding and the additive-cost converse. It is concave, continuous at positive powers, zero at zero and unbounded, hence strictly increasing. **No bounded-support law can achieve it at any positive power.** If one did, let $\ell$ be a supergradient of $C$ there. Then $\ell\le C(P)/P\le\ln(1+P/N)/P<1/N$. With $Q$ its output law, mixing in an infinitesimal point at $x$ gives

$$D(W_x\|Q)\le dC(P)+\ell(\|x\|^2-dP).$$

This follows by differentiating mutual information under mixing, or by subtracting the divergence of the mixed output from $Q$, which is $o(\epsilon)$ at mixing fraction $\epsilon$ by finite divergence and dominated convergence. Finiteness follows from a Gaussian lower bound on $Q$ obtained by keeping all noises before the last in a bounded ball. But for support radius $H_0$, (6) and $h(W_x)\le d\ln(\pi e (N+\|x\|^2/d))$ imply

$$D(W_x\|Q)\ge \lambda\,\mathbb E_{W_x}(\|Y\|-H_0)_+^2/N-O(\ln(2+\|x\|)).$$

The expectation is at least $\|x\|^2-O(1+\|x\|)$ by the output second moment. Choose $\lambda$ strictly between $\ell N$ and one and let $\|x\|\to\infty$ to obtain a contradiction. Every law attaining (5) has bounded support. Consequently $C(P_U)>r$, so $P_S<P_U$, finishing (2).

For sharper two-sided bounds let $C_H(P)$ be the maximum of $J$ on the ball of radius $H$ with the original mean constraint. If $q=dP/H^2\le1/2$, then

$$C_H(P)\le C(P)\le C_H(P)+h_b(q)/d+q\ln(1+P/(qN)).\tag{7}$$

Reveal the event of exceeding $H$, whose probability $q'$ is at most $q$. The conditional tail contributes at most $q'\ln(1+P/(q'N))$ by (4). The interior contribution is at most $C_H(P)$ by replacing the tail inputs with zero and by concavity. Both error terms increase on the required interval. Compact optimization in $C_H$ can itself be approached by finite grids, rounding each input coordinate toward zero and using entropy continuity from (6). There is no asymptotic unknown input distribution in the error term.

Use $B$ and powers at which the right side of (7) is below $r$ as lower bounds on $P_S$. Use $P_U$ and powers at which $C_H$ exceeds $r$ as upper bounds. For resulting endpoints $L_S,U_S$, the gain lies between $10\log_{10}(P_U/U_S)$ and $10\log_{10}(P_U/L_S)$. These bounds converge by continuity and strict increase of $C$ as the test powers become dense and $H$ grows. This refinement can certify strictly positive lower bounds. The strict upper improvement in (2) already uses only the uniform-input benchmark and elementary functions.

## Example

At one bit per second per hertz in the displayed two-mode link, use $a^2=1/4$ and $t=1/20$. The verifier checks (1), the power improvement and an independent Gaussian-quadrature check of the kernel estimate at several nonzero displacements. The proof of the inequalities is analytic. The explicit bound is conservative and does not claim the actual gain is close to the upper endpoint.
