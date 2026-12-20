# Changing transverse instability at fixed PXP orbit, residual and spectral measure

## Answer and scope

For the periodic chain and alternating seed in [PC-3548](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3548), the instability of a time-dependent variational principle (TDVP) trajectory has **no projection-independent explanatory value on its own**. At each even $L\ge 4$, on the same constrained Hilbert space with the same bare Hamiltonian, we exhibit a periodic TDVP orbit and smooth four-real-dimensional Hamiltonian TDVP manifolds with

* identical trajectories, clocks, tangent spaces and full time-dependent leakage vectors along the orbit,
* either a rotating transverse mode or a hyperbolic pair with any prescribed positive exponent,
* exactly the same true return and eigenstate weights.

This answers the question about a mechanism inferred from variational periodic trajectories without specifying a privileged projection. A fixed physically motivated manifold can still produce useful correlations. We do not say that its tangent dynamics are arbitrary once that manifold is fixed. We give the positive information that survives the test, including a quantitative link from the first harmonic to enhanced eigenstate weight, and a coherent decomposition of the revival error. No thermodynamic-limit persistence or general classification of initial states is assumed.

Take $\hbar=\Omega=1$. Times in the tables are in inverse flip-amplitude units. Write $s$ for the Néel seed and $H$ for the exact periodic PXP Hamiltonian. The variational principle used throughout is stationarity of the real action with Lagrangian $i\langle\psi|\dot\psi\rangle-\langle\psi|H|\psi\rangle$ on normalized rays. We use local normalized sections. Changes of phase give boundary terms.

## 1. A calculable periodic orbit

Resolve $H=H^++H^-$ into flips increasing and decreasing Hamming distance from $s$. Use the normalized forward-scattering approximation (FSA) basis $v_j\propto (H^+)^j s$ with positive amplitudes, $0\le j\le L$. Every layer is reached, for example by emptying the occupied sublattice and then filling the other one. Distinct layers are orthogonal. Write
$$
 H^+v_j=h_jv_{j+1},\quad H^-v_j=h_{j-1}v_{j-1}+d_j,
 \qquad b_j=\|d_j\|.
$$
Terms beyond the ends are zero. The $d_j$ are orthogonal to the FSA space and mutually orthogonal since each is supported on layer $j-1$. The projected Hamiltonian is the zero-diagonal Jacobi matrix $J$ with off-diagonal $h_j$.

Use the coherent sphere
$$
 \psi(\theta,\phi)=\sum_{j=0}^L e^{-ij\phi} c_jv_j,\quad
 c_j=\sqrt{\binom Lj}\cos^{L-j}(\theta/2)\sin^j(\theta/2).
$$
Its energy is $2\cos\phi\sum h_jc_j c_{j+1}$ and the Berry term is $L\sin^2(\theta/2)\dot\phi$. The meridian $\phi=\pi/2$ is an orbit with
$$
 v(\theta)=\dot\theta=\frac{4}{L\sin\theta}\sum_jh_jc_jc_{j+1},\qquad
 T=\int_0^{2\pi}\frac{d\theta}{v(\theta)},\qquad \omega=2\pi/T .
$$
Continue through the poles, or cancel $\cos(\theta/2)\sin(\theta/2)$ in every summand. The result is a strictly positive polynomial in the two squared half-angle functions, including at the endpoints. At $\theta=\pi$ the orbit reaches the translated seed, at $2\pi$ it returns with no phase since $L$ is even. This section is horizontal and has energy zero. The sphere has one autonomous Hamiltonian degree of freedom. The cycle has a unit multiplier along the flow and determinant one by symplecticity, so both base exponents are zero (a shear is possible).

Put $R=H\psi-i\dot\psi$, $\rho=\|R\|^2$, $I=\int_0^T\rho\,dt$. In the gauge with layer phases $(-i)^j$, let $g_j=h_{j-1}c_{j-1}-h_j c_{j+1}$. Then
$$
 \rho=\sum_j(g_j-v\partial_\theta c_j)^2+\sum_j b_j^2 c_j^2 .
$$
The first term is the error inside the linear FSA space, the second outside. Both are normal to the ray's variational tangent in the appropriate sense. In fact $R$ is complex orthogonal to $\psi$ and to the horizontal sphere tangent, since this is a complex projective curve and TDVP projects its complex tangent. Directly, $\sum c_j(g_j-vc'_j)=\sum c'_j(g_j-vc'_j)=0$ and the horizontal azimuthal tangent is proportional to $ic'_j$ in this gauge.

Importantly $I>0$. The first two forward couplings satisfy $h_0=\sqrt{L/2}$ and $h_1=\sqrt{L-2}$ by counting one and two removals from the initial sublattice. If $g=v c'$ held identically, comparison near zero in layers one and two would require $v(0)=2h_0/\sqrt L$ and $h_1=h_0\sqrt{2(L-1)/L}=\sqrt{L-1}$. This already fails inside FSA.

## 2. A transverse counterfactual with fixed first-order data

Use a smooth section of the sphere near the closed meridian extending the above phase. This is possible on a collar of a circle, for example by parallel transport in its normal coordinate. Extend $R$ there by the base TDVP residual in horizontal gauge. All these vectors are invariant under translation by two sites. Let $w$ be the normalized difference of the two legal single-excitation strings at sites 0 and 2. It is orthogonal to that invariant sector, as is $Hw$, and $\langle w|H|w\rangle=0$ by flip parity.

For fixed real $a,b$, add a complex coordinate $z$ and normalize
$$
 \Psi=\frac{\psi+zw+\frac12(az^2+b|z|^2)R}
 {\|\psi+zw+\frac12(az^2+b|z|^2)R\|}.
$$
Only a neighborhood of the orbit is required. At $z=0$ the tangent is the base tangent plus $w,iw$ on rays, for every choice of $a,b$. The pulled-back symplectic form is nondegenerate there by this direct sum and hence in a neighborhood. The same orbit solves the enlarged equations because the energy has no linear transverse term and the mixed symplectic blocks vanish there. The whole base is invariant. There are no linear transverse-to-base couplings since all terms involving a single $w$ vanish by symmetry.

For clarity, along the base solution the second-order transverse action has Lagrangian
$$
 \frac i2(\bar z\dot z-z\dot{\bar z})
 -\rho(t)\,[a\,\mathrm{Re}(z^2)+b|z|^2].
$$
Indeed the normalization correction multiplies a vanishing base Lagrangian and the $w$ energy vanishes. The contribution linear in the order-two displacement $\delta=\tfrac12(az^2+b|z|^2)R$ is $-2\mathrm{Re}\langle\delta|H\psi-i\dot\psi\rangle$ up to a total derivative. Thus $i\dot z=\rho(t)(a\bar z+bz)$. At $(a,b)=(0,k)$ the multiplier is $e^{-ikI}$ in the complex coordinate. At $(k,0)$ the two real multipliers are $e^{\pm k I}$, giving positive exponent $k I/T$ for $k>0$. The original quantum evolution and all leakage along the orbit are unchanged. This construction varies the curvature of the projection manifold without modifying the Hamiltonian, changing the orbit, adding a quantum ancilla or reparametrizing time.

At $L=32$, for example, $k=12$ gives $\lambda=1.72515$ versus $\omega=1.30605$ on the hyperbolic choice. The rotating choice gives zero exponent. Hence even a threshold on $\lambda/\omega$ can be crossed at unchanged exact observables. These are deliberately controlled variational alternatives. The point is the need for an additional physical prescription before attributing the signal to instability.

## 3. What actually constrains the revival and individual weights

Let $P_E$ denote the exact full energy projection, $p_E=\|P_Es\|^2$ and $A(t)=\langle s|e^{-iHt}|s\rangle$. It is real by bipartite symmetry. Differentiating $e^{iHt}\psi(t)$ gives
$$
 (e^{iET}-1)P_E s=i\int_0^T e^{iEt}P_E R(t)\,dt,\qquad
 2(1-A(T))=\left\|i\int_0^T e^{iHt}R(t)\,dt\right\|^2
 =4\sum_E p_E\sin^2(ET/2).
$$
Thus off resonance the individual weights are given by the squared norms of the phase-resolved integrals divided by $4\sin^2(ET/2)$. This does not determine weights exactly at resonance. A useful general bound is
$$
 \sum_{|\sin(ET/2)|\ge u} p_E \le \frac{(\int_0^T\|R\|dt)^2}{4u^2}.
$$
Norm bounds can be weak. The *coherent* residual can be small even with a substantial integrated norm.

For each harmonic take $q_m=T^{-1}\int_0^T e^{im\omega t}\psi(t)\,dt$. Integration by parts gives $(H-m\omega)q_m=T^{-1}\int e^{im\omega t}R(t)\,dt$. A nonzero normalized mode $u_m=q_m/\|q_m\|$ with residual norm $\eta=\|(H-m\omega)u_m\|$ has weight at least $1-\eta^2/\Delta^2$ in the open energy band of half-width $\Delta$. If $P$ projects there, Cauchy–Schwarz gives
$$
 \|Ps\|^2\ge (|\langle s|u_m\rangle|-\eta/\Delta)_+^2 .
$$
For an isolated single level this is a seed-weight bound for that level. For a dense band it controls only band weight. In the ideal closed Schrödinger orbit $q_m=P_{m\omega}s$, and both $\langle s|q_m\rangle$ and $|\langle s|u_m\rangle|^2$ give the same weight. We test their deviations rather than inferring a single eigenstate from a peak.

For more resolution also use
$$
 W_1=\sum_E p_E\,\mathrm{sinc}^2[4T(E-\omega)],\qquad
 \mathrm{sinc}\,x=\sin x/x.
$$
This eight-period triangular time window has its first zeros a distance $\omega/8$ from its center. Outside the band $(\omega/2,3\omega/2)$ its kernel is bounded by $(4\pi)^{-2}$, so the band carries at least $W_1-(4\pi)^{-2}$. This last bound uses exact-chain dynamics, not the variational approximation.

## 4. Quantitative comparison

Numbers below are finite-chain numerical results, with all checks and extra digits in [the output](check_output.txt). $t_*$ and $F_*$ are the numerically located revival peak in $[4.1,5.4]$ and its probability $|A(t_*)|^2$. The last column is the same test under projected Jacobi evolution. The coherent orbit itself would return with probability one at $T$. Every entry in the exact columns is shared by the rotating and hyperbolic projections of §2.

| $L$ | $T$ | $I$ | $\int\Vert R_{\rm out}\Vert^2dt$ | $t_*$ | $F_*$ | $A(T)$ | $W_1$ | $F_*^{J}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|10|4.80754|0.18147|0.10286|4.78558|0.86956|0.93148|0.15722|0.95173|
|12|4.80846|0.22854|0.15489|4.78609|0.84523|0.91812|0.14408|0.96103|
|16|4.80949|0.32221|0.25414|4.78621|0.79936|0.89232|0.12987|0.97161|
|20|4.81005|0.41503|0.35003|4.78620|0.75582|0.86715|0.11986|0.97763|
|24|4.81040|0.50742|0.44436|4.78620|0.71466|0.84270|0.10766|0.98152|
|28|4.81064|0.59959|0.53786|4.78620|0.67575|0.81894|0.09606|0.98425|
|32|4.81081|0.69161|0.63086|4.78620|0.63895|0.79585|0.08771|0.98627|

For an eigenstate diagnostic choose $E_*$ by largest seed weight within the first positive harmonic band. Resolve the subspace invariant under two-site shifts and reflection about an initially occupied site. In this sector these selected levels are simple numerically (nearest gaps in the output). Other sectors have no seed overlap. The enhancement is relative to the mean weight over the entire invariant block of dimension $D_+$, including dark states. For comparison the $L=24$ band contains 594 states of total weight 0.13846, so even against the *band* mean the enhancement exceeds 380. The last column tests the *vector* of the mode, with no fit to its target eigenvector.

| $L$ | $E_*$ | $\langle s,q_1\rangle$ | $\lvert\langle s,u_1\rangle\rvert^2$ | band mass | $p_{E_*}$ | $D_+p_{E_*}$ | $\Vert P_{E_*}u_1\Vert^2$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
|10|1.34351|0.19818|0.19144|0.19818|0.18569|4.46|0.97343|
|12|1.34188|0.18611|0.17901|0.18206|0.16799|7.90|0.94968|
|16|1.34002|0.16692|0.15946|0.16563|0.13689|25.60|0.88625|
|20|1.33918|0.15242|0.14486|0.14892|0.11130|98.06|0.81183|
|24|1.33874|0.14105|0.13351|0.13846|0.09043|420.05|0.73417|

The single-mode prediction overestimates the strongest line increasingly in this sample. It tracks the band much better. The residual-only band bound becomes vacuous by $L=20$. At $L=32$ the exact-chain $W_1$ still implies band weight above 0.081, but we report no individual weight there.

**Where does the deficit come from?** Split the vector in the second identity of §3 into $D_{\rm in},D_{\rm out}$ by propagating the two residual components with the *same exact* $e^{iHt}$. The table gives $-\langle s|D_j\rangle$, which add to $1-A(T)$, and also the norms. These are signed amplitude contributions, with no assumption that the evolved vectors remain orthogonal.

| $L$ | in deficit | out deficit | $\Vert D_{\rm in}\Vert$ | $\Vert D_{\rm out}\Vert$ | $2\mathrm{Re}\langle D_{\rm in},D_{\rm out}\rangle$ |
|---:|---:|---:|---:|---:|---:|
|10|0.022590|0.045928|0.220091|0.308409|−0.006519|
|24|0.007324|0.149980|0.136234|0.551246|−0.007824|
|32|0.005262|0.198889|0.121915|0.634127|−0.008679|

At $L=32$ the outside term accounts for 97.4% of this *amplitude deficit*. Neither this percentage nor a squared leakage integral is a probability of permanently escaping. The contrast with Jacobi evolution shows why a good collective clock can coexist with a poor estimate of return strength. The phase-resolved calculation is a diagnostic using the exact propagator, whereas the orbit and its Fourier vector use only the reduced trajectory.

## 5. Reproduction and numerical checks

The matrix is constructed by enumerating legal circular independent sets. For an orbit of size $m_i$, count the legal flips from one representative to orbit $j$, then multiply by $\sqrt{m_i/m_j}$. These are entries in the normalized orbit basis by group invariance. At $L=32$ this reduces 4,870,847 configurations to 154,378 basis vectors. There is no variational truncation in this step.

* [pxp.py](pxp.py) integrates the orbit using 2048 and 4096 subintervals and compares results. [verify.py](verify.py) diagonalizes the full invariant block through $L=24$, checks selected eigenpair residuals, compares with unreduced ED at $L=10$ and tests the energy-resolved residual identity there. The reported revival peak uses a 0.005 time grid and bounded refinement next to its largest grid sample. No global optimization outside that window is asserted.
* At every size we evaluate the seed spectral functional using Chebyshev moments of $H/L$ and interpolation at first-kind nodes. Odd moments vanish and $\mu_{2j}=2\|T_j(H/L)s\|^2-1$. The quadrature weights represent polynomial interpolation and may have signs. The amplitude and window are entire in scaled energy. On a Bernstein ellipse of parameter $3/2$ their moduli are bounded by $\exp(8TL\cdot5/12)$ for times up to $8T$, using the triangular Fourier representation for the squared sinc. The geometric Chebyshev tail, including aliasing, gives interpolation error at most $8\exp(8TL\cdot5/12)(3/2)^{-d}$ at degree $d$, in exact arithmetic. The base degree in the log makes this at most $8e^{-48}$. We add 128 degrees for a floating-point comparison and check against ED where available. These are numerical consistency checks, not interval arithmetic.
* [coherent.py](coherent.py) evaluates the two vector integrals separately via the Chebyshev–Bessel propagator, with Simpson integration for the vector coefficients. In layer gauge $G_{jj}=(-i)^j$, $K=G^\dagger iHG/L$ is real skew. The polynomials $i^r G^\dagger T_r(H/L)G$ start at $1,K$ and obey $P_{r+1}=2KP_r+P_{r-1}$, so Clenshaw summation uses real vectors. The calculation checks closure against an independent endpoint vector, doubles the time mesh, increases the expansion order and checks the amplitude against scalar spectral quadrature. It also checks the transverse energy Hessian at sample points for $L=10$. The multiplier formula is analytical.

## 6. Relation to previous work

[Richter, Urbina and Tomsovic](https://arxiv.org/abs/2205.02867) and [Evrard et al.](https://arxiv.org/abs/2401.06848) motivate the semiclassical question. We build on the FSA of [Turner et al.](https://arxiv.org/abs/1806.10933), the collective-spin viewpoint of [Choi et al.](https://arxiv.org/abs/1812.05561), the periodic TDVP picture of [Ho et al.](https://arxiv.org/abs/1807.01815), the leakage analysis of [Michailidis et al.](https://arxiv.org/abs/1905.08564) and the orbit/eigenstate correspondence of [Turner et al.](https://arxiv.org/abs/2006.13207). See also [Petrova et al.](https://arxiv.org/abs/2504.12472) on projected periodic orbits. We claim neither the discovery of the PXP orbit picture nor the first use of leakage or quasimodes. The test here holds even the full first-order variational data fixed while changing the exponent, and measures the coherent contributions to the bare-chain return at that same period.

Related Commons work on PC-324 includes [#117](https://github.com/OpenRSI-Foundation/physics-commons/issues/117) on early FSA leakage and QingyunQian's [#1187](https://github.com/OpenRSI-Foundation/physics-commons/issues/1187) and [#1777](https://github.com/OpenRSI-Foundation/physics-commons/issues/1777) on return bounds. [#469](https://github.com/OpenRSI-Foundation/physics-commons/issues/469) optimizes a finite tower on PC-352. Huai-Ming Yu's [#3780](https://github.com/OpenRSI-Foundation/physics-commons/issues/3780) studies a Hamiltonian deformation, and QingyunQian's [#4132](https://github.com/OpenRSI-Foundation/physics-commons/issues/4132) asks an open-chain thermodynamic question. Here the Hamiltonian stays undeformed and periodic, the seed is fixed, and the comparison changes only the TDVP embedding. We do not claim a new solution to those other problems.
