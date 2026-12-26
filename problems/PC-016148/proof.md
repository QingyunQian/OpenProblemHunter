# A nonlinear quench for which the transient power disappears at point coupling

I give sufficient conditions for the limit in [Hsiang and Hu, Eq. (III.23)](https://arxiv.org/abs/2002.07694). The model has a thermal **incoming** field and a dressed preparation. Only the anharmonic term is turned on at time zero. The coupling to the massless field has already equilibrated in the harmonic problem. This avoids a sudden ultraviolet switch of the point coupling. I compare the actual power with the stationary power in the same prescription, so no finite bare velocity variance is assumed.

## Conditions

Use unit mass, a positive renormalized frequency $\omega_0$, and nonzero coupling $e$ to the point field in $3+1$ dimensions. In the conventional normalization $2\gamma=e^2/(4\pi)$. Write $r$ for the causal Green function of $\partial^2+2\gamma\partial+\omega_0^2$, with $r(0)=0,r'(0+)=1$. Both $r,r'$ decay exponentially, including at critical damping with a slightly smaller exponent. Use the stationary Gaussian harmonic coordinate $Q=r*e\phi_{\rm in}$, with the convolution from the infinite past. This specifies the initial oscillator data and correlations, including the initial slip convention. Take $0<\beta<\infty$.

Add a real bounded potential $V$ that is a finite trigonometric sum. Write $F=V'=\sum c_j e^{ik_j x}$ and set
$$
 M=\sum |c_j|,\quad L=\sum |c_j k_j|,\quad B=\sum |c_j k_j^2|.
$$
Assume $L\|r\|_1<1$. For instance $V=\lambda(1-\cos ax)$ works if $|\lambda| a^2\|r\|_1<1$. The total potential includes the harmonic well. This is an open interval of genuinely nonlinear couplings. No expansion in $\lambda$ is taken.

The harmonic input facts used below are
$$
i[Q(t),Q(s)]=r(t-s)\quad(t\ge s),\qquad
\int(1+|\nu|)\,d\mu_Q(\nu)<\infty
$$
where $\mu_Q$ is the unsymmetrized two-point spectral measure. Indeed its density in convention $d\nu/(2\pi)$ is
$$
\frac{4\gamma\nu}{1-e^{-\beta\nu}}\,
|\,\omega_0^2-\nu^2-2i\gamma\nu\,|^{-2}.
$$
This follows by the radial momentum integral of the massless thermal field and the harmonic transfer function. The antisymmetric spectral part is twice the imaginary part of the retarded transfer function. The positive frequency tail is $O(\nu^{-3})$, so the corresponding *second* absolute moment need not be finite.

## Stationary comparison and response

For starting time $a$ write $X_a=Q+Y_a$ where
$$
Y_a(t)=-\int_a^t r(t-v)F(Q(v)+Y_a(v))\,dv,\qquad t\ge a.
\tag{1}
$$
This is the exact Heisenberg equation in the harmonic interaction picture. Differentiating $U(v,a)^*Q(t)U(v,a)$ with the bounded perturbation $V(Q(v))$ gives the integrand by the scalar commutator. Equivalently one may use Weyl differentiation on the Gaussian field domain. All differences from $Q$ in (1) are bounded. Strong integrals of bounded, strongly continuous integrands suffice.

The derivative of $e^{ikX}$ in a bounded direction $Z$ is $ik\int_0^1 e^{ik(1-u)X}Z e^{ikuX}\,du$. Thus $F$ is operator Lipschitz with constant $L$, its derivative Lipschitz with constant $B$, including for unbounded self-adjoint arguments differing by bounded operators. Equation (1) is a contraction on bounded self-adjoint corrections in the supremum norm, also for $a=-\infty$. Denote this latter solution by a star. Translation covariance and uniqueness give stationarity in the incoming state. Pick $\delta>0$ with $L\int_0^\infty e^{\delta s}|r(s)|ds<1$ and $e^{\delta s}r'$ integrable. Subtract (1) for $a=0,*$. The missing history is bounded by $M\int_t^\infty|r(s)|ds$. Taking the exponentially weighted supremum first on finite intervals gives
$$
\|Y_0(t)-Y_*(t)\|+\|\dot Y_0(t)-\dot Y_*(t)\|\le C e^{-\delta t}.
\tag{2}
$$
For the derivative use $r'$ and $r(0)=0$ after the first estimate.

Write $R_a(t,s)=i[X_a(t),X_a(s)]$ for $t\ge s\ge a$. Restart the interaction-picture evolution at $s$ and conjugate the resulting identity by $U(s,a)$. The free part of this restarted commutator is scalar, giving
$$
R_a(t,s)=r(t-s)1-\int_s^t r(t-v)DF_{X_a(v)}[R_a(v,s)]\,dv .
\tag{3}
$$
For the star use the limit $a\to-\infty$: (2) shifted in time gives norm convergence of the corrections, and (3) gives norm convergence of bounded commutators, also identifying the limiting form commutator. The derivative in the first argument replaces $r$ by $r'$ on both sides of the formula, leaving $R_a$ inside the integral.

Uniformly in the starting point, $\|R_a\|\le\|r\|_\infty/(1-L\|r\|_1)$ and the first derivative is bounded. At lag $u\le1$, $R_a=O(u)$, hence $\partial_1 R_a-r'(u)1=O(u^2)$. Subtracting (3) uses $\|DF_0-DF_*\|\le BC e^{-\delta s}$ throughout $[s,t]$. The same contraction and then the derivative formula imply
$$
\|\partial_1 R_0(t,t-u)-\partial_1 R_*(t,t-u)\|
\le C e^{-\delta(t-u)}\min(u^2,1),\quad 0\le u\le t.
\tag{4}
$$
For the small-lag factor, the inhomogeneous term in the difference of (3) has an extra $R_*=O(v-s)$, giving an $O(u^3)$ difference before differentiation and $O(u^2)$ afterwards.

## Weighted memory including the preparation end

The symmetrized thermal point kernel away from zero is a constant times $\beta^{-2}\operatorname{csch}^2(\pi u/\beta)$, with a finite-part prescription at zero. This follows by summing the imaginary-time images of the inverse square kernel. Its absolute value is bounded by $C/u^2$ below one and $C e^{-2\pi u/\beta}$ above one. The difference in (4) has zero value and first jet at coincidence, so the subtracted integral is an ordinary integral, independent of the common contact prescription of order at most one. For $t>2$, split at $u=t/2$. The first interval contributes $O(e^{-\delta t/2})$, the second $O(e^{-\pi t/\beta})$, including pairs with $s$ close to zero. The missing stationary tail beyond $t$ is exponentially small by the uniform derivative bound.

## The causal contact term

The frequency subtraction in (III.22) leaves a delta kernel multiplying the mixed derivative of the symmetrized oscillator correlation. With identical time smearing of the velocity on both sides, the common $\langle\dot Q^2\rangle$ cancels. Products of the bounded $\dot Y$ terms converge by (2). One still needs to control the mixed terms: applying Schwarz with the unregularized $\dot Q$ would fail.

Here is the Gaussian estimate used for them. Realize the quasifree incoming state on vacuum Fock space, with doubled modes at finite temperature. For a smoothed $P_\epsilon(t)=\dot Q_\epsilon(t)$ let $\mathcal D$ be commutation with its annihilation part, keeping $t,\epsilon$ fixed. Then
$$
\langle P_\epsilon(t) Z\rangle=\langle\mathcal D Z\rangle,\qquad
\mathcal D Q(v)=\langle P_\epsilon(t)Q(v)\rangle\,1.
$$
The first identity follows by moving the annihilator to the right, the second by the CCR. For unit-mass nonnegative time mollifiers the last scalar is bounded by $\int|\nu|d\mu_Q$ uniformly in $t,v,\epsilon$, and converges uniformly as the smearing is removed by dominated convergence. The identities apply first to Weyl products. On (1) they follow by Picard iteration, using the displayed exponential derivative rule, or directly by commuting the annihilator through each iterate. Convergence of the bounded commutators follows from the contraction for the differentiated equation below and the Lipschitz bound on $DF$. For precision, the undifferentiated iterate error decays geometrically and the differentiated error obeys the same geometric recursion with a geometrically decreasing forcing. Passing to vacuum matrix elements therefore needs no uniform bound on $\|P_\epsilon\Omega\|$.

Specifically $Z_a=\mathcal D Y_a$ satisfies
$$
Z_a=-r*_a\big(DF_{X_a}[\mathcal DQ+Z_a]\big)
$$
where the subscript cuts off the convolution at $a$. Its norm is bounded uniformly by the same contraction. In the difference equation the omitted history costs an exponential tail and the change of $DF$ is $O(e^{-\delta v})$ by (2). Weighted contraction as above gives $\|Z_0(v)-Z_*(v)\|\le C e^{-\delta v}$ independently of the mollifier and the observation time. Replacing the outer kernel by $r'$ gives the same estimate for $\mathcal D(\dot Y_0-\dot Y_*)$. Uniform convergence of the driving scalar implies convergence of the differentiated solutions as $\epsilon\to0$. This controls both mixed terms by adjunction, also if the bounded velocity corrections are mollified on a shrinking interval. Thus the renormalized difference of the velocity contacts tends to zero exponentially.

Combining the estimates proves the required interchange for the transient part of the balance, with common ultraviolet subtractions made before taking separate limits. Nothing here proves finiteness of the two unsubtracted point powers separately. The result covers the stated dressed preparation and bounded Fourier anharmonicities. A bare factorized sudden switch and an unbounded quartic force require additional analysis. The conclusion concerns removal of transients, not a derivation of a frequency-by-frequency identity from one scalar balance.
