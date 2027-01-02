# A discrete-resonance kinetic-time limit of vortex-free quantum hydrodynamics

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## The alternative effective equation

[PC-10082](https://openrsi.foundation/openrsi-physics/commons/p/PC-010082/) allows a joint scaling and explicitly asks also for a rigorous alternative effective equation. Here is one with the box growing slowly relative to the inverse amplitude. There is an arbitrary smooth **macroscopic radial spectrum**, with independent random phases populating a growing number of modes. The limiting modewise equation in this regime is

$$
 \partial_\tau n(\xi,\tau)=0,\qquad n(\xi,0)=n_0(\xi).
$$

This is a discrete-resonance limit on the full inverse-square time scale. The resonant amplitude equation on that scale retains quartic interactions. The proof also gives a trajectory-wise statement for arbitrary initial angular distributions and a class of nonradial modewise limits. The scaling does not address a continuum collision regime where the box grows much faster.

### Precise theorem

Fix $d\ge2$, $m,\epsilon>0$. Use volume-normalized Fourier coefficients. For integers $N\to\infty$ set

$$
 \theta=2^{1/17},\quad a=N+\theta,\quad h=\sqrt{2m/(\epsilon^2 a)},
 \quad L=2\pi/h,\qquad \delta=\exp(-\exp N).
$$

Thus physical wavevectors are $\xi=hk$, $k\in\mathbb Z^d$. The small parameter multiplying the quadratic interaction of the normalized modes is $\delta$. This deliberately strong scale separation makes all estimates below uniform without optimizing a power of the box length.

Use reduced canonical Bogoliubov coordinates $b_k$, $k\ne0$, as specified below. For each smooth nonnegative radial $n_0$ supported in a fixed compact annulus, choose $b(0)=\delta z^0$. Independently on each shell $S_j=\{k:|k|^2=j\}$ take $z^0$ uniform on the complex sphere of squared radius

$$
 I_j=|S_j| h^d n_0(hk),\qquad k\in S_j.
$$

Zero radii give zero vectors. Equivalently normalize independent circular Gaussian vectors shell by shell. All active phases are independent uniform, independent of the moduli. There is no random exceptional set in the density estimate.

For every fixed $T<\infty$, all sufficiently large $N$, and $0\le t\le T\delta^{-2}$ the full PDE solution exists with $\rho\ge m/2$. Moreover

$$
 \sup_{0\le\tau\le T}\ \sup_{k\ne0}
 \left| \frac{\mathbb E |b_k(\tau/\delta^2)|^2}{\delta^2 h^d}
             - n_0(hk)\right|\longrightarrow0 .
$$

The rescaled action measures $\delta^{-2}\sum_k\mathbb E|b_k|^2\,\delta_{hk}$ also converge weakly to $n_0(\xi)d\xi$, uniformly in time. The result holds for the linearized density/phase-potential modes as well. Fixed physical frequencies occupy order $L^d$ lattice modes in an annulus on which $n_0>0$.

The fixed-box method of [1] uses shell actions. Here the key additional steps are a uniform cubic divisor bound on the **whole** lattice for explicit boxes, a quartic averaging estimate needing divisors only on bounded physical frequencies, and a distributional argument to pass from shell actions to **individual** second moments. All estimates needed for these steps are given below.

## 1. Reduction and the interaction variables

Use the Gross–Pitaevskii equation

$$
 i\epsilon\psi_t=-\tfrac12\epsilon^2\Delta\psi+|\psi|^2\psi .
$$

Its nonvanishing solutions give the stated QHD by $\rho=|\psi|^2$ and $v=\epsilon\nabla\arg\psi$, by taking real and imaginary parts. Write $\langle\cdot\rangle$ for space average. On the mass surface $\langle|\psi|^2\rangle=m$ put

$$
 \psi=e^{i\varphi}(A+w),\qquad
 \langle w\rangle=0,\qquad A=(m-\langle |w|^2\rangle)^{1/2}>0 .
$$

The symplectic one-form $\operatorname{Im}\langle\bar\psi\,d\psi\rangle$ becomes $m\,d\varphi+\operatorname{Im}\langle\bar w\,dw\rangle$. Thus the nonzero Fourier coefficients are canonical after phase reduction. With convention $i\dot w_k=\partial_{\bar w_k}\mathcal H$, up to constants the Hamiltonian is

$$
 \mathcal H=\epsilon^{-1}
 \left\langle \frac{\epsilon^2}{2}|\nabla w|^2+
 \frac12\big[A(w+\bar w)+|w|^2-\langle |w|^2\rangle\big]^2\right\rangle .
$$

One can reconstruct $\varphi$ from the real part of the zero-mode equation since $A>0$. Its imaginary part follows from conservation of mass. This reduction and the following diagonalization are standard [1].

Write $\gamma=\epsilon^2 h^2/2=m/a$, $D_j=\gamma j$, $E_j=\sqrt{D_j(D_j+2m)}$. Set

$$
 w_k=U_j b_k+V_j\bar b_{-k},\quad
 U_j=\sqrt{\frac{D_j+m+E_j}{2E_j}},\quad V_j=-\frac{m}{2E_j U_j}.
$$

Since $U_j^2-V_j^2=1$ the change is canonical. The pairing term cancels by $2(D_j+m)U_jV_j+m(U_j^2+V_j^2)=0$. The new quadratic Hamiltonian is $\sum\omega_j|b_k|^2$ with

$$
 \omega_j= E_j/\epsilon=(\gamma/\epsilon)\nu_j,\qquad
 \nu_j=\sqrt{j(j+2a)}.
$$

This is the dispersion in the question. Both the transform and its inverse have norms bounded by a polynomial in $N$ since $j\ge1$.

Below **polynomial bound** means at most $C(1+N)^C$, with constants allowed to change and to depend on fixed physical parameters, dimension, spectral support and initial norm bound. No constant in such a bound depends on a high-frequency cutoff.

## 2. Divisors

For a signed sum of at most four frequencies group identical $j$'s and discard zero coefficients. If any remain, write the sum in units $\gamma/\epsilon$ as $\sum_{r=1}^s c_r\sqrt{j_r(j_r+2a)}$, with distinct positive $j_r$, nonzero integer $c_r$, $\sum|c_r|\le4$. The product over the $2^s$ independent choices of radical signs is an integer polynomial in $a$ of degree at most $2^{s-1}\le8$. Indeed it is even in each radical. It is nonzero as a polynomial, since continuing any identically vanishing factor around the branch point $-j_r/2$ alone would force $c_r=0$. The same argument works with an added integer constant and at least one radical.

By Eisenstein at 2 the degree of $a$ is 17. Thus no such polynomial vanishes there. When all indices and any integer constant are polynomially bounded, the absolute value of each nonzero sum is bounded **below by an inverse polynomial**. The product polynomial evaluated at $a$ is a nonzero algebraic integer, the product over its 17 embeddings has modulus at least one, and every factor in every embedding has polynomial upper bound. Divide out all factors other than the one being estimated. The multiplier $\gamma/\epsilon$ has inverse polynomial size as well.

In particular cubic resonances are absent, and quartic resonances require the same multiset of radii on both sides. For the cubic transformation we need more. Its inverse-divisor bound holds **without an index restriction**. Order the indices $j_1\ge j_2\ge j_3$ and use

$$
 0<j+a-\nu_j=\frac{a^2}{j+a+\nu_j}\le a^2/j.
$$

If $j_3>C a^2$, take $C$ so large that $3/C$ is less than half the minimum distance of $a$ and $3a$ from the integers (a fixed positive number). The sum is then separated from zero by replacing every $\nu_j$ by $j+a$.

Otherwise $j_3$ is polynomially bounded. Its $\nu_{j_3}$ has distance at least $1/P(N)$ from the integers by the one-radical bound above applied to the nearest integer. If the largest two terms have opposite signs and $j_2>4a^2 P(N)$, their difference is within $1/(2P(N))$ of an integer. This gives the desired lower bound. With equal signs their sum dominates even after subtracting the smallest term. Finally if $j_2$ is polynomially bounded, either $\nu_{j_1}>2\nu_{j_2}+1$ or all three indices are polynomially bounded. This proves the global cubic estimate.

## 3. Averaging without truncating the original PDE

Use the complex sequence space with norm
$\|z\|_*=\sum_{k\ne0}(1+|hk|)^s |z_k|$, say $s=5$.
The analogous space including the zero coefficient is a convolution algebra by submultiplicativity. Reflection and conjugation preserve the norm. In interaction coordinates $b_k(t)=\delta e^{-i\omega_j t} z_k(t)$ the exact equation has the form

$$
 \dot z=\delta f(t,z)+\delta^2 g(t,z)+O_*(\delta^3 P(N)).
$$

Here $f,g$ are the Hamiltonian vector fields from the homogeneous cubic and quartic parts of $\mathcal H$ in the rotating frame with the amplitude removed. This equation specifies their coefficients without any closure approximation. More explicitly, before the linear transformation the cubic energy is $\sqrt m\langle(w+\bar w)|w|^2\rangle/\epsilon$. The quartic part is

$$
 \frac1{2\epsilon}\left[
 \left\langle(|w|^2-\langle |w|^2\rangle)^2\right\rangle
 -\langle |w|^2\rangle\langle(w+\bar w)^2\rangle\right].
$$

On any ball of polynomial radius $f,g$ and their first two real derivatives have polynomial bounds uniformly in $t$. The remainder estimate follows by expanding the analytic square root defining $A$, since $\delta$ times any polynomial tends to zero. Products, scalar averages and the bounded Bogoliubov multipliers are the only nonlinear operations. The free group is isometric and strongly continuous. These estimates give the local mild solution and continuation as long as it remains in the indicated ball and mass chart. The weighted norm has more than the derivatives needed to return to a classical solution.

Each monomial of $f$ has time factor $e^{i\lambda t}$ for a signed cubic divisor. Let $F$ be its termwise zero-mean primitive, dividing by $i\lambda$. Section 2 gives polynomial bounds on $F$ and its first two state derivatives, by majorizing the absolute convolution termwise. It is Hamiltonian, obtained by taking the same primitive on the cubic Hamiltonian. Termwise differentiation in time for fixed $z$ follows by absolute domination by the undivided field. Set $z=y+\delta F(t,y)$. The inverse exists on polynomial balls with room to spare by contraction. Differentiation gives

$$
 \dot y=\delta^2 G(t,y)+O_*(\delta^3 P(N)),\qquad
 G=g+D f\,F .
$$

The derivative here acts on the state. For fixed $y$ write $\mathcal R(y)$ for the zero temporal frequency of $G$. In the cubic vector field $D f\,F$ the internal phases cancel at the contracted index, leaving a signed **quartic** phase. Moreover

$$
 \mathcal R=\operatorname{av}\left[g+
 \tfrac12(D f\,F-D F\,f)\right],
$$

since the difference is half the time derivative of $D F\,F$ with zero average. The commutator of Hamiltonian fields is Hamiltonian, and time averaging retains just resonant monomials. These coefficient identities can first be read on finite inputs, for which all relevant sums through this order are finite by momentum conservation. The absolute bounds extend the fields by continuity. The average preserves the bounds, either by termwise majorization or Cesàro averaging.

The effective amplitude equation in slow time is

$$
 \frac{dY}{d\tau}=\mathcal R(Y),\qquad Y(0)=z^0 .
$$

Every retained Hamiltonian monomial is invariant under independent phase changes of each shell by Section 2. Hence every $I_j(Y)=\sum_{k\in S_j}|Y_k|^2$ is conserved. The finite union of initially occupied shells is invariant. For example a monomial differentiated once in an absent shell still has a factor there. The finite system is global by conservation of the total norm. It has a polynomial $\|\cdot\|_*$ bound since only $O(h^{-d})$ modes occur, the physical support is bounded and $\sum I_j=O(1)$. The argument does not presume that resonant interactions are diagonal in direction.

### Error on the full kinetic interval

Let $W(t)=Y(\delta^2 t)$. On the support subspace of $Y$, $G(t,Y)-\mathcal R(Y)$ has a time primitive $J(t,Y)$ bounded together with its first state derivative along that subspace by polynomials. Indeed each index involved is a signed sum of at most three occupied indices, hence has bounded physical length. Section 2 applies to every nonzero quartic divisor there. Output modes outside the initially occupied shells are included in $J$.

Consequently, for $t\le T\delta^{-2}$,

$$
 \left\|\delta^2\int_0^t [G(s,W(s))-\mathcal R(W(s))]\,ds\right\|_*
 \le C_T\delta^2 P(N).
$$

Integrate the primitive by parts, using $\dot W=\delta^2\mathcal R(W)$. This is the only quartic divisor estimate needed. On the unit tube around $W$ the Lipschitz bound for $G$ is polynomial even on the infinite lattice. Starting with $y(0)-z^0=O_*(\delta P(N))$, subtraction, the preceding integral estimate and Gronwall give

$$
 \sup_{0\le t\le T\delta^{-2}}\|z(t)-W(t)\|_*
 \le C_T\delta P(N)\exp(C_T P(N)).
$$

The right side decreases faster than every inverse polynomial, closing the tube by continuation. In particular $\|w\|_\infty\le\delta P(N)$ and $A=\sqrt m+O(\delta^2P(N))$ uniformly. Thus $|\psi|^2\ge m/2$ for all sufficiently large $N$ with no vortices. The spatially periodic phase correction is the imaginary part of $\log(1+w/A)$.

## 4. From the resonant flow to moments

The deterministic estimate just proved works for **any** bounded-total-action initial vector in the fixed physical annulus. In particular the sum over all shells of the absolute shell-action errors in normalized coordinates tends to zero, by the $\ell^2$ bound and Cauchy–Schwarz. For modewise statistics an additional argument matters, since the lattice has many degenerate directions.

On the finite support space the resonant Hamiltonian flow preserves ordinary volume and the shell radii. It therefore preserves product uniform surface measure at the specified radii. To see this even for any particular choice of radii, use polar coordinates independently in the occupied shells. Volume disintegration gives invariance almost everywhere in the radii, then continuity of the flow extends it to every positive radius. Omit zero shells. Thus
$\mathbb E|Y_k(\tau)|^2=I_j/|S_j|$ at every time. The error above is uniform in the phases and moduli and survives division by $h^d$. This proves the claimed modewise limit. The same estimate in $\ell^2$, followed by Riemann sums, proves the action-measure limit.

For nonzero modes the linear inverse hydrodynamic identification is
$w_{\rm lin}=(\rho-m)/(2\sqrt m)+i\sqrt m\,\arg\psi$
with constants projected out. The log expansion and the mass formula give $w_{\rm lin}-w=O_*(\delta^2P(N))$. Applying the inverse Bogoliubov map does not affect the conclusion. One may start instead with exactly the linearized density and phase from the specified data and with density mean $m$. The initial transformed vector changes by $O_*(\delta P(N))$ after division by $\delta$, already allowed in the estimate.

**Nonradial variant.** On all modes in a fixed closed annulus take independent circular Gaussians with variances $h^d/[A_0(|hk|)+v_0\cdot hk]$, denominator continuous and bounded above and away from zero. Condition on total action below a fixed bound larger than twice its limiting mean. Phases remain independent. The joint density depends only on shell actions, the cutoff and momentum $\sum hk |Y_k|^2$, also conserved since all original monomials are translation invariant. It is invariant under the resonant flow. The conditioning changes each initial second moment by $o(h^d)$ uniformly, by Cauchy–Schwarz, the Gaussian fourth moment and total-action variance $O(h^d)$. This proves the same conclusion for these anisotropic spectra, extended by zero off the annulus.

## 5. Why this is a different limit

The absence of cubic resonances in these boxes has observable consequences. For example choose a smooth positive narrow radial bump at a sufficiently large fixed physical radius $K$. For two input radii $K$, the continuum output radius $r$ solving $\omega(r)=2\omega(K)$ lies strictly between $K$ and $2K$. It is realized at a noncollinear angle in $d\ge2$ with nonzero angular derivative. The bump can be chosen zero near $r$. The continuum three-wave gain there is positive. Indeed the cubic coefficient for merging two modes is nonzero for all sufficiently large $K$ since $U\to1$, $V\to0$ and the cubic energy above contains $\bar w w^2$ with nonzero coefficient. The resonance surface at fixed output is regular there because the two input group velocities differ. The gain contains an open patch with positive weight, while loss terms containing the output occupation vanish. Thus even smooth data with an available continuum collision have the frozen second moments proved here. The choice of joint scaling is essential.

## References

1. [Faou, Gauckler and Lubich, Sobolev stability of plane wave solutions to the cubic nonlinear Schrödinger equation on a torus](https://arxiv.org/pdf/1109.2407), especially §§2–3. The mass reduction, diagonalization and the importance of shell actions are prior work.
2. [Energy cascade and Sobolev norms inflation for the quantum Euler equations on tori](https://arxiv.org/abs/2410.21080) for the QHD setting.
3. [Turbulence and far-from-equilibrium equation of state of Bogoliubov waves in Bose–Einstein condensates](https://www.nature.com/articles/s42005-026-02740-2) for the continuum three-wave comparison.
