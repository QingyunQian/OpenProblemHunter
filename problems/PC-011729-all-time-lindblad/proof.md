# Uniform semiclassical correspondence and both iterated limits

Here is one sufficient class with nonlinear Hamiltonian and explicit parameters. Write $z=(q,p)$, $J(q,p)=(p,-q)$ and use $\hbar=h$. Take
$$
H(z)=\omega |z|^2/2+V(z),\qquad V=\sum_k v_k e^{ik\cdot z},\qquad L=\sum_k |v_k||k|^2<\gamma.
$$
The real potential is a finite Fourier sum with arbitrary real frequencies, $\omega,\gamma>0$. Use per mode the two jumps
$$
\ell_\pm=\sqrt{(D/h\pm\gamma)/2}\,(q_j\pm i p_j),
\qquad D>0,\quad 0<h<D/\gamma .
$$
This is a diffusion scaling of linear Lindblad noise in the convention of the question. The square-root factors are **not** divided by another $\sqrt h$ inside the symbols. Keep the outer $1/h$ in the generator. Use bounded smooth observables with all derivatives bounded (the usual order-zero test class), initial Wigner convergence on compact smooth tests to a probability density, and the question's stationary-state assumption.

Let $T_h(t)$ be the Heisenberg semigroup and $P_t$ the classical backward semigroup with generator
$$
G b=(\omega Jz-\gamma z+J\nabla V)\cdot\nabla b+(D/2)\Delta b .
$$
Then, with a constant independent of time and small $h$,
$$
\sup_{t\ge0}\|T_h(t)\operatorname{Op}_h(a)-\operatorname{Op}_h(P_t a)\|\le C_a h^2 .
$$
Moreover the expectations from the stated initial data converge uniformly for all times, and both iterated limits equal $\mu_0(a)$. The initial-data term need not have a polynomial rate.

## 1. Integrable derivative bounds

The quadratic and linear-jump part acts exactly by the corresponding Ornstein–Uhlenbeck evolution on Weyl symbols. For a jump $c(q+ip)$ the drift on a coordinate is $-c^2 z$ in that plane and the second-order coefficient is $hc^2/2$. Conjugating the jump reverses only the drift. These follow by applying $([L^*,B]L+L^*[B,L])/(2h)$ and using the canonical commutators. The sum gives the displayed generator for $V=0$.

For the classical stochastic flow driven by the same additive Brownian noise, derivative transport has norm at most $e^{-\alpha t}$, $\alpha=\gamma-L>0$, by the symmetric drift derivative bound. For the $j$th variation, $j\ge2$, the homogeneous propagator obeys the same estimate. Its forcing is a sum of bounded higher derivatives of the drift times products of at least two lower variations. Induction and convolution of $e^{-\alpha t}$ with $e^{-2\alpha t}$ give $C_j e^{-\alpha t}$ for every positive order. Consequently
$$
\|\nabla^j P_t a\|_\infty\le C_{a,j} e^{-\alpha t}\quad (j\ge1).
$$
Synchronous coupling to a stationary start gives pointwise convergence of $P_ta$ to $\mu_0(a)$ by bounded convergence, with no moment assumption on the test initial law.

## 2. Uniform operator comparison

The exact contribution of a Fourier term to the quantum backward symbol is
$$
i v_k e^{ik\cdot z}
\frac{b(z+hJk/2)-b(z-hJk/2)}{h}.
$$
Subtracting the classical derivative leaves a third-derivative integral times $h^2$. Apply this at $b=P_s a$. Every fixed number of symbol derivatives of the residual is bounded by $C h^2 e^{-\alpha s}$ by Step 1, including derivative zero. The uniform semiclassical Calderón–Vaillancourt bound gives this same operator-norm estimate. Variation of constants, with contractive quantum evolution on the residual, integrates it to $C h^2/\alpha$.

For clarity about unbounded drift, this step can be done entirely in the weak operator topology. Write $U_t$ for the unperturbed quantum Gaussian semigroup. For $b_s=P_s a$, differentiate $U_{t-s}\operatorname{Op}_h(b_s)$ by the explicit classical Gaussian convolution followed by linear drift on the symbol. Pair first with Schwartz vectors, so all polynomial growth from differentiating the drift is integrable. The uncancelled symbol is just $J\nabla V\cdot\nabla b_s$, bounded with bounded derivatives. This gives the integrated inhomogeneous free equation by density. Replacing that term by the bounded fixed-$h$ commutator with $\operatorname{Op}_h(V)$ minus the residual, the ordinary bounded-perturbation series on the trace-class predual gives the asserted variation of constants.

Let $\nu_h$ be the Husimi probability of the initial state. Its integral against $b$ is the Wigner expectation of $e^{h\Delta/4} b$ by Gaussian coherent-state smoothing. The difference from the Weyl expectation is $O(h)$ uniformly over $b=P_t a$ by the derivative bounds and the same operator theorem. Thus $\nu_h$ converges weakly to the given initial law, since compact-test convergence has a probability limit. The class $\{P_ta\}$ has uniformly bounded sup and Lipschitz norms. Bounded-Lipschitz convergence now gives the required uniform-in-time expectation limit.

## 3. Actual relaxation at fixed quantum parameter

Define $[B]$ as the Lipschitz seminorm in operator norm of translating $B$ by phase-space displacements, with Euclidean displacement distance. It is finite for our initial observable by the symbol bound. The Gaussian evolution contracts this seminorm by $e^{-\gamma t}$ by displacement covariance with the damped rotation.

For the pure potential subflow $C_t$, translating its equation by a displacement $y$ replaces the potential by $V(\cdot+y)$. The difference of the propagated observables is bounded by the initial translated difference plus the integral of
$$
h^{-1}\|[\operatorname{Op}_h(V(\cdot+y)-V), C_s B]\|\le L |y|[C_s B].
$$
Indeed a Fourier unitary conjugates by displacement of length $h|k|$ and its coefficient changes by at most $|v_k|\,|k|\,|y|$. At fixed $h$ finiteness on bounded intervals follows first by bounding the commutator by twice the product of norms using the translated potential difference. Gronwall gives the factor $e^{Lt}$. Product splitting with the Gaussian flow thus gives
$$
[T_h(t)B]\le e^{-\alpha t}[B].
$$
The product formula holds strongly on the trace class by bounded perturbation and the seminorm is lower semicontinuous under the dual weak-star limit.

Every weak-star cluster point as $t\to\infty$ commutes with every Weyl displacement, hence is scalar by irreducibility. Its scalar equals the expectation in the stationary normal state by invariance. Compactness of the bounded operator ball in this topology therefore proves convergence against every initial density matrix. This step avoids inferring relaxation from uniqueness alone. Taking time to infinity in the uniform expectation bound now gives convergence of the stationary expectations as well as the reverse iterated limit.

## Example and limits

With $\omega=\gamma=D=1$ one may take $V(q)=\cos(2q)/8$ in one dimension, giving $L=1/2$. The calculation below the theorem does not require closing a hierarchy of moments. The script checks the parameter conversion, centered-difference coefficients and the derivative decay margin. The result supplies sufficient conditions with fixed positive diffusion. It does not address small-noise metastability or the sharp threshold for subelliptic diffusion.
