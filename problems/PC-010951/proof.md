# A recoil floor for localization-preserving dissipators

## Answer in a specified class

There is a nonempty class of translation-covariant dissipative jump models with exact DP real initial contrast loss and finite asymptotic free kinetic energy. Yet even optimal feedback in that class cannot cool a point mass to a stationary rms momentum below $\sqrt{\pi}\hbar/(2R_0)$ with Gaussian mass smearing of standard deviation $R_0$. A weaker bound survives a uniform absolute error in localization, without differentiating the error. The point-mass hypothesis on contrast loss is stronger than the macroscopic requirement of PC-10951. This distinction identifies an escape from the obstruction.

## What is held fixed

Let $p,q$ be physical momenta in three dimensions. Use a finite jump measure $W_p(dq)$ of uniformly bounded total rate, no extra force, and Hamiltonian $P^2/(2M)$. For a density take
$$ L_q=e^{iq\cdot X/\hbar}\sqrt{W_P(q)}. $$
A sum of channels with the same total momentum jump rates also works (each has a momentum multiplier after the shift is factored out). Momentum populations follow the classical jump process. Conjugation by translations changes $L_q$ by a scalar phase. The gain map is completely positive and bounded on trace class by the rate bound, and the loss anticommutator gives trace preservation. The free unitary group with this bounded Lindblad perturbation generates a CPTP semigroup $\Phi_t$.

For translated interferometer arms use $T_a=e^{-ia\cdot P/\hbar}$ and the complex fringe functional
$\operatorname{Tr}[T_a^\dagger\Phi_t(T_a\rho)]$.
At zero time this is one. Moving $T_a$ through the shift in each gain term shows that minus the real initial derivative is the momentum-population average of
$$ D_p(a)=\int [1-\cos(q\cdot a/\hbar)] W_p(dq). $$
This is an initial contrast experiment with recombination, not an assertion that arbitrary position matrix elements satisfy a closed equation at later times.

The reference measure is
$$ \nu(dq)=C |\widehat\mu(q)|^2 e^{-R_0^2 |q|^2/\hbar^2}\frac{d^3q}{|q|^2},\quad
\widehat\mu(q)=\sum_j m_j e^{iq\cdot r_j/\hbar}. $$
Here $r_j$ are fixed offsets for a rigid translation. For a point use $\widehat\mu=M$. $C$ is the positive DP prefactor in the chosen normalization (for the rate $G/\hbar$ times the Newton self-minus-cross integral, $C=G/(2\pi^2\hbar^2)$ by Fourier inversion). Write $D$ for the corresponding contrast rate and $m_j^\nu=\int |q|^j\nu(dq)$, abbreviated below as $b_j$. The bounds do not fit or tune $C$.

## Necessary heating and a floor

Assume $D_p(a)=D(a)$ for every displacement and almost every momentum, equivalently the contrast test for every preparation. One can start with a countable dense set of displacements and use continuity. The symmetrization of $W_p$ then equals $\nu$ off zero, since their difference has constant Fourier transform and hence is supported at zero. Discard null kicks. Positivity gives $W_p=(1+h_p)\nu$ where $h_p$ is odd in $q$ and $|h_p|\le1$.

Let $Y(t)=\mathbb E |P_t|^2$ and $B=\max_{|e|=1}\int |e\cdot q|\nu(dq)$. Direct evaluation gives
$$
Y' = b_2+2\mathbb E\int P_t\cdot q\, h_{P_t}(q)\nu(dq)
\ \ge\ b_2-2B\sqrt Y .
$$
Truncation is justified by the uniform second jump moment and Poisson domination on finite time intervals. At each fixed nonzero $p$ even the most favorable feedback can only choose the negative sign on the unfavorable half of each pair of opposite kicks. For the isotropic case the drift bound at fixed $p$ is attained by $h_p=-\mathrm{sgn}(p\cdot q)$. The rms bound need not be attained. The scalar comparison implies
$$ \liminf_{t\to\infty}Y(t)\ge [b_2/(2B)]^2.$$
Indeed below any strictly lower positive threshold the derivative is uniformly positive and the threshold cannot be crossed downwards. In particular at $Y\le[b_2/(4B)]^2$ the energy injection is at least $b_2/(4M)$, half the frictionless value. For a point $B=b_1/2$ and the radial law is proportional to $e^{-u^2}du$ with $u=R_0 |q|/\hbar$. The integrals of $u,u^2$ are $1/2,\sqrt\pi/4$, giving the claimed momentum and energy floor $\pi\hbar^2/(8MR_0^2)$. The latter is a nonrelativistic model prediction.

## A robust variant

Suppose instead $|D_p(a)-D(a)|\le\epsilon$ for all $a,p$ (units of inverse time). Write $w_j(p)$ for the corresponding absolute moments off zero. Average over centered Gaussian $a$ with component variance $s^2$. Sending $s$ to infinity yields $w_0(p)\le b_0+\epsilon$. For any $s>0$, using $1-e^{-x}\le x$ yields
$$ w_2(p)\ge L_s=\frac{2\hbar^2}{s^2}
\left[\int(1-e^{-s^2 |q|^2/(2\hbar^2)})\nu(dq)-\epsilon\right]_+ .$$
For the point measure the integral is $b_0[1-(1+s^2/(2R_0^2))^{-1/2}]$. For any stationary law of finite second moment the balance equation and Cauchy–Schwarz on the joint intensity give
$$ \mathbb E w_2\le 2\sqrt{(b_0+\epsilon)Y\,\mathbb E w_2},\qquad
Y\ge\frac{\sup_s L_s}{4(b_0+\epsilon)} .$$
Here the incoming and outgoing second moments in the stationary jump flux agree and are finite by bounded activity, so $|q|^2\le2(|p+q|^2+|p|^2)$ justifies the balance even without a uniform second jump moment assumption. This test still needs access to small separations. It cannot be inferred just from a plateau at very large separations.

## A model attaining finiteness

Take $h_p(q)=-\eta\tanh(p\cdot q/p_*^2)$ with $0<\eta<1$ and fixed momentum $p_*>0$. This preserves even rates at every momentum. The embedded walk has transition kernel $K$ with increments distributed as $(1+h_p)\nu/b_0$. It admits a unique stationary probability with exponential tails, and kinetic energy converges from every finite-energy preparation.

To see this take $V=e^{a|p|}$. Along any sequence with $|p|\to\infty$ and direction tending to $e$, the ratio $KV/V$ tends to
$$ b_0^{-1}\int e^{ae\cdot q}(1-\eta\,\mathrm{sgn}(e\cdot q))\,\nu(dq). $$
Dominated convergence uses $2e^{a|q|}$, and planes have zero measure. At $a=0$ the value is one. Its derivative is strictly negative uniformly on the unit sphere since the form factor is nonzero near zero. The quadratic remainder is uniform by Gaussian tails. Compactness thus gives $KV\le rV+b$ with $r<1$, and geometric contraction outside a ball. The density is positive almost everywhere (the form factor is analytic). Two steps dominate a constant times the convolution of two copies of the increment density truncated from above at one. This continuous strictly positive convolution has a positive minimum on each compact set. Thus balls are small, irreducibility holds and positivity also excludes a period. The geometric drift theorem gives convergence from each $p$ with finite stationary $V$ moment.

For clarity, a finite initial second moment suffices. Iteration gives $\mathbb E_p e^{a|P_n|}\le e^{a|p|}+b/(1-r)$. Hence the positive excess $(|P_n|-|p|)_+$ has uniformly exponentially bounded tails. This yields convergence of second moments at each fixed $p$ and a bound $2|p|^2+\mathrm{const}$ for integration over initial data. Poissonizing at constant rate $b_0$ preserves the limit.

This constructs a rigid-body center-of-mass family including interference of all fixed constituents. It leaves internal dynamics, experimental radiation, and simultaneous damping and cryogenic constraints unresolved. A colored bath, a separate friction generator, or localization required only for massive aggregates can lie outside the inequalities. In particular finite limiting energy alone provides no low-temperature compatibility test.
