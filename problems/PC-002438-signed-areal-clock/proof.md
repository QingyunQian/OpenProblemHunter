# A sufficient criterion in a regulated inhomogeneous Gowdy sector

I use a reduced canonical quantization with two explicit inputs: a finite but arbitrary number of gravitational Fourier modes, and a smooth inverse-area prescription at a positive quantum scale. The field truncation below is classically consistent. The prescription through zero is a quantization choice, not a consequence of the unmodified Wheeler–DeWitt equation.

## Classical endpoint

In units $8\pi G=1$ take polarized Gowdy geometry
$$ds^2=e^{\lambda/2}t^{-1/2}(-dt^2+dx^2)+t(e^Pdy^2+e^{-P}dz^2)$$
with periodic coordinates and homogeneous massless scalar $\phi=\phi_0+p\log(t/t_0)$, $p\ne0$. Here $t$ is orbit area in chosen units. Use the reflection-even sector where $P$ is a finite cosine series including at least one nonzero wave number. Substitution into $R_{\mu\nu}=\partial_\mu\phi\partial_\nu\phi$ gives
$$P_{tt}+P_t/t-P_{xx}=0,\quad
\lambda_t=t(P_t^2+P_x^2)+2p^2/t,\qquad \lambda_x=2tP_tP_x.$$
The two reconstruction equations are compatible by the wave equation and periodic by reflection. No Fourier truncation of $\lambda$ is needed. Fix the additive reconstruction constant by $\lambda(t_0,0)=\lambda_0$. The reflection plane provides the marked point; fix the torus moduli and normalization of the Killing coordinates as boundary data. This is the reduced wave sector, not a quantization of those global moduli.

The curvature invariant is the four-dimensional Ricci scalar at the marked orbit,
$$K(t)=-p^2 t^{-3/2}e^{-\lambda(t,0)/2}.$$
Since $\lambda(t,0)\le\lambda_0$ for $t<t_0$, it diverges at zero. The normal curve at the reflection point is geodesic by reflection and Killing symmetry and reaches the endpoint in finite proper time by integrating a constant times $t^{-1/4}$. The example is not just an incomplete coordinate chart.

## Clock, generator and state space

Use orthonormal cosine functions $f_j$ on the circle, eigenvalues $j^2$, write $P=\sum q_j f_j$ and use momenta $\pi_j=t\,dq_j/dt$. Equivalently the reduced wave action is the integral of $t(P_t^2-P_x^2)/2$ in the chosen field normalization. Work at fixed scalar momentum, which decouples from these wave equations. The integrated translation constraint vanishes in the even sector. Parameterize this reduced system by the constraint
$$C=P_T+\tfrac12\sum_j [\pi_j^2/b(T)+b(T)j^2 q_j^2],\qquad b(T)=\sqrt{T^2+\ell^2}.$$
Here $T$ is signed oriented orbit area, taken to agree with $t$ on the positive incoming side, with incoming evolution toward decreasing $T$. The two orientations are included from the start in the clock line. Use $b$ as the quantum inverse-triad regularization in the reduced Hamiltonian and curvature reconstruction; $\ell>0$ can tend to zero with $\hbar$. For $T\gg\ell$ the coefficients differ from classical ones by relative $O(\ell^2/T^2)$. A scalar-only time-dependent phase is suppressed. Clock coverage means $P_T$ acts on the whole line, not two disconnected half-lines. The clock bracket is one. This is essential to the criterion.

On $L^2(\mathbb R^{N+1},dq)$ take Schrödinger momenta and Schwartz core. The constraint equation is $i\hbar\partial_T\Psi=H(T)\Psi$. The classical linear Hamiltonian matrix is continuous and bounded on any compact interval through zero. Its unique symplectic fundamental matrix lifts by the continuous metaplectic lift starting at identity to the unitary propagator; differentiation on Schwartz vectors gives the stated quadratic generator. Equivalently conjugation by this propagator on the kinematic time direct integral reduces the constraint to the line momentum, with domain the transported $H^1$ domain. This fixes the self-adjoint realization and excludes an extra matching matrix at zero. Physical inner product is the $L^2(dq)$ product of solutions at any one reading.

## Relational curvature and uniform tails

Use Heisenberg variables referred to $T=t_0$. At the marked point $P_x=0$. Put
$$L(T)=\lambda_0+\int_{t_0}^{T}\frac{(\sum f_j(0)\pi_j(s))^2+2p^2}{b(s)}\,ds,\qquad
\widehat K(T)=-p^2 b(T)^{-3/2}\exp[-L(T)/2].$$
This quantizes the reduced classical expression, replacing the same area factors throughout. The integral on Schwartz space is a real Weyl quadratic plus a scalar because each momentum evolves linearly. Its closure is self-adjoint by the quadratic-generator theorem (differentiate its own metaplectic one-parameter group). Use spectral calculus for the exponential and projections. Probabilities require no assumption that the exponential has a finite expectation.

On a compact interval $I$ including the initial slice and zero, the coefficients of $L$ are bounded by finite-dimensional ODE bounds and $b\ge\ell$. Consequently on Schwartz states
$$\sup_I\|L(T)\psi\|\le C_{I,N,\ell}(1+\sum_{j,k}\|Z_jZ_k\psi\|)$$
for unit vectors and canonical coordinates $Z=(q,\pi)$. For $R>p^2\ell^{-3/2}$ the spectral projection on $|K|>R$ requires $L<-2\log(R\ell^{3/2}/p^2)$. The desired probability is therefore uniformly at most
$$\frac{\sup_I\|L(T)\psi\|^2}{4\log^2(R\ell^{3/2}/p^2)}\longrightarrow0.$$
This applies uniformly to coherent Gaussian incoming packets with centers in a compact classical set, at least one excited inhomogeneous mode, and covariance eigenvalues between fixed positive multiples of $\hbar$ at fixed $\hbar$. Their fourth moments are uniformly bounded. These states follow the classical incoming waves away from zero in the semiclassical limit by continuous dependence of the linear flow and transport of covariance. No uniform limit as $\ell\to0$ or removal of the spatial cutoff is claimed.

## Check

Check a nonzero Fourier-mode symplectic evolution across the endpoint by reversible drift and kick steps at two resolutions.

## Regulator dependence and an improved Gaussian tail

The replacement $b(T)=\sqrt{T^2+\ell^2}$ is an input in **both** the constraint and curvature operator. Even at the classical level each regulated trajectory on a compact interval has finite $L$, hence finite $|K|\le p^2\ell^{-3/2}e^{-L/2}$. This is not a state-independent ceiling on curvature. The earlier probability bound uses Chebyshev. [Martín-Benito, Garay and Mena Marugán](https://arxiv.org/abs/0804.1098) already give singularity resolution in a hybrid loop/Fock quantization of linearly polarized Gowdy cosmology. The present finite-mode regulated model instead tests clock coverage, propagation on a single signed time line and tails of a particular relational observable. No derivation from their operator or claim of regulator independence is intended.

For the Gaussian family one can improve the tail at fixed cutoffs. Express $L$ in centered canonical variables $Z_i-\langle Z_i\rangle$ as a finite sum of ordered words of degree at most two, including the identity. Let $A$ bound the sum of absolute coefficients over the compact family and interval, and $D\ge1$ bound the absolute ordered two-point functions. Take $C=\max(1,AD)$. By the Gaussian pairing rule in the given operator order, each term of $L^{2m}$ has at most $(4m-1)!!$ pairings (odd moments vanish), each bounded by $D^{2m}$. Thus
$$
 \langle L^{2m}\rangle\le(4mC)^{2m}.
$$
This argument keeps operator order and uses Schwartz vectors in the domains of the powers. For $u=2\log(R/R_0)>0$, $R_0=p^2\ell^{-3/2}>0$, choose $m=\lfloor u/(8C)\rfloor$. Markov gives a bound of $4^{-m}$ for $|L|>u$ when $m\ge1$, and the trivial bound one suffices otherwise. In particular
$$
 \sup_{T\in I}\Pr(|K(T)|>R)\le\min\{1,4(R/R_0)^{-\log(4)/(4C)}\}.
$$
This is a power tail, with a cutoff- and state-family-dependent exponent. It neither proves finiteness of the curvature mean for every packet nor justifies removing the cutoffs.
