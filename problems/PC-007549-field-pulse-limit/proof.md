# An engineered momentum-record environment for two fields

**Partial result.** A repeated momentum measurement with re-preparation realizes reciprocal scalar forces and the local Gaussian history weight. In the iterated time, ultraviolet and volume limits I construct a completely positive channel on the hybrid Schwartz Weyl algebra. The packet scale cancels from the instrument. The noise strength is independently chosen.

In the measurement and feedback framework of [Tilloy](https://arxiv.org/abs/2403.19748), the Gaussian readout drives the classical record and the latter drives the quantum Hamiltonian. I specialize this mechanism to a compensated scalar collision and analyze its smeared limit. Here the ratio $E_f$ only controls a packet width. It disappears from the observable instrument, so this does not derive a diffusion constant from the ratio. The choice of decoherence channel and a compensating interaction matter. A fixed bare Hamiltonian with only a change of Planck parameter need not give reciprocal forces.

## Two quantum fields before taking the limit

Use a periodic box with a real orthonormal Fourier cutoff. Each mode has field pairs $(Q,P)$ and $(\varphi,\pi)$ with commutators $i\epsilon$ and $i$, respectively. Free evolution uses the corresponding Planck parameters. Write $K_c=-\Delta+m_c^2$ and $K_q=-\Delta+m_q^2$ with positive masses and $0<g^2<m_c^2m_q^2$. At times separated by $h$ the environment has classical records $(q,p)$, realizable by orthogonal pointer registers. It prepares a product minimum-uncertainty packet of the first field with these means, momentum variance $Dh$ per mode and position variance $\epsilon^2/(4Dh)$, $D>0$. Set $\epsilon=E_f h$. Both variances vanish. Use the following quantum collision between decoherences.

1. Apply
$$U=\exp\{-ih[(Q-q)\cdot(K_c q+g\varphi)/\epsilon+g q\cdot\varphi]\}.$$
2. Read the momentum of the first field into the environment, calling it $p'$. Set $q'=q+h p'$ and reprepare at $(q',p')$. Apply free quantum evolution for the second field for time $h$.

This is a measure-and-prepare decoherence model with classical feedback. It uses the recorded center to subtract a singular mean phase. The free first-field drift is implemented on the packet centers by the environment. The pulse contains a genuine quantum bilinear coupling. Dropping the inverse $\epsilon$ enhancement would give an order $\epsilon$ classical force per unit time, whereas enhancing an uncompensated $Q\varphi$ would give a divergent mean quantum force. This explains why just specifying the ratio of the two small parameters is insufficient.

## Instrument and paths

For $n$ real modes, Fourier translation gives the conditional Kraus density, up to a scalar phase,
$$M_{p'}=e^{-ihH_q}e^{-ihgq\cdot\varphi}(2\pi Dh)^{-n/4}
\exp[-\|p'-p+h(K_cq+g\varphi)\|^2/(4Dh)].$$
The packet is centered at $q$ so there is no residual translation phase depending on $\varphi$. Spectral integration gives $\int M^\dagger M\,dp'=I$. Transport the operator density by $M\rho M^\dagger$ and the deterministic position update. Its trace is the probability density and division by that trace gives the state conditional on the current configuration (average all paths reaching it). Each step works unchanged with an identity ancilla.

On the two quantum paths put $\bar\varphi=(\varphi_++\varphi_-)/2$, $\delta\varphi=\varphi_+-\varphi_-$. Completing the two squares gives, besides the ordinary difference of quantum actions including $-gq\varphi$, the real exponent
$$-\int d^{d+1}x\left[
{((\Box+m_c^2)q+g\bar\varphi)^2\over2D}
+{g^2(\delta\varphi)^2\over8D}\right].$$
Here $\Box=\partial_t^2-\Delta$. This is the local Gaussian Oppenheim–Weller-Davies form with one classical history and two quantum histories. The definition is the time-sliced instrument with fixed initial data, not a pointwise square of white noise. The change from kicks to the second difference has field-independent Jacobian. Scalar constant $D$, local coupling and no dissipative preferred-frame term give the Lorentz scalar bulk expression in Minkowski space. Initial data and the regulator select a slicing. Colored or spatially smoothed kernels generally change this covariance statement.

Equivalently the finite-mode limiting equation for the operator density is
$$\partial_t\rho=-i[H_q+gq\cdot\varphi,\rho]-p\cdot\partial_q\rho+
\partial_p\cdot(K_cq\rho+g\{\varphi,\rho\}/2)
+(D/2)\Delta_p\rho-{g^2\over8D}\sum_j[\varphi_j,[\varphi_j,\rho]].$$
In particular the conditional mean momentum drift contains $-g\langle\varphi\rangle$. Complete positivity follows from the instrument. The diffusion and decoherence coefficients multiply to $g^2/16$ in these conventions.

## Control and continuum meaning

In a quantum Wigner transform the two real factors give an ordinary momentum kick of variance $Dh$ about $-h(K_cq+g\varphi)$ and an independent quantum momentum convolution of variance $g^2h/(4D)$. This follows by Fourier transforming the difference-coordinate Gaussian. The mean quantum kick is $-hgq$. Free quadratic transport is exact. Thus characteristic functions undergo a linear update with matrix $I+hA+O(h^2)$ and noise covariance $hB+O(h^2)$, where $A$ is the coupled Klein–Gordon drift and $B$ has only those two momentum entries. At fixed cutoff the matrix powers converge to $e^{tA}$ and the covariance sums to $\int_0^t e^{sA}Be^{sA^t}ds$. This argument on Weyl characteristics does not assume a positive quantum Wigner function.

Take the time limit first. Different spatial modes evolve independently as channels, so every fixed cylinder marginal is already consistent under further cutoff enlargement. For smooth test functions the drifts have at most polynomial growth in momentum on bounded time intervals, by diagonalizing the positive two-by-two mass matrix. The noise sums converge against rapidly decreasing tests. For example start in centered Gaussian data of polynomially bounded covariance. The limiting characteristic functional defines distribution-valued classical data and a quantum Weyl state. Positivity of every finite matrix of smeared observables, including ancillas, passes to the limit by continuity. Conditional states can equivalently be specified on a countable dense family of smeared observables by disintegrating the joint Gaussian state. The box may be removed for translation-invariant massive vacuum initial quantum data and zero classical data by the corresponding convergent smeared Fourier integrals. This is algebraic continuum control, without a claim of finite unsmeared heating density or a trace-class density matrix for infinitely many white-noise-driven modes. A finite physical ultraviolet cutoff is needed for such heating predictions.

The check compares the finite-step characteristic covariance with successively refined steps in a coupled mode and verifies the real path identity.

## Smeared limit and dilation

Use real Schwartz test columns in the order $(q,\varphi,p,\pi)$, with Fourier measure $dk/(2\pi)^d$ and the usual reality condition. Define
$$M=\begin{pmatrix}m_c^2&g\\g&m_q^2\end{pmatrix},\quad
A=\begin{pmatrix}0&I\\-(|k|^2I+M)&0\end{pmatrix},\quad
\Omega=\begin{pmatrix}0&J\\-J&0\end{pmatrix},\quad J=\mathrm{diag}(0,1).$$
Write $S_t=e^{tA}$, $B=\mathrm{diag}(0,0,D,g^2/(4D))$ and $Y_t=\int_0^t S_s B S_s^T ds$. In each eigendirection of $M$ the oscillator matrix has entries $\cos(\omega t),\sin(\omega t)/\omega,-\omega\sin(\omega t),\cos(\omega t)$ with $\omega^2=|k|^2+\lambda$, $\lambda>0$. Every fixed momentum derivative grows at most polynomially uniformly on $[0,T]$, so $X=S_t^T$ preserves the test space. In particular $\|S_t\|\le C_T(1+|k|)$ and $\|Y_t\|\le C_T(1+|k|)^2$.

Periodize the real-space tests on a cube of side $L$. Their coefficients against normalized plane waves are $L^{-d/2}\hat f(2\pi n/L)$. Thus noise pairings are sums with weight $L^{-d}$. For $|\hat f|,|\hat u|\le C_N(1+|k|)^{-N}$, the absolute tail above $\Lambda\ge2$ is at most
$$ C'_{N,T}(1+\Lambda)^{d+2-2N},\qquad 2N>d+2.$$
Indeed, a dyadic shell of radius $R$ contains at most $C_d(LR)^d$ lattice points for $L\ge1$. The integral has the same estimate. Take time steps to zero for a finite list of modes as above, then remove the cutoff at each $L$, then use compact Riemann sums followed by the uniform tail. For zero initial classical data and quantum massive vacuum the transported covariance is $S_t V_0 S_t^T$ with $V_0=\mathrm{diag}(0,1/(2\omega_q),0,\omega_q/2)$, $\omega_q^2=|k|^2+m_q^2$. Use $d+3-2N$ instead. The resulting Gaussian characteristic exponent converges on each test, and Weyl multiplication gives convergence on finite products by the same symplectic pairings. This is convergence of expectation values.

For the Weyl convention $W(f)W(u)=e^{-i\Omega(f,u)/2}W(f+u)$ consider
$$\Phi_t(W(f))=e^{-Y_t(f,f)/2}W(Xf).$$
Here matrix kernels denote integrated pairings. The generator inequality follows because the only nonzero block of $B-i(A\Omega+\Omega A^T)/2$ is
$$\begin{pmatrix}D&ig/2\\-ig/2&g^2/(4D)\end{pmatrix}\succeq0.$$
Conjugate by $S_s$ and integrate to obtain $Y_t+iR/2\succeq0$ where $R=\Omega-X^T\Omega X$. This makes $e^{-Y_t(f,f)/2}$ a state on the Weyl algebra of the possibly degenerate form $R$. Indeed the Gram kernel for $W_R(f_i)^*W_R(f_j)$ is a positive diagonal rescaling of the entrywise exponential of $(Y_t+iR/2)(f_i,f_j)$, positive by the Schur product theorem and the power series. The normalized positive functional gives a representation by unitaries via its cyclic construction. Now $W(f)\mapsto W(Xf)\otimes W_R(f)$ respects multiplication and involution, hence extends by universality. Slicing with that state is unital and completely positive at every matrix level. The integrated covariance composition rule gives the semigroup property. No norm convergence of differently smeared Weyl operators is used.
