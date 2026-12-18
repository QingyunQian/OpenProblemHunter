# A double scaling construction with a momentum-record environment

I give one explicit environment and continuum limit. The choice of decoherence channel and a compensating interaction matter. A fixed bare Hamiltonian with only a change of Planck parameter need not give reciprocal forces.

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
