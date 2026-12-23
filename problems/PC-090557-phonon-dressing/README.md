# A kinetic-time removal of the local Gaussian mass term

For the actual inhomogeneous deterministic evolution of [PC-90557](https://github.com/OpenRSI-Foundation/physics-commons/issues/4116), we reduce the convergence problem to a single integrated correlation with a Wick-subtracted force, with error $O(\lambda)$ uniformly on each bounded macroscopic time interval. The subtraction uses an explicitly known harmonic covariance. No assumed moment closure for the nonlinear solution is needed. The target collision operator itself is not derived here. See [Spohn](https://arxiv.org/abs/math-ph/0505025) for the kinetic program.

Write $\varepsilon=\lambda^2$, $\Omega=\omega(D)$, and $J_\varepsilon$ for the midpoint operator of the question. Take real tests and extend by linearity. With inner product linear in the second slot set

$$
 v_x(s)=\mathbb E(q_x^{\rm free}(s))^2,\quad
 B_s=(\Omega^2+3\lambda\operatorname{diag}v(s))^{1/2},\quad
 \varphi_s=(B_s^{1/2}q_s+i B_s^{-1/2}p_s)/\sqrt2.
$$

The free motion uses the same initial law without quartic interaction. For $t=\tau/\varepsilon$ write

$$
 J_s(r,k)=J(r+(\tau-\varepsilon s)\nabla\omega(k)/(2\pi),k),\qquad
 Q_s=(J_s)_\varepsilon,\qquad R_s=q_s^3-3v(s)q_s
$$

with pointwise products. Then for $0\le\tau\le T$,

$$
 \langle J,W_\varepsilon(\tau)\rangle
 =\int J_0(r,k)a(r,k)^2\,dr\,dk
 +\sqrt2\lambda\varepsilon^3\int_0^t
 \operatorname{Im}\mathbb E\langle\varphi_s,Q_s B_s^{-1/2} R_s\rangle\,ds
 +O_{a,J,T}(\lambda). \tag{1}
$$

In particular the entire linear comparison evolution with squared frequency $\Omega^2+3\lambda\operatorname{diag}v(s)$ has the free transport limit on this scale, despite the phase accumulation over times of order $\lambda^{-2}$.

## 1. Uniform estimates

The coefficients of the midpoint kernels and their spatial symbol derivatives decay faster than any inverse power of the lattice displacement, by periodic integration by parts. Schur's test gives bounded operator norms and commutators with a fixed lattice translation of size $O(\varepsilon)$ by the mean value theorem. Summing translations with rapidly decaying coefficients gives $[\Omega,A_\varepsilon]=O(\varepsilon)$, and likewise for $Q_s$. Also $\|A_\varepsilon\|_{\rm HS}^2=O(\varepsilon^{-3})$ by counting allowed midpoints for each displacement.

The harmonic normal covariance is $C_s=e^{-is\Omega}A_\varepsilon A_\varepsilon^*e^{is\Omega}$. Properness and reality of the kernel of $\Omega$ give $v_x=(\Omega^{-1/2} C_s\Omega^{-1/2})_{xx}$. Translation commutators and $\partial_s C_s=-i[\Omega,C_s]$ keep their initial operator norm bounds under this conjugation. Hence

$$
 \sup_{x,s} v_x=O(1),\qquad
 \sup_{x,s}(|\dot v_x|+\max_{|e|=1}|v_{x+e}-v_x|)=O(\varepsilon).
$$

In particular $[\operatorname{diag} v,Q_s]=O(\varepsilon)$ by kernel summation.

Expected initial energy is $O(\varepsilon^{-3})$: use the Hilbert–Schmidt estimate for the quadratic part and $\sum_x\mathbb E q_x^4=3\sum_x v_x(0)^2$ for the quartic part. Global $\ell^2$ evolution follows from the locally Lipschitz cubic map on $\ell^2$ and the conserved coercive energy. Thus $\varepsilon^3\mathbb E(\|q_s\|^2+\|p_s\|^2)=O(1)$ uniformly. Differentiation and integration at fixed $\varepsilon$ are justified by the same pathwise energy bound and finite Gaussian moments of every order of the initial Hilbert norm.

## 2. Commutators on the kinetic scale

On a fixed contour around the common positive spectral interval of $D_s=B_s^2$ and $\Omega^2$, holomorphic functional calculus gives

$$
 \|B_s^\nu-\Omega^\nu\|=O(\lambda),\quad
 \|\partial_s B_s^\nu\|=O(\lambda\varepsilon)
 \qquad(\nu=1,1/2,-1/2).
$$

Moreover $[B_s-\Omega,Q_s]=O(\lambda\varepsilon)$. Indeed in the contour integral the commutator of a resolvent is the resolvent sandwich of $[D_s,Q_s]$. Subtract the analogous free expression: the middle difference is $O(\lambda\varepsilon)$ and a resolvent difference is $O(\lambda)$ multiplying an $O(\varepsilon)$ commutator.

The free midpoint identity is

$$
 \partial_s Q_s+i[\Omega,Q_s]=O(\varepsilon^3)
$$

in operator norm. To verify the sign and remainder Fourier transform $J_s$ in $r$ with phase $2\pi i\xi\cdot r$ for inversion. Each component shifts momentum by $\varepsilon\xi$ with symbol evaluated at the midpoint $k$. The commutator multiplier is $i[\omega(k+\varepsilon\xi/2)-\omega(k-\varepsilon\xi/2)]$. Its linear term cancels the explicit derivative, leaving a norm bounded by $C\varepsilon^3|\xi|^3$ times the supremum of the Fourier amplitude. Integrate using rapid decay, uniform for the stated times.

## 3. Exact force remainder

The nonlinear equations can be written as $\dot p=-B_s^2q-\lambda R_s$. Differentiating the dressed field gives

$$
 \dot\varphi_s=-iB_s\varphi_s-i\lambda B_s^{-1/2}R_s/\sqrt2+e_s,
 \qquad \|e_s\|\le C\lambda\varepsilon(\|q_s\|+\|p_s\|).
$$

In the derivative of $\varepsilon^3\mathbb E\langle\varphi_s,Q_s\varphi_s\rangle$ the force gives exactly the integrand and prefactor of (1). All remaining terms are bounded by $C(\lambda\varepsilon+\varepsilon^3)$ using Sections 1–2. Integrating for $t\le T/\varepsilon$ costs $O_T(\lambda)$. At either endpoint replacing the dressed field by the original one costs $O(\lambda)$ by Section 2. Finally

$$
 \varepsilon^3\operatorname{Tr}(Q_0 A_\varepsilon A_\varepsilon^*)=
 \int J_0 a^2+O(\varepsilon).
$$

For this trace fix the two displacements in the three-kernel product. Replacing the three midpoint arguments by the first lattice position times $\varepsilon$ costs at most $C\varepsilon$ times the sum of displacement lengths after normalized spatial summation, with arbitrarily rapid additional decay in the displacements. This follows by integrating the spatial derivative along each segment and counting the translates of the fixed support. The remaining Riemann sum has the same order of error, and the displacement convolution integrates the product of symbols. This proves (1).

For the linear comparison set the remainder to zero in the differentiated equation. The dressed norm then grows by at most a factor $\exp(C\lambda\varepsilon t)$, providing the needed energy bound without nonlinear energy conservation. For the original equation, evaluating the remaining correlation on the **free** Gaussian fields would give zero exactly, since for each linear observable $Y$, $\mathbb E Y(q_x^{\rm free})^3=3v_x\mathbb E Y q_x^{\rm free}$. Our identity keeps the nonlinear fields there. Identifying that integrated non-Gaussian contribution with the transported collision integral and controlling recollisions remain necessary.

Run `python3 check.py` for a midpoint sign diagnostic, degree-four Gaussian cubature and scale checks.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
