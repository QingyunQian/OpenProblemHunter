# PC-9687 · Static budgets for reciprocal electromagnetic coupling to a free electron

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Result and conventions.** We use the single-mode extinction convention of Xie et al., Eqs. (2)–(5), with $e^{-i\omega t}$, and the static response of the *whole scatterer* as an operator on fields. We obtain a sharp bound with respect to the passive reciprocal spectral constraints, a sharper formula for a simple mode, and a finite-window version. Magnetic response can exceed the electric-only bound computed from the same electric static data. This comparison does not assert an improvement over every optimized purely electric geometry.

Use energy-normalized fields $f=(e,h)=(\sqrt{\epsilon_0}E,\sqrt{\mu_0}H)$ and induced polarizations $p=(P/\sqrt{\epsilon_0},\sqrt{\mu_0}M)$, with $B=\mu_0(H+M)$. The work pairing is the spatial $L^2$ inner product. Let $p=T f_{\rm inc}$. Assume a finite static limit and passivity for independently applied six-component drives, in the sense that the work into $\dot p$ up to every time from rest is nonnegative. This holds for a passive material with that property in total fields coupled to vacuum Maxwell propagation. Indeed subtracting the work of the scattered fields adds their stored vacuum energy by Poynting's identity integrated over space. This is stronger than passivity tested on plane waves alone. The static inputs are spatial operators or their upper bounds on the relevant incident field subspace. Ordinary dipole tensors on uniform fields alone do not specify the required data.

## Dispersion and static sum rule

Write $J=\mathrm{diag}(I,-I)$. Reciprocity gives $T=JT^tJ$ (transpose includes spatial interchange), and reality gives $T(-\bar z)=\overline{T(z)}$. By the passive convolution representation (Welters, Avniel and Johnson, Appendix B), $zT(z)$ is Herglotz in the upper half-plane, with
$$
 zT(z)=C+zD+\int_{\mathbb R}
 \left(\frac1{t-z}-\frac{t}{1+t^2}\right)d\Lambda(t),\quad
 C=C^\dagger,\quad D\succeq0,\quad d\Lambda\succeq0.
$$
These statements and the calculations below can be tested on finite real field subspaces and polarized. Uniqueness gives $d\Lambda(-t)=\overline{d\Lambda(t)}$ under reflection, and $d\Lambda=Jd\Lambda^t J$. The slope $D$ is real block diagonal. The imaginary part of $iyT(iy)$ divided by $y$ is $D+\int(t^2+y^2)^{-1}d\Lambda$. Monotone convergence as $y\downarrow0$ gives finite inverse-square moments and no zero atom. Subtract the representation at zero, where $zT(z)$ vanishes. The subtraction is justified near zero by those moments and at infinity by the Herglotz integrability condition. Divide by $z$, pair opposite frequencies, and set
$$
 dW(\nu)=2\nu^{-2}d\Lambda(\nu)=
 \begin{pmatrix}dP&i\,dC_1\\-i\,dC_1^t&dQ\end{pmatrix},\quad \nu>0.
$$
The blocks displayed without $i$ are real. The dispersion relation is
$$
 T(z)=D+\int_0^\infty\frac1{\nu^2-z^2}
 \begin{pmatrix}
 \nu^2 dP&i\nu z\,dC_1\\-i\nu z\,dC_1^t&\nu^2dQ
 \end{pmatrix}.
$$
Taking $z=iy\to0$ by dominated convergence yields
$$
 T(0)-D=\mathrm{diag}(A,B),\qquad A=\int dP,\quad B=\int dQ.
$$
If $D$ is unknown, use the diagonal blocks of $T(0)$ for larger budgets. Equivalently $\operatorname{Im}_{H}T(\nu)\,d\nu=(\pi\nu/2)dW(\nu)$ in the spectral-measure sense by Stieltjes inversion, where $\operatorname{Im}_{H}T=(T-T^\dagger)/(2i)$. In particular the electric–magnetic block contributes through the real part of the original off-diagonal response. Its positive-frequency moment need not vanish. This is an inverse-frequency rule for the dissipative operator. It requires no universal magnetic plasma frequency or high-frequency oscillator-strength constant.

## Optimal static inequalities

Let $U=\mathrm{diag}(I,-iI)$, $g=U^\dagger f=(e,ih)$ and $dS=U^\dagger dW U$. Then $dS$ is real symmetric positive. In the stated convention the probability integrated over a window $I\subset(0,\infty)$ is
$$
 \frac{\pi}{4\hbar}\int_I \nu\,g(\nu)^\dagger dS(\nu)g(\nu),
$$
since the work spectrum is $(\nu/2) f^\dagger\operatorname{Im}_H T f$ and each quantum carries $\hbar\nu$. A window of weight between zero and one only decreases this expression.

For an isolated spectral atom at $\omega_0$, evaluate the incident fields there and form real two-column matrices
$$
 X=A^{1/2}[\Re e,\Im e],\qquad Y=B^{1/2}[\Re(ih),\Im(ih)].
$$
Then
$$
 |g_Q|^2\le\frac{\pi\omega_0}{4\hbar}
 \left(\|X\|_F^2+\|Y\|_F^2+2\|XY^t\|_*\right).
 \tag{1}
$$
Here $*$ denotes the nuclear norm, so only two singular values are needed. Indeed complete the atom's two diagonal blocks to $A,B$ by adding positive diagonal remainders. The cross block of the resulting positive matrix has form $A^{1/2}K B^{1/2}$ with $K$ a real contraction. This follows from the two-vector quadratic discriminant, $|x^t C_1 y|^2\le(x^tAx)(y^tBy)$, defining a bounded form on the two square-root ranges. Conversely every such contraction is admissible. The maximum of the cross pairing is the nuclear norm by singular value decomposition. Putting the completed matrix at the one frequency in the dispersion relation achieves (1) in the spectral model, allowing degeneracy.

For a **rank-one** atom replace the parenthesis in (1) by the smaller or equal exact optimum
$$
 \max_{\theta\in[0,2\pi]}(\|X u_\theta\|+\|Y u_\theta\|)^2,\qquad
 u_\theta=(\cos\theta,\sin\theta)^t.
 \tag{2}
$$
Indeed its real generating vector has halves $A^{1/2}a,B^{1/2}b$ with $\|a\|,\|b\|\le1$. The modulus of its complex overlap is the largest real projection over phases. For any phase the two vectors can align independently to attain the sum in (2). Place unused diagonal strength elsewhere. These optimizations concern spectral constraints alone. Maxwell radiation or restrictions on local materials can further reduce attainable strength.

For a finite isolated band $I=[l,r]$ no field-freezing approximation is necessary. Let $p(g)$ be the square root of the parenthesis in (1). For any $\omega_0\in I$ set $u(\nu)=\sqrt\nu\,g(\nu)$. A bound on the integrated probability is
$$
 \frac{\pi}{4\hbar}\left[p(u(\omega_0))+
 \int_l^r p(u'(\nu))\,d\nu\right]^2.
$$
To prove it, express $u$ as a constant plus an integral of its derivative with signed subinterval indicators. Apply the triangle inequality in the seminorm $(\int_I u^\dagger dS u)^{1/2}$. Each indicator restricts the positive measure to a subset with the same diagonal upper budgets, so (1)'s quadratic estimate applies. This controls narrow lines even when the propagation phase varies across a long interaction.

## Explicit separation and length dependence

For a straight trajectory along $x$ let $k_v=\omega_0/v$, $\kappa=(k_v^2-\omega_0^2/c^2)^{1/2}$, $\beta=v/c$, and $q_e$ the charge magnitude. With cylindrical radius $\rho$ and a common immaterial sign, the physical field is
$$
 E=\frac{q_e\kappa e^{ik_v x}}{2\pi\epsilon_0\omega_0}
 [i\kappa K_0(\kappa\rho)\hat x-k_v K_1(\kappa\rho)\hat\rho],
 \qquad h=\beta\hat x\times e.
$$
The magnetic relation follows from the uniformly moving charge field, equivalently by taking the curl. For an axial span $L$ at $\rho\ge d$ use
$$
 I_E=\frac{q_e^2\kappa^2 L}{2\pi\epsilon_0\omega_0^2}
 \int_d^\infty \rho[\kappa^2 K_0^2(\kappa\rho)+k_v^2K_1^2(\kappa\rho)]\,d\rho .
$$
The full exterior cylinder overbounds $\|e\|^2$ and $\beta^2 I_E$ overbounds $\|h\|^2$. Consequently (1) implies the simple shape-independent bound
$$
 |g_Q|^2\le\frac{\pi\omega_0 I_E}{4\hbar}
 (\sqrt{\|A\|}+\beta\sqrt{\|B\|})^2
$$
by the Frobenius product bound. It reduces to the electric estimate at $B=0$.

## Why the electric static data alone fail

An explicit magnetic resonator can use a spatially nonlocal, single-coordinate Lorentz magnetization. Choose a smooth real unit vector field $b$ in $L^2$, compactly supported in a small ball in the allowed region and with $\langle b,h(\omega_0)\rangle\ne0$, possible by continuity. Use zero electric susceptibility and, in the magnetic channel, induced normalized magnetization $a(t)b$ with
$$
 \ddot a+\gamma\dot a+\Omega^2a=s\langle b,h_{\rm total}\rangle,\quad s>0,\ \gamma>0.
$$
This is reciprocal and passive by multiplying by $\dot a/s$, which exhibits stored oscillator energy and nonnegative dissipation. The dressed scalar response is
$$
 \frac{s}{\Omega^2-z^2-i\gamma z-sG(z)},\qquad
 G(z)=\langle b,G_{MM}^{\rm vac}(z)b\rangle .
$$
For clarity the vacuum kernel in normalized units is $[(z/c)^2 I+\nabla\nabla^t]e^{iz|x|/c}/(4\pi|x|)$ distributionally. It follows by solving the outgoing vacuum wave equation for magnetic polarization. Moving the derivatives onto the smooth tests shows $G$ is analytic near the target and finite at zero. Its imaginary part on positive frequencies is nonnegative by outward radiated power (equivalently the Fourier-shell transverse projector).

Choose $\gamma$ small, $\Omega$ near $\omega_0$ and $s$ sufficiently small. The isolated positive-frequency simple pole persists by the implicit function theorem from $\sqrt{\Omega^2-\gamma^2/4}-i\gamma/2$ at $s=0$. Its real part can be tuned to $\omega_0$ by the nonzero $\Omega$ derivative. The imaginary part of the scalar response on a real neighborhood is strictly positive because $\gamma\nu+s\Im G(\nu)>0$. Its contribution integrated in that window is positive. Yet the static electric block vanishes identically. This is a comparison at fixed electric data with a genuine additional magnetic drive. It makes no claim about effective magnetic descriptions that lack independent-drive passivity, or about the optimum if an electric material is granted a different static budget.
