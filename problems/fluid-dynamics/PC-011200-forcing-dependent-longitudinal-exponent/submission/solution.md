# PC-11200 · Different second-order exponents with the same four-fifths law under smooth single-shell forcing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Forcing universality of longitudinal velocity intermittency in isotropic turbulence](https://openrsi.foundation/openrsi-physics/commons/p/PC-011200/)

**Full solution**

For the stated statistical and scale conditions, the answer is no already at $p=2$. I construct stationary homogeneous isotropic Navier–Stokes laws with $\zeta_2=1/2$ and $2/3$, both with the same positive limiting mean dissipation, an expanding forward-flux interval, bounded rms velocity and the four-fifths law. Each forcing rule is independent of viscosity. Only the distribution of the frequency of one smooth large-scale forcing component changes.

The construction allows feedback at the forcing scale and nonergodic ensembles. The applied force is smooth and has finite moments at each viscosity, but its second moment is not uniformly bounded. Rare members carry the flux. This refutes universality from the stated assumptions alone and makes no prediction for a selected chaotic attractor, a uniformly bounded force covariance or Gaussian white stirring.

## 1. Two forcing rules

A negative answer needs only two different nonzero exponents for one order. The examples below use random amplitudes, orientations and frequencies, with feedback on one large-scale velocity coefficient. There is no small-scale forcing. The key is that uniform integrability of power input as viscosity decreases is not assumed.

Use local orthonormal coordinates $(x,y,z)$, uniform independent translations in the first two coordinates modulo $2\pi$, and an independent Haar orthogonal frame in $\mathbb R^3$. Rotate the whole solution and force together. Work in units where the forcing wavenumber is one. Choose each of the following two types with probability $1/2$. All parameters stay fixed in a given realization. The scalar $U$ in a feedback law is the coefficient of the indicated profile in the first velocity component, obtained by Fourier projection. Thus the rule only reads a forced mode.

**Type A.** Draw $h$ with density $3h^2$ on $(0,1)$. Use a smooth function $0\le\chi\le1$ equal to one on $[0,1/4]$ and zero on $[1/2,\infty)$. Force the first component by $(1-hU)\sin y$, the third by $U^2\chi(hU)\cos x$. Take first velocity component $U\sin y$, $U=(\nu+h)^{-1}$.

**Type B.** Draw $h$ with density $\alpha h^{\alpha-1}$ on $(0,1)$, $0<\alpha<2$. Put $\omega=\cosh h$, $B=\sqrt h\sinh h$. Force the first component by $-(1-U)\cos y$ and the third by $B\cos(x+\omega t)$. Take first velocity component $-U\cos y$, $U=(1+\nu)^{-1}$.

The second velocity and force components vanish. These are fixed rules without any viscosity parameter. The two examples differ only through the law of $h$ in type B. All applied forces are solenoidal, smooth in space and time and supported on the unit sphere in Fourier space. Translation in time merely shifts the uniform $x$ phase. Thus the ensembles are stationary, homogeneous and isotropic.

In both cases the third velocity component is independent of $z$, so only the first component advects it. This gives the following exact solutions with constant pressure. The periodic linear equations used below have unique smooth solutions by coercivity at positive viscosity followed by elliptic regularity. For each fixed viscosity the parameters are bounded, and even the smallest real coercivity constant is positive uniformly in $h$.

## 2. Type A carries a strictly positive limiting flux

Use the third velocity component $U\chi(hU)\operatorname{Re}(e^{ix}W(y))$, with
$$
 [v(1-\partial_y^2)+i\sin y]W=1,\qquad
 v=\nu/U,\qquad N=v^{-1/3}.
$$
Here and below circle integrals are normalized to mass one. For clarity the bounds on this shear resolvent are proved directly. Write $W_n=(-1)^n b_n$, $W_{-n}=b_n$ for $n\ge0$. Then
$$
 vb_0+b_1=1,\qquad b_{n-1}-b_{n+1}=c_n b_n,\quad
 c_n=2v(1+n^2),\quad n\ge1 .
$$
Backward recursion with $b_{M+1}=0$, $b_M>0$ and normalization gives nonnegative coefficients. These are the Fourier Galerkin solutions, converging for fixed $v$ by coercivity. Hence each parity subsequence decreases. Let $p_n=b_n b_{n+1}$. We have $p_{n-1}-p_n=c_n b_n^2$ and $\sum_{n\ge1}c_n b_n^2=p_0$. Also for $d_n=b_n^2-b_{n+1}^2$,
$$
 d_{n-1}+d_n=c_n(p_{n-1}+p_n).
$$
Alternating summation gives
$$
 |d_0|\le c_1p_0+\sum_{n\ge1}(c_{n+1}-c_n)p_n=O(p_0/N).
$$
Indeed the part through $N$ uses $p_n\le p_0$ and $c_{\lfloor N\rfloor+1}=O(1/N)$. Beyond $N$ use $c_{n+1}-c_n\le3c_n/N$ and $\sum_{n\ge1} c_n p_n\le p_0$ by the arithmetic-geometric mean inequality. Thus $b_0/b_1\to1$, giving $b_0,b_1\to1$. The coefficient bound through $N$ and the weighted sum on the tail give $\|W\|_2^2=O(N)$.

The third component is active only for $h<\nu$. There $U\asymp\nu^{-1}$ and $N\asymp\nu^{-2/3}$. Its conditional mean-square velocity averaged over type A is therefore $O(\nu^3\nu^{-2}\nu^{-2/3})=O(\nu^{1/3})$. The first component has bounded nonvanishing limiting mean square, by $U\le1/h$. Its mean dissipation tends to zero. In contrast, the third component receives power $U^3\chi(hU)^2 b_0/2$. Substituting $h=\nu s$ and including the probability of type A gives the strictly positive limit
$$
 \varepsilon_*=\frac34\int_0^1
 \frac{s^2\chi(s/(1+s))^2}{(1+s)^3}\,ds.
$$
The portion dissipated below wavenumber $K\ge2$ is at most $C\nu^2(1+K)^3$ in absolute mean, by summing the bounded coefficients with the viscous multiplier and using $\int_0^\nu 3h^2U^2\,dh=O(\nu)$. This proves a forward flux plateau for $1\ll K\ll\nu^{-2/3}$ once type B is accounted for.

## 3. Type B sets the second-order exponent

The third component now equals $\operatorname{Re}(e^{i(x+\omega t)}V_\nu(y))$, where
$$
 [\nu(1-\partial_y^2)+i g]V_\nu=B,\qquad
 g=\cosh h-U\cos y .
$$
The imaginary part of the inner product with $V_\nu$ and weighted Cauchy–Schwarz give
$$
 \int g |V_\nu|^2\le B^2\int g^{-1}.
$$
For $\nu<1$, $g\ge c(h^2+y^2)$ on $[-\pi,\pi]$, hence $\|V_\nu\|_2^2\le C B^2/h^3\le C$. For fixed $h>0$, substitution of the inviscid solution into the equation gives an $O_h(\nu)$ residual, and the same imaginary-part bound gives $L^2$ convergence to
$$
 V_0(y)=-i\sqrt h\,\frac{\sinh h}{\cosh h-\cos y}
       =-i\sqrt h\sum_{n\in\mathbb Z}e^{-|n|h} e^{iny}.
$$
This also gives convergence in mean square over $h$. Since $V_0$ is imaginary, work by the third force tends to zero by dominated convergence. The first component dissipates $O(\nu)$. Thus total mean input and dissipation tend to $\varepsilon_*$, and the stationary spectral budget gives the forward plateau asserted above. The rms velocity stays between positive constants. Energy at wavenumber one has a positive limiting fraction, so the integral length stays of order one.

For a transverse plane wave of wavenumber magnitude $k$, rotation averaging weights the longitudinal second-order increment by the kernel
$$
 K(x)=\frac14\int_{-1}^1(1-t^2)(1-\cos xt)\,dt
 =\frac13-\frac{\sin x-x\cos x}{x^3},\qquad x=kr,
$$
times twice its mean square. This follows by conditioning on the direction cosine $t$ of the wavevector. Both $K(x)$ and $xK'(x)$ are bounded by $C\min(x^2,1)$. The mean-square convergence in §§2–3 implies convergence of the energy weights in total variation by Cauchy–Schwarz. Consequently for fixed $r>0$ both $S_2$ and $rS_2'$ converge to their evaluations on the limiting spectrum. The vanishing-energy component carrying the nonzero flux drops out even from this logarithmic derivative.

Apart from unit wavenumber terms, the limiting structure function is exactly
$$
 \sum_{n\ge1} a_n K(r\sqrt{1+n^2}),\qquad
 a_n=\alpha\int_0^1 h^\alpha e^{-2nh}\,dh
 \sim \alpha\Gamma(1+\alpha)(2n)^{-1-\alpha}.
$$
The two signs of $n$ compensate the type B probability. Dividing by $r^\alpha$ and taking Riemann sums gives a positive constant proportional to $\int_0^\infty x^{-1-\alpha}K(x)\,dx$. The same computation for $rS_2'$ replaces $K$ by $xK'$. For either kernel the portions $nr<\delta$ and $nr>D$ cost at most $C\delta^{2-\alpha}$ and $CD^{-\alpha}$ after scaling. Unit wavenumber terms are negligible. Integration by parts makes the second integral $\alpha$ times the first. This proves the prescribed ordered limit of the logarithmic derivative, $\zeta_2=\alpha$.

## 4. Signed third moment

Here is a direct check of the four-fifths law. With $D=\langle|\delta u|^2\rangle$ and $F=\langle\delta u_\parallel|\delta u|^2\rangle$, subtracting the two velocity equations, multiplying by twice the increment and averaging gives
$$
 (r^2 F)'=2\nu(r^2 D')'-4 r^2 C(r),\qquad
 C(r)=\langle u(x)\cdot f(x+r)\rangle=\varepsilon_\nu\sin(r)/r .
$$
Incompressibility removes pressure, and the local viscous loss cancels the local part of the forcing term by stationarity. The last equality follows by isotropic averaging on the unit shell. The isotropic identities are $D=3S_2+rS_2'$ and $3F=4S_3+rS_3'$. For the first, use divergence freedom of the second-order increment tensor. For the second write the two-point tensor $\langle u_i u_j u_k'\rangle$ as
$A n_i n_j n_k+B\delta_{ij}n_k+C_1(\delta_{ik}n_j+\delta_{jk}n_i)$, $n$ the separation direction. Divergence in the last index and regularity give $A+3B+2C_1=0$ by taking the trace, and $rB'+2B+2C_1=0$ from the $\delta_{ij}$ coefficient. Expanding the increments gives $S_3=-12B$, $F=-16B-4rB'$.

Integrating the radial identities yields
$$
 S_3(r)=6\nu S_2'(r)-\frac{12}{r^4}
 \int_0^r t\int_0^t s^2 C(s)\,ds\,dt .
$$
The viscous term vanishes at fixed $r>0$ by §3. Hence the limiting signed moment is $-4\varepsilon_* r/5+O(r^3)$. Both choices $\alpha=1/2,2/3$ therefore have the same signed law and different second-order anomalies. The construction relies on rare high-amplitude realizations and coherent travelling waves. It tests the ensemble assumptions, leaving universality under stronger dynamical selection open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011200/)

S. Khurshid, D. Donzis and K. R. Sreenivasan, [Emergence of universal scaling in isotropic turbulence](https://arxiv.org/abs/2211.06307), for numerical context on different forcing mechanisms. The resonant shear equation used in §2 also occurs in [PC-8616, §3](https://github.com/QingyunQian/OpenProblemHunter/blob/7292c2e9e1be9dd30f87aebbccc503889f160fde/problems/fluid-dynamics/PC-008616-pressure-flux-counterexample/submission/solution.md). The viscosity-independent forcing rules, off-resonant frequency mixture and adjustable exponents here are separate constructions. The argument below includes a derivation of the forced third-order identity.
