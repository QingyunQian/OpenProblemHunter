# Causal half-harmonic and integer spectra of a separable two-valley reversal pulse

The half-integer extension treats both same-ramp triangles explicitly. The contour comparisons test integrated weights. Gaussian weights alone fail near several minima, including an approximately thirtyfold power overestimate at 38.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9713#issuecomment-8112306396) identified the missing odd multiples of the two-ramp fundamental and the frequency-independent excitation factor on integer lines.

## Model and observable

Here is a case in which the contributing complex roots can be identified without guessing their intersection numbers from their imaginary actions. Take a 1D band insulator with lattice spacing and $\hbar$ set to one. Rotate the two real eigenvectors of $\mathrm{diag}(-\Delta/2,\Delta/2)$ by angle $k+h\sin k$, with
$$
 \Delta(k)=D-B\cos(2k),\quad D=31,\quad B=24,\quad h=.46.
$$
The Bloch Hamiltonian is analytic, periodic and has distinct valleys at 0 and $\pi$. The diagonal Berry connections vanish. The real derivative coupling $d=1+h\cos k$ has constant sign on the real axis, and the off-diagonal velocity has magnitude $\Delta d$. The unequal couplings distinguish the two valleys even though their gaps agree.

Start filled below and empty above. Use the coherent low-excitation interband current (no depletion or dephasing), with vector potential $A(t)=-|t|$ on $[-2\pi,2\pi]$, continuous modulo a reciprocal period at the pulse ends. Thus $\dot A=\sigma=\pm1$ on the successive ramps. Write $q_t=k+A(t)$, using $k$ at the reversal. In a common normalization of the source and current, measure
$$
 J_n=\int\frac{dk}{2\pi}\int_{-2\pi}^{2\pi}\frac{dt}{2\pi}e^{-int}
 \Delta(q_t)d(q_t)\int_{-2\pi}^t\frac{ds}{2\pi}
 \sigma(s)d(q_s)\cos\!\left(\int_s^t\Delta(q_u)\,du\right).
 \tag{1}
$$
The $k$ integration covers one zone. This follows by integrating the off-diagonal two-level equation with real source proportional to $\dot A\, d$ against its free phase, and taking the real coherence in the velocity expectation. The overall scale is irrelevant here. The spectrum is $|J_n|^2$, with frequencies in inverse ramp-period units ($2\pi$ per ramp). These are integer samples, even multiples of the fundamental of the two-ramp period. No repeated-cycle steady state is required.

## Why the ordered domain becomes three circles

First, the two triangles in which $s,t$ are on the same ramp cancel at every integer $n$. Translate the first triangle forward by $2\pi$ and replace $k$ by $-k$. On the second triangle the accelerated momentum is the negative of its former value modulo $2\pi$. The gap and coupling are even, the Fourier factor unchanged and the source reversed. This argument retains the diagonal endpoint. What remains is exactly the rectangle $s<0<t$.

Put $G(z)=Dz-(B/2)\sin 2z$, $x=k+s$ and $y=k-t$. The positive phase minus $nt$ becomes
$$
 -G(x)+[ny-G(y)]+[2G(k)-nk].
$$
Each new time variable traverses a complete zone, the reversal of orientation for $y$ being absorbed in its limits. Since $D,n$ are integers, the three exponential factors separately descend to circles. In particular one may shift the $k$-dependent endpoints **before** deformation. Define $\langle\cdot\rangle$ as one circle average. Then
$$
 Z_n=\langle d(x)e^{-iG(x)}\rangle
 \langle\Delta(y)d(y)e^{i(ny-G(y))}\rangle
 \langle e^{i(2G(k)-nk)}\rangle,\qquad
 J_n=(Z_n+\overline{Z_{-n}})/2. \tag{2}
$$
The stationary conditions are $\Delta(x)=0,\Delta(y)=n,2\Delta(k)=n$. In the original variables the return equation is $2\Delta(k)-\Delta(x)-\Delta(y)=0$, so the last condition enforces return, not another excitation. All three variables can be complex. Odd $n$ vanish by the $k$ integral.

## Selection, orientations and weights

Each circle has phase $\phi(z)=a z+b\sin(2z)/2$, analytic amplitude $p(z)$ and integrand $p e^{i\phi}$. The ordered $(a,b)$ pairs are $(-D,B),(n-D,B),(2D-n,-2B)$ with corresponding amplitudes $d,\Delta d,1$. Use the same rules for $-n$.

* If $|a|>|b|$, displace the entire circle to height $\eta=\frac12{\rm sgn}(a)\operatorname{arcosh}|a/b|$. It runs once in the positive direction through both roots $z=r+i\eta$ with $\cos(2r)=-{\rm sgn}(ab)$. Indeed $\operatorname{Im}\phi=a\eta+(b/2)\cos(2r)\sinh(2\eta)$ is minimal there. The growing conjugate roots do not occur. In particular the excitation integral has two contributing roots, both below the real axis.
* If $|a|<|b|$, pass through all four real roots on $z(r)=r+i\phi'(r)/(2|b|)$. Setting $v=\operatorname{Im}z$, the imaginary phase is $2|b|v^2+(b/2)\cos(2r)(\sinh(2v)-2v)$. For $|v|\le1$, the absolute value of the second term is at most $(\sinh 2-2)|b|v^2/2$, by the positive Taylor coefficients. The contour therefore damps away from each root. Its orientation is increasing real part.
* At coalescence use the continuous undecomposed contour integral or a uniform treatment, not the isolated Gaussian formula. None of the original 35 even lines coalesce. Auxiliary modes in the half-integer calculation do include coalescences.

Both graph homotopies have cancelling end segments by periodicity. The integrands are entire, including at complex zeros of the velocity. The product of the cycles is therefore a representative of the original rectangular contribution after the exact cancellation. This is a constructive contour rule for this family. It does not require a claim of unique global thimble decomposition.

Assign to each root the integral of $p(z(r))e^{i\phi(z(r))}z'(r)/(2\pi)$ from the preceding to the following midpoint in real projection, with cyclic wrap. These oriented weights, multiplied across the factors and summed coherently, give an exact saddle-centered quadrature. The midpoints fix a finite-frequency convention. The leading local weights are
$$
 \frac{p(z_*)e^{i\phi(z_*)}}{\sqrt{2\pi}\sqrt{-i\phi''(z_*)}}.
$$
The square root is principal, fixed by the positive horizontal orientation at displaced saddles or by rotation from the real oscillatory integral. In a scaling of all phase coefficients by a large common integer, nondegenerate isolated arcs have the usual inverse-scale Gaussian expansion after factoring out the saddle exponential. Destructive interference can make its *relative* error large. In particular the two excitation valleys have opposite phase because $D$ is odd. Dropping one is unsafe.

## Frequencies between the integer lines

The two same-ramp triangles no longer cancel. Write $p(u)=e^{-i\pi u}\operatorname{sinc}(\pi u)$ with $\operatorname{sinc}(z)=\sin(z)/z$. Define the integer mode coefficients
$$
 x_l=\langle d(z)e^{i(lz-G(z))}\rangle,\quad
 y_l=\langle\Delta(z)d(z)e^{i(lz-G(z))}\rangle,\quad
 k_l=\langle e^{i(2G(z)-lz)}\rangle .
$$
Each is a circle to which the previous contour prescription applies. For **real** frequency n, the rectangle is
$$
 R(n)=\sum_l p(n-l)\,[x_0 y_l k_l+\overline{x_0 y_{-l}k_{-l}}]/2 .
$$
Indeed the bracket is the ordinary l-th Fourier coefficient of the rectangle current on the second ramp by (2). For the triangles use local ramp time $0\le u\le2\pi$. Averaging the complex coherence kernel over the initial momentum fixes opposite Fourier indices of the observation and source factors. At lag v this gives $\sum_l \bar y_l x_l e^{ilv}$, before taking the real part. Both coefficients are real by reflection of z. Integrating from zero to u gives $\sin(lu)/(2\pi l)$ per coefficient, with limit $u/(2\pi)$ at zero. The first ramp has Fourier phase multiplier $e^{2\pi i n}$, and the second has opposite source sign by reflection. Thus
$$
 T(n)=(e^{2\pi i n}-1)
 \sum_l \Re(\bar y_l x_l)\frac{p(n-l)-p(n+l)}{4\pi i l}.
$$
Use $-p'(n)/(2\pi i)$ for the zero-index quotient. The total is $R(n)+T(n)$. The sums converge absolutely by smooth periodicity. This procedure applies deformed contours to integer coefficients only. A fractional phase would invalidate the endpoint cancellation on a circle.

[The additional computation](fractional.py) uses $|l|\le132$ and 68 half-integer frequencies 16.5 through 83.5. At coalescence it uses the real circle with 512 points even in the Gaussian estimate, so the latter is a hybrid. The direct integral uses the original prefix quadrature at 512, 768 and 1024 points per ramp and zone. Cancel the inverse-square error on successive pairs, then the inverse-fourth error between the resulting estimates, as in Richardson extrapolation for smooth ramp integrands. Against that extrapolate the 1024-point direct result has relative amplitude error .00776, the last two-grid estimate .0000254 and the 64 and 84 node arcs about .0000010. The Gaussian hybrid has amplitude and power norm errors .1654 and .4197. Keeping only the rectangle gives .9823 amplitude error. These are numerical comparisons without certified extrapolation bounds.

At 38.5 the direct power is $9.05548\,10^{-6}$, the rectangle alone gives $7.09\,10^{-9}$ and the Gaussian hybrid gives $1.02990\,10^{-5}$. Powers of the two pieces do not add incoherently. See [all half-integer powers](fractional.txt). The much smaller integer 38 power below illustrates why even integer lines alone are an inadequate sample of the pulse.

## Integer test with the full causal time integral

The program evaluates (1) by a prefix trapezoidal integral of the source with its accumulated phase, retaining both same-ramp triangles and both signs of the coherence. It independently evaluates (2) with Gauss–Legendre rules on the two sides of every saddle, and also computes the leading Gaussian sum without any arc integration. Grid sizes 512 and 768 per ramp and zone, and 48 and 64 nodes per half-arc, give relative Euclidean complex-amplitude discrepancies below $10^{-9}$ against the finer direct calculation over the 35 even frequencies 16 through 84. This is numerical agreement, not an interval error bound.

| $n$ | Direct power | Contour power | Gaussian power |
|---:|---:|---:|---:|
| 18 | 4.52259e-6 | 4.52259e-6 | 5.47645e-6 |
| 38 | 8.16096e-11 | 8.16096e-11 | 2.45142e-9 |
| 54 | 1.77591e-10 | 1.77591e-10 | 1.32993e-10 |
| 56 | 5.73204e-7 | 5.73204e-7 | 3.95667e-7 |
| 66 | 1.40127e-10 | 1.40127e-10 | 1.45200e-10 |

The direct comparison includes emission above the maximum real gap 55. The Gaussian approximation has relative amplitude error .09025 and power error .12808 over the sample. Retaining only the 0 or only the $\pi$ excitation arc gives amplitude errors .51362 and 1.51362. Adding the two arc powers incoherently has relative power error 1.55483. The full table is in the captured check. Thus the test distinguishes a leading asymptotic estimate, finite-frequency contour correction, and valley interference. The construction relies on a commensurate reversal pulse and a specified two-band crystal. Extension to an arbitrary multidimensional band structure or dephasing kernel would need new contour analysis.
