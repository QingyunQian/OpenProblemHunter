# PC-9141 | A local resonance law for twisted normal bundles

Let $(Y^m,g_Y)$ be any closed negatively curved manifold, $m\ge2$, and $F\to Y$ any rank $q\ge1$ real Euclidean vector bundle with any metric connection. On its total space, use the metric

$$
 g=dr^2+\sinh^2 r\,g_{\rm vert}+\cosh^2 r\,g_Y
$$

in polar coordinates in the fibers. The round unit sphere metric acts on vertical vectors of the sphere bundle and vanishes horizontally for the given connection. The base term is pulled back. Take $V=0$. This includes generally curved bases and connections with curvature.

**Result.** For every $E>0$ this model meets the hypotheses of PC-9141 with $n=m+q$ and $d=m-1$. For every fixed $\gamma>0$,

$$
 \lim_{h\downarrow0} h^{m-1}N_h(\gamma)
 =m\,\frac{\omega_m\operatorname{vol}(Y)}{(2\pi)^m} E^{(m-2)/2}
 \sum_{t\ge0}\binom{q+t-1}{t}\,
 H\big(\gamma-(q+2t)\sqrt E\big), \tag{1}
$$

where $\omega_m$ is the Euclidean unit ball volume and $H$ equals $0,1/2,1$ on negative, zero and positive arguments respectively. Thus $\gamma\ge q\sqrt E$ suffices for the requested lower bound for **every** sufficiently small $h$. This is a special class with a smooth trapped set. The general question including nonsmooth fractal trapping remains open here.

## Geometry

Writing the covariant fiber differential as $Dv$, the normal part is $|Dv|^2+(\sinh^2 r-r^2)g_{\rm vert}$, smooth at the origin since $r^4g_{\rm vert}=r^2|Dv|^2-\langle v,Dv\rangle^2$. The metric is complete. At infinity $y=2e^{-r}$ gives

$$
 y^2g=dy^2+(1-y^2/4)^2g_{\rm vert}+(1+y^2/4)^2g_Y .
$$

This gives an even compactification by the unit sphere bundle, so the even asymptotically hyperbolic resolvent theory applies (see [Datchev and Dyatlov, §1](https://arxiv.org/pdf/1206.2255)).

For a geodesic with unit normal direction $\theta$ whenever $r>0$, the radial equation is

$$
 \ddot r=\sinh r\cosh r\big(|D_t\theta|^2+|\dot y_{\rm base}|^2\big)\ge0 .
$$

Thus $r^2$ is convex also across the zero section by smoothness. If bounded in both directions it is constant, which at positive energy forces $r=0$. The zero section is totally geodesic by fiber reflection. Hence $K_E$ is its speed shell of dimension $2m-1$, and the positive energy is regular.

Normal variations $\xi$ there satisfy $D_t^2\xi=|\dot y_{\rm base}|^2\xi$. Indeed the quadratic normal part of the geodesic energy integrand is proportional to $|D_t\xi|^2+|\dot y_{\rm base}|^2|\xi|^2$, with no mixed term by reflection. For the Hamiltonian speed $2\sqrt E$ the two graphs $D_t\xi=\pm 2\sqrt E\,\xi$ have uniform exponential rates since parallel transport is orthogonal. Adding the stable and unstable spaces of the negatively curved base gives the required dimensions $m-1+q$.

## Reduction and poles

Put $\rho=(m+q-1)/2$, and $z=h^2(\rho^2+\lambda^2)$ on the branch near $\lambda=\sqrt E/h$. Spherical harmonics of degree $\ell$ in the normal directions form a bundle $\mathcal H_\ell$ on $Y$, preserved by horizontal transport. For $q=1$ use only degrees $0,1$, the even and odd functions on the two-point sphere. The radial density is

$$
 w(r)=(\sinh r)^{q-1}(\cosh r)^m.
$$

The Dirichlet form splits into the radial, spherical and horizontal squared derivatives with the inverse warp factors. Parallel transport preserves spherical measure. Thus for an eigenvalue $\mu$ of the connection Laplacian on $\mathcal H_\ell$, the exact radial operator is

$$
 -w^{-1}\partial_r(w\partial_r)+
 \frac{\ell(\ell+q-2)}{\sinh^2 r}+\frac{\mu}{\cosh^2 r}.
$$

At zero impose smoothness in the fiber, giving the $r^\ell$ solution (including the even or odd condition when $q=1$).

Let $R^2=\mu-(m-1)^2/4$, $R\ge0$ for large $\mu$, $x=\tanh^2 r$ and $s=\rho-i\lambda$. Substitution of $x^{\ell/2}(1-x)^{s/2}f(x)$ in the radial equation at eigenvalue $\rho^2+\lambda^2$ gives

$$
 x(1-x)f''+[c-(1+a+b)x]f'-abf=0,\quad
 c=\ell+q/2,\qquad a,b=(c-i\lambda\pm iR)/2 .
$$

The regular solution has $f={}_2F_1(a,b;c;x)$. The outgoing exponent at $x=1$ is $s/2$. Since $c-a-b=i\lambda$, the incoming coefficient by [the Gauss connection formula, DLMF 15.8.4](https://dlmf.nist.gov/15.8) is

$$
 \frac{\Gamma(c)\Gamma(-i\lambda)}{\Gamma(a)\Gamma(b)} .
$$

Near the window $\operatorname{Re}\lambda\to+\infty$ the exponents do not differ by an integer. The solution normalized to unit outgoing coefficient and no incoming part is holomorphic there, and its weighted Wronskian with the regular solution is this incoming coefficient times a nonvanishing holomorphic factor. The half-line Green kernel is the product of regular and outgoing solutions at the lesser and greater radii divided by that Wronskian, up to a sign. Hence the poles there are exactly

$$
 \lambda=R-i b_t,\qquad b_t=q/2+t,\qquad t=\ell+2j,\quad j=0,1,\ldots. \tag{2}
$$

Indeed $a=-j$ for the plus sign, and the other gamma argument has nonzero imaginary part. The branch with negative real part and the finitely bounded values of $R$ cannot enter this window. Each zero is simple and the two nonzero radial solutions become proportional, giving a rank-one residue per angular and base eigenchannel.

These channel statements also count the full resolvent. On annular test functions the matrix elements of the diagonal decomposition continue from the upper half-plane. At any pole all Laurent coefficients of negative degree are determined by these matrix elements, by completeness on annuli and interior elliptic regularity across the zero section. In particular an extra polar part supported on that section is impossible. Only finitely many channels from (2) can meet a fixed window at fixed $h$. Ranks add in their orthogonal angular and base spaces. The change from $\lambda$ to $z$ has nonzero derivative there, so the contour rank in the question gives exactly this count.

## Counting in a fixed-width window

We detail the frequency input. For each fixed $\ell$, let $r_\ell=\operatorname{rank}\mathcal H_\ell$. In an interval $[L+A,L+B]$ with fixed $A<B$, the number of real $R$ with multiplicity is

$$
 r_\ell\,m\,\frac{\omega_m\operatorname{vol}(Y)}{(2\pi)^m}
 L^{m-1}(B-A)+o(L^{m-1}). \tag{3}
$$

Endpoints can move by $o(1)$ by squeezing. In particular the **scalar** $\ell=0$ case suffices for the lower bound, directly by the aperiodic Weyl law ([Zelditch, §8.4](https://sites.math.northwestern.edu/zelditch/Eigenfunction.pdf)). Periodic geodesics are a countable union of orbits of measure zero.

Here are details for the bundle version of (3). Work first with frequencies $\sqrt\mu$. Test their translates by $-L$ against a Schwartz function with compactly supported smooth Fourier transform. In the half-wave trace the small-time Weyl contribution is the scalar principal term times $r_\ell$, since the principal symbol of the square root is $|\xi|I$. In local coordinates the leading amplitude at time zero is the identity and radial integration of the principal volume gives $m\omega_m L^{m-1}$ times the integral of the test function, with the usual volume and $(2\pi)^{-m}$ factors. Lower symbol orders contribute $O(L^{m-2})$. Away from zero each closed orbit in the fixed time range contributes $O(1)$ by the isolated nondegenerate orbit trace formula, with the connection entering through parallel transport (see [Čekić and Lefeuvre, §4, formula (4.1)](https://arxiv.org/pdf/2209.11109)). Negative curvature gives finitely many such orbits in a bounded time interval. Simplicity of the length spectrum is unnecessary for this estimate since one can localize near each orbit in phase space before adding their contributions at identical times. These terms are lower order since $m\ge2$.

For clarity, pass to intervals by first using a nonnegative band-limited Schwartz majorant of $1_{[-1,1]}$ (square a dilated real Schwartz function with smooth compact Fourier support and nonzero value at zero, then rescale). This bounds counts in each unit interval about $u\ge0$ by $O((1+u)^{m-1})$. Thus the translated counting measures divided by $L^{m-1}$ are uniformly bounded on Schwartz tests in a fixed weighted supremum norm. Smooth Fourier cutoffs approximate every compactly supported smooth test in that norm. The limiting measure is constant times Lebesgue measure, so continuous upper and lower approximation yields (3). Replacing $\sqrt\mu$ by $R$ changes endpoints by $O(L^{-1})$.

Finally the window itself forces $\lambda=\sqrt E/h+O(1)$, hence only bounded $t$ occur. Put $R=\sqrt E/h+u$. Equation (2) gives

$$
 \operatorname{Re}z=E+2h\sqrt E\,u+h^2(u^2+\rho^2-b_t^2),
 \qquad -\operatorname{Im}z/h=2b_t(\sqrt E+hu).
$$

So the real window has limiting $u$ interval $[-1/(2\sqrt E),1/(2\sqrt E)]$. At the threshold $\gamma=2b_t\sqrt E$ the width condition keeps exactly the part $u\le0$. Above or below threshold the whole or none of the interval survives. Summing (3) now gives (1), since $\sum_{\ell+2j=t}r_\ell=\binom{q+t-1}{t}$ by the harmonic decomposition of degree $t$ homogeneous polynomials in $q$ variables. The same identity holds with the two parities for $q=1$.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
