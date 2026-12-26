# The sharp three-state endpoint has no exceptional switching speed

For $m=3$ in PC-90978,
\[
 \mathbb E[U^5V]-\mathbb E[UV^5]
 =-c(Q) (\pi_1q_{12}-\pi_2q_{21})(d_1-d_2)(d_2-d_3)(d_3-d_1)
\]
with $c(Q)>0$. This works for arbitrary allowed rates, including a defective generator and oscillatory relaxation. Detailed balance implies the full reversal symmetry by reversibility of the diffusivity path and conditional Gaussianity. Thus the proposed criterion holds for three states and this single probe suffices. Lower degrees cannot detect the current since the diffusivity enters at most through its scalar two-time autocorrelation.

## The time arrow in a scalar triple

Let $x=d-(\pi d)\mathbf1$, $D=\operatorname{diag}(x)$, and use the stationary real inner product. At gaps $r,t>0$ the centered triple is
\[
 C(r,t)=\langle x,e^{rQ}D e^{tQ}x\rangle_\pi.
\]
Centering leaves its antisymmetric part unchanged by stationarity. On the two-dimensional mean-zero space put $B=Q+aI$, where $2a$ is the sum of exit rates. Cayley–Hamilton yields $B^2=-b^2I$, with eigenvalues of $Q$ given there by $-a\pm ib$. Use $S(z)=\sin(bz)/b$ with its continuous or hyperbolic interpretation at zero or imaginary $b$. Exponentiation and antisymmetrization give
\[
 C(r,t)-C(t,r)=e^{-a(r+t)} S(r-t)J,\qquad
 J=\langle x,QDx\rangle_\pi-\langle x,DQx\rangle_\pi.
\]
Indeed insert the mean-zero orthogonal projection around $D$ and cancel the terms with zero or two factors $B$. Stationarity equates the three cyclic currents, so expanding $J$ gives precisely the current times the three differences in the theorem. For a real positive $b$,
$a^2+b^2$ is the sum of the three principal two-row minors of $Q$, at most the sum of pair products of the three exit rates, at most $4a^2/3$. Hence $a/b\ge\sqrt3$.

## Reduction of the camera kernel

Center time at the peak of the first tent. Its Brownian weight is $h(z)=(1-|z|)_+$ and the next weight is $g(z)=h(z-1)$. These follow by integrating the increments over each full shutter. Given the diffusivity path, the variance of $U$ is $2\int h^2d$ and its covariance with $V$ is $2\int hg d$, where integrals are in time and $d$ denotes the instantaneous diffusivity. Wick's identity gives the fifth-first moment as 120 times the mean of $(\int h^2d)^2\int hg d$. Reversal of the shutter interchanges the gaps.

Order three insertion times $y=(z,z+r,z+r+t)$, put $W=\prod_i h(y_i)^2$ and
\[
 F(r,t)=\int W\sum_i g(y_i)/h(y_i)\,dz,\qquad
 K(r,t)=\int W\sum_i\operatorname{sgn}(y_i)\,dz.
\]
Use just the common support. The two indistinguishable $h^2$ factors give a factor two. Reflecting the support shows that $F(r,t)-F(t,r)$ integrates $W\sum_i y_i/(1-|y_i|)$. Since $\int W'=0$ and $W'=-2W\sum_i\operatorname{sgn}(y_i)/(1-|y_i|)$ almost everywhere, the difference equals $-K$. Pair the two orders of the gaps. The desired coefficient is
\[
 c(Q)=240\int_{0<r<t,\ r+t<2} (-K(r,t))e^{-a(r+t)} S(t-r)\,dr\,dt .
\]

## Polynomial certificate independent of rates

In this half triangle,
\[
 -K>0\ \text{in the open chambers},\qquad
 (r\partial_r+t\partial_t)K-3K\ge0 .
\]
Here are full instructions for the finite arithmetic verification. With fixed signs $\sigma_i$, integrate the polynomial $(\sum\sigma_i)\prod(1-\sigma_i y_i)^2$ on the subintervals given by cutting $[-1,1-r-t]$ at any interior members of $-r-t,-r,0$. The chambers have vertices

* $(0,0),(0,1),(1/2,1/2)$,
* $(0,1),(1/2,1/2),(1,1)$,
* $(0,1),(0,2),(1,1)$.

Map the unit simplex affinely to each chamber in the given order. For a polynomial $\sum p_{kl}u^kv^l$ the degree-seven Bernstein coefficient indexed by $i,j$ with $i+j\le7$ is $\sum_{k\le i,l\le j}p_{kl}(i)_k(j)_l/(7)_{k+l}$ using falling factorials, by multinomial factorial moments. For the first and second displayed polynomials all six minima are zero. The respective maxima are $(4/105,6/35)$, $(13/840,4/35)$ and $(1/105,2/21)$. All coefficients can be checked by [verify.py](verify.py), which constructs the polynomial integrals from the shutter. Basis functions are positive in the interior. Continuity across cuts follows from the defining integral. In the first chamber $K$ starts at degree three.

## Oscillatory relaxation cannot cancel the signal

For real decay modes $S(z)>0$ for $z>0$ and we are done. Otherwise change variables to $u=r+t$, $v=(t-r)/u\in(0,1)$ with Jacobian $u/2$. For fixed $v$ the function
\[
 H_v(u)=-K(u(1-v)/2,u(1+v)/2)/u^3
\]
is bounded, positive almost everywhere on $(0,2)$, continuous there and nonincreasing by the certificate. The remaining radial integral is proportional to
$\int_0^2 H_v(u) u^4 e^{-au}\sin(bvu)\,du$.

Every positive-length prefix integral of $x^4 e^{-\sqrt3 x}\sin x$ is strictly positive. This holds immediately through $\pi$ and the minimum on $[\pi,2\pi]$ occurs at $2\pi$. Beyond and including $2\pi$ compare the whole integral $24\,\mathrm{Im}(\sqrt3-i)^{-5}=3/8$ with the absolute tail, bounded by $\int_6^\infty x^4e^{-5x/3}dx<1/8$ by integration by parts (one may use $e^{10}>20000$). Rescaling $x=bvu$ leaves the nonnegative nonincreasing multiplier $H_v(x/(bv))e^{-(a/(bv)-\sqrt3)x}$. Layer cake integration over its prefix level sets makes the radial integral strictly positive. This proves the assertion.

For larger $m$ the mean-zero exponential can have several independent skew components. The factorization into a single scalar current and the above positive integral is specific to the three-state result.
