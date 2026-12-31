# PC-8616 · A positive-flux family with pressure-to-advection ratio tending to one fifth

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Pressure contribution to the squared-speed correlation at large spatial dimension](https://openrsi.foundation/openrsi-physics/commons/p/PC-008616/)

**Full solution**

Pressure need not be subleading under the stated ensemble and scale assumptions. I construct smooth stationary homogeneous isotropic Navier–Stokes ensembles with variance one per component, forcing supported at vanishing wavenumbers, and forward kinetic energy flux tending to one across an expanding band. At every fixed nonzero separation the two divergences have ratio $1/5+o(1)$ even though $\|p\|_2/\||v|^2\|_2\to0$. This tests the general large-scale stochastic forcing formulation.

The forcing is colored, non-Gaussian and dimension-dependent. The examples have a structured invariant subspace and nonlocal transfer. They disprove a universal deduction from the stated statistical and scale assumptions. They do not determine the ratio for Gaussian white pumping, dynamically selected chaotic states or a prescribed local cascade.

## 1. Claim and scope

Write $Q=|v|^2$ and define
$$
 P(r)=\langle(v\cdot\nabla p)(r)Q(0)\rangle,\qquad
 A(r)=\tfrac12\langle(v\cdot\nabla Q)(r)Q(0)\rangle .
$$
These are the proposed divergences by incompressibility. I give a counterexample to a universal $P=o(A)$ for the general large-scale stochastic forcing in the question. It even has a positive asymptotically constant forward spectral energy flux. It uses a special invariant class of Navier–Stokes flows. It does **not** settle the separate Gaussian white forcing case. There is no claim about typicality, ergodicity, scale locality or selection of these stationary laws from generic initial data.

Use the subsequence $d=m^{12}$, $m$ a large integer. The parameters are
$$
 J=m^2,\quad U=m^5,\quad N=m^7,\quad G=m^{1/4},
 \qquad \nu=UG/N^3 .
$$
All coordinates in the building blocks below are phase coordinates, i.e. physical coordinates divided by $G$, with period $2\pi$. All phases are translated independently and uniformly. Take $J$ independent copies of a group consisting of two planar blocks and a three-coordinate shear block. Use mutually orthogonal coordinate spaces, extending fields by zero in the unused components. Each block depends only on its own coordinates. Rotate the whole field and the forcing by a common independent Haar orthogonal matrix in $\mathbb R^d$. This gives spatial homogeneity and full isotropy on Euclidean space. The common rotation makes the distribution of the phase displacement for a fixed separation of length $r$ a uniform direction times $r/G$.

The velocity is the orthogonal sum of the block velocities. The pressure is the sum of the mean-zero block pressures. Cross advections vanish identically. Each summand in $P$ or $A$ pairs only with its own $Q$ because, conditional on the rotation, the spatial average of a divergence within a block is zero. This cancellation occurs **before** taking the large-$d$ limit. In particular the full mean energy cannot be used as a multiplicative factor in estimating either divergence.

## 2. Planar blocks with known pressure

For a finite list of $(k,s)$ use the real planar field
$$
 b(x)=\sum_{k} i u_k e^{ik\cdot x},\qquad
 u_k=s(-k_2,k_1),\qquad u_{-k}=-u_k ,
$$
where both signs of each listed vector are included in the sum. The lists are

* $B$ uses $((1,0),1),((0,1),2),((1,1),1)$.
* $C$ uses $((1,0),1),((0,1),1),((1,1),1),((2,-1),1)$.

Let $\pi$ be determined by $\Delta\pi=-\partial_i\partial_j(b_i b_j)$. Take physical velocities $Hh(t)b$, pressures $H^2h(t)^2\pi$ and prescribe the following random body force, with derivatives here in phase coordinates,
$$
 Hh'b+\frac{H^2 h^2}{G}\big[(b\cdot\nabla)b+\nabla\pi\big]
 -\frac{\nu Hh}{G^2}\Delta b.
$$
All coefficients are specified in advance. For each block take $h=1+\tfrac12\cos(\omega t+\Theta)$ with $\Theta$ uniform and $\omega$ uniform on $[1,2]$, independently. This is a stationary stochastic forcing with bounded temporal frequencies. It is solenoidal with spatial support $0<|k|_{\rm phys}\le2\sqrt5/G$. Substitution verifies Navier–Stokes. The amplitude $H$ is set in §4.

For $q=|b|^2$ and $D=b\cdot\nabla$, write
$$
 T_s(a)=\langle Da\,(-\Delta)^s q\rangle_{\rm phase}.
$$
The exact entries are

| field | $\langle q\rangle$ | $T_0(\pi)$ | $T_1(\pi)$ | $T_0(q/2)$ | $T_1(q/2)$ |
|---|---:|---:|---:|---:|---:|
| $B$ | 14 | $48/5$ | $312/5$ | 0 | $-24$ |
| $C$ | 18 | $-48/5$ | $-64$ | 0 | $16$ |

For a direct computation use $q_h=-\sum_{k+l=h}u_k\cdot u_l$ and $\pi_h=\sum_{k+l=h}(h\cdot u_k)(h\cdot u_l)/|h|^2$ for $h\ne0$, with $\pi_0=0$. Then
$$
 T_s(a)=-\sum_{k,l}(u_k\cdot l)a_l q_{-k-l}|k+l|^{2s}.
$$
Use the multiplier one at $s=0$. The verifier computes this finite sum in rational arithmetic.

The isotropic average of a phase factor with frequency $h$ equals
$$
 1-\frac{|h|^2 r^2}{2dG^2}+O\left(\frac{|h|^4 r^4}{d^2G^4}\right),
$$
by the second and fourth moments $1/d$ and $3/[d(d+2)]$ of a uniform direction coordinate and the cosine remainder. Both constant terms cancel upon summing the two blocks. Since the lists are fixed, their combined contribution over all copies is
$$
 \binom{P_{\rm pl}}{A_{\rm pl}}
 =
 \frac{JH^5\mathbb E[h^5]}{G}
 \left[\frac{r^2}{2dG^2}\binom{8/5}{8}
    +O_r(d^{-2}G^{-4})\right].                                      \tag{1}
$$

## 3. A forward transfer driven only at the first harmonic

In a separate three-coordinate block take velocity
$$
 (U\sin y,0,w),\qquad w=\beta\,\Re(e^{ix}W(y)).
$$
The pressure vanishes and the forcing is
$$
 (\nu U G^{-2}\sin y,0,\beta U G^{-1}\cos x).
$$
Here $W$ satisfies the periodic equation
$$
 [N^{-3}(1-\partial_y^2)+i\sin y]W=1.                                 \tag{2}
$$
Indeed the last velocity component is advected by the first. This is the familiar two-dimensional three-component reduction. The solution of (2) is unique and smooth by coercivity and elliptic regularity at each finite $N$.

Here are uniform estimates, using normalized circle measure. Set $v=N^{-3}$ in the recurrence only. Write $W_n=(-1)^n b_n$, $W_{-n}=b_n$ for $n\ge0$. The equations are
$$
 vb_0+b_1=1,\qquad b_{n-1}=b_{n+1}+2v(1+n^2)b_n\quad(n\ge1).
$$
The coefficients are nonnegative. To see this, impose $b_{M+1}=0$, propagate backwards from $b_M>0$, then normalize by the first equation. These are exactly Fourier Galerkin solutions. For fixed $N$ coercivity gives convergence to (2), hence the inequalities survive. Each parity subsequence decreases, so $b_{\rm odd}\le1$ and $b_{\rm even}\le b_0$.

For $1\le j\le N$, telescoping at odd indices gives $b_{2j}\ge b_0-C$ since $v\sum_{n\le2N+1}(1+n^2)$ is bounded. Telescoping at even indices gives
$$
 1\ge b_1\ge 2v\sum_{j=1}^N(1+4j^2)b_{2j}.
$$
Thus $b_0\le C'$. Conversely $b_{2j+1}\ge1-C''b_0$ for $0\le j\le N$ by the same even-index sum and $b_1=1-vb_0$. Summing at odd indices bounds $b_0$ below by a positive constant. Consequently
$$
 b_0\asymp1,\qquad v(\|W\|_2^2+\|W'\|_2^2)=b_0,\quad
 \|W\|_2^2=O(N),\quad \|W\|_\infty=O(N).
$$
The equality follows by taking the real part against $\bar W$. For the last two estimates use the coefficient bound up to $N$, and on the tail use the derivative norm, with Cauchy–Schwarz and $\sum_{n>N}n^{-2}\le1/N$ for the absolute Fourier sum. In particular $\langle|W|^4\rangle=O(N^3)$.

Choose $\beta^2=2G/(J U b_0)$. Total input into the $J$ out-of-plane components is exactly $J\beta^2 U b_0/(2G)=1$. It is dissipated by (2). The fraction dissipated below physical wavenumber $K$ is at most $C(1+KG)^3/N^3$, by the coefficient bound. All the large-scale velocities together dissipate $O(\nu d/G^2)=o(1)$, using §4. Thus by the stationary low-pass energy identity the outgoing nonlinear kinetic energy flux is $1+o(1)$ whenever
$$
 1\ll KG\ll N .
$$
In particular $K=1/r$ and even $K=\sqrt d/r$ lie inside the band at fixed $r>0$. The latter check accounts for projection onto a random direction in high dimension. This gives an explicit separation from both the forcing and the dissipation. The flux is due to highly structured shear transfer. More explicitly, wavenumbers at most $\delta N/G$ dissipate at most $O(\delta^3)+o(1)$ of the total. The dissipation length thus vanishes compared with the fixed displacement even after allowing a projection factor $\sqrt{d}$, since $G\sqrt{d}/N=m^{-3/4}$. In contrast the forcing scale grows like $G$.

## 4. Normalization and comparison

The mean energy of all shear blocks is
$$
 E_s=J(U^2/2+\beta^2\|W\|_2^2/2)=d/2+O(JG).
$$
Choose $H^2=(d-E_s)/(32J\,\mathbb E h^2)$, positive for large $m$ and comparable to $U^2$. Thus $\mathbb E|v|^2=d$ and each component has variance one. Independence of translated mean-zero planar pressures gives $\|p\|_2=O(\sqrt J H^2)=O(m^{11})$. Since $\|Q\|_2\ge d=m^{12}$, pressure is small in that comparison.

In the shear block $v\cdot\nabla Q=U G^{-1}\sin y\,\partial_x w^2$. Pairing with the shear part of $Q(0)$ gives zero by averaging in $x$. For the remaining term $|\partial_x w^2|\le2\beta^2|W|^2$ and Cauchy–Schwarz bound the full contribution uniformly in separation,
$$
 |A_s|\le C J (U/G)\beta^4 N^3=O(m^{14}G),\qquad P_s=0 .
$$
By (1) the planar leading order is $\asymp_r J U^5/(dG^3)=m^{15}/G^3$ up to constants. To make the error strictly smaller we use the following improved shear estimate. From (2) the Fourier coefficients of $i\sin y\,W$ have absolute sum bounded by
$$
 1+v\sum_{n\in\mathbb Z}(1+n^2)|W_n| \le C.
$$
Indeed $2v(1+n^2)b_n=b_{n-1}-b_{n+1}$ telescopes for $n\ge1$. Hence $|\sin y\,\partial_x w^2|\le C\beta^2 |W|$. Cauchy–Schwarz now gives
$$
 |A_s|\le C J(U/G)\beta^4\|W\|_2\|W\|_4^2
       =O(m^{14}G/N).
$$
This is negligible since $G^4=m$ and $N\to\infty$. Thus at each fixed $r>0$ the denominator is eventually positive and
$$
 \lim_{m\to\infty}P(r)/A(r)=\frac{8/5}{8}=\frac15 .
$$

The fifth-order terms are dominated by large-scale correlations even at displacements in the kinetic energy flux band. That is precisely a caveat about using scale separation and a pressure-amplitude estimate alone. The forcing has strong solenoidal large-scale terms with zero mean work as well as the energy-injecting terms. A bound on forcing amplitudes, Gaussianity, irreducibility, or locality assumptions could select a different class.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008616/)

G. Falkovich, I. Fouxon and Y. Oz, [New relations for correlation functions in Navier–Stokes turbulence](https://arxiv.org/abs/0909.3404), especially the discussion of (15) and (21)–(22) in the preprint. Their argument motivates the comparison of the two divergences.

A. Alexakis and L. Biferale, [Cascades and transitions in turbulent flows](https://arxiv.org/pdf/1808.06186), discussion of two-dimensional three-component flows. The out-of-plane velocity acting as a transported scalar is standard. The matched family, finite pressure moments and scale estimates below are the proposed construction.
