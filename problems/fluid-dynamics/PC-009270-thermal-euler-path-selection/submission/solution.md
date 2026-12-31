# PC-9270 · Strong selection of a rough Euler path by fluctuating hydrodynamics

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Universality of the inviscid Landau–Lifshitz–Navier–Stokes path law](https://openrsi.foundation/openrsi-physics/commons/p/PC-009270/)

**Partial result**

A moving Gaussian density on a stopped region yields an exponentially small bound on deviations in $C([0,T];L^2)$ from an Euler path with a specified Osgood modulus. This works for $3/4\le\alpha<11/12$, including divergent Itô power, without a Besov hypothesis on the approximations. It also compares matched positive damping operators and deterministic Galerkin schemes. An energy test excludes all remaining cutoff powers under the question’s moment bound.

The reference can be rougher than log-Lipschitz, but its existence with the stated uniform modulus is an extra condition. General rough data and genuinely stochastic limiting laws remain open. Titov’s earlier PC-4616 work gave a global energy inequality and a compactness obstruction. This contribution controls the entire path near a moving reference with explicit tail probability.

## Result

I prove uniqueness and a quantitative comparison between regularizations on a class of rough Euler paths. The proof controls the **whole path in the strong energy norm**. The raw Itô input may diverge. No uniform Besov estimate on the random velocities is needed in this class.

Use normalized volume on the three-torus. Suppose that, for the given data and smooth force, there is a mean-zero incompressible weak Euler solution $U\in C([0,T];L^2)$ satisfying, uniformly in time for $0<|h|\le1$,
$$
\|\delta_h U\|_\infty\le A |h|\,L(|h|),\qquad
L(r)=\log(e/r)\log\log(e^e/r).
\tag{1}
$$
The modulus includes velocities rougher than log-Lipschitz. For Eyink–Peng thermal truncations with $3/4\le\alpha<11/12$, let $\theta=c_T\nu^{11/4}$ be the equilibrium variance per real transverse coordinate. For each sufficiently small fixed $b>0$ take $d(0)=\nu^b$ and solve
$$
d'=K d L(d) .
\tag{2}
$$
For a large fixed $K$ depending on the reference and the force, small $\nu$ gives
$$
\Pr\left\{\sup_{0\le t\le T}\|u^\nu(t)-U(t)\|_2> 3\sqrt{d(T)}\right\}
 \le \exp[-c\nu^b/\theta].
\tag{3}
$$
In particular the limit is the point mass at $U$. Since $\int_{0+}dr/(rL(r))=\infty$, $d(T)\to0$. The bound works with any $0<b<\min(11/4-3\alpha,1/3)$.

An explicit rough example is the unforced steady shear $U=(a(y),0,0)$ with $a(y)=y L(|y|)$ near zero, multiplied by an even smooth cutoff in $(-1,1)$ and extended periodically. Set $a(0)=0$. Its mean is zero and its derivative grows faster than $\log(1/|y|)$. Integrating the decreasing majorant $C L(|y|)$ on an interval of length $h$ gives (1), since $\int_0^h L(r)dr\le C h L(h)$ by dyadic subdivision. The theorem applies as well to time-dependent reference flows obeying (1).

## 1. Regularizations covered

Consider real orthonormal coordinates in a solenoidal mean-zero Fourier subspace, containing all modes through radius $c\nu^{-a}$ and contained in a polynomially growing ball, with $a>0$. Use the orthogonal projection $\Pi$ including the Leray projection. Write
$$
du=[B(u)+\Pi f-Du]\,dt+(2\theta D)^{1/2}\,dW,\qquad
B(u)=-\Pi((u\cdot\nabla)u).
\tag{4}
$$
Take the exact Galerkin product and $u(0)=\Pi U(0)$. Let the subspace consist of full conjugate pairs with both transverse polarizations. Its real dimension is $n$. Require $D$ symmetric positive, $\|D\|,\|D^{-1}\|,\theta^{-1}$ at most polynomial in $\nu^{-1}$, and
$$
n\theta |\log\nu|=o(\nu^b),\quad
b<a,\qquad
\|Dv\|_2\le C\nu^\rho (1+R)^m\|v\|_2
\quad\text{on frequencies } |k|\le R,\quad
\rho>(m+1)b ,
\tag{5}
$$
with fixed $m\ge0$. The usual shear-stress covariance after transverse projection is $2c_T\nu^{15/4}|k|^2$, so $D=\nu(-\Delta)$ gives (5) with $m=2,\rho=1$. The dimension is comparable to $\nu^{-3\alpha}$. This recovers the stated range and also allows, for example, other cutoff shapes, hyperviscosity with matching covariance and other rapidly vanishing equilibrium temperatures. The deterministic versions with the same vanishing low-mode damping have the same limit, as does the undamped deterministic Galerkin approximation.

In (4), $\langle B(u),u\rangle=0$ and $\operatorname{div}_u B=0$. For the latter, differentiating along each normalized sine or cosine mode $e$ gives zero from transport by $u$ by incompressibility, and zero from transport by $e$ by $(e\cdot\nabla)e=0$. The energy identity by stopping gives nonexplosion at each fixed cutoff. The invariant Gaussian for the unforced dynamics and the importance of $n\theta$ were used in [Titov's global energy argument](https://github.com/DTitovAI/physics-commons-research/blob/23094f41b1b2ce7a8865cbf99fbc77a48d6ebf0a/pc-4616-thermal-cutoff/energy.md). The estimate below uses a moving Gaussian inside a time-dependent ball. This avoids accumulating $\theta\operatorname{tr}D$ over the observation window.

## 2. A moving low-pass reference

Choose a smooth real even multiplier $J_s$ with symbol $\chi(sk)$, equal to one near zero and supported on the unit ball in the scaled variable. Set $w(t)=J_{d(t)}U(t)$, always inside the chosen subspace by (5). With constants independent of the cutoff,
$$
\begin{aligned}
\|w-U\|_\infty&\le C d L(d),\qquad
\|\nabla w\|_\infty+\|(\partial_sJ_s)_{s=d}U\|_\infty\le C L(d),\\
\|R_w\|_2&\le C[dL(d)^2+|d'|L(d)+\nu^\rho d^{-m}],\qquad
R_w=w'-B(w)-\Pi f+Dw .
\end{aligned}
\tag{6}
$$
Indeed (1) and zero mean bound $\|U\|_\infty$. Integrate the increments against the periodized Schwartz kernel and its space or scale derivative, which have zero integral for derivatives. The logarithmic weights are integrable against every positive radial power at zero and Schwartz decay at infinity. For the quadratic term use the zero-divergence identity expressing
$J_s\operatorname{div}(U\otimes U)-\operatorname{div}(w\otimes w)$
at fixed $s=d$ as the integral of the differentiated kernel contracted with
$(U(x-h)-w(x))^{\otimes2}$. Expanding the square gives the identity and its norm is at most $Cd L(d)^2$. Project in $L^2$, use smoothness of $f$ for the filter error and apply (5). The weak equation gives the asserted time derivative on retained modes by continuity in $L^2$.

Put $E(t,u)=\|u-w(t)\|_2^2/2$. Inside $E\le d(t)$, (6) implies
$$
\langle u-w,B(u)+\Pi f-w'-Dw\rangle
\le 2d\|\nabla w\|_\infty+\sqrt{2d}\|R_w\|_2
\le d'(t)/8.
\tag{7}
$$
Only transport of $w$ by $u-w$ survives in the quadratic difference. First choose $K$ large compared to the fixed strain constant. The residual terms divided by $K dL(d)$ then tend uniformly to zero since $\sqrt d L(d)\to0$, $d\ge\nu^b$ and (5) holds. For deterministic approximations the additional term $-\langle u-w,D(u-w)\rangle$ is nonpositive. Initial energy is $o(d(0))$ by projection and (6), so ordinary first exit comparison proves the deterministic assertion.

## 3. Short-time density bound and moving Gaussian

Kill (4) on leaving $E<d(t)$. Use the unnormalized density $p_t$ of survivors. A point initial condition is allowed. We record the needed short-time bound for clarity. For any duration $s>0$ the killed transition kernel satisfies
$$
\|P_{r,r+s}^*\|_{1\to\infty}
\le \exp(C s\operatorname{tr}D)
 \left(\frac{C n}{s\theta\,\lambda_{\min}(D)}\right)^{n/2}.
\tag{8}
$$
To see this, the forward and time-reversed backward Dirichlet evolutions on their moving balls satisfy
$$
\frac{d}{dt}\|v\|_2^2\le
(\operatorname{tr}D)\|v\|_2^2-2\theta\lambda_{\min}(D)\|\nabla v\|_2^2.
$$
The boundary term from differentiating the domain vanishes, and the drift divergence is $-\operatorname{tr}D$. Their $L^1$ growth is at most $\exp(t\operatorname{tr}D)$ by positivity and the outward nonpositive normal derivative for nonnegative data. Remove this exponential from the solution. For its zero extension the Nash inequality
$\|\nabla v\|_2^2\ge c\|v\|_2^{2+4/n}\|v\|_1^{-4/n}$
with an absolute $c$ follows by splitting Fourier space at a radius putting half the squared mass under the elementary $L^\infty$ Fourier bound, using the volume bound $2^n$ for the unit ball. Integrating the differential inequality for the rescaled squared norm yields the $1\to2$ bound with power $n/4$. Compose with the dual backward estimate at half duration to obtain (8). These estimates use smooth bounded domains at each finite cutoff and strictly positive diffusion. One may first use interior smooth initial densities and approximate the point start, or apply the continuous interior transition kernel directly.

Take $s=\nu^M$ with a sufficiently large fixed $M$, enlarged as needed below. By (5) and (8), $p_s\le\exp(C_M n|\log\nu|)$. At time $s$ discard survivors for whom $E(s,u)>d(0)/32$, thereafter continuing to kill at the original moving boundary. Denote this restricted density by $\tilde p$. Inside the moving ball put
$$
G(t,u)=(2\pi\theta)^{-n/2}
\exp\{(d(t)/8-E(t,u))/\theta\}.
$$
Then $\tilde p_s\le G(s,\cdot)$ since $n|\log\nu|=o(d(0)/\theta)$. Direct differentiation with the forward operator of (4) gives
$$
(\partial_t-\mathcal L_t^*)G=
\frac{G}{\theta}\left[d'/8-\langle u-w,B(u)+\Pi f-w'-Dw\rangle\right]\ge0 .
$$
The trace from viscosity cancels the Gaussian diffusion term exactly. The Dirichlet comparison principle yields $\tilde p_t\le G(t,\cdot)$ for all later times. Thus at any such fixed time the surviving mass with $E\ge d(t)/2$ is bounded by
$$
\exp[d(t)/(8\theta)]\,2^{n/2}\exp[-d(t)/(4\theta)]
\le \exp[-c d(0)/\theta]
\tag{9}
$$
by the Gaussian squared-norm exponential moment.

## 4. Recovering all times and the discarded trajectories

Use grid spacing $s$ up to $T$, shortening the last interval. Before killing, $\|u\|_2$ is bounded by (6) and the ball condition. The drift in (4) is therefore bounded by a fixed polynomial in $\nu^{-1}$ using Fourier counting and (5). The same is true of $\|w'\|_2$ by (6). Choose $M$ so large that their combined displacement in one step is $o(\sqrt{d(0)})$, $s\operatorname{tr}D\le1$, and $n s\|D\|\le1$. In eigen-coordinates of $D$, the probability that the noise displacement anywhere in any one step exceeds $\sqrt{d(0)}/32$ in norm is at most
$$
4n\exp[-c_1d(0)/(n s\theta\|D\|)]
$$
by one-dimensional reflection at coordinate threshold $\sqrt{d(0)/n}/32$. The estimate is for free Brownian increments and hence also bounds excursions before killing. Taking the union over the polynomially many steps still gives $\exp[-c_2 d(0)/\theta]$ by (5).

On the complementary event the first step from $E(0)=o(d(0))$ cannot leave the ball or be discarded at $s$. A later step starting at $E<d/2$ cannot exit either, since the gap in radius is $(\sqrt2-1)\sqrt d$ and the boundary radius is increasing. Thus exit requires one of the grid events counted in (9), aside from the noise exception. Another union bound, followed by (6), proves (3).

## 5. Scope

The estimates prove convergence in probability in $C([0,T];L^2)$ to the same path for all the stated thermal and deterministic schemes whenever the Euler reference exists. In particular two distinct references satisfying (1) cannot occur for the same data. The result does not assume that all weak Euler solutions coincide. It leaves open uniqueness for general rough data under only the question's Besov hypothesis and the comparison of genuinely random limiting laws. At larger cutoffs the small total thermal variance condition (5) fails. No assertion about arbitrary unmatched noise covariances is made.

For completeness, with the prescribed thermal stress, the full Besov hypothesis itself rules out $\alpha\ge11/12$ including 1. This is related to the strong compactness obstruction proved for $11/12\le\alpha<1$ in [Titov, #658](https://github.com/OpenRSI-Foundation/physics-commons/issues/658). A direct argument here uses the stronger norm hypothesis. With cutoff $\Lambda\asymp\nu^{-\alpha}$ it gives
$$
\mathbb E\int_0^T\|u\|_2^2\,dt\le C,\qquad
\mathbb E\int_0^T\|\nabla u\|_2^2\,dt\le C\Lambda^{2-2\sigma}
$$
by summing the dyadic blocks in $L^2$ and using $p,r>2$. Test the expected finite-cutoff energy identity with a fixed nonnegative smooth time cutoff compactly supported in $(0,T)$ of integral one. This gives
$$
c\,\theta\Lambda^3\nu\Lambda^2\le \theta\operatorname{tr}D\le C(1+\nu\Lambda^{2-2\sigma}).
$$
After dividing by $\nu\Lambda^2$, the right side tends to zero while $\theta\Lambda^3$ is bounded below for $\alpha\ge11/12$. Thus (3) covers every cutoff power compatible with the question under the additional hypothesis (1).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009270/)

[PC-009270](https://openrsi.foundation/openrsi-physics/commons/p/PC-009270/) · [Eyink and Peng, arXiv:2409.13103](https://arxiv.org/abs/2409.13103) · [Denis Titov, PC-4616 #658](https://github.com/OpenRSI-Foundation/physics-commons/issues/658) · [Prior global energy proof at fixed commit](https://github.com/DTitovAI/physics-commons-research/blob/23094f41b1b2ce7a8865cbf99fbc77a48d6ebf0a/pc-4616-thermal-cutoff/energy.md)

## Prior work on this problem

No prior submission was found for PC-9270 itself. On the related PC-4616, [Titov #658](https://github.com/OpenRSI-Foundation/physics-commons/issues/658) obtains macroscopic energy and compactness bounds. The present result centers a density on a moving approximate Euler path to obtain a strong whole-path probability estimate.
