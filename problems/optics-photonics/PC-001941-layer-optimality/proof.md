# PC-1941 · Sharp finite-thickness dielectric bounds with a regular zero-loss limit

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Consider a nonmagnetic slab between identical vacuum half spaces at normal incidence. Use $x=k_0 z$, total length $L=k_0\ell$, time convention $e^{-i\omega t}$ and relative permittivity $u(x)+i\gamma(x)$ with $1\le u\le N^2$, $N>1$, $\gamma\ge0$. Allow every measurable $u$ in the box and write $\Gamma=\int_0^L\gamma$. We optimize the single-frequency attenuation $-\log|t|$ of the transmission amplitude. This remains informative for nearly perfect mirrors. In the lossless case we obtain the exact maximum reflectance too.

The optimization below needs at most $1+\lfloor NL/\pi\rfloor$ scalar monotone inversions, regardless of how finely the slab is discretized. The optimum is attained by binary layers. No upper limit on contrast or electrical thickness is required.

## A local phase constraint and its sharp dual

Let $\Phi(L)$ be the maximal log spectral norm of the lossless transfer matrix in coordinates $(E,E')$. As the matrix is real, we can maximize over real initial unit vectors. For $E''+uE=0$ use $(E,E')=r(\cos\theta,-\sin\theta)$. Differentiation gives
$$
 \theta'=1+(u-1)\cos^2\theta,\qquad
 (\log r)'=(u-1)\sin\theta\cos\theta.
$$
Put $K=N^2-1$, $D(\theta)=1+K\cos^2\theta$ and $v=dx/d\theta$. The exact local constraints are
$$
 1/D\le v\le1,\quad dx=v\,d\theta,\quad
 d\log r=\tan\theta(1-v)\,d\theta.
$$
At the isolated poles the last density extends by zero in the sense of its uniform envelope. Conversely the corresponding $u$ is recovered from the first differential equation almost everywhere.

Charge a price $\lambda\ge0$ per unit length. The upper envelope of log gain less price is the periodic function
$$
 g(\theta)=\max\{-\lambda,(K\sin\theta\cos\theta-\lambda)/D(\theta)\}.
$$
The high material wins when $\tan\theta>-\lambda$. If the total angle traverses $p$ whole half-turns and a remainder, then $p\pi/N\le L$ by integrating $1/D$. For any such trajectory
$$
 \log(r_f/r_i)\le\lambda L+p(G-\lambda T)+(G_+-\lambda T_+).
$$
Here $G,T$ are the gain and time for one period of the maximizing rule and $G_+,T_+$ are those on the positive arc of $g$ in one period. Indeed any residual interval of length below $\pi$ contributes at most the integral of the positive part. The positive arc is connected modulo $\pi$, which makes that bound attainable.

For $h=\arctan\lambda$ integration gives
$$
 T=\pi/2-h+(\pi/2+\arctan(\lambda/N))/N,\qquad G=\tfrac12\log D(h).
$$
When $\lambda<K/2$, put $a=\frac12\arcsin(2\lambda/K)$, $b=\pi/2-a$. Then
$$
 T_+=\frac{\arctan(\tan b/N)-\arctan(\tan a/N)}{N},
 \qquad G_+=\tfrac12\log(D(a)/D(b)).
$$
Use continuous endpoint values. When $\lambda\ge K/2$ both arc quantities vanish. These integrals follow from $d\theta/D=d[\arctan(\tan\theta/N)]/N$ on a branch and high-material gain density $-D'/(2D)$. The rule uses high material on $(-h,\pi/2)$ modulo $\pi$.

For each integer $0\le p\le NL/\pi$ take $\lambda=0$ if $L\ge pT(0)+T_+(0)$. Otherwise solve
$$
 pT(\lambda)+T_+(\lambda)=L.
$$
This continuous function decreases to $p\pi/N$ because the fast portion grows and the positive arc shrinks. At the limiting endpoint use $\lambda=\infty$ and zero gain. The displayed dual bound becomes $pG+G_+$. At the limiting endpoint this follows directly since minimum length requires high material almost everywhere and no residual angle.

**Equality construction.** Start at angle $a$ if the positive arc exists, follow the maximizing rule for $p$ periods, then traverse $[a,b]$. For an empty arc start at zero and use just $p$ periods. If the zero-price construction leaves slack, append that length of vacuum, a norm-preserving rotation. This padding may change the angular count, which is immaterial since the maximum is over all counts. Each candidate gain is therefore achievable and
$$
 \boxed{\displaystyle \Phi(L)=\max_p(pG+G_+).}
$$
The Wronskian fixes the determinant to one. The unitary traveling-wave change of basis has columns $(1,\pm i)^t/\sqrt2$. In this basis the lossless transfer has conjugate diagonal and conjugate off-diagonal entries, of moduli $\cosh f,\sinh f$ for log norm $f$ (their squared difference is one and their sum is the norm). Outgoing boundary conditions give $t=1/M_{22}$ and reflection amplitude $-M_{21}/M_{22}$. Thus the exact optimal attenuation is $\log\cosh\Phi$ and maximal power reflectance is $\tanh^2\Phi$.

## Controlled low-loss extension

Define $C=N^2e^{\pi/2}$. We first prove
$$
 \Phi(s)+\Phi(t)\le\Phi(s+t)+\log C.
$$
Between optimal segments insert a uniform high-index spacer rotating the output maximizing direction of the first onto the input maximizing line of the second. The angular time needed is at most $\pi/N$ and the norm loss at most a factor $N$, by the explicit high-index matrix with rows $(\cos Nx,\sin Nx/N)$ and $(-N\sin Nx,\cos Nx)$. Pad to $\pi/N$ with vacuum at the end. Submultiplicativity then costs at most another $e^{\Phi(\pi/N)}$. In coordinates $(N E,E')$ the symmetric part of the generator has norm $(N-u/N)/2\le N/2$. Integrating the log norm derivative and undoing the rescaling gives $e^{\Phi(\pi/N)}\le Ne^{\pi/2}$, proving the estimate.

For the same real profile compare the lossy transfer $M_\gamma$ to $M_0$. The added generator has only one nonzero entry $-i\gamma$ in position $(2,1)$. Iterating variation of constants, the term with $j$ insertions contains $j+1$ real-profile propagators. Their norm product is at most $e^{\Phi(L)} C^j$ by the preceding estimate. Integration over ordered points gives $\Gamma^j/j!$, whence
$$
 \|M_\gamma-M_0\|_2\le e^{\Phi(L)}\delta,\qquad
 \delta=\exp(C\Gamma)-1.
$$
The traveling-wave basis is unitary and the determinant remains one. For any prescribed loss profile the optimal attenuation $A_\gamma$ therefore obeys
$$
 \log\cosh\Phi+\log(1-2\delta)
 \ \le A_\gamma\ \le
 \log\cosh\Phi+\log(1+2\delta).
$$
Use the lower bound for $2\delta<1$ by applying the loss to the lossless optimum. The upper bound holds always. These also work for a material-dependent loss of total at most $\Gamma$ when every real design has an allowed such implementation. The error is uniform in slab length at fixed integrated loss, with a polynomial small-loss coefficient in $N$.

## Numerical conditioning and scope

Bisect in $h$ on a compact interval. Use $\operatorname{atan2}(\sin h,N\cos h)$ and the analogous expression for the arc endpoints. The gain never requires subtracting two large transfer solutions. For an explicit residual certificate at a finite price with $F=pT+T_+$, the trial dual value is $B=pG+G_++\lambda(L-F)$. If $F\le L$, padding realizes $pG+G_+$. If $F>L$, trimming the trajectory loses at most $K(F-L)/2$ by the differential equation. Thus the indexed upper bound exceeds a feasible global lower bound by at most $(\lambda+K/2)|L-F|$. Candidates very near minimum length can instead use $pG+G_+$ bracketed at the two bisection endpoints, since both gains are nonincreasing. Compute $\log\cosh f=f+\log(1+e^{-2f})-\log2$ and use expm1 for $\delta$. These operations have no inverse-loss factor. The approach concerns stratified normal-incidence optics. It gives no bound for arbitrary lateral patterns or for large fixed absorption as thickness diverges.
