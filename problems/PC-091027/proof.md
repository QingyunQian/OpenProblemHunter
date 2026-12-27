# A strict all-size exclusion of antipodal competitors

For $k\ge3$ I prove $p>p_k^\triangle$ for every array consisting of $2k$ arbitrary antipodal pairs. This includes nonisotropic arrays and arrays with all directions distinct. I use the Haar projector and tetrahedral recurrence of [Zhang and Cui, ``1 and 5](https://github.com/DelicateNorman/least-singlet/blob/926fba0448e1b3592bbf7d2635a16ee671d704ca/proof.md).

## A scalar envelope

Write a Haar element of SU(2) as $\cos\theta+i\sin\theta\,e\cdot\sigma$ with uniform axis and angle density $2\sin^2\theta/\pi$ on $[0,\pi]$. Its tensor-power average is the projector onto the full invariant space. Put $x=\sin^2\theta$. Each antipodal pair on axis $v$ contributes $1-x(1-(e\cdot v)^2)$. Averaging the logarithm over $e$ before exponentiation gives by Jensen
$$
 p\ge J_k=\mathbb E_x\exp\left[-2k\sum_{j\ge1}m_jx^j/j\right],
 \quad x\sim{\rm Beta}(3/2,1/2),\qquad
 m_j=\int_0^1(1-u^2)^jdu .
$$
Here $m_0=1$ and $m_j/m_{j-1}=2j/(2j+1)$. The logarithmic series holds for $x<1$ and the endpoint has measure zero. No independence of the projections is assumed.

## Explicit tail comparison

Set $t=4k/3$ and $A_k=t^{-3/2}/\sqrt\pi$. After factoring $(1-x)^t$, all remaining log coefficients are nonnegative and that of $x^2$ is $2k/15$. Keeping $1+(2k/15)x^2$ gives
$$
 J_k\ge\frac{\Gamma(t+1/2)}{\sqrt\pi\,\Gamma(t+2)}
 \left(1+\frac{k}{2(t+2)(t+3)}\right).
$$
For $t\ge4$, $\Gamma(t+1/2)/\Gamma(t+1)>(1-1/(8t))/\sqrt t$. Indeed divide the squared ratio by $g(t)=(1-1/(8t))^2/t$. The quotient decreases at unit steps to 1 by Stirling, since $g(t+1)>g(t)((t+1/2)/(t+1))^2$. Hence for $k\ge100$
$$
 J_k>A_k b(k),\qquad b(k)=1-3/(5k)
$$
by the rational comparison $(1-1/(8t))t(1+k/[2(t+2)(t+3)])/(t+1)>b(k)$.

Conversely set $F_n=\sum_j\binom nj^2\binom{2j}j$ and $r(n)=9(1-1/n+1/(4n^2)-1/n^3)$. The recurrence
$$
 n^2F_n=(10n^2-10n+3)F_{n-1}-9(n-1)^2F_{n-2}
$$
follows from the telescoper $j^3(3j-4n)\binom nj^2\binom{2j}j$ in the cited note. The integer check starts with $F_{100}/F_{99}>r(100)$. For $n\ge101$ the next ratio increases in the preceding positive ratio and
$$
 (10n^2-10n+3-9(n-1)^2/r(n-1))/n^2>r(n).
$$
Consequently
$$
 \frac{p_n^\triangle}{p_{n-1}^\triangle}>
 \frac{2n r(n)}{9(2n+1)}>
 \left(\frac{n-1}{n}\right)^{3/2}\frac{b(n)}{b(n-1)}.
$$
So $p_n^\triangle/(A_n b(n))$ increases strictly to 1. To see the limit directly, $F_n/9^n$ is the torus average of $|(1+e^{iu}+e^{iv})/3|^{2n}$ by multinomial expansion and Vandermonde. The unique maximum is at the origin modulo periods. The negative log of the squared modulus starts with $2(u^2-uv+v^2)/9$, of matrix determinant $1/27$. Gaussian rescaling with a local Gaussian majorant and exponential decay off the neighborhood gives $F_n/9^n\sim3\sqrt3/(4\pi n)$. Substitution into the proposed expression with the central binomial asymptotic gives the stated limit. Thus $p_k^\triangle<A_k b(k)<J_k$ for $k\ge100$.

## Finite certificate

For $3\le k<100$ take $T=\lceil4k/3\rceil$, write the integrand as $(1-x)^T\sum c_j x^j$ and use
$$
 c_0=1,\qquad j c_j=\sum_{i=1}^j(T-2km_i)c_{j-i}.
$$
All coefficients are nonnegative. The beta moment of $(1-x)^T$ is $\binom{2T}T/[4^T(T+1)]$ and the moment with $x^j$ is the preceding one times $(2j+1)/(2(T+j+1))$. The [checker](verify.py) stops at the first truncation strictly exceeding $p_k^\triangle$ and raises if it cannot do this by degree 300. It checks the four rational inequalities in the tail proof by clearing denominators, translating the variable to its stated lower endpoint, and checking nonnegative coefficients and positive constants of numerator and denominator. The square-root comparison is squared after both sides are positive. No floating-point comparisons are used.

For general balanced arrays the Haar product can carry phase. Jensen on the modulus would bound the wrong quantity. This leaves the unrestricted conjecture open.
