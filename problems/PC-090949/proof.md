# A shape-uniform spectral gap between standing-wave transparency lines

The corrected meridian density retains the radius. The new estimate gives C₁₂ > 1/√3, enough for every downstream use of 1/2.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10019#issuecomment-8116988144) supplied the missing radius and suggested the stronger correlation estimate.

Set $p_i=n k_i$, $R=\max_{\bar D}|x|$, $H=\max_{\bar D}|z|$. I obtain the following necessary condition, without any near-ball or curvature condition:
$$
 (p_2^2-p_1^2)^2 R^2>8p_1p_2 .
$$
In particular $R(p_2-p_1)>4/3$, and for ratios tending to one the liminf of this normalized gap is at least $\sqrt 2$. There is also a sum rule restricting clusters of three or more lines. This concerns a fixed body as in [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/8483).

## Correlated Neumann data

Convolve $\mathbf1_D\cos(k_i z)$ with the outgoing fundamental solution with sign chosen for $(\Delta+p_i^2)w_i=\mathbf1_D\cos(k_i z)$. The defining integrals say that the far field is zero. Exterior uniqueness gives a zero exterior. The interior solution has zero Dirichlet and Neumann traces by volume-potential regularity, and is smooth up to the boundary by the interior Dirichlet problem. It is real by Cauchy uniqueness for the imaginary part. Only the normal-normal entry of its boundary Hessian can be nonzero since the entire gradient vanishes there. By the equation that entry is $\cos(k_i z)$. Therefore $\partial_1w_i$ is a nonzero Dirichlet eigenfunction with normal derivative $\nu_1\cos(k_i z)$. Normalize it by its positive $L^2$ norm to get $v_i$.

Let $\sigma$ be the probability measure on the boundary proportional to $(x\cdot\nu)\nu_1^2 dS$, and write $c_i=\cos(k_i z)$. The weighted correlation of the normal data is
$$
 C_{12}=\frac{\mathbb E_\sigma[c_1 c_2]}
 {\sqrt{\mathbb E_\sigma c_1^2\,\mathbb E_\sigma c_2^2}}
 \ge\sqrt{\mathbb E_\sigma c_2^2}.
$$
Here $1\ge c_1\ge c_2>0$. In fact $C_{12}>1/2$ uniformly. To see this, parametrize the upper side by the radius $a(z)$, $0<z<H$, which is decreasing and concave. Integrating the azimuth and using symmetry gives density proportional to
$$
 a(a-za')h,\qquad h=(1+a'^2)^{-1}.
$$
The area element is $a\sqrt{1+a'^2}\,dz\,d\phi$. Set $F=a^2$. Since $h$ decreases, integration by parts gives $\int -zF'h/2\le\int Fh/2$. Indeed the upper endpoint term $-zFh/2$ is nonpositive even on a truncated interval and $\int zF\,dh\le0$. Thus the total weight is at most $3\int Fh/2$. Both $Fh$ and $\cos^2(\pi z/(2H))$ decrease. Integrating the product of pairwise differences gives
$$
 \int c_2^2a(a-za')h >\int\cos^2(\pi z/(2H))a^2h\ge\tfrac12\int a^2h .
$$
Dividing gives $\mathbb E_\sigma c_2^2>1/3$, hence $C_{12}>1/\sqrt3>1/2$. This is where both the antinode and meridian hypotheses enter.

## A quadratic rather than linear spectral difference

Use the identity underlying [Barnett's boundary quasi-orthogonality](https://arxiv.org/abs/math-ph/0601006). For clarity, with $A=-\Delta$, $X=x\cdot\nabla$ and $\lambda_i=p_i^2$, Green's formula and $[A,X]=2A$ give
$$
 \int_{\partial D}(x\cdot\nu)\partial_\nu v_i\,\partial_\nu v_j
 =2\lambda_j\delta_{ij}+(\lambda_j-\lambda_i)\langle v_i,Xv_j\rangle .
$$
On the off-diagonal $[A,|x|^2]=-6-4X$ and $|x|^2v_j$ satisfies the Dirichlet condition. Thus the integral is $(\lambda_j-\lambda_i)^2\langle v_i,|x|^2v_j\rangle/4$. The diagonal identity normalizes the left side for $i\ne j$ to $2p_i p_j C_{ij}$. Consequently
$$
 \langle v_i,(|x|^2-R^2/2)v_j\rangle
 >\frac{4p_i p_j}{(p_j^2-p_i^2)^2}.
$$
The operator norm of the multiplier is at most $R^2/2$, proving the claimed pair bound. If $p_2/p_1\le2$, then $8p_1p_2/(p_1+p_2)^2\ge16/9$. Otherwise the gap exceeds $p_1$, with $p_1R\ge\pi$ by first-eigenvalue comparison with the enclosing ball.

For a list of distinct transparent lines in the same antinode regime, Bessel's inequality applied to the centered multiplier times $v_j$ gives the stronger joint restriction
$$
 \sum_{i\ne j}\frac{16p_i^2p_j^2}{(p_j^2-p_i^2)^4}\le R^4/4 .
$$
Alternatively the dimensionless adjacent spacing exceeds $4/3$ by the two cases above, so a list of $m$ lines has $4(m-1)/3<n\pi R/(2H)$.

The proposal's separate lower bounds on the first and second internal sizes do not themselves imply a gap at arbitrarily high internal size. This argument rules out close lines there as well. It leaves widely spaced lines on general convex bodies open.
