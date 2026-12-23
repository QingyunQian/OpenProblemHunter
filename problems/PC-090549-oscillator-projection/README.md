# A meagre endpoint domain and nonlinear control in infinite projection

For [PC-90549](https://github.com/OpenRSI-Foundation/physics-commons/issues/3871) with the single step at $\pi$, fix $T\ge\pi$ and use interaction coordinates $`P(u)=e^{iHT}\psi(T)`$. We obtain two results.

* In a neighborhood of zero in real $`L^2(0,T)`$ the controls for which $`P(u)\in Y`$ form a **meagre set**. Even the mixed second variation at zero fails to be bounded into $Y$.
* For each $`\epsilon>0`$ there is a fixed infinite set of excited modes of natural density greater than $1-\epsilon$ on which every sufficiently small projected $Y$ target can be reached exactly, together with the ground coefficient's phase. The omitted excited modes have size quadratic in the prescribed data in $`D(H^{3/4})`$.

Neither assertion settles surjectivity onto a full $Y$ neighborhood. A meagre set of controls could still supply the required preimages. We address the nonlinear step following the linear moment problem in [Boussaïd and Duca, `5](https://arxiv.org/abs/2504.16641).

## 1. Analyticity in an intermediate space

Let $X$ have norm squared $`\sum_j(j+1)^{3/2}|z_j|^2`$. Put $`M_{jk}=\langle\phi_j,\mu\phi_k\rangle`$, $`b_j=M_{j0}`$. At the step the fixed-point Hermite estimates give $`\phi_j=O((j+1)^{-1/4})`$, $`\phi'_j=O((j+1)^{1/4})`$, the second also following by the lowering relation. We use the normalized asymptotic

$$
 \phi_n(\pi)=c(n+1)^{-1/4}
 \big[\cos\theta_n+O((n+1)^{-1/2})\big],
 \quad c=2^{1/4}/\sqrt\pi,\qquad
 \theta_n=\pi\sqrt{2n+1}-n\pi/2
$$

from the fixed-argument expansion ([DLMF `18.15(v)](https://dlmf.nist.gov/18.15#v), or `5 of the cited paper). For $j\ne k$, integration by parts gives

$$
 2(j-k)M_{jk}=\phi'_j(\pi)\phi_k(\pi)-\phi_j(\pi)\phi'_k(\pi).
$$

In particular $`b_j=\phi_0(\pi)\phi_{j-1}(\pi)/\sqrt{2j}`$ for $j\ge1$.

Write $J=j+1,K=k+1$. We show that for $`z\in C([0,T],X)`$ the integral

$$
 G(t)=\int_0^t e^{-iH(t-s)}u(s)\mu z(s)\,ds
$$

satisfies $`\|G\|_{CX}\le C_T\|u\|_2\|z\|_{CX}`$. Split rows and columns into dyadic blocks of $J,K$. On block pairs at index distance at most one the weighted matrix $`J^{3/4}M_{jk}K^{-3/4}`$ is bounded on $\ell^2$ by the contraction property of the unweighted block and a fixed factor for the weights. Summing the three block diagonals and integrating gives the bound there.

On the remaining pairs $`|J-K|\ge\max(J,K)/2`$, so the Wronskian bound gives

$$
J^{3/4}|M_{jk}|K^{-3/4}\le C/K.
$$

For each fixed $k$, Bessel's inequality on intervals of length $\pi$, using zero extension on the last one, bounds the $`\ell^2_j`$ norm of the integrals of $`e^{i(2j+1)s}u(s)K^{3/4}z_k(s)`$ over $`[0,t]`$ by $`C_T\|u K^{3/4}z_k\|_2`$. Sum this bound with weights $C/K$ by Cauchy–Schwarz in $k$. This proves the assertion. Continuity follows from the same estimate on time differences in the interaction picture and strong continuity of the group. Thus the mild equation has a norm-convergent Neumann expansion on a small complex $L^2$ ball and the endpoint is analytic and uniformly bounded into $X$ there. In physical $L^2$ it agrees with the unique mild solution.

## 2. A resonance transferring a well-coupled neighbor into a weak mode

Take $j=2l^2+2$ with $l\to\infty$. Then $j-1$ is odd and $`\sqrt{2j-1}=\sqrt{4l^2+3}=2l+O(1/l)`$. Thus the cosine for $`\phi_{j-1}(\pi)`$ is $`O(j^{-1/2})`$, while the one for $`\phi_{j-2}(\pi)`$ has modulus tending to one. The lowering identity $`\phi'_j=\sqrt{2j}\phi_{j-1}-x\phi_j`$ and the Wronskian now give

$$
 b_j=O(j^{-5/4}),\qquad |b_{j-1}|\asymp j^{-3/4},
 \qquad |M_{j,j-1}|\longrightarrow 1/\pi,\qquad M_{j,1}=O(j^{-5/4}).
$$

Indeed $`\phi_j(\pi)`$ also has leading cosine of modulus tending to one, $`\phi'_j(\pi)=O(j^{-1/4})`$, and the surviving adjacent Wronskian term has modulus tending to $\sqrt2 c^2$ before division by two.

Use $`h=1_{[0,\pi]}`$ and $`v_j=h\cos(2(j-1)t)`$. Put $`d_k=M_{jk}b_k`$. The mixed second variation is

$$
 D^2 P_j(0)[h,v_j]=-\frac{\pi}{4i}
 \left[d_{j-1}-d_j+d_0-d_1+
 \frac{-d_j+d_0-d_{2j-1}}{2j-1}\right]. \tag{1}
$$

To verify, integrate over $`0<s<t<\pi`$ with frequencies $2A$ at $t$ and $2B$ at $s$. For integer $A+B\ne0$ the integral divided by $`\pi/(2i)`$ equals $1/A$ for $B=0$, and $`-1_{A=0}/B`$ otherwise. Use $`(A,B)=(j-k,k+v),(j-k+v,k)`$ for $`v=\pm(j-1)`$ and average. The intermediate series is absolutely summable by the $\ell^2$ row and column bounds.

In (1) all terms except the first are $`o(j^{-3/4})`$, using also $`|M_{jk}|\le1`$. Hence $`j^{3/4}|D^2P_j(0)[h,v_j]|`$ stays bounded away from zero while $`j^{3/4}|b_j|\to0`$. The input norms are bounded. This rules out a bounded $Y$ second derivative.

## 3. Category consequence

In a sufficiently small real open ball around zero let $`E_m=\{u:\|P(u)\|_Y\le m\}`$, interpreting the norm by finite partial sums followed by the supremum. Each $`E_m`$ is relatively closed. If it contains a ball about $`u_*`$, consider the holomorphic functions of three scalar variables

$$
 f_j(a,b,d)=j^{3/4} P_j(a u_*+b h+d v_j)
$$

along the subsequence of Section 2. They are uniformly bounded on a common polydisc about zero with first radius greater than one and other radii positive: choose the radii so the argument remains inside the complex ball of Section 1, using the uniform norm bounds. On a real box near $`(1,0,0)`$ they tend uniformly to zero by $`m j^{3/4}|b_j|\to0`$. By normal compactness a subsequence converges locally uniformly to a holomorphic function, necessarily zero by applying the one-variable identity theorem in each coordinate. Its mixed derivative in $b,d$ at zero must also converge to zero by Cauchy's formula. This contradicts (1). Thus the countable union of the $`E_m`$ is meagre. Multiplication by the free phases does not affect membership in $Y$.

## 4. Infinite simultaneous projection

For $`0<\tau<1`$ use

$$
 S_\tau=\{j\ge1:j^{1/4}|\phi_{j-1}(\pi)|\ge c\tau\}.
$$

Its natural density is $`1-2\arcsin(\tau)/\pi`$. Indeed on each parity class of $n=j-1$, the fractional parts of $\sqrt{2n+1}$ are uniform. In each interval $`[m,m+1)`$ of square roots, the count in a fixed subinterval $`[m+a,m+b)`$ is $`((m+b)^2-(m+a)^2)/4+O(1)`$ from the arithmetic progression of radicands. Summing and allowing one final incomplete interval proves the assertion. The parity shift in the cosine preserves the limiting absolute-cosine law, and the vanishing asymptotic error does not affect threshold densities.

On $`S_\tau`$, $`|b_j|\asymp_\tau j^{-3/4}`$, so projection from $X$ to the restricted $Y$ is bounded. The real analytic map to $`(\arg P_0,(P_j/b_j)_{j\in S_\tau})`$ takes values in $`\mathbb R\oplus\ell^2(S_\tau;\mathbb C)`$ near zero. Restrict the real controls to $`[0,\pi]`$ with Fourier support in $`\{0\}\cup(\pm S_\tau)`$, extending by zero. The derivative is

$$
 u\mapsto\left(-b_0\int u,\ \left(-i\int u(t)e^{2ijt}\,dt\right)_{j\in S_\tau}\right),
$$

an isomorphism by the real Fourier series and $`b_0>0`$. The inverse function theorem gives exact matching with control norm bounded by a constant times data size. The other excited modes have zero linear response on this control subspace, hence quadratic $X$ size by Section 1. Ground modulus is determined by normalization including those omitted modes. Choosing $\tau$ small establishes the stated projection result. It does not prescribe the omitted modes or guarantee finite full $Y$ norm.

Run `python3 check.py` for the integer resonance table and a Hermite recurrence diagnostic. All asymptotic conclusions use the proof rather than finite sweeps.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
