# An exponentially growing window of nondecay in the quantum XY model

For [PC-90533](https://github.com/OpenRSI-Foundation/physics-commons/issues/3837) write $b=\beta J$. We prove that for some absolute $c_0>0$, for all sufficiently large finite $b$,

$$
 \liminf_{L\to\infty,\ L\ {\rm even}}G_{L,\beta}(x)\ge c_0
 \quad\text{whenever}\quad |x|\le \exp(10^{-4} b).
$$

This is a lower bound on an exponential distance window, uniform in temperature in that range. It implies an exponential lower bound on the spatial sum of the correlations in any such limit. It leaves the large-distance tail at each fixed temperature open, and we use even tori for reflection positivity.

Measure energy in units of $J$. Use $X,Y,Z$ for spin operators with eigenvalues $\pm1/2$. Write $C(x)=\langle X_0 X_x\rangle$, so $G=2C$ by symmetry. Put $a=C(e_1)$, $d=\langle Z_0 Z_{e_1}\rangle$. With $V=L^2$ and momenta $k$ in radians define

$$
 X_k=V^{-1/2}\sum_x e^{ik\cdot x} X_x,\quad
 S(k)=\langle X_k^* X_k\rangle,\qquad
 \gamma=(\cos k_1+\cos k_2)/2.
$$

Then $V^{-1}\sum\gamma S=a$.

## 1. Inputs to the infrared bound

The aligned $X$ product state has energy per site $-1/2$. The Gibbs variational principle and entropy at most $V\log2$ give $a\ge1/8-\log2/(4b)\ge0.124$ for $b\ge200$. On the star of a site and its four neighbors,

$$
 \sum_{y\sim0}(X_0X_y+Y_0Y_y-Z_0Z_y)\le3/2.
$$

Rotate the central spin by $\pi$ about $Z$ to get minus the dot product with a spin of size at most two, then add angular momenta. Hence $-d\le3/8-2a\le1.03a$.

For $k\ne0$, the normalized Duhamel correlation $D(k)=\int_0^1\langle X_k^*;X_k\rangle_s ds$ (imaginary-time split $s,1-s$) satisfies

$$
 D(k)\le [4b(1-\gamma)]^{-1}.
$$

Here is the Gaussian domination argument to fix conventions. Write the $X$ energy as a constant plus $\frac12\sum_{\langle xy\rangle}(X_x-X_y)^2$. Replace each difference by $(X_x-h_x)-(X_y-h_y)$ for real $h$. The partition function is maximal at constant $h$. Indeed choose a basis in which both $X,Y$ are real. For a bond-plane reflection of the even torus, put the two one-sided squares on the respective halves. Crossing interactions in the negative Hamiltonian are then positive products of reflected factors $X_x-h_x$ and their partners, and likewise $Y_x,Y_y$. Expanding the exponential by Duhamel in these crossing products gives an integral and sum of products of real half traces with identical time arguments and crossing labels. Cauchy–Schwarz bounds the partition function by the geometric mean of those for the two reflected duplications of the halves. A maximizer exists modulo constants by quadratic decay. Choose one minimizing the number of disagreeing edges. If any edge disagrees, reflect across its midpoint and the opposite seam. Both duplications maximize, and the average number of disagreements strictly falls, a contradiction. Differentiating twice at zero therefore gives $b D(X(-\Delta h))\le(h,-\Delta h)$ for the unnormalized linear combination $X(v)=\sum v_x X_x$. Use sine and cosine waves with Laplacian eigenvalue $4(1-\gamma)$ to get the assertion.

The double commutator is $\langle[X_k^*,[H/J,X_k]]\rangle=4(a-d\gamma)$, by the spin commutation relations. The spectral Falk–Bruch estimate gives

$$
 S(k)\le D(k)+\tfrac12\sqrt{D(k)\,4b(a-d\gamma)} .
$$

Indeed in the energy basis the symmetrized moment has Duhamel weights times $(u/2)\coth(u/2)$ for scaled energy difference $u$. Use $(u/2)\coth(u/2)\le1+|u|/2$ and Cauchy–Schwarz, with the second moment of $u$ equal to the scaled double commutator. The two orderings agree because the $X$ operators commute.

## 2. Keeping the positive nearest-neighbor moment

Set $C_*(x)=\frac14\sum_{e:\,|e|=1} C(x+e)$. Then

$$
 a-C_*(x)=V^{-1}\sum_{k\ne0}\gamma(1-\cos(k\cdot x))S(k).
$$

Discard the negative terms. The remaining integrand is bounded by $1-\cos(k\cdot x)$ times

$$
 \frac{\gamma_+}{4b(1-\gamma)}+
 \frac{\sqrt{1.03a}}2 H(k),\qquad H(k)=\gamma_+\sqrt{(1+\gamma)/(1-\gamma)} .
$$

The factor $1-\cos$ makes Riemann sums converge for every fixed $x$. Use normalized measure on the square $[-\pi,\pi]^2$. The first integral is at most $10(1+\log(1+|x|))/b$: use $1-\gamma\ge |k|^2/\pi^2$, $1-\cos(k\cdot x)\le\min(2,|k|^2|x|^2/2)$ and integrate radially to $\sqrt2\pi$, splitting at $(1+|x|)^{-1}$.

We claim $\int H<0.66$. In law $\gamma=\cos u\cos v$ for independent uniform angles, since $(u+v,u-v)$ is Haar on the torus. With $m_j=\mathbb E|\cos u|^j$ and $c_j=\binom{2j}j/4^j=m_{2j}$, the nonnegative series gives

$$
 \int H=\frac12\sum_{j\ge0}c_j(m_{2j+1}^2+m_{2j+2}^2).
$$

Here $m_0=1,m_1=2/\pi$ and $m_{j+2}=(j+1)m_j/(j+2)$. The first 400 terms are below $0.63$ using $2/\pi<100/157$ and rational recurrence. The remaining terms are bounded by $\sum_{j\ge400}(3j+1)^{-3/2}<0.02$ by integral comparison and $c_j\le(3j+1)^{-1/2}$, immediate by induction. The enclosed script verifies the margins.

Consequently $\sqrt{1.03a}\int H/2\le0.96a$. By the Riemann–Lebesgue lemma applied to the fixed integrable $H$, choose a fixed $R_0$ so that for $|x|\ge R_0$ the cost including the cosine is at most $0.97a$, uniformly for $a\ge0.124$. The thermal term costs less than $0.002$ for $|x|\le\exp(10^{-4}b)$ at sufficiently large $b$. Thus $\liminf C_*(x)\ge0.001$ throughout this annulus, taking even volumes. This reasoning only uses bounds uniform in the possible limiting values of $a$.

## 3. From averages to individual sites

The equal-time case of [Benassi, Lees and Ueltschi, Theorem 1](https://arxiv.org/abs/1510.03215), applied to $X_0X_y$ and $X_y X_x$, gives $C(x)\ge4 C(y)C(x-y)$ because $X_y^2=1/4$. Therefore $C(x)\ge4a C_*(x)$ by averaging the four choices $y=x+e$. The short distances also have an absolute positive bound by iterating the same inequality along a nearest-neighbor path, $C(x)\ge(4a)^{|x|_1}/4$. Together these prove the theorem. The restriction on distance is essential here because the thermal estimate grows logarithmically.

Run `python3 check.py` for the rational series, star and infrared margins.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
