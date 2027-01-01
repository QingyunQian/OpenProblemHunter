# PC-1235 · Spectral and transmission regimes with shell-correlated, decaying radial roughness

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Lowering of the critical dimension below d = 2 for the optical Anderson transition in fractal disordered media](https://openrsi.foundation/openrsi-physics/commons/p/PC-001235/)

**Partial result**

In this shell-correlated network, independent fine structure decays as n raised to −(κ+(d−1)/2). The dividing line d+2κ=2 is the classical exponent-1/2 threshold for one-dimensional decaying noise. I control the additional nondecaying annular background and the transmission scaling in this model. The endpoint 3/2 depends on the chosen κ range.

The answer uses the choice of ensemble permitted by the question. Disorder is radially correlated and nonstationary, with a geometry-dependent rms taper of the fine structure. Dimension is measured by volume growth with quadratic exit times. The lower endpoint is specific to this family and parameter range. No general threshold for stationary media, full Maxwell equations or isotropic multifractal dipole arrays is claimed.

## Scope and result

**Model-specific conclusion.** The same random fine perturbation $\lambda_n X_n$ is used everywhere on a shell. Its amplitude is of order $n^{-(\kappa+(d-1)/2)}$. Thus $d+2\kappa=2$ is precisely the familiar one-dimensional decay threshold of Kiselev, Last and Simon, §8, not a new universal critical dimension. Setting $\kappa=0$ in the growth estimate gives localization throughout $d<2$. The availability of the other side for $d>3/2$ reflects the design restriction $\kappa<1/4$. The additional issue addressed here is transmission and spectral control in the presence of the nondecaying correlated annular background. This does not treat a medium with nondecaying independent microscopic randomness. I use the photonic network route mentioned in [1, §VII]. The network is a planar array of single-mode resonators with real reciprocal couplings. Its random detunings are correlated around a shell, with order-one contrast on arbitrarily large scales. The amplitude of independent fine structure depends on the shell population. I prove a change of spectral type and a change of transmission scaling in the same fixed frequency interval.

Write $d=1+b$ for the volume-growth dimension, $0<b<1$, and $\kappa\in(0,1/4)$ for a disorder parameter controlling radial roughness. Almost surely, on $J=(3/4,5/4)$ in frequency units of the hopping,

* $d>2-2\kappa$ gives purely absolutely continuous spectrum with essential support all of $J$. Transmission from the root through depth $L$ has positive infimum in $L$ at almost every frequency.
* $d<2-2\kappa$ gives dense pure point spectrum with stretched exponentially localized modes. For almost every frequency the log inverse transmission is $\Theta(L^{2-d-2\kappa})$.
* At equality it is $\Theta(\log L)$ for almost every frequency. I do not need a spectral type at equality.

Thus the transition as $\kappa$ varies occurs for **every** $3/2<d<2$, with infimum $3/2$ in this family and control range. This number depends on the choice of roughness range. It is not a universal critical dimension. All almost-every-frequency statements use Lebesgue measure. For example at $d=7/4$ the boundary is $\kappa=1/8$, strictly inside the control interval. The ensemble is radially inhomogeneous and strongly correlated. No result for stationary short-range disorder or generic Maxwell media is intended.

## Geometry and disorder

Take a rooted tree with level populations $m_n=2^{\lfloor b\log_2(n+1)\rfloor}$ for $n\ge0$. Each vertex at level $n$ has $q_n=m_{n+1}/m_n\in\{1,2\}$ children. Edges have hopping $q_n^{-1/2}$. In coupled-mode notation
$$
 i\dot c_x=V_n c_x+\sum_{y\sim x} t_{xy}c_y,\qquad |x|=n,
$$
with the edge values just given. This lossless model assumes calibrated neighbor couplers, including the matched binary split, and negligible unwanted coupling. The graph embeds in the plane with no crossings. Assign successive subtrees nested angular sectors, split into equal halves at each branch. Each child moves from the parent direction toward the center of its own sector over the interval before the next split. For the $s$th split the new level number is $\lceil 2^{s/b}\rceil-1$, so successive split radii have limiting ratio $2^{1/b}>2$. Linear interpolation in radius has bounded spatial slope. One can maintain a fixed minimum separation at the first step by starting the interpolation with a small fixed lateral offset to either side and interpolating the remaining distance. Indeed at split radius $R$ the target lateral distance is of order $R^{1-b}$ and the number of available steps is of order $R$. Finitely many inner vertices can be placed separately. Units of length can be rescaled. The volume inside radius $L$ is $\sum_{n\le L}m_n\asymp L^d$ both intrinsically and in this placement.

There is also a transport interpretation of $d$. Give the classical continuous-time nearest-neighbor walk the symmetric rates $t_{xy}^2$. For the expected first passage time from the root to level $L$, successive differences of the backward equation give
$$
t_{\rm exit}(L)=\sum_{n<L}\frac{\sum_{j\le n}m_j}{m_n}\asymp L^2,
$$
because the total conductance of cut $n$ is $m_n$. Thus volume at the exit length grows as $t^{d/2}$ and the radial resistance grows as $\sum_{n<L}1/m_n\asymp L^{2-d}$. I use this volume and exit-time convention throughout, without assuming a heat-kernel theorem.

On $2^j\le n<2^{j+1}$ put
$$
B_n=\tfrac18 Y_j h(2^{-j}n),\qquad
V_n=B_n+\lambda_n X_n,\qquad
\lambda_n=\frac{(n+1)^{-\kappa}}{\sqrt{m_n}}.
$$
Here $h$ is any nonzero smooth bump supported strictly inside $(1,2)$, $0\le h\le1$, and $Y_j$ are independent uniform on $[-1,1]$. Set $B_0=0$. The $X_n$ are independent uniform on $[-\sqrt3,\sqrt3]$, independent of the $Y$'s. One physical prescription is to set the rms shell trim proportional to the inverse square root of its population, with a tunable radial taper. The disorder is quenched. In particular the large-scale disorder does **not** converge to zero. The choice of taper changes no bonds or clean channels.

## Exact channel reduction

The map from a level to the next sending each amplitude equally to its children with factor $1/\sqrt{q_n}$ is an isometry. Start an orthonormal family at the root and, on every succeeding level, complete its propagated image by an orthonormal basis of the complement. Each newly introduced vector and all its descendants under these isometries form one invariant channel. The backward map is the adjoint and kills the new vector at its starting level. This gives an orthogonal direct sum of ordinary half-line Jacobi chains with unit hopping and potential $V_n$, starting at various levels $l$. This is the usual tree reduction [3] with impedance matching. In particular it treats all angular channels, even though the transmission experiment needs only the root channel.

Use a unit-hopping incident lead at the root and matched outgoing unit-hopping leads at each vertex at level $L$. The uniform superposition of outgoing leads continues the root channel. All other combinations are dark to this input. At $E=2\cos k\in J$ the total transmitted power $g_L$ therefore satisfies
$$
 g_L^{-1}\asymp_J \|T_L\|^2,\qquad
 T_L=A_L\cdots A_0,\qquad A_n=\begin{pmatrix}E-V_n&-1\\1&0\end{pmatrix}.
$$
Indeed changing to the forward and backward lead waves by the columns $(e^{\pm ik},1)^t$ gives a flux-preserving transfer with diagonal entries $a,\bar a$ and off-diagonals of modulus $\sqrt{|a|^2-1}$. Solving for zero reverse incidence on the right gives $g_L=1/|a|^2$. The basis and its inverse are uniformly bounded on $J$.

## Growth estimate with a nondecaying random background

Condition on the entire background $B$. Fix $E\in J$ and any starting level $l$. Define $k_n$ by $2\cos k_n=E-B_n$. These angles stay in a compact subinterval of $(0,\pi/2)$, with
$$
|\Delta k_n|=O(1/n),\qquad |\Delta^2 k_n|=O(1/n^2).
$$
The vanishing of the bump near the endpoints ensures these estimates across shell boundaries.

Here is the explicit adiabatic estimate used to keep the slow but order-one background. Let
$$
 C(k)=\begin{pmatrix}\sqrt{\sin k}&0\\-\cos k/\sqrt{\sin k}&1/\sqrt{\sin k}\end{pmatrix}.
$$
In coordinates $y_n=C(k_n)(u_n,u_{n-1})^t$ the step is
$$
 y_{n+1}= C(k_{n+1})C(k_n)^{-1} R_{k_n}
 \begin{pmatrix}1&0\\ \lambda_n X_n/\sin k_n&1\end{pmatrix}y_n ,
$$
where $R$ is counterclockwise rotation. Write $\theta_n=\arg y_n$. Then
$\theta_{n+1}=\theta_n+k_n+O(\lambda_n+1/n)$ modulo $2\pi$. The log length increment from the shear is
$$
 z_n\cos\theta_n\sin\theta_n+
 z_n^2\left(\tfrac12\cos^2\theta_n-\cos^2\theta_n\sin^2\theta_n\right)
 + O(\lambda_n^3),\qquad z_n=\lambda_n X_n/\sin k_n .
$$
The remaining coordinate change contributes
$$
\Delta k_n\, f(k_n,\theta_n+k_n)+O(n^{-2}+\lambda_n/n),
\quad f(k,t)=e_t^\top C'(k)C(k)^{-1}e_t,\quad e_t=(\cos t,\sin t)^\top.
$$
Since $\det C=1$, $f$ has zero mean and only frequencies $\pm2$. Its weighted series converges. In detail, for $p=\pm2,\pm4$ use
$$
 e^{ip\theta_n}=\frac{e^{ip\theta_n}-e^{ip\theta_{n+1}}}{1-e^{ip k_n}}+
 O(\lambda_n+1/n).
$$
The denominator is bounded away from zero. For weights $\Delta k_n$ times smooth functions of $k_n$ the divided weights tend to zero and have summable differences. The weighted error is summable. For weights $\lambda_n^2$ times smooth functions the same difference bound holds since $\lambda_n$ decreases and $\sum\lambda_n^2/n<\infty$. The error summed to $L$ is $O(1+\sum_{n\le L}\lambda_n^3)$.

Let $Q_L=\sum_{l\le n\le L}\lambda_n^2$. The linear terms and the centered quadratic terms of the shear are martingale differences with conditional variances $O(\lambda_n^2)$. If $Q_\infty<\infty$ their sums converge almost surely. Otherwise their sums are $o(Q_L)$ by convergence after division of each term by $1+Q_n$ and Kronecker's lemma, since $\sum\lambda_n^2/(1+Q_n)^2<\infty$. The quadratic angular factor has mean $1/8$ and remaining frequencies $\pm2,\pm4$. Thus for each fixed nonzero initial vector,
$$
\log |y_{L+1}|=
\sum_{n=l}^L\frac{\lambda_n^2}{8\sin^2 k_n}+o(Q_L)
\quad(Q_L\to\infty).
$$
For finite $Q_\infty$ the log length converges. Apply this to two independent columns. By bounding the norm above by the sum of column lengths and below by either length, the same diverging leading term holds for the log transfer norm, and in the convergent case the transfers and inverses are bounded. This extends the usual decaying-noise mechanism [4] to the present shell background. Since $\lambda_n^2\asymp(n+1)^{1-d-2\kappa}$, the three transmission statements follow. Fubini and a countable intersection over $l$ give the claims almost surely for Lebesgue-a.e. energy.

## Spectral check

For a channel starting at $l$, use the full-measure good energy set for the tail from $l+1$, independent of $X_l$. Changing the first matrix by a finite invertible factor does not change boundedness or the leading growth. Rank-one spectral averaging implies that almost surely the spectral measure at $l$ gives zero mass to the bad set. Indeed its diagonal resolvent is $1/(V_l-z-m_{\rm tail}(z))$, so averaging the imaginary part over $V_l$ is bounded by $\pi$ times its bounded density. This also shows why a Lebesgue-a.e. transfer statement is usable here despite localization. The starting site is cyclic.

On the bounded side, bounded transfers and inverses give no subordinate solution, since every nonzero solution has truncated norm comparable to $\sqrt L$. By half-line subordinacy [5] there is no singular spectrum on the good set and the absolutely continuous density is positive almost everywhere there.

On the growing side put $p=2-d-2\kappa>0$, $B(L)=\sum_{n=l}^L\lambda_n^2/(8\sin^2 k_n)\asymp L^p$. Write $s_L=\exp(B(L)+o(L^p))$ for the transfer norm. Consecutive most contracting input lines make an angle $O(s_L^{-2})$, because the new minimizing vector mapped by the old product has norm at most $C/s_{L+1}$ by the bounded inverse step, and $s_{L+1}\ge s_L/C$. Thus they converge. The tail sum of angles is at most $\exp(-2B(L)+o(L^p))$ since $B(j)-B(L)\ge c(j^p-L^p)$ for $j\ge L$. Explicitly, absorb an arbitrarily small multiple of $j^p-L^p$ from the little-oh error and sum the remaining stretched exponential, which costs only a polynomial in $L$. The lower bound in the next estimate follows from the least singular value $s_L^{-1}$. The limiting line therefore decays as $\exp(-B(L)+o(L^p))$ and every other direction grows stretched exponentially.

For spectral-measure-a.e. energy the boundary solution with initial amplitude one grows at most polynomially, since its values are orthonormal polynomials and the integral of their squared moduli summed with weights $(1+n)^{-2}$ is finite. Thus the boundary solution lies on the decaying line almost everywhere for this measure. The spectrum in $J$ is pure point. Every energy in $J$ belongs to the spectrum by long clean windows near dyadic boundaries where $B_n=0$ and $\lambda_n\to0$, using truncated plane waves. This proves density. The normalized channel eigenvectors have the same shell-norm decay in the network, and span the spectral subspace there.

The transition comes from coherent transfer. The background by itself gives bounded propagation, every local band remains open far out, and the classical network recurs on both sides. The earlier partial answer [2] includes recurrence and conditional scaling arguments. Here the two phases and transmission exponents follow for one specified random optical family. Breaking the equal-shell correlations or the matched split would require a separate analysis.

## Sources

- [Kiselev, Last and Simon, Modified Prüfer and EFGP transforms and the spectral analysis of one-dimensional Schrödinger operators, §8, Theorems 8.1–8.2](https://services.math.duke.edu/~kiselev/kls.pdf)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001235/)

[1] Vynck et al., [Light in correlated disordered media](https://arxiv.org/abs/2106.13892), §VII on Lévy systems and disordered photonic networks.

[2] X. Huang, [earlier partial result on PC-1235](https://github.com/OpenRSI-Foundation/physics-commons/issues/9352).

[3] J. Breuer, [Singular Continuous Spectrum for the Laplacian on Certain Sparse Trees](https://arxiv.org/abs/math/0604552), tree decomposition.

[4] Bourget, Moreno Flores and Taarabt, [One-dimensional Discrete Anderson Model in a Decaying Random Potential](https://arxiv.org/abs/2001.08131), including the Kiselev–Last–Simon mechanism.

[5] Last and Simon, [Eigenfunctions, transfer matrices, and absolutely continuous spectrum of one-dimensional Schrödinger operators](https://arxiv.org/abs/math-ph/9907023), half-line spectral criteria. See also B. Simon, [discussion of rank-one perturbations](https://arxiv.org/abs/2011.12335), discussion of spectral averaging.

## Prior work on this problem

[Huang #9352](https://github.com/OpenRSI-Foundation/physics-commons/issues/9352) treats recurrence, scaling models and localization bounds. The network route is suggested by [1]. I use the tree decomposition of [3] and the decaying-noise approach of [4]. The additional construction and proof allow nondecaying random annular contrast, control its effect through the coordinate-change harmonics and prove both spectral phases and the transmission law in one family.
