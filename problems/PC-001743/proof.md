# Exact equality of the two Werner simulation costs in a left neighborhood of one half

There exists $r_0<1/2$ such that for $r_0<r<1/2$ every finite ensemble simulating all projective measurements at $r$ also simulates all POVMs at the **same** $r$, with the **same** ensemble. In particular the two minima in PC-1743 coincide throughout that interval. The proof is nonquantitative. A possible gap farther from the threshold is left open.

## 1. Dual tests

Represent Bob's states by Bloch vectors in the closed unit ball, with probability law $\mu$ and mean zero. The singlet sign can be absorbed into the directions. A POVM target is a list of masses $p_i$ and vectors $r u_i$ with $|u_i|\le1$, $\sum p_i=1$, $\sum p_i u_i=0$. It requires splitting $\mu$ by stochastic responses into parts with those masses and first moments $p_i r u_i$. These statements follow by expanding each qubit effect as $p_i(I-u_i\cdot\sigma)$.

For a projective pair $\pm u$ the response for the first outcome has mass $1/2$ and first moment $ru/2$. Consequently, for every real $b$,
\[
 \int |u\cdot x-b|\,d\mu(x)\ge r.
\]
Indeed multiply the affine function by twice the response minus one and integrate.

If some finite POVM fails, separation of the compact convex attainable list gives affine functions $a_i+v_i\cdot x$ such that the integral of their maximum is strictly less than $\sum p_i(a_i+r v_i\cdot u_i)$. Minimize
$M(z)=\max_i(a_i+r|v_i-z|)$ over vectors $z$. This coercive function majorizes the latter sum by the zero barycenter. Subtract the common affine function $M(z)+z\cdot x$ at a minimizer from every branch. The integral of the maximum becomes negative. No active branch can have $v_i=z$, since that would leave an identically zero branch. The convex optimality condition and Carathéodory now give at most four active branches with
\[
 0\in\operatorname{conv}\{n_i\},\quad |n_i|=1,\qquad
 \int\max_i c_i(n_i\cdot x-r)\,d\mu(x)<0,\quad 0<c_i\le1,\quad \max_i c_i=1 .
 \tag{1}
\]
Here $n_i=(v_i-z)/|v_i-z|$, and the positive slopes have been rescaled together. Dropping branches preserves strict negativity. Conversely, for a projective pair with opposite normals and **arbitrary** positive slopes the integral of this maximum is nonnegative by applying that pair's responses. The finite-outcome criterion also extends to continuous outcomes on standard Borel spaces by compactness of couplings with given marginals and the first-moment condition, or by weak limits of finite outcome binning on the compact Bloch ball followed by disintegration.

## 2. Two endpoint rigidity statements

Suppose there were failures at $r_j\uparrow1/2$. Pass to a subsequence with fixed branch count, converging coefficients and normals, and $\mu_j$ converging weakly to $\mu_*$. Averaging the binary inequality at $b=0$ over $u$ yields $\int |x|/2\,d\mu_*(x)\ge1/2$. Hence $\mu_*$ lives on the sphere and its absolute projection integral is exactly $1/2$ in every direction by continuity.

This pins the even part to uniform spherical probability $\sigma$. Indeed the zonal transform with kernel $|t|$ multiplies each even spherical harmonic degree by a nonzero factor. For degree $2k\ge2$ the integral $\int_0^1 t P_{2k}(t)dt$ is $-P_{2k}(0)/((2k-1)(2k+2))$, by the Legendre equation. The even part therefore agrees with $\sigma$ by harmonic density. Every great circle has measure zero. The inequality for all $b$ makes zero a median of every projection, so the sign transform vanishes. It has nonzero odd multipliers since $\int_0^1 P_{2k+1}(t)dt=P_{2k}(0)/(2k+2)$. This proves $\mu_*=\sigma$. The multiplier assertions also follow by integrating a test harmonic about a pole, using its latitude mean $P_l(t)$ times the pole value.

The limiting integral in (1) is nonpositive. A zero coefficient would force it strictly positive, since another coefficient is one. For each distinct normal take its spherical Voronoi cell and any one of its positive slopes. The cell lies in its centered hemisphere by the convex hull condition and contains a neighborhood of its pole. On each meridian it covers an initial segment down to a height $h\in[0,1)$ because the comparisons are hemispheres. The integral in height of $t-1/2$ on $[h,1]$ is $h(1-h)/2$. Thus the maximum has nonnegative integral and equality forces each cell to be an entire hemisphere up to null sets. There are exactly two distinct normals and they are antipodal. Slopes for a repeated normal must be identical, since the linear factor changes sign in its cell. Opposite slopes must also agree, since at the common equator a smaller slope strictly improves the maximum on the neighboring side. After normalization all limits are one.

## 3. Stability against splitting either binary branch

The endpoint equalities alone would allow small violations tending to zero. We rule these out directly. Suppress $j$. Group the normals into clusters $+$ and $-$ approaching $u_*,-u_*$. Choose probability weights on all normals representing zero. Each cluster has positive total weight. Normalize within a cluster to weights $p_i$. Its mean direction is $\ell v$ with $v$ unit, $\ell\to1$, and the two $v$'s are opposite. Write $f_i(x)=c_i(n_i\cdot x-r)$. Within each cluster use weights
\[
 \lambda_i=\frac{p_i/c_i}{\sum_h p_h/c_h},\quad
 m=(\sum_h p_h/c_h)^{-1},\qquad
 F=\sum_i\lambda_i f_i=m(\ell v\cdot x-r).
\]
The comparison branch $G=m(v\cdot x-r)$ differs by at most $m(1-\ell)$. Since $\int\max(G_+,G_-)d\mu\ge0$ by the projective hypothesis, the integral of the two averaged branches is at worst minus the sum of these errors.

On the cap $\{\pm u_*\cdot x>3/4\}$ the corresponding cluster is strictly positive, the other strictly negative for all sufficiently large $j$. There the full maximum improves on $\max(F_+,F_-)$ by at least
$\frac12\sum_{ih}\lambda_i\lambda_h|f_i-f_h|$
within that cluster, by taking the average maximum of two independent draws. On each cap there is a common $\delta>0$ for which
\[
 \int_{\rm cap}|b+w\cdot x|\,d\mu_j\ge\delta(|b|+|w|)
\]
for all sufficiently large $j$. Otherwise take a convergent subsequence of normalized coefficients and use weak convergence, the zero boundary measure and the fact that no nonzero affine function vanishes on an open spherical cap. Thus the integrated gain is at least a fixed positive constant times $\sum_{ih}p_i p_h |n_i-n_h|$, since the slopes tend to one and
$|c_i n_i-c_h n_h|^2=(c_i-c_h)^2+c_i c_h|n_i-n_h|^2$.

In contrast,
\[
 1-\ell\le1-\ell^2=\tfrac12\sum_{ih}p_i p_h|n_i-n_h|^2 .
\]
The within-cluster diameters tend to zero. Hence each cap gain covers its error eventually, even for arbitrarily small weights or zero spread. Off the two caps the maximum dominates both averages. This contradicts (1) and proves the theorem.

## 4. Finiteness on the interior

For completeness a finite projective ensemble exists at every $r<1/2$. Approximate the sphere weakly by finite antipodal measures. The integrals of $|u\cdot x|$ converge uniformly in $u$ by compactness and equicontinuity. The compact convex set of $\int x f(x)d\mu$ for odd $|f|\le1$ has these integrals as support function, so eventually contains the radius-$r$ ball. The response $(1+f)/2$ implements each pair. Thus the equality above concerns finite integers and precludes even an additive gap arbitrarily close to the threshold.
