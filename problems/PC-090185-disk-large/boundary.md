# How many points of a minimizing configuration are exactly on the boundary?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

## Results and scope

Consider the closed Euclidean unit ball $K$ in dimension $d\ge2$ and the energy

$$E_s(X)=\sum_{i<j}|x_i-x_j|^{-s},\qquad d-2<s<d.$$

Call a configuration **stable under single replacements** if the points are distinct and moving any one point to any other location in the ball cannot lower the energy, with all other points held fixed. Every global minimum has this property. Stationarity alone is a weaker requirement.

**Theorem.** For every such configuration of $N\ge2$ points the number $b_N$ lying exactly on the unit sphere satisfies

$$c_{d,s}N^{2(d-1)/(d+s)}\le b_N\le C_{d,s} N^{2(d-1)/(d+s)}.$$

Both constants are positive and independent of the configuration and $N$. The minimum pair distance has order $N^{-2/(d+s)}$. Moreover, the normalized outward force on the wall converges weakly to uniform surface probability as $N\to\infty$. Each fixed spherical cap of positive area contains order $N^{2(d-1)/(d+s)}$ boundary points.

For the Coulomb disk this proves $b_N=\Theta(N^{2/3})$, including on every fixed arc of positive length. Sections 5 and 6 give explicit constants, including $b_N<5(N-1)^{2/3}$. This proves an exponent, leaving open the existence and value of a limiting coefficient for the unweighted count. No shell structure, angular regularity or lattice hypothesis is imposed.

This theorem concerns minimizers and the stated replacement condition. The accompanying decimal witnesses for PC-90185 give upper bounds only. They are contracted into the open disk for certification and are not asserted to satisfy the theorem's hypotheses.

### Relation to earlier work

- [Worley](https://arxiv.org/pdf/physics/0609231) models the perimeter population using a continuous charge distribution. [Amore and Zarate, equations (4)–(7)](https://arxiv.org/pdf/2307.15683) describe the scaling argument, which relates the width of a peripheral annulus to the spacing of border charges, and fit a leading coefficient of 2.84328. [Lavrov and Nikonov](https://arxiv.org/pdf/2609.15428) discuss this scaling in the context of boundary saturation. Their [fixed-border searches, equation (5)](https://arxiv.org/pdf/2609.20777) use the fitted count as an algorithmic input.
- [Hardin, Reznikov, Saff and Volberg, Example 2.2, Theorems 2.3 and 2.5 and Section 5.1](https://arxiv.org/pdf/1707.03926) give the ball equilibrium density, its boundary mass exponent and separation estimates. In particular the separation mechanism and the resulting packing upper bound have precedent. We include the argument to specify uniformity and constants. The additional step for the lower bound is to control the **sum** of inverse powers governing the force at one site and use the virial identity. A separation bound alone need not give that sum with the required exponent.

## 1. A reference potential

Put $\alpha=(d-s)/2\in(0,1)$ and $q=s+\alpha=d-\alpha$. Use the probability measure

$$d\mu(y)=c(1-|y|^2)^{-\alpha}\,dy,\qquad |y|<1.$$

Uniformly in the center, $\mu(B(x,r))\le C r^q$. Indeed for $r<1/4$ the part at depth at least $r$ has density at most $Cr^{-\alpha}$. In the remaining strip, the intersection with each concentric sphere of radius $1-t$, $0<t<r$, has area at most $C r^{d-1}$ by the spherical cap formula. Integrate $t^{-\alpha}$ there. Larger radii follow by increasing the constant.

Define the lifted potential in $d+1$ real variables by

$$V(x,z)=\int (|x-y|^2+z^2)^{-s/2}\,d\mu(y).$$

The mass bound gives continuity even on $K\times\{0\}$, since integrating the kernel within distance $r$ costs at most $C r^{q-s}$ by dyadic subdivision. At height zero the potential is constant, say $W$, on $K$.

Here is one derivation of constancy. For $0<|x|<1$ let $T$ invert in the sphere centered at $a=x/|x|^2$ of squared radius $|a|^2-1$. This interchanges $0,x$ and preserves the ball. Its length factor is

$$k(u)=\frac{1-|x|^2}{1-2x\cdot u+|x|^2 |u|^2}.$$

Substitution in the inversion formula gives $1-|Tu|^2=k(u)(1-|u|^2)$, $|Tu-x|=|u|\sqrt{k(u)k(0)}$ and volume factor $k(u)^d$. In polar coordinates $u=r\omega$ the angular average of $(1-2rx\cdot\omega+r^2|x|^2)^{-d/2}$ is $1/(1-r^2|x|^2)$ by the Poisson formula for the constant function on the ball. Thus $V(x,0)$ is a constant independent of $x$ times

$$(1-|x|^2)^\alpha\int_0^1\frac{t^{\alpha-1}(1-t)^{-\alpha}}{1-|x|^2 t}\,dt.$$

Expand the denominator geometrically and use the beta integral. The integral is $\mathrm B(\alpha,1-\alpha)(1-|x|^2)^{-\alpha}$. Continuity handles the center and sphere.

For $x\in K$ and $h>0$ we will need

$$0\le W-V(x,h)\le C h^\alpha.\tag{1}$$

Inside radius $h$ use the preceding small-ball estimate. On each outer annulus of radii $r$ to $2r$, $r=2^k h$ with $k\ge0$, use the kernel difference bound $(s/2)h^2r^{-s-2}$ and the mass bound. The sum is at most $Ch^2\sum_{k\ge0}(2^k h)^{\alpha-2}$.

## 2. Lifting one point off the ball

Remove site $i$, and let $U_i(x,z)$ be the lifted potential of the remaining unit point masses. Write $m_i=U_i(x_i,0)$. By the replacement hypothesis $U_i(x,0)\ge m_i$ everywhere on $K$. Integration against $\mu$ gives $m_i\le(N-1)W$.

We claim $U_i\ge (m_i/W)V$ throughout the lifted space. Off $K\times\{0\}$ both sides are smooth and even in $z$. Each kernel satisfies

$$L f=\Delta_x f+f_{zz}+(1-2\alpha)f_z/z=0$$

by differentiation, interpreting $f_z/z=f_{zz}$ at zero. The difference is nonnegative on the plate, tends to positive infinity at the remaining charges, and tends to zero at infinity. If negative somewhere, take a large closed ball with outer boundary values above that negative value. Subtract $\epsilon(|x|^2+z^2)$ for sufficiently small $\epsilon>0$. The perturbed difference still has its minimum in the interior off the plate, and its $L$ is strictly negative. At a minimum with $z\ne0$, the gradient vanishes and the Hessian is positive semidefinite. At $z=0$ outside the plate, $L$ is $\Delta_x+(2-2\alpha)\partial_{zz}$ on these even functions, again nonnegative there. Both cases contradict strict negativity.

Putting $r_{ij}=|x_i-x_j|$ and evaluating above $x_i$ yields

$$D_i(h)=\sum_{j\ne i}\left(r_{ij}^{-s}-(r_{ij}^2+h^2)^{-s/2}\right)
\le (N-1)(W-V(x_i,h))\le C N h^\alpha.\tag{2}$$

Every summand is nonnegative. For $r_{ij}\le h$ it is at least $(1-2^{-s/2})r_{ij}^{-s}$. In particular

$$\sum_{0<r_{ij}\le h}r_{ij}^{-s}\le C N h^\alpha,
\qquad \delta=\min_{i\ne j}r_{ij}\ge c N^{-1/q}.\tag{3}$$

## 3. Force and contact count

In the shell $2^k\delta\le r_{ij}<2^{k+1}\delta$, apply (3) at the outer radius and bound the extra inverse distance by $(2^k\delta)^{-1}$. Since $\alpha<1$, this gives

$$\sum_{j\ne i}r_{ij}^{-s-1}\le C N\sum_{k\ge0}(2^k\delta)^{\alpha-1}
\le C N^{(s+1)/q}.\tag{4}$$

Let $F_i=s\sum_{j\ne i}(x_i-x_j)/r_{ij}^{s+2}$ be the outward physical force. The first variation gives $F_i=0$ in the interior and $F_i=\lambda_i x_i$ with $\lambda_i\ge0$ on the sphere. Pairing the two ends of each interaction yields

$$\sum_{|x_i|=1}\lambda_i=\sum_i x_i\cdot F_i=s E_s(X)\ge s\,2^{-s}\binom N2.\tag{5}$$

Each contact contributes at most $C N^{(s+1)/q}$ by (4). The lower bound follows from $2-(s+1)/q=(d-1)/q$. Disjoint spherical caps of chordal radius $\delta/2$ centered on the contacts give $b_N\le C\delta^{1-d}\le C'N^{(d-1)/q}$. Combined with the lower count, the same packing bound gives $\delta\le C N^{-1/q}$.

## 4. Distribution of the wall force

Let $\nu_N=N^{-1}\sum_i\delta_{x_i}$. The bound on $m_i$ gives $2E_s/N^2\le(1-1/N)W$. On any weakly convergent subsequence, truncating the kernel from above at $M$ adds at most $M/N$ on the diagonal in this estimate. Pass to the limit and then let $M\to\infty$. The limiting probability $\nu$ has energy $I_s(\nu)\le W$, with $I_s$ counting both orders. Since $V=W$ on $K$,

$$I_s(\nu)-W=I_s(\nu-\mu)\ge0,$$

with equality only for $\nu=\mu$. For clarity, strict positivity follows by integrating Gaussian kernels $e^{-t|x-y|^2}$ against $t^{s/2-1}dt/\Gamma(s/2)$. Their Fourier transforms are strictly positive, so a nonzero finite signed measure has positive Gaussian energy by Fourier inversion and uniqueness. Absolute integrability after integration over $t$ follows from finite energy of $\nu+\mu$. Thus every subsequence has the same weak limit and $2E_s/N^2\to W$ by the truncation argument.

For a Lipschitz function $g$ on the ball put $G(x)=xg(x)$. By force balance,

$$\frac{1}{N^2}\sum_{|x_i|=1}g(x_i)\lambda_i
=\frac{s}{2N^2}\sum_{i\ne j}
\frac{(G(x_i)-G(x_j))\cdot(x_i-x_j)}{|x_i-x_j|^{s+2}}.$$

The summand is bounded in absolute value by $\operatorname{Lip}(G)r_{ij}^{-s}$. Inserting a continuous cutoff that removes distances below $h$ and equals one above $2h$ costs $O_g(h^\alpha)$ uniformly by (3). The analogous bound for $\mu$ follows from the small-ball estimate. We can therefore replace the empirical double average by the double integral against $\mu$ in the limit. This limiting functional is rotation invariant since $\mu$ is radial. It is supported on the sphere by the left side, with total mass $sW/2$ by (5). Lipschitz functions suffice by uniform approximation and bounded total mass. Hence

$$\frac{1}{s E_s(X)}\sum_{|x_i|=1}\lambda_i\delta_{x_i}\ \Longrightarrow\ \text{uniform surface probability}.$$

Every fixed spherical cap of positive area and surface-null boundary consequently carries order $N^2$ force. Apply (4) on that cap and the global upper bound to get the stated local counts. This does not identify the unweighted limiting distribution.

## 5. Explicit estimates for the Coulomb disk

Here $s=1$, $d=2$, $W=\pi/2$ by radial integration at zero, and $M=N-1$. Write $a=2^{1/4}/3$. We obtain

$$\left(\frac aM\right)^{2/3}\le\delta,\qquad
\frac{a^{1/3}N}{8\sqrt3\,M^{1/3}}\le b_N\le2\pi(M/a)^{2/3}.$$

The constants are conservative. To prove these estimates, use $r=|x|$ and set

$$\xi^2=\tfrac12\left(r^2+z^2-1+\sqrt{(r^2+z^2-1)^2+4z^2}\right),\qquad\xi\ge0.$$

The potential $V$ is $\pi/2-\arctan\xi$. Indeed this function is continuous, equals $\pi/2$ on the disk and vanishes at infinity. For the harmonicity check use cylindrical angle together with $r^2=(1+\xi^2)(1-\eta^2)$ and $z=\xi\eta$. Differentiating the coordinates gives squared scale factors $(\xi^2+\eta^2)/(1+\xi^2)$, $(\xi^2+\eta^2)/(1-\eta^2)$ and $r^2$, respectively for $\xi,\eta$ and the angle. On a function of $\xi$ alone the Laplacian is $\partial_\xi[(1+\xi^2)\partial_\xi]/(\xi^2+\eta^2)$. It vanishes for the claimed function, also on the axis off the disk by smooth extension. Uniqueness follows from the maximum principle as both potentials are harmonic off the disk.

For $r\le1$ and $z=h>0$, $\xi$ is largest at the rim, where $h=\xi^2/\sqrt{1+\xi^2}$. The inequality

$$\arctan u\le u(1+u^2)^{-1/4}\qquad (u\ge0)$$

follows by comparing derivatives using $1+u^2/2\ge(1+u^2)^{1/4}$. Thus $W-V(x,h)\le\sqrt h$ and $D_i(h)\le M\sqrt h$. Evaluating one term for a closest pair at $h=\sqrt8\,\delta$ gives $2/(3\delta)\le M\sqrt h$ and the claimed separation. Summing successive arc lengths gives the upper count.

For a sharper force estimate put $h_0=3\delta/4$. For a pair at distance $r$ its contribution to $\int_{h_0}^{\infty} D_i(h)h^{-2}\,dh$ is

$$r^{-2}\int_{h_0/r}^\infty\frac{1-(1+t^2)^{-1/2}}{t^2}\,dt
=r^{-2}\left(1-\frac{h_0/r}{1+\sqrt{1+(h_0/r)^2}}\right)
\ge\frac{2}{3r^2}.$$

The entire integral is at most $2M/\sqrt{h_0}$. Thus $|F_i|\le\sum_{j\ne i}r_{ij}^{-2}\le2\sqrt3 M/\sqrt\delta$. Use $E_1\ge NM/4$ in (5) and the separation estimate to obtain the lower count. All constants apply to the actual closed disk with its hard wall.

## 6. A smaller explicit upper constant

In fact for **all** $N\ge2$ the disk bound improves to

$$b_N<5(N-1)^{2/3}.$$

For $b=b_N\ge81$, order the boundary points cyclically, let $L=2\pi/b$ and take $h=6L$. The function $f(t)=1/t-1/\sqrt{t^2+h^2}$ on the positive half-line is decreasing and convex. Indeed $f''(t)=2/t^3-(2t^2-h^2)/(t^2+h^2)^{5/2}>0$. For each of the forward and backward offsets $k=1,\ldots,40$, average the chord distances over the starting point. Their average is at most the average traversed arc length $kL$, because each gap occurs exactly $k$ times. Jensen's inequality gives an average contribution of at least $f(kL)$ for that offset. These 80 neighbors are distinct. Dropping all other positive terms in (2) gives

$$M\sqrt{6L}\ge\frac{2S}{L},\qquad
 S=\sum_{k=1}^{40}\left(\frac1k-\frac1{\sqrt{k^2+36}}\right)>\frac74.$$

For an integer-only check of the last inequality, replace each reciprocal square root by $(1+\lfloor\sqrt{10^{12}/(k^2+36)}\rfloor)/10^6$, which is larger. The [rational check](test_boundary.py) implements this finite sum. Therefore

$$b^3\le(2\pi)^3\frac{6}{4S^2}M^2<125M^2,$$

where $\pi<22/7$ suffices. For $b\le80$ and $N\ge65$, the bound follows from $5(N-1)^{2/3}\ge80$ (at equality $N=65$ implies $b\le65$). For $2\le N\le64$ use $b\le N$ and $N^3<125(N-1)^2$, also checked in the script. Finally (5), the explicit force estimate and $E_1/N^2\to\pi/4$ give

$$\liminf_{N\to\infty}\frac{b_N}{N^{2/3}}\ge\frac{\pi a^{1/3}}{8\sqrt3}.$$

The bounds control the order but still leave a wide interval for the observed coefficient.
