# A finite-network theorem for the saturation of dipole stiffness reliability in two and three dimensions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Take a pinned network with compatibility matrix $M$ of full column rank and fixed unit bond directions. A unit contractile load $f$ acts at two distinct nodes, with opposite forces along their separation. For a displacement vector $X$ set $u=f^T X$ and $z=MX$. Minimize
$$
 \sum_e a_e(z_e^2/2+c_e z_e^4/4)-F u,\qquad
 c_e=1\ (z_e\ge0),\quad c_e=0.04\ (z_e<0).
$$
Independent $a_e$ are uniform on $[0.45,1.55]$. This is a convex, asymmetric stiffening approximation with relatively soft compression. It has no abrupt geometric buckling. A reference strain rescales the units of displacement and force.

**Result.** At any fixed mesh, both the mean and standard deviation of the differential dipole stiffness grow like $F^{2/3}$, so their ratio has exponent zero. This holds for any strictly positive fixed values of the two quartic coefficients.

Strict convexity gives a unique equilibrium. Scaling $X=F^{1/3}Y$ and dividing by $F^{4/3}$ leaves the loaded quartic functional and a quadratic term of order $F^{-2/3}$. Uniform coercivity and uniqueness imply uniform convergence of minimizers over the compact coefficient cube, by taking convergent subsequences. The limit satisfies $f^T Y_\infty=D>0$ by testing the force balance against $Y_\infty$. Hence $u\sim D F^{1/3}$.

One cannot simply differentiate this equivalence. Put $H=M^T\mathrm{diag}(a_e(1+3c_e z_e^2))M$. Then $1/k=f^TH^{-1} f$. Testing the compliance with $X$ gives the upper bound below. The edge stresses $s_e=a_e z_e(1+c_e z_e^2)$ satisfy $M^T s=F f$. Weighted Cauchy–Schwarz against a trial displacement gives the lower bound.
$$
 \frac{F^2}{\sum_e s_e^2/[a_e(1+3c_e z_e^2)]}
 \le k\le\frac{\sum_e a_e(z_e^2+3c_e z_e^4)}{u^2}.
$$
Since $\sum s_e z_e=Fu$, the left denominator is $Fu/3+O(F^{2/3})$ by division and the right numerator is $3Fu+O(F^{2/3})$. Thus $k/F^{2/3}\to 3/D$ uniformly, even for edges with vanishing leading strain. The limit has positive variance because uniformly scaling all coefficients by $b$ scales $3/D$ by $b^{1/3}$ and neighborhoods of distinct constant assignments have positive probability. This proves the reliability claim.

## Direct tests

Use a square or cubic grid with axis and face-diagonal bonds in $[-r,r]^d$, clamp its outside layer and pull the nodes $\pm e_1$ inwards. Axis bonds already give full rank by the zero-extension test along every coordinate line. Backtracking Newton iteration is followed by a separate tangent solve. Reported slopes use the last three decades sampled at $10^4,10^5,10^6$.

| dimension | r | draws | reliability at 0.1 | at $10^6$ | fitted slope |
|---:|---:|---:|---:|---:|---:|
|2|5|50|10.68|24.88|−0.00083|
|2|8|40|10.13|19.36|−0.00024|
|3|3|28|12.08|35.79|−0.00041|
|3|4|20|15.47|50.19|−0.00148|

The finite samples illustrate the theorem. Their scatter does not determine a bulk exponent. Taking network size to infinity first, adding bending or allowing bond rotation may change the result. The very large nondimensional loads test the mathematical law and should not be interpreted as realizable strains of a finite collagen specimen.
