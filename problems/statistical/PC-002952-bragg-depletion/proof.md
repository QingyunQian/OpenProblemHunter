# A canonical exclusion bound for nearly saturated FCC peaks (PC-002952)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result

Use units with conventional FCC cube side one, density $4$ and wavevectors written as $4\pi k$. In these units the FCC reciprocal lattice is $\Gamma=\mathbb Z^3\cup(\mathbb Z+1/2)^3$. Put $R=K/(4\pi)$, so $\chi=4\pi R^3/9$. Consider
$$
0.746<R^2\le 0.75 .
$$
Take any bounded nonnegative radial Fourier profile $w$ vanishing outside radius $R$ in these units and bounded below by a positive constant on $0<|k|\le R_0=\sqrt{0.746}$. This includes the step profile. In periodic cubes of integer side $m$, $N=4m^3$, write
$$
A_k=N^{-1/2}\sum_j e^{4\pi i k\cdot x_j},\quad
k\in(2m)^{-1}\mathbb Z^3,\qquad
E=\sum_{0<|k|\le R} w(k)|A_k|^2 .
$$
The fixed density prefactor may be absorbed in $w$, and constants in the energy are omitted.

Fix a primitive basis $G_1,G_2,G_3$ of $\Gamma$. There exists $\delta>0$ independent of $T,m$ such that for the **unrestricted** canonical probability of the event
$$
B_\delta=\{\ |A_{G_i}|/\sqrt N\ge1-\delta,\quad i=1,2,3\ \}
$$
one has
$$
\limsup_{T\downarrow0}\limsup_{m\to\infty}
\frac{\log\Pr_T(B_\delta)}{N\log(1/T)}
\le -5\cdot10^{-6}. \tag{1}
$$
No displacement restriction or single-occupancy assumption is imposed on this event. The theorem excludes simultaneous near saturation of three FCC peaks for this thermodynamic sequence. Weaker macroscopic peaks, other boundary conditions and the full pure-phase diagram remain unresolved.

## From peak amplitudes to almost-full site occupancy

Let $S$ denote the FCC sites in the torus. On $B_\delta$ choose a translation $t$ matching the phases of the three peaks. This is possible by duality of the bases. The three mean squared complex phase discrepancies are at most $2\delta$ each. Since these phases give coordinates modulo the direct lattice, for any fixed small $b>0$ all but $O(\delta/b^2)N$ particles are within $b$ of $t+S$. Count these particles at the nearest sites, writing their multiplicities as $n_s$. To control vacancies we use a smooth cardinal interpolation kernel.

The Voronoi cell of $\Gamma$ lies strictly inside the $R_0$ ball. In the symmetry chamber $x\ge y\ge z\ge0$ the nearest-center inequalities give $x\le1/2$ and $x+y+z\le3/4$, so $x^2+y^2+z^2\le3/8$. Choose a smooth nonnegative function positive on the cell, supported strictly inside that ball, and divide by the sum of its $\Gamma$-translates. Call the result $h$. Then $\sum_{G\in\Gamma} h(k+G)=1$, $h(0)=1$. Put
$$
H_s(v)=N^{-1}\sum_{k}h(k)e^{4\pi i k\cdot(v-t-s)},\qquad
z_s=\sum_j H_s(x_j),
$$
summing over the supercell reciprocal grid. Grouping by characters of $S$ gives $H_s(t+s')=1_{s=s'}$. Poisson summation represents $H_s$ as a constant times the periodization of a fixed Schwartz function shifted by $s+t$. Thus $\sum_s(|H_s(v)|+|\nabla H_s(v)|)$ is uniformly bounded. Consequently
$$
\sum_s |n_s-z_s|\le C N (b+\delta/b^2).
$$
By discrete Parseval, grouping the bounded number of aliases of each character and using the positive lower weight on the support,
$$
\sum_s |z_s-1|^2\le C E.
$$
The zero character contributes exactly the constant. Therefore
$$
N^{-1}\sum_s |n_s-1|\le C(b+\delta/b^2+\sqrt{E/N}).
$$
Choose $b$ sufficiently small, then $\delta$ and $e_0>0$ sufficiently small. On $B_\delta\cap\{E\le e_0N\}$ at least $(1-10^{-6})N$ distinct sites each admit a particle within $b$. The translation can be snapped to a fixed finite $b$-net of a primitive cell at the price of increasing the radius to $2b$.

## Upper bound with arbitrary remaining particles

At the perfect FCC configuration, the derivative of the normalized amplitude vector on $0<|k|\le R_0$ splits by characters $q$ of $S$. Each block has rows proportional to $(q+G)^\top$ for $|q+G|\le R_0$, with phases of unit modulus. This follows by the unitary site Fourier transform. Opposite complex modes pair to give the same singular-value count over real displacements, or one can complexify the real Gram matrix.

In the symmetry chamber above, the origin and both $(1/2,1/2,\pm1/2)$ lie in the ball about $q$ whenever $x+y-z-|q|^2\ge e=0.004$. These give rank three except on a plane. Failure implies $x<4e$ and then $x<e/(1-12e)$ by $|q|^2\le3x^2$. The normalized missing rank is at most $32(e/(1-12e))^3<3\cdot10^{-6}$, using reciprocal volume $1/2$ and at most two missing axes almost everywhere. Thus for some fixed $\zeta>0$ and all large $m$ at least $(3-5\cdot10^{-6})N$ singular values exceed $\zeta$. This follows by Riemann sums of the piecewise continuous Gram symbol with a small continuity threshold.

Retain one particle from each occupied site as above and hold the others arbitrary and fixed. Restricting input columns loses at most $3\cdot10^{-6}N$ stiff directions by subspace intersection. In particular one may take a subspace of dimension $l=\lfloor(3-10^{-5})N\rfloor$ with minimum gain $\zeta$. The derivative varies in operator norm by $O(b)$ on the retained displacement domain. Indeed expand each extra phase $e^{4\pi i k\cdot u_s}$ into Cartesian monomials, extend input vectors by zero at unretained sites and apply the unitary Fourier transform. The alias count is bounded and degree $j\ge1$ costs at most $C(C'b)^j/j!$. Decrease $b$ at the outset so this variation is below $\zeta/2$.

Project the amplitude onto the image of the stiff subspace under the reference derivative. On each slice parallel to that subspace the map is injective with all singular values at least $\zeta/2$, by the fundamental theorem of calculus on the convex displacement domain and closeness to the fixed reference map. The other particles merely add an offset. Changing variables bounds the Gaussian integral in those directions by $(C\sqrt T)^l$. The complementary projection lies in a ball of radius $C\sqrt N$, of volume at most $e^{CN}$ in every dimension up to $3N$ by the ball volume formula.

Use the factor $1/N!$ in both partition functions. Site subsets and net points cost at most $e^{CN}$. If $r$ particles are unrestricted, label assignments leave a factor $1/r!$ and free volume $(N/4)^r$, together at most $e^{CN}$. Finally $E>e_0N$ costs at most $e^{CN-e_0N/T}$ by the full ideal volume. Hence
$$
Z(B_\delta)\le e^{CN}\big(T^{l/2}+e^{-e_0N/T}\big). \tag{2}
$$

## A competing entropy lower bound in the same cubes

Use a slightly strained body-centered lattice with $\lfloor am\rfloor,\lfloor am\rfloor,\lfloor cm\rfloor$ conventional cells along the three axes, where $a=63/50$, $c=2/a^2$. It has $N'=N-O(m^2)\le N$ sites. Its reciprocal lattice tends to the even-sum integer triples scaled along the axes by $a/2,a/2,c/2$. Its shortest reciprocal vector eventually exceeds $0.89$, whereas $R<0.867$. Thus all constrained amplitudes vanish on this competitor. In the cube of half-side $0.012$ about the origin the only possible alias is the central one, since the cube radius is below $0.021$. Each such character has at least two unconstrained polarizations in the linearization. The limiting reciprocal cell volume is $1/2$, so at least $4\cdot10^{-5}N'$ directions lie in its kernel for large $m$ by $4(0.024)^3>4\cdot10^{-5}$.

Use displacements in the orthogonal sum of a kernel cube section of radius $T^{1/4}$ and a complementary cube section of radius $\sqrt T$. The linear contribution has norm at most $C\sqrt{NT}$ by Parseval. The quadratic and higher terms have this same bound by the monomial estimate above. Thus the energy is at most $CNT$. A unit-radius central cube section has volume at least $e^{-CN}$ by Fubini, since it is the largest parallel section by Brunn–Minkowski and its complementary projection lies in a radius $O(\sqrt N)$ ball. Scaling the two sections gives volume at least $e^{-CN}T^{(3/2-10^{-5})N'}$.

Add the remaining $r=N-N'$ particles uniformly. Conditional on the other positions the expected energy increment is $O(r)$, by orthogonality of the nonzero Fourier characters and the $O(N)$ mode count. Jensen gives a lower factor $e^{-Cr/T}$. Site permutations of the first $N'$ labels give disjoint regions for small $T$, and $N'!(N/4)^r/N!\ge4^{-r}$. Thus
$$
Z\ge e^{-CN-Cr/T} T^{(3/2-10^{-5})N'} .
$$
At fixed $T$ the $r/T$ term is subextensive. Combining with (2) gives (1). This lower bound uses the body-centered configuration as an entropy competitor and does not identify it as a pure equilibrium phase.
