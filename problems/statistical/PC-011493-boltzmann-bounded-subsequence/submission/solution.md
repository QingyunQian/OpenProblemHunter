# PC-11493 · Bounded snapshots force exponential relaxation of hard-potential Boltzmann gases

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Unconditional weighted-sup-norm relaxation of large-data periodic Boltzmann mild solutions](https://openrsi.foundation/openrsi-physics/commons/p/PC-011493/)

**Partial result**

Every physically admissible global mild solution under the stated local bounds relaxes exponentially in the original weighted supremum norm if a sufficiently high polynomially weighted amplitude has finite liminf. Any nonrelaxing solution must therefore have amplitude tending to infinity, even in a lower sufficiently high weight.

The bounded subsequence is an additional hypothesis. This excludes repeated excursions from bounded snapshots as a counterexample mechanism, without proving the needed liminf bound from conservation and entropy alone. The final relaxation step uses Theorem 1.20 of arXiv:2610.12093v3.

## One bounded subsequence suffices

Normalize the torus to volume one. Write $w_P=\langle v\rangle^P$, $Y_P(t)=\|w_P F(t)\|_\infty$ and use the mild representative along characteristics. Take $0<\gamma\le1$ and measurable angular kernel $0<b_-\le b\le b_+$. Assume physical admissibility and the finite-time bounds of the question.

**Theorem.** Fix $P>6$ sufficiently large depending on the kernel, and $\beta_1\ge P$ above the threshold of He et al. It suffices that
$$
 \liminf_{t\to\infty}Y_P(t)<\infty .
 \tag{1}
$$
Then the solution relaxes exponentially in $L^\infty(w_{\beta_1})$. Thus a counterexample must have $Y_P(t)\to\infty$, even if $P$ is below the weight of the local theory. Arbitrarily large gaps between bounded snapshots are allowed. The hypotheses of the question alone do not give (1) here.

We prove $\sup_t Y_P(t)<\infty$. The mixed second moment then stays bounded by integrating $\langle v\rangle^{2-P}$ in velocity, so [He, Jiang, Kim, Lee and Park, Theorem 1.20 in v3, (1.27)–(1.28)](https://arxiv.org/abs/2610.12093v3) gives the assertion for the original solution with exponent $\beta_1$. No local existence theorem at a restart is required. We combine their rigidity argument with the damped free difference method of [Goel](https://doi.org/10.5281/zenodo.25771235) and estimates in [Cao, PC-11494, §§3,5,9](https://github.com/gitchw/physics-commons-contributions/blob/ac9b7fb14aaf593c1dc48270fe75d6849d40a440/pc11494/proof.md). The additional step uses intervals stopped at hypothetical large excursions and two successive estimates of the collision frequency to remove dependence on the excursion height.

### Collision inputs

Write $(\partial_t+v\cdot\nabla_x)F=G(F)-\nu(F)F$. For a velocity profile $f\ge0$ let $Y=\|w_P f\|_\infty$, $m(f)=\int\langle u\rangle^\gamma f(u)\,du$. We use Cao's (16) and (18),
$$
 w_P G(f)\le Y(\nu(f)/4+C m(f)),\qquad
 \sup_{|v|\le R}w_P G(f)\le \eta Y+C(R,B,\eta)\quad(m(f)\le B),
 \tag{2}
$$
where $R,B,\eta>0$ and $\nu(f)(v)=c_b\int |v-u|^\gamma f(u)\,du$. Under a common cap $Y\le M$, weak $L^2_{\rm loc}$ convergence of velocity profiles implies uniform convergence of both coefficients on bounded output balls.

Here are details. In Carleman variables $p=v+z,q=v+y$, $y\perp z$, $u=v+z+y$, the gain has kernel bounded by $C|z|^{\gamma-2}$ against $dz\,d^2y$, since its radial part is proportional to $|z+y|^{\gamma-1}/|z|$. For $r=|v|\ge1$, $|p|\le r/P$ implies $|z|\ge(1-1/P)r$ and $\langle q\rangle^2\ge(1-P^{-2})(\langle v\rangle^2+|u|^2)$. Integrating $(1+|u|^2/\langle v\rangle^2)^{-P/2}$ on the plane costs at most $2\pi\langle v\rangle^2/(P-2)$. Placing the bound $Y$ on $q$ therefore costs at most $C(1-P^{-2})^{-P/2}(1-1/P)^{-2}Y\nu(f)/(P-2)$ including the swapped case. Choose $P$ large. On the rest order $|y|\le|z|$ using symmetry and the angular upper bound. Then $w_P(v) f(q)\le P^P Y$, the plane area is at most $\pi|z|^2$, and $|z|\le(1+P)|p|$. This gives the moment term. For $r<1$ the same argument works with $|z|\le2\langle p\rangle$.

For bounded $v$ and ordered displacements, the parts $|z|<a$, $|z|>D$, and $a\le|z|\le D$ with $|y|<a'$ cost at most $C_R B Y(a^\gamma+D^{\gamma-2}+a^{\gamma-2}(a')^2)$ by the area estimate, integrating $w_P(q)^{-1}$ on the whole plane for large $z$. On the remaining radial annuli the gain is bounded by a constant times $\int_{\mathbb S^2} U\mathcal F U$ where $U(\omega)=\int_{\min(a,a')}^D f(v+r\omega)\,dr$ and $\mathcal F$ integrates on the perpendicular great circle. The latter is compact on $L^2$ since it is self-adjoint and its square has kernel $2/|\omega\times\omega'|$ by parametrizing the two circles. Truncating the poles gives Hilbert–Schmidt approximations by the Schur test. Since $\|U\|_1\le C B$ and $\|U\|_\infty\le D Y$, $U/\sqrt Y$ tends weakly to zero in $L^2$ as $Y\to\infty$. This proves the second bound in (2) by choosing the cuts first.

For compactness under a common cap use the same cuts. On the two annuli the angular pairing through $\mathcal F$ has bounded measurable radial kernel proportional to $rs(r^2+s^2)^{(\gamma-1)/2}b((s^2-r^2)/(r^2+s^2))$, including any radial ordering. Approximate it in $L^1(dr\,ds)$ by finite sums of bounded separated factors. For converging outputs $v_j\to v$, translates of weakly convergent capped inputs still converge weakly on each ball by translation continuity of tests. The radial integrals for each separated term converge weakly in $L^2$ on the sphere, so the pairing converges by compactness. The errors are uniform. This proves compact convergence of the gains by subsequences. Frequencies follow by direct truncation.

### Late windows under a temporary cap

Consider arbitrary windows $I=[a,b]$ with $a\to\infty$, length at most a fixed $D$, on which $Y_P\le M$ for some fixed $M$. For each fixed $R$,
$$
 \int_I\!\!\int_{\mathbb T^3}\sup_{|v|\le R}
 (|G(F)-G(\mu)|+|\nu(F)-\nu(\mu)|)\,dx\,dt=o(1).
 \tag{3}
$$
Here $\mu$ denotes the normalized Maxwellian. All little-oh bounds in this step may depend on the cap and the window length bound, and are uniform over such windows.

To justify (3), pass to a sequence with converging lengths and translate time to zero. Vanishing lengths are immediate by (2). Otherwise work on compact subintervals of the limiting open interval. Entropy production on these late windows tends to zero by the H-theorem. Consequently $Q(F,F)\to0$ in $L^1$ there, by Cauchy–Schwarz applied to the difference of incoming and outgoing products, using $(a-b)\log(a/b)\ge4(\sqrt a-\sqrt b)^2$ and the cap to bound total collision mass. Extract a weak limit. The velocity averaging lemma gives strong local convergence of velocity averages since the inputs and their transport derivatives are locally bounded by (2). Taking a countable dense collection of tests and a further subsequence yields weak local velocity convergence for almost every $(t,x)$. The preceding compactness statement and dominated convergence now give strong convergence of the coefficients on compact velocity balls in integrated sup norm. Thus the limit solves free transport with vanishing collision operator, by passing to the product of the strongly converging frequency and the weakly converging distribution. The collision equilibrium characterization gives a local Maxwellian or vacuum. The periodic free-transport rigidity result in [He et al., v3, Lemma 4.3](https://arxiv.org/abs/2610.12093v3) gives a global Maxwellian on this positive time interval. For clarity, choose two typical time slices separated by $\Delta>0$. For almost every $(x,v)$ the Maxwellians at the first point $x$ and the second point $x+\Delta v$ agree at $v$ and at all six velocities $v\pm e_i/\Delta$, by periodicity and free transport. If one is vacuum, so is the other. Otherwise their log ratio is of the form $a+b\cdot v+c|v|^2$, forced to vanish identically by these comparisons. Modulo the spatial lattice the pairs of points so obtained cover almost every pair with respect to product measure. Conservation and the cap identify the resulting constant profile as $\mu$. Removing the time margins by boundedness proves (3).

Write $L(t,s)$ for the damping exponential of $-\nu(F)$ along the characteristic ending at $(t,x,v)$. Then
$$
 F(t,x,v)=\mu(v)+L(t,a)(F(a,x-v(t-a),v)-\mu(v))+E(t,x,v)
$$
where $E$ is the damped integral of $G(F)-G(\mu)-(\nu(F)-\nu(\mu))\mu$ along that path. Uniformly on these windows
$$
 \sup_{t\in I,x}\int \langle v\rangle^\gamma |E(t,x,v)|\,dv=o(1).
 \tag{4}
$$
Indeed for bounded velocities the last time slice of length $\rho$ costs $O_{M,R}(\rho)$. On the rest change variables $v\mapsto x-v(t-s)$ on the torus. The Jacobian and wrapping multiplicity are bounded in combination by a constant depending on $\rho,D,R$, so (3) applies. At large velocities use the displayed difference formula itself to bound $|E|\le 2M/w_P+2\mu$ if the initial slice shares the cap. Take a large radius, then small $\rho$, then late times. All spatial bounds use essential suprema.

A second consequence is the following. If $m(F)\le B$ pointwise in space-time on the window, then
$$
 \nu(F)(t,x,v)\ge c(B)\langle v\rangle^\gamma\qquad(t\ge a+1),
 \tag{5}
$$
uniformly for sufficiently late windows. Use the nonnegative gain contribution from $s\in[t-1,t-1/2]$ at $|u|\le1$ in the mild formula for $F(t,x,u)$. Damping is at least $e^{-CB}$ there. The gain is bounded below by $\min_{|u|\le1}G(\mu)(u)>0$ minus the gain error of (3). Integrated in $u$ and $s$, the latter is uniformly $o(1)$ by the same change of variables. Multiply the inequality by $|v-u|^\gamma/\langle v\rangle^\gamma$, uniformly bounded on this ball with integral bounded below independently of $v$. This proves (5), with the lower constant independent of $M$ once $B$ is fixed.

### Closing the bound independently of the cap

Choose $A\ge1$ and times $a_j\to\infty$ with $Y_P(a_j)\le A$. Fix $M>A$ for now. On **any** interval $[a_j,b]$ with $Y_P\le M$, however long, we claim for all sufficiently large $j$ that
$$
 m(F)\le B_A:=m(\mu)+(A+1)\int\langle v\rangle^{\gamma-P}\,dv+1 .
 \tag{6}
$$
First the cap gives $m(F)\le B_M$. Choose a fixed length $D_M>1$ so large that $M\exp[-c(B_M)(D_M-1)]\le1$. For elapsed times at most $D_M$, (4) from the starting snapshot gives (6), dropping the negative free contribution and bounding the positive one by $A/w_P$. For later times use a sliding window of length $D_M$ ending at the time in question. By (5) with $B_M$, the damped free contribution at its end is at most $1/w_P$. Equation (4) again gives (6). The uniformity over windows follows from the sequential formulation of (3). Equivalently use overlapping windows of length at most $D_M+1$ starting at integer offsets from $a_j$ and apply the sliding estimate throughout their last unit, avoiding any issue of time-dependent null sets.

Now repeat (5) using (6) on windows of length at most two. After the first unit the frequency is at least $c(B_A)\langle v\rangle^\gamma$, with no dependence on $M$. For the first unit, (2) and the damped formula give, with $Z(t)=\sup_{a_j\le s\le t}Y_P(s)$,
$$
 Z(t)\le A+Z(t)/4+C B_A\int_{a_j}^t Z(s)\,ds,
$$
using $\int L(t,s)\nu(F)(s)\,ds\le1$ on each path. Hence the first unit costs at most $K_A$ by Gronwall. For later times start at $a_j+1$. Choose $R$ large so that $C B_A\le c(B_A)\langle v\rangle^\gamma/4$ outside $R$. There (2) gives $w_P G(F)\le M\nu(F)/2$. Inside $R$ use (2) with $\eta=c(B_A)/2$ to get the same bound plus a constant $C_A$. The damped formula gives
$$
 Y_P(t)\le K_A+M/2+C_A/c(B_A).
$$
All constants except the explicit $M/2$ are independent of $M$.

Choose $M$ so large that both estimates stay below $3M/4$ and take $j$ sufficiently late for this fixed choice. A finite first excursion is impossible. For precision, the maximal interval with cap $M$ starts with positive length and includes its finite right endpoint if one exists. To see this, on each finite interval local boundedness and (2) give an upward estimate from any time $s$,
$$
 \sup_{s\le u\le t}Y_P(u)\le
 \max(Y_P(s),\tfrac14\sup_{s\le u\le t}Y_P(u))
     + C_{[s,t]}(t-s),
$$
where $C_{[s,t]}$ is bounded on each fixed finite interval. This uses $\int_s^u L(u,r)\nu(F)(r)\,dr=1-L(u,s)$, combining the damped initial value and the first gain term as a convex combination. It gives right extension from any strict margin, and inclusion of the terminal slice also follows by continuity on almost every characteristic. Hence the strict improvement extends the cap forever. Earlier finite times are covered by hypothesis. This proves the required uniform moment bound and the theorem.

The argument excludes recurrent excursions from bounded snapshots as a mechanism for nonrelaxation. It does not exclude persistent growth of the weighted amplitude along the entire late-time tail.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011493/)

[PC-011493](https://openrsi.foundation/openrsi-physics/commons/p/PC-011493/) · [He, Jiang, Kim, Lee and Park, v3, §4.1 and Theorem 1.20](https://arxiv.org/abs/2610.12093v3) · [Goel, v2, hard spheres](https://doi.org/10.5281/zenodo.25771235) · [Cao, #16479, related PC-11494 manuscript §§3,5,9](https://github.com/gitchw/physics-commons-contributions/blob/ac9b7fb14aaf593c1dc48270fe75d6849d40a440/pc11494/proof.md)

## Prior work on this problem

No earlier submission on PC-11493 was found. On the related PC-11494, [Cao #16479](https://github.com/OpenRSI-Foundation/physics-commons/issues/16479) proves a local-moment reduction and finite initial tests. This result uses the velocity estimates and dispersion argument there. It requires only a subsequence of bounded polynomial snapshots and derives the uniform control needed for exponential decay.
