# Equal-success quantum erasure and an explicit noncommuting qubit frontier

## Revised result

The commuting curve specializes the density-band theorem of Fauß and Zoubir. The additional result is a geometric closed form for equal-spectrum, generally noncommuting qubit records, including their exact perfect-fringe threshold. This is an ideal conditional erasure model.

### Relation to prior results

Throughout the spaces are finite dimensional, $0<s\le1$, and fidelity means $\|\sqrt X\sqrt Y\|_1$, without a square. The deterministic endpoint is the limited-access erasure ceiling of [Miatto et al., II–III](https://arxiv.org/abs/1410.2313) and [their Eqs. 4–6](https://arxiv.org/abs/1502.07030), expressed here for balanced branches. Their outcome averaging is nonselective. Here a contraction can depend coherently on the branch and the two success probabilities must coincide. At unit success the order constraints force the original two marginals. Schmidt filtering and purification alignment below are standard.

For classical records put $u=x/s,v=y/s$. The bands are $[0,p/s],[0,q/s]$. Maximizing affinity minimizes squared Hellinger divergence, an f-divergence. The two clipped vectors below are precisely the zero-lower-bound specialization of [Fauß and Zoubir, Theorem 4, Eq. 22](https://arxiv.org/abs/1510.04524v2) with mixing parameter zero and constants a,b above the common-mass threshold, in the common-support regime. That theorem gives simultaneous f-divergence optimality. Positive mixing handles zero coordinates. If either scalar clipping equation cannot attain s with zero mixing, fill the unmatched mass on the other distribution's zero set, where affinity vanishes, as detailed below. The commuting optimization is not a novelty claim.

### A quantum frontier beyond common eigenbases

For equal-spectrum qubits a common basis rotation puts the Bloch vectors at $(\pm a,0,c)$, $a,c\ge0$, $r^2=a^2+c^2\le1$. For $ac>0$ the two density operators need not commute. Joint concavity of root fidelity (equivalently its positive block matrix maximization), complex conjugation and exchange combined with conjugation by Z allow an optimizer with subnormalized Bloch vectors $(\pm u,0,z)$ and trace s. For the block formulation, maximize the real trace of the off-diagonal block of a positive matrix with diagonal blocks X,Y. Factor that block as $\sqrt X K\sqrt Y$ for a contraction K by the Schur complement, using limits for singular blocks. Polar decomposition gives root fidelity. Thus averaging these symmetries cannot decrease the objective.

The normalized visibility is $\sqrt{1-u^2/s^2}$ by the two-dimensional identity $F^2=\mathrm{tr}(XY)+2\sqrt{\det X\det Y}$. The allowed point lies in the two disks
$$u^2+z^2\le s^2,\qquad (a-u)^2+(c-z)^2\le (1-s)^2.$$
Reflection of negative u to positive only helps. The optimum is the smallest nonnegative u in their intersection. In particular perfect fringes occur exactly up to
$$
 s_*=\begin{cases}1-a,& c\le1-a,\\
 (1-r^2)/(2(1-c)),& c>1-a.
 \end{cases}
$$
Indeed at zero u use $z=\min(c,s)$ and solve the second inequality. For $s>s_*$, if $(a+s-1,c)$ is in the first disk with nonnegative first coordinate, take this leftmost point of the second disk. Otherwise use
$$u=(a h-c\sqrt{s^2-h^2})/r,\qquad h=(r^2+2s-1)/(2r).$$
Both circles must then bind, since the leftmost point of the first disk is negative, the intersection contains $(sa,sc)$, and it misses the vertical axis. Subtract their equations and take the smaller projected coordinate. The identical-state case $r=0$ is already covered. For $(a,c)=(3/5,7/10)$ the threshold is $1/4$, strictly below $1-a=2/5$. This example distinguishes operator domination from merely using trace distance.

## Operational assumptions

Use two orthogonal accessible branch labels with balanced amplitudes, each accompanied by a pure joint state on an accessible register and an inaccessible environment. Include all purifying degrees of freedom explicitly. Allow coherent branch-controlled contractions of the register, retaining the label, with a common success flag and equal success probability $s>0$. On success scan the relative phase and read the label in the X basis. Visibility is the sinusoidal amplitude divided by the mean. The controls must be fixed independently of the scanned input phase. This specifies both the reversal target and the subsequent measurement.

Let $\rho,\sigma$ be the original environment marginals. The best visibility is

$$s^{-1}\max_{0\le X\le\rho,\,0\le Y\le\sigma,\,{\rm tr}X={\rm tr}Y=s}\|\sqrt X\sqrt Y\|_1.$$

Indeed the successful environment marginal is dominated by the original since failure contributes a positive operator. Conversely in a Schmidt basis a filter effect with transpose $\rho^{-1/2}X\rho^{-1/2}$ on the support realizes $X$. Accessible isometries then realize any purification with sufficient workspace. The fringe amplitude uses the overlap of the two success purifications. Writing their amplitude matrices as square roots times isometries bounds the absolute overlap by the trace norm, attained by the polar unitary. Keeping a coherent Kraus index covers general successful filters.

## Explicit optimum for commuting records

In a common basis write the laws $p_i,q_i$, initially strictly positive. Dephasing both candidates cannot decrease their best overlap since the same dephasing isometry can be applied to both purifications and its ancilla included in the purifying space. We must maximize $\sum\sqrt{x_i y_i}$ under the component caps and two sums.

Perfect visibility requires $x=y$ by Cauchy-Schwarz, so it is possible precisely through $s_0=\sum\min(p_i,q_i)$. Above this point choose $a,b\ge1$ by

$$\sum\min(p_i,a q_i)=s=\sum\min(q_i,b p_i).$$

Use those two clipped vectors for $x,y$. To prove optimality, the tangent of $\sqrt{xy}$ in $x$ has slope $1/(2\sqrt a)$ where $x$ is free (then $y=q_i$), and at least this on capped coordinates since $y\ge x/a$. The analogous statement holds for $y$. Every feasible change has zero sums and nonpositive increments on caps. Joint concavity now proves the result. For zero probabilities, extend by mixing both laws with vanishing uniform noise. Compactness bounds the upper limit, and mixing any feasible pair with the same mass-$s$ uniform pair proves the lower limit.

For $(.6,.3,.1)$ versus $(.1,.3,.6)$, perfect visibility survives only to half yield. At 80 percent yield the exact ceiling is $7/8$. This differs from simply dividing deterministic visibility by yield. Thus discarded trials can erase evidence of leakage at one rate while leaving an unavoidable visibility loss at another. A deficit from an optimum alone cannot establish collapse, since imperfect control can also reduce visibility.

## Sources

[Physics Commons PC-6174](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6174) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/4836638b38cae1f5a3b3a03133e96dcbc83e678f/data/commons/p/308.json)

Background abstract — Universal Quantum Computation in a Wigner's Friend Framework (https://arxiv.org/abs/2611.18839)

[[Challenge] PC-6174: A branch-interference measurement and coherent recovery agree on statistics only after specifying a readout](https://github.com/OpenRSI-Foundation/physics-commons/issues/2979)

[[Newly posed problem] Sharp decay rate of interference visibility for a partially accessible Ising record](https://github.com/OpenRSI-Foundation/physics-commons/issues/3274)
