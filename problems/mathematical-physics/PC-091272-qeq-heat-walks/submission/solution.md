# PC-91272 · Uniform constant-depth periodic QEq at fixed covering radius by summing heat excursions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can uniform constant-depth threshold circuits approximate periodic charge-equilibration energies to fixed total error?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091272/)

**Partial result**

For any fixed R, if every point of the periodic cell lies within R of a site, DLOGTIME-uniform TC⁰ suffices unconditionally. A heat-resolvent split turns the exact neutral problem into a uniformly conditioned block operator. The field zero mode imposes neutrality. Full excursions into the continuous field collapse to Gaussian kernels. An exponential moment bound permits truncation by total walk length O(log N), yielding polynomially many logarithmic descriptions even in disordered cells. This reaches the required absolute total error.

The additional hypothesis allows arbitrary site disorder and variable hardnesses but excludes growing holes. Neither the universal upper bound nor a lower bound for the remaining geometries is claimed.

### Theorem

Fix any positive integer $R$. On the instances of PC-91272 satisfying the additional promise
$$
 \sup_{x\in\mathbb T_L^3}\min_i d(x,r_i)\le R, \tag{1}
$$
there is a DLOGTIME-uniform $\mathsf{TC}^0$ family with the required **total** error. Here $d$ is Euclidean torus distance. More generally the energy before final output quantization can be computed to $N^{-p}$ for any fixed positive integer $p$. The hardnesses, electronegativities, site order and positional disorder are unrestricted subject to the problem and (1). The circuit size exponent can depend on $R,p$. The complexity separation in the question is unnecessary for this result.

The construction uses a scalar auxiliary field with a zero mode that enforces neutrality. Although the field is continuous, the algorithm only computes entries between atoms. Its key size bound is on the **sum** of spatial displacements along a walk, so the walks are described by logarithmically many bits.

### 1. A bounded block operator

Use Lebesgue measure on the torus and let $P_t=e^{t\Delta}$, with convolution kernel $p_t$. Put $a=1/8$, the parameter in the given Fourier exponential, and $b=(a+1)/2$. Define
$$
 \begin{aligned}
 D&=I-P_1,\qquad Uq=\sqrt{4\pi}\sum_i q_i p_b(\cdot-r_i),\\
 s(z)&=4\pi e^{-az}\left(\frac1z-\frac{1}{e^z-1}\right),\qquad s(0)=2\pi,\\
 B_{ij}&= h_i\delta_{ij}+L^{-3}\sum_k s(|k|^2)e^{ik\cdot(r_i-r_j)},\\
 K&=\begin{pmatrix}B&U^*\\-U&D\end{pmatrix}
 \quad\text{on }\mathbb R^N\oplus L^2(\mathbb T_L^3).
 \end{aligned} \tag{2}
$$
Wave vectors range over the reciprocal lattice, including zero. Since $e^z-1\ge z$ for real $z\ge0$, $B\ge I$. On nonzero wave vectors
$$
 s(z)+4\pi e^{-2bz}/(1-e^{-z})=4\pi e^{-az}/z.
$$
Consequently the solution of $K(q,f)=(-\chi,0)$, once invertibility is shown, gives exactly the minimizing charge. Indeed $Df=Uq$ forces $\sum q_i=0$ by integration. Eliminate the mean-zero part of $f$ in the first row. The zero-frequency part of $B-\operatorname{diag}(h)$ annihilates a neutral vector, and $U^*$ of the remaining constant is a constant vector, just the Lagrange multiplier. Thus the answer is $\chi^Tq/2$ by stationarity. This accounts for all self terms.

We need two uniform locality bounds. Lift the sites periodically to $\mathbb R^3$ and call the resulting separated set $X$. Every unit cube contains a bounded number of points, by disjoint balls of radius $1/2$. For some $\eta>0$ and finite $C$ independent of the instance,
$$
 \sup_i\sum_j |B_{ij}|e^{\eta d(r_i,r_j)}\le C,\qquad
 \sup_i\sum_j |(U^*P_\ell U)_{ij}|e^{\eta d(r_i,r_j)}
 \le C e^{C\ell}\quad(\ell=0,1,\ldots). \tag{3}
$$
For the first bound the free-space inverse transform of $s(k\cdot k)$ decays exponentially. In fact the singularity at zero is removable. For real $k$ and a shift $iv$ of sufficiently small fixed norm, the only possible other poles require $|k|=|v|$ and $2k\cdot v=2\pi m$ for a nonzero integer $m$, which is impossible. The shifted multiplier has an integrable Gaussian majorant uniformly in direction, by compactness on bounded sets and the real part $|k|^2-|v|^2$ at infinity. Shifting the Fourier contour toward the spatial argument gives the decay. Periodizing this kernel gives (2) by its Fourier coefficients. Sum absolute values over the lift, using a smaller $\eta$ than the decay exponent. For the second bound the entries are exactly $4\pi p_{2b+\ell}(r_i-r_j)$. In the periodized Gaussian use
$$
 \exp(\eta |x|-|x|^2/(4t))\le e^{2\eta^2 t} e^{-|x|^2/(8t)} .
$$
Summing the last Gaussian over $X$ gives $O(t^{3/2})$ for $t\ge1$ by packing in shells. This proves (3). By symmetry and the row sum bound, $B,U^*U$ and hence $K$ have uniformly bounded norms.

### 2. A gap for the field Schur complement

For every $f$ one has, with constants depending only on $R$,
$$
 \|f\|_2^2\le C_R\big(\langle f,Df\rangle+\|U^* f\|^2\big). \tag{4}
$$
Here is a proof avoiding point evaluation of a general Sobolev function. Put $g=P_bf$ and $u=P_{b/2}f$. The Fourier multipliers give
$$
 \|f-g\|_2^2+\|\nabla u\|_2^2\le C\langle f,Df\rangle,
$$
since $(1-e^{-bz})^2+z e^{-bz}$ is bounded by a constant times $1-e^{-z}$ on $[0,\infty)$. By (1) every point in a lifted Voronoi cell of $r_i$ lies within $R$ of it. On this cell
$$
 |g(x)|^2\le 2|g(r_i)|^2+2R^2\sup_{|y-r_i|\le R}|\nabla g(y)|^2 .
$$
In the lift, Jensen applied to $\nabla g=P_{b/2}\nabla u$ bounds the supremum by
$$
 C_R\int_{\mathbb R^3} e^{-c|z-r_i|^2}|\nabla u(z)|^2\,dz
$$
for some $c>0$, with $u$ extended periodically. Integrate on the cells of one set of representatives (a fundamental domain up to null sets). Cell volumes are bounded by the radius-$R$ ball volume. Fold the integrals back to the torus. Packing bounds the sum of Gaussian weights over all lifted sites uniformly. The resulting estimate for $\|g\|_2^2$, together with $(U^*f)_i=\sqrt{4\pi}\,g(r_i)$, proves (4).

Since $I\le B\le CI$, (4) gives $D+UB^{-1}U^*\ge c_R I$. This bounded self-adjoint operator has bounded inverse. Block elimination using $B$ now proves invertibility of $K$ and
$$
 \|K\|+\|K^{-1}\|\le C'_R.
$$
In particular the constant mode has not been discarded in the conditioning argument.

### 3. A polynomial number of walks

Choose a fixed positive dyadic $\gamma$ small enough that $\|I-\gamma K^*K\|\le\rho_R<1$, possible by the two norm bounds. With $v=(\chi,0)$ the energy is
$$
 -\frac{\gamma}{2}\sum_{j=0}^{\infty}
 \langle v,(I-\gamma K^*K)^jK^*v\rangle . \tag{5}
$$
Writing $n$ for the bit length of the instance and $m=\lceil\log_2(n+1)\rceil$, keep $j\le A m$ with a fixed integer $A$ sufficiently large that the omitted tail is below $N^{-p}/4$. This is possible because $\|v\|^2\le N$ and the error is bounded by a constant times $N\rho_R^{Am}$.

Expand the remaining expressions distributively. For each of the $j$ factors choose identity or $-\gamma K^*K$, expand the two blocks of each matrix multiplication, and for $D$ choose $I$ or $-P_1$. Read a word from input to output. There are at most $C_0^{j+1}$ words with coefficients bounded by the same quantity. Each starts and ends in the atomic space. Between visits to that space an excursion consists exactly of $U$, some field identities and $\ell$ heat steps, and $U^*$, with scalar signs outside. Replace it by $U^* P_\ell U$. The resulting products use only matrices from (3) and identities. Their total number of factors and sum of heat indices are each at most $2j+1$.

Expand these products into sums over atom sequences. Give a walk the length $S$ equal to the sum of torus distances of consecutive atoms. By successive absolute row sums in (3), all walks for a fixed $j$, including word coefficients and end factors, have summed absolute weight after multiplication by $e^{\eta S}$ at most
$$
 N C_1^{j+1}.
$$
This bound uses $\|\chi\|_\infty\le1$ and absorbs $e^{C\sum \ell}$ into the constant to the power $j+1$. Hence walks with $S>F m$ contribute in absolute value at most $N(Am+1)C_1^{Am+1}e^{-\eta Fm}$, below $N^{-p}/4$ for a sufficiently large fixed integer $F$. It is enough to retain a superset of the short walks. No cancellation is used in this second truncation.

### 4. Logarithmic descriptions and constant depth

Partition each side into $H=\lceil4L\rceil$ equal half-open cells. The cell side is between $1/5$ and $1/4$, so each three-dimensional cell contains at most one atom. Its occupant, if present, is recoverable by testing all input positions in parallel with rational arithmetic. Describe a walk by its starting atom, its word, and for each surviving atomic transition the three signed modular differences of cell indices, choosing the least absolute representative with a fixed tie convention. Use a unique signed unary encoding, fixing the sign of zero. Their combined unary cost per transition is $O(1+d)$, since the minimum cyclic difference in each coordinate is at most one plus five times the corresponding absolute minimum-image displacement. Thus a fixed $G m$ bits suffice for every walk of length at most $F m$ in (5) after the first truncation.

Use all $Gm$-bit strings, rejecting malformed descriptions. One precise format uses fixed-width symbols for the word, the end marker, signs, unary digits, delimiters and a distinct padding symbol. Use one symbol per factor of (5) specifying its full finite choice of blocks and signs, with a separate leading symbol for $K^*$. Mark an atomic identity from a skipped factor explicitly, or a field identity if in the field. Require adjacent block types to agree and both endpoints to be atomic. Supply a displacement triple for every return to the atomic space and every atom-to-atom step, with zero required for atomic identities. Use only trailing padding. Start indices may be in a separate $m$-bit field. Every retained summand has a unique encoding for its word and list of atom indices. Distinct distributive choices that yield the same numeric product must all be counted.

These checks and the reconstruction do not require a sequence of lookups following the walk. The elementary symbols of each factor occupy at most a fixed number of slots. Identify consecutive returns by checking absence of intermediate returns in parallel over all pairs of slots, and count heat steps between them. Match return numbers to delimited triples by parallel prefix counts. For every triple position sum all preceding displacements and the current one with the starting cell, coordinatewise modulo $H$, and look up that cell in parallel. Reject empty cells and noncanonical differences. Prefix counts and all such sums are iterated additions on polynomially many bits. Unused slots contribute factors one. Thus the description can be evaluated in constant depth provided scalar entries can be computed. There are only polynomially many descriptions. In particular, no address of an arbitrary atom is supplied at each of the logarithmically many steps.

### 5. Entries, precision and uniformity

Here are details for the standard bit circuit model. We use DLOGTIME-uniform threshold arithmetic for iterated addition, iterated multiplication and integer division [1]. Polynomial lists of polynomial-bit rationals can be added by a common product of denominators and products excluding one factor, and multiplied directly. We only compose a constant number of such operations on polynomial-size lists, so bit lengths stay polynomial. Division with rounding to prescribed dyadic precision follows by scaling.

Both types of entries in (3) can be computed in parallel to error $n^{-Q}$ for any fixed $Q$. Use the Fourier series in (2) and the heat multiplier $4\pi e^{-(2b+\ell)|k|^2}$. Pair imaginary parts away, using cosines. For example, restrict integer wave indices to a cube of radius $C_Q n^2$. Indeed both multipliers are bounded by $C e^{-a|k|^2}$ on the real axis, and a Gaussian tail bound by one-dimensional sums, using $L\le4N^{1/3}$, makes the omitted entries smaller than $n^{-Q}/2$ with sufficiently large $C_Q$. The retained arguments are polynomially bounded. At $k=0$ use the stated values. At all other frequencies use
$$
 \frac{1}{e^z-1}=\frac{e^{-z}}{1-e^{-z}}.
$$
Here $z$ and $1-e^{-z}$ are bounded below by inverse polynomials since $z\ge4\pi^2/L^2$. All error amplification in the displayed scalar formulas and the polynomial-size Fourier sums is therefore polynomial.

For specificity approximate $\pi$ by the Machin formula $16\arctan(1/5)-4\arctan(1/239)$ and geometric-rate Taylor sums. Use Taylor polynomials at zero for the cosines and negative exponentials with rational arguments after this substitution. For real cosine and for the exponential on the negative axis the remainder at degree $d-1$ is bounded by $|x|^d/d!$. Taking $d$ a power of $n$ large compared with every argument and the desired precision suffices by $d!\ge(d/e)^d$. Form each power and factorial in parallel using iterated products, sum the signed rationals exactly, then round. This avoids any assumption of stable low-precision subtraction in the Taylor sums. Approximating $\pi$ to sufficiently many extra bits handles argument errors by the real derivative bounds. All scalar outputs for the atomic walks may be rounded to a common dyadic grid.

By (3) or the operator norms, entries before rounding are uniformly bounded independently of $\ell$ (use $\|P_\ell\|\le1$). The products have $O(m)$ bounded factors, counting end factors and scalar coefficients individually. Telescoping bounds the perturbation of one product by $O(m)C_2^{O(m)} n^{-Q}$. The number of products is polynomial, with exponent fixed **before** choosing $Q$. Choose $Q$ large enough to give summed error below $N^{-p}/4$, evaluating final products and sums exactly on the rounded data. This proves the accuracy claim. For the requested output take e.g. $p=6$, round $64$ times the approximation to an integer, and clip to $[-32N,0]$. The true energy lies in the corresponding interval. The error is at most $N^{-6}+1/128<1/16$.

All constants chosen above are fixed for the promised family. To spell out uniformity, pad polynomial index ranges to powers of two with exponents fixed multiples of $m$ and mask out-of-range terms by circuit comparisons. Gate labels can use a constant number of such fields, including the description string. A bit of the description is a bit of the copy index. Wiring for the padded copies, projections, equalities of tuple fields and ordered slot comparisons uses scans of $O(\log n)$ bits. More involved indices, including field offsets in the input, powers for series masks, and modular cell arithmetic, can all be computed inside the circuit with parallel selection over candidate indices. The $N$ field can equivalently be handled by parallel guesses of $N\le n$ checked against its binary prefix and the specified padded input length (the valid length increases strictly). Zero-pad arithmetic subcircuits to fixed power-of-two widths, using neutral elements for missing operands. This is a constant number of layers of uniformly indexed copies of the arithmetic families and Boolean wiring. It gives DLOGTIME uniformity without requiring the wiring machine to decode a walk or compute a transcendental constant.

### 6. Scope

The unbounded field volume is harmless because complete excursions are summed by the heat semigroup. The extra hypothesis enters at (4). The average density and minimum separation in the problem allow a macroscopic empty region, for instance a unit lattice in a small subcube of a much larger allowed cell. A smooth field bump supported deep inside a growing hole, scaled to unit norm and to a growing width, has vanishing heat dissipation and exponentially small sampled heat values when the hole grows proportionally to $L$. Thus the gap argument has a real limitation. This leaves the unrestricted yes/no question open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091272/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/10970)

[1] Hesse, Allender and Barrington, [Uniform constant-depth threshold circuits for division and iterated multiplication](https://doi.org/10.1016/S0022-0000(02)00025-9), JCSS 65 (2002), 695–716. This supplies the arithmetic primitives.

[2] Background on the physical models and particle-mesh methods, [Ibrahim](https://arxiv.org/abs/2611.06575) and [Accelerating fourth-generation machine learning potentials by quasi-linear scaling particle mesh charge equilibration](https://arxiv.org/abs/2403.02155). For locality in a different continuum model see [Nazar and Ortner](https://arxiv.org/abs/1509.06753). The operator and circuit bounds above are derived directly for the kernel in this question.
