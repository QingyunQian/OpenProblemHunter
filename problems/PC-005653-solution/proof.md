# An attainable staircase for a planar sheet with a fixed port

For the fabrication rule below I obtain **three efficient designs** at 100 MHz. A complete mask enumeration with the driven Maxwell sheet equation gives approximate breakpoints at 5.09, 5.67 and 6.50 nH and descending magnetic quality factors 3.29, 3.25 and 3.17. I give the exact envelope as a convergent matrix construction and the numerical resolution of its steps. The optimization is sharp within the rule, with no assumption that an arbitrary optimized current can be realized by etching.

## Specification

Use free space and a single planar resistive sheet of $`0.10`$ ohm per square. The footprint is $`5\times5`$ mm, with free-space $`k`$ times the side about .0105. Unit tiles are indexed by their lower left corner $`(X,Y)`$ in millimetres, both indices from 0 through 4. A single-turn symmetric frame process fixes the entire perimeter except the feed gap $`(2,0)`$. It permits four independent additions to the inside of the frame.

- Bits of weight 1, 2, 4 add the pair $`(1,Y),(3,Y)`$ at $`Y=1,2,3`$ respectively.
- The bit of weight 8 adds $`(2,3)`$.

There are no other traces, tuning elements, substrates or vias. Adjacent tiles share their full edges. This allows thickening each pair of side segments and the middle of the top separately. The result below is a bound for every permitted mask. Changing the rule, pitch, frequency or terminals requires reevaluation.

Use an ideal distributed current port. For one ampere the fixed impressed bridge $`b`$ points along $`+x`$ on $`0<y<1`$ mm. In A/mm its value rises linearly from zero to one on $`1<x<2`$, is one on $`2<x<3`$, and falls linearly to zero on $`3<x<4`$, distances in mm. This imposes two equal and opposite uniform terminal source densities on the facing pads, with unit integrated flux through the gap. The prescribed return and its field are included in the one-port reference. External leads are de-embedded. The ideal bridge has no ohmic loss. Only the induced current on the uniform sheet dissipates. No point gap or fitted series inductance is needed.

## A matrix construction of the sharp bound

Use $`e^{i\omega t}`$ and peak phasors. Extend sheet currents by zero, with zero normal flux at exposed edges, and define

```math
G_k(r)=e^{-ikr}/(4\pi r),\qquad
Z_0(u,v)= i\eta k\langle u,G_k v\rangle
+\frac{\eta}{ik}\langle\nabla\cdot u,G_k\nabla\cdot v\rangle
```

with the free-space impedance $`\eta`$ and the first argument conjugated. The forms integrate over both source and observation coordinates. These are the vector- and scalar-potential contributions to minus the electric field tested against the current. The driven sheet current $`j`$ satisfies

```math
R_s\langle u,j\rangle+Z_0(u,j+b)=0
```

for all mask test currents. Write $`J=j+b`$. Testing with $`j`$ yields

```math
Z_{\rm in}=Z_0(b,J)=R_s\|j\|^2+Z_0(J,J).
```

The real part gives $`2P`$, including ohmic and radiated power. The latter term's real part is nonnegative. Indeed the sine kernel admits the plane-wave average $`\sin(kr)/(kr)`$ and Fourier transformation of the divergence produces the subtraction of longitudinal far-field power from total current power. The remaining angular integral is proportional to the squared transverse far field.

For each mask subdivide each tile into $`n\times n`$ equal squares. Put a linear rooftop of unit integrated flux on every interior edge, rising on one panel and falling on the next, constant along the edge. Let $`A`$ be the matrix of the sheet equation in this basis, $`g_i=Z_0(u_i,b)`$, and $`z=Z_0(b,b)`$. The basis and bridge are real. Reciprocity makes the reaction matrix complex symmetric. Use

```math
c=-A^{-1}g,\quad Z_{\rm in}^{(n)}=z-g^T A^{-1}g,\qquad a=(c,1)^T .
```

In the augmented matrix with last column $`(g,z)^T`$, write $`X`$ for its imaginary part. Use [the source's Appendix A](https://arxiv.org/pdf/2604.20497) convention, differentiating at **fixed currents**,

```math
X_m=(\omega\partial_\omega X+X)/2,\qquad
L^{(n)}=\frac{\operatorname{Im}Z_{\rm in}^{(n)}}{\omega},\quad
Q^{(n)}=\frac{a^\dagger X_m a}{\operatorname{Re} Z_{\rm in}^{(n)}} .
```

Thus $`W_m=a^\dagger X_m a/(4\omega)`$. Differentiating the solved input reactance would include redistribution and give a different prescription.

### Limits and threshold ties

Here is a precise continuum interpretation. Use the closure of the conforming dyadic rooftop spaces in the norm squared

```math
\|u\|_2^2+\langle d,G_0 d\rangle,\qquad d=\nabla\cdot u.
```

The second term is the positive Coulomb energy of the distributional divergence (planar Fourier weight proportional to $`1/|\xi|`$). Each refinement contains the preceding space by subdivision. Smooth compactly supported currents are approximated by matching average edge fluxes, since this interpolates the field and cell-averages its divergence.

At fixed positive frequency the scalar-potential correction using $`G_k-G_0`$ is bounded in the first term of the norm alone. Integrate by parts twice on the zero extensions. The constant in the expansion of $`G_k-G_0`$ drops out, and the second derivatives are $`O(1/r)`$ near the diagonal, integrable on the bounded plane patch. The integral operator is bounded by the row and column integral test. The vector kernel has the same bound. Thus on the diagonal the imaginary part of the sheet form is $`-\eta\langle d,G_0d\rangle/k`$ plus a term bounded by $`C\|u\|_2^2`$. Its real part is at least $`R_s\|u\|_2^2`$ by radiation positivity. Rotating by a sufficiently small positive angle gives a coercive real part in the full norm. This proves uniqueness and existence and bounds the Galerkin error by a constant times the best approximation error by testing the error equation against differences of approximants. The bridge has finite norm, and the frequency-differentiated forms are continuous by the same kernel bounds. Power is strictly positive since any nonzero induced current dissipates, and the bridge alone has nonzero transverse far field near the normal. Hence the dyadic matrix limits give $`L_s,Q_s`$ for mask $`s`$.

Retain the masks on the inductive branch below first self-resonance. In an exact frequency test one can require strictly positive minimum input reactance on every $`[\omega/j,\omega]`$ for integers $`j\ge2`$. These minima are infima on dense frequency grids by continuity of the driven problem. For a numerical frequency audit see below.

Sort by descending $`L_s`$, merging ties by largest $`Q_s`$. Scan once, recording a mask only when its $`Q_s`$ exceeds every earlier value. If the records are $`(\ell_i,q_i)`$, the exact answer is $`q_i`$ for $`\ell_{i+1}<L_0\le\ell_i`$, using a last lower endpoint of $`-\infty`$. No layout is feasible above $`\ell_1`$. Equivalently one can take the largest $`Q_s^{(2^d)}`$ among retained masks above $`L_0-\epsilon`$ on that mesh, take the upper limit as $`d\to\infty`$, then let $`\epsilon`$ decrease to zero. Use $`-\infty`$ for the empty maximum. Finiteness of the mask set proves this equality, including threshold ties. At each feasible threshold the recorded **actual layout** attains the bound. This construction needs only known kernels and matrix inverses. It has no unknown current or layout optimization left after the finite scan.

## Numerical evaluation

[check.py](check.py) uses exact edge incidence for the divergence. In panel units the autocorrelation of a pulse is $`(1-|x|)_+`$ and that of a tent is $`[(2-|x|)_+^3-4(1-|x|)_+^3]/6`$. These reduce the four-dimensional integrals to two dimensions. Each unit square is split into two triangles anchored at the nearest corner to the origin. Mapping their coordinates by $`(u,uv)`$ and $`(uv,u)`$ with Jacobian $`u`$ removes the Coulomb singularity. Tensor Gauss order eight is used. The kernel derivative is $`\omega\partial_\omega G_k=-ikrG_k`$. The impressed bridge is exactly representable on the full panel grid, even though some of those edges are excluded from the conductor unknowns.

The driven scan gives records in order 0, 4, 12 at every mesh shown. Entries are $`(L\text{ in nH},Q^m)`$.

| panels per mm | 0 | 4 | 12 |
|---:|---:|---:|---:|
|3|6.559, 3.249|5.740, 3.334|5.141, 3.381|
|4|6.531, 3.209|5.709, 3.291|5.116, 3.338|
|5|6.516, 3.189|5.693, 3.270|5.103, 3.317|
|6|6.508, 3.178|5.683, 3.258|5.095, 3.305|
|7|6.503, 3.171|5.677, 3.251|5.090, 3.297|
|8|6.499, 3.166|5.673, 3.246|5.087, 3.292|

At the finest mesh use mask 12 up to its inductance, then 4 up to its inductance, then 0. The solidest mask 15 yields only 2.856 nH and 3.187. Lowering resistance by filling more of the interior eventually costs too much magnetic energy. This is why unconstrained maximization of conductor area would miss the frontier.

[Main output](output.txt) gives the full scan at seven panels per mm. It also includes the full eight-panel scan (final block). The five numeric columns after each mask are inductance, quality factor, real input impedance, radiation resistance and electric-to-magnetic stored energy ratio. The last refinement changes each recorded point by below .005 in either table coordinate. At three panels per mm, doubling quadrature order changes both quantities by less than $`10^{-8}`$ across the family. The sheet solution also checks real and reactive power balance. All masks have positive reactance on a separate 10, 25, 50, 100, 200, 400 and 800 MHz sweep at three panels per mm. The maximum electric-to-magnetic ratio stays below .006 there and below .00011 at 100 MHz on the finest mesh.

The first-resonance check and numerical identification of continuum steps are empirical, without interval enclosures between frequencies or for the mesh error. Use the limiting construction for the sharp definition, especially at an inductance threshold close to an estimated break. No assertion about arbitrary unrestricted metal patterns follows from this manufacturing class.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
