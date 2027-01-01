# PC-9207 · An operational boundary discrimination cost for internal five-sphere cuts in conformal Yang–Mills theory

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Gauge-invariant boundary quantum-information dual of minimal areas in the internal S^5 of AdS5 x S^5](https://openrsi.foundation/openrsi-physics/commons/p/PC-009207/)

**Full solution**

I construct a gauge-invariant quantum-information quantity from two coherent CFT insertions and the integrated minimum error in a many-copy binary test. A single boundary calibration by the universal spatial-ball entropy logarithm fixes its units. The resulting cost equals the ten-dimensional area in gravitational entropy units at leading order for each internal interface, so minimization gives the same cutoff surfaces. The symmetry-fixed equator and the unrestricted minimum have distinct prescriptions.

The question allows a quantum-information quantity. This answer uses an operational, probe-dependent distinguishability cost. It does not identify a von Neumann entropy of an internal algebra, establish tensor factorization, or assert uniqueness of the proposed quantity. The calibration is common to all partitions. The result uses vacuum conformal two-point functions and leading supergravity in undeformed AdS5 × S5.

## A boundary experiment

I use the option in the question of a gauge-invariant quantum-information quantity. It will be a calibrated binary discrimination cost in the vacuum CFT. It is probe dependent. There is no claim that a color subgroup defines a tensor factor or that this cost satisfies entropy axioms.

All preparation and measurement instructions can be given in the undeformed theory on $\mathbb R^{3,1}$. Use a unit vector $n$ in the six-dimensional space of scalar couplings. Take a dimension-three half-BPS chiral primary in the symmetric trace-free rank-three representation, contracted with $n^I n^J n^K$, and a Hermitian dimension-four exactly marginal scalar singlet (the real gauge-coupling direction). Use the conformal-primary representative with its vacuum expectation removed. Denote these gauge-invariant operators by $O_n$ and $D$. We only insert the latter as a local operator, keeping the coupling fixed. Normalize two-point coefficients to one at coincident orientations. The two sectors are orthogonal by R symmetry. Work at $N\ge3$.

Prepare states at time zero from a point insertion at Euclidean time $-z$, $z>0$, spatial location $\mathbf x$. For either operator $B$ let
$$|B;z,\mathbf x\rangle=(2z)^{\Delta_B} e^{-zH}B(0,\mathbf x)|0\rangle.$$
Reflection positivity and the two-point function give norm one. Prepare the coherent superposition
$$|p\rangle=\sqrt t\,|O_n;z,\mathbf x\rangle+\sqrt{1-t}\,|D;z,\mathbf x\rangle,\qquad p=(z,\mathbf x,n).$$
The preparation uses an R-reference frame, which is allowed for a global symmetry. A singlet reference also ensures that $n$ and $-n$ give distinct rays. Take the UV prescription $z\ge\epsilon$ in the boundary experiment, work initially in a large finite spatial box with $z\le Z$ as integration regulators (no change of CFT state), and remove the infrared regulators after local limits.

Here is a boundary rule for the mixing weight. Require the same infinitesimal discrimination cost for a unit variation of logarithmic preparation time and a unit R-angle variation. Indeed the exact overlap is
$$\langle p|p'\rangle=t F^3 P_3(n\cdot n')+(1-t)F^4,\qquad
F=\frac{4zz'}{(z+z')^2+|\mathbf x-\mathbf x'|^2},\qquad
P_3(c)=\frac{C_3^{(2)}(c)}{C_3^{(2)}(1)}.$$
The spherical polynomial results from contracting the trace-free projectors. It equals $(8c^3-3c)/5$, so $P_3'(1)=21/5$. Expand $1-|\langle p|p+dp\rangle|^2$ to second order. The Fubini–Study metric is
$$ds_{\rm FS}^2=\frac{4-t}{2}\frac{dz^2+d\mathbf x^2}{z^2}+\frac{21t}{5}\,dn^2.$$
The stated rule gives $t=20/47$, and the common coefficient is $s=84/47$. This is fixed before specifying a partition. No interface-dependent parameter is adjusted. In particular the nine-dimensional metric measured by state overlaps is
$$ds^2_{\rm FS}=s\,ds_0^2,\qquad ds_0^2=\frac{dz^2+d\mathbf x^2}{z^2}+d\Omega_5^2.\tag{1}$$

## The quantum-information quantity

Give the preparation at the shortest allowed smearing time $\epsilon$ a bit according to membership of $n$ in a chosen part of the R sphere. Extend the bit to preparations with larger smearing times. Write $A$ for the positive bit set. For a fixed labeling, sample pairs of candidates at uniform Fubini–Study volume density with opposite labels. The two candidate descriptions are known. Give the receiver $m$ copies of one candidate chosen with equal probability. Charge one unit for an incorrect identification of the bit. Each pair admits its own optimal measurement. These are ordinary measurements on gauge-invariant states, for example the spectral projectors of the difference of the two rank-one density matrices on the copies. Define the *total* error integrated with the same pair intensity for all labelings,
$$L_m(A)=\int_A dV_{\rm FS}(p)\int_{A^c}dV_{\rm FS}(q)\,
\frac{1-\sqrt{1-|\langle p|q\rangle|^{2m}}}{2}.$$
The integrand is the Helstrom minimum error, by diagonalizing the density difference on its at most two-dimensional span. With probability-normalized uniform sampling on the entire regulator box one can measure the same number by discarding equal-bit trials and restoring the known volume normalization. Do not renormalize separately by the number of opposite-bit pairs.

Define $L(A)=\lim_{m\to\infty}m^5 L_m(A)$ for a fixed regular labeling. For a prescribed full split use its $L$. If only the UV bit assignment is given, take the infimum of $L$ over extending labelings with that trace. In particular take the large-copy limit **before** minimizing. A trace imposed on a set of zero volume alone would have no cost at finite copy number. Allow piecewise smooth interfaces and smooth approximation with the specified trace. If a symmetry constraint on all scales is desired, impose it explicitly.

Here is the interface theorem behind this definition. Let $\Sigma$ be the interior separating hypersurface. On compact regulator boxes away from the diagonal the fidelity is bounded strictly below unity, since $F\le1$ with equality only for coincident spacetime labels, and the coherent mixture has absolute overlap one there only at identical $n$. In normal coordinates an offset $v/\sqrt m$ gives fidelity to the power $m$ tending to $e^{-|v|^2}$. The rescaled kernel is dominated locally by a Gaussian because the Fubini–Study metric is positive definite and $1-\sqrt{1-x}\le x$. The nine-dimensional offset volume contributes $m^{-9/2}$. With normal oriented from $A$ to its complement, the first point can cross the interface under this offset only in a layer of width $(v_\perp)_+/\sqrt m$ to leading order. Tubular coordinates and dominated convergence therefore give
$$L(A)=C_9\,{\rm Area}_{\rm FS}(\Sigma),\qquad
C_9=\int_{\mathbb R^9}(v_\perp)_+\frac{1-\sqrt{1-e^{-|v|^2}}}{2}\,d^9 v.$$
This positive finite universal constant is independent of orientation, state labels and cut shape. Intersections with the regulator walls and edges of transverse piecewise smooth patches have one more small dimension and do not contribute. The same perimeter infimum may be taken by relaxation from smooth interfaces if a limiting cut is singular. By (1), $L=C_9s^4{\rm Area}_0$. This derivation starts with pair error counts and does not prescribe a bulk surface as the measurement.

## One calibration using only the CFT

Error counts are not measured in entropy units. Convert them by a fixed boundary reference experiment. For a spatial ball of radius $b$, assign the positive bit if $|\mathbf x|^2+z^2<b^2$ independently of the internal polarization. Use the absolute coefficient of $\log(b/\epsilon)$ in $L$ for this test to define the unit of cost. Multiply every $L$ by the ratio of the absolute universal log coefficient of the ordinary vacuum ball entanglement entropy to this reference coefficient. This uses only vacuum information quantities of the boundary theory. The reference labeling is also the surface of reflection under sphere inversion of the Euclidean preparation coordinates. It is independent of the choice of internal partition.

In the metric $ds_0^2$ the area of this reference is
$$4\pi\,{\rm vol}(S^5)\int_\epsilon^b b\sqrt{b^2-z^2}\,\frac{dz}{z^3}.$$
Expansion shows its log coefficient is $-2\pi\,{\rm vol}(S^5)=-2\pi^4$. The CFT entropy coefficient in magnitude is $4a_{\rm CFT}$ in anomaly conventions with $a_{\rm CFT}=(N^2-1)/4$. Thus the calibrated information cost is
$$\mathcal C(A)=\frac{4a_{\rm CFT}}{2\pi^4 C_9s^4} L(A)
=\frac{2a_{\rm CFT}}{\pi^4}{\rm Area}_0(\Sigma). \tag{2}$$
Only the first expression is needed to perform the experiment. The calibration fixes an overall central-charge scale which normalized two-point functions alone cannot supply.

## Comparison and the equatorial test

Now invoke the leading supergravity dictionary. On the static Poincaré slice the ten-dimensional Einstein metric is $R^2 ds_0^2$ with radial cutoff $z=\epsilon$. The anomaly relation and dimensional reduction give
$$a_{\rm CFT}=\frac{\pi R^3}{8G_5},\qquad G_5=\frac{G_{10}}{\pi^3R^5},\qquad
\frac{2a_{\rm CFT}}{\pi^4}=\frac{R^8}{4G_{10}}$$
at leading order. Hence (2) equals $\operatorname{Area}_{10}/(4G_{10})$ for every regular labeling surface. Equality of the functionals for all labeling deformations gives equality of their first variations and of their infima, with matching trace, homology and regulator conditions. This also covers caps closing at finite smearing time and general non-rotationally-symmetric smooth cuts. There is no additional normalization for a cap or a choice of its orientation.

For a hemisphere assigned at every scale, take the bit to be the sign of $n^6$. The fixed split is stationary by reflection, and per spatial coordinate volume $V_3$ its value is
$$\frac{\mathcal C_{\rm eq}}{V_3}
=\frac{2a_{\rm CFT}}{\pi^4}\frac{8\pi^2}{3}\int_\epsilon^\infty z^{-4}\,dz
=\frac{16a_{\rm CFT}}{9\pi^2\epsilon^3}.$$
For a scale-dependent latitude $\theta(z)$ the integrand instead acquires $\sin^4\theta\sqrt{1+z^2\theta'^2}$. This gives a direct boundary variational prescription when only a UV cap is specified. The constant equator is an extremal surface, and calling it an absolute minimum without constraints would be problematic. For $\theta=\pi/2+u$ the quadratic change is proportional to
$$\int_\epsilon^\infty z^{-4}(z^2u'^2-4u^2)\,dz.$$
Writing $u=z^{3/2}v(\log(z/\epsilon))$ for a compactly supported variation gives $\int[(v')^2-7v^2/4]\,d\log z$, negative for sufficiently long support. Such a variation is allowed in the unrestricted UV-only problem. Thus the all-scale hemisphere cost reproduces the equatorial stationary area, while the optimized cost reproduces the actual least area for the same anchor even when it slips away from the equator.

This tests the operational geometry of distinguishable gauge-invariant preparation states. Its normalization and scale-angle calibration are explicit choices. It does not claim a factorization of the color Hilbert space or equality of vacuum entropies under a choice of gauge subgroup.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009207/)

- [Official expert problem PC-009207, shard 460](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/460.json) and [Karch and Uhlemann](https://arxiv.org/pdf/1501.00003) for gauge invariance and R-symmetry surfaces.
- [Information geometry in quantum field theory](https://arxiv.org/abs/2001.02683) for the relation of conformal symmetry and information geometry.
- [Casini, Huerta and Myers](https://arxiv.org/abs/1102.0440) for the universal spherical entanglement term in a CFT.

## Prior work on this problem

I found no matching PC-9207 issue. Prior work identifies the R-symmetry question and the difficulty of a gauge-invariant color split. I use known CFT two-point geometry and spatial spherical entropy as inputs. The coherent singlet reference, equal-discrimination prescription and large-copy cut observable provide a different operational quantity.
