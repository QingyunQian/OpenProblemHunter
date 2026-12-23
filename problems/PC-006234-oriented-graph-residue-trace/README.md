# PC-6234 | Oriented images with a complete boundary calculation

Use the oriented generalization allowed in the question. The data retained over the Grassmannian image are the maps of the oriented boundary strata, including multiplicity. We give a criterion for this version at arbitrary $k,n$, **without** requiring injectivity of boundary measurement. The stronger assertion that the unweighted set of positive points alone is a positive geometry is not needed.

## Objects and test

Use the edge-weight torus modulo internal gauges, with its saturated character lattice. In an oriented integral coordinate basis $x_1,\ldots,x_d$ the graph form upstairs is $\eta=\bigwedge_i d\log x_i$. Use the boundary measurement $f$ with the signs of the chosen diagram. The rational map can also be computed by eliminating internal linear relations in the network. We use the graph-form convention of [Non-planar on-shell diagrams](https://arxiv.org/abs/1502.02034) and [the mathematical treatment, §5](https://arxiv.org/abs/2610.10041). In particular for a finite-degree graph the on-shell form means the sum over the algebraic sheets as in Remark 5.9 of the latter. A contour selecting one root must retain that sheet.

Take the following oriented object over the image $Y$.

* Compactify by $(\mathbb P^1)^d$ with the oriented positive cube $[0,\infty]^d$. Resolve the rational map to a smooth projective model of $Y$ over the reals, keeping the toric boundary normal crossing. Take the closure of the positive chamber from the isomorphism locus. Its image with local orientation degrees is a semialgebraic chain. Concretely subdivide by the discriminant, images of boundary and exceptional strata and the critical values. On each open piece count positive preimages with Jacobian signs in oriented charts. Equivalently use the proper push of the triangulated chamber. Include maps of its logarithmic boundary strata as below. One can use real blowups with sides distinguished for this chain.
* Retain the algebraic maps of these strata, adding with the residue orientation whenever they cover the same divisor. The dimension-zero prescription is signed multiplicity. The form in higher dimension is specified by their recursive residues, with no poles elsewhere **on the smooth model**. Null boundaries and a zero total form are allowed. The sign convention is outward residue in the logarithmic coordinate, $+1$ at zero and $-1$ at infinity for $dx/x$.
* The test for a generically finite oriented object is $\dim Y=d$, or rank $d$ of the measurement differential over the function field. This is automatic for reduced graphs in the dimension definition. A positive-dimensional generic fiber obstructs transferring a $d$-form to the smaller image as a top form by finite pushforward. One then needs further data such as a fiber contour. For a **nonzero** oriented form impose in addition the finite trace test below.

The real chain indicates the regions. The extra incidence data matter. A front of the real image produced by a fold need not be a pole. Counting the absolute number of real inverse branches or replacing the chain by its support generally implements neither the residue convention nor the graph form.

## Boundary algorithm and proof

On a log resolution of the source, mark the components with nonzero residue. Initially they are the coordinate faces. When a smooth permissible center of codimension $c$ lies in $b$ polar components, the exceptional order is at least $c-1-b$, by the Jacobian of the blowup. Thus a new pole is possible only for $b=c$. Generically this is the blowup of a full polar stratum. In the chart $x_1=t,\ x_j=t u_j$ for $2\le j\le c$ the local polar product becomes

$$
 d\log t\wedge d\log u_2\wedge\cdots\wedge d\log u_c .
$$

Keep its residue with the ordering sign. With a regular prefactor restrict that prefactor as well. In particular this rule sees boundaries from simultaneous rates of approach even when no single original face maps dominantly to them. Inductively the polar divisors are birational to rational strata or projective bundles over such strata, and their logarithmic flags have positive real sectors. Indeed the only new polar blowups subdivide toric corners generically. Centers involving extra nonpolar equations introduce no new pole and leave generic old polar strata unchanged.

For a prime divisor $D$ on the target model, discard source divisors not dominating it. The prescription is

$$
 \operatorname{Res}_D\Omega
   =\sum_{E\to D}\operatorname{Tr}_{E/D}\operatorname{Res}_E\eta.       \tag{1}
$$

There is **no ramification multiplier**. At the generic point use a transverse uniformizer $y=t^e$ after an étale change absorbing a unit. A term $a(t)\,dt/t$ becomes $a(t)\,dy/(e y)$. Summing over the $e$ roots retains only powers divisible by $e$ and cancels the factor $1/e$ in the constant term. The tangential coefficient is then traced over the residue fields. Regular terms have zero residue and no pole. This argument applies after normalization in the finite function-field extension, since above the generic point of a target divisor all extending valuations appear on a proper smooth source mapping to the target. It also works after any further target resolution. Thus the field trace of $\eta$ exists with exactly the recursive data (1), including cancellations. Repeat on the dominating faces using smooth models for their images. The procedure lowers dimension at every residue.

Uniqueness follows since the difference with identical residues and at most simple poles is a global holomorphic top form. The target is unirational and in positive dimension such a form vanishes. Indeed pull it back along a resolved dominant generically finite parametrization by a rational variety. Pullback is injective at the generic point in characteristic zero, while regular top forms on a smooth projective rational variety vanish. The same proof applies to the lower targets dominated by polar strata. This gives a boundary characterization, in addition to a map defining the form. Proper pushes compose and the valuation formula is invariant under further blowups. On a singular image the prescription is interpreted on its normalization and models, with the flags retained.

## Direct evaluation without rational inversion

Choose separating local coordinates $z_1,\ldots,z_d$ on $Y$ (a separating transcendence basis suffices). In the generic fiber algebra over $\mathbb C(Y)$ impose **all** the chart coordinates of $f(x)$, invert all nonzero torus variables and chart denominators and put

$$
 J=\det\left(x_j\frac{\partial f^*z_i}{\partial x_j}\right),\qquad
 \Omega=\operatorname{tr}(m_{J^{-1}})\,dz_1\wedge\cdots\wedge dz_d .
$$

Here $m$ is multiplication on the finite algebra, computed by ordinary polynomial reduction. Separability ensures invertibility generically. Using only $d$ coordinates to *define the fiber* would count the degree of the chosen projection as well. The displayed expression follows by the change of variables on each local sheet. It tests vanishing and reproduces the on-shell differential before imposing external delta constraints. It applies in particular to the degree-two situation of Example 2.13 of the mathematical treatment. In a quadratic fiber $u^2+b u+c=0$, reduction $J^{-1}=A+B u$ gives $2A-bB$ immediately.

For a check on cancellations, $z=x+1/x$ has $J=x-1/x$. The trace of its reciprocal vanishes, the two residues over infinity cancel, and the fold at $z=2$ contributes no pole. By contrast $z=x^m$ gives $J=mz$ and exactly $dz/z$, not $m\,dz/z$. These are local map checks, not claims that these maps themselves represent particular graphs.

The torus pushforward is prior work. The result here is the resolved oriented realization, the zero/nonzero test and the recursive rule including exceptional boundaries. Compare [ordinary positive geometries](https://arxiv.org/abs/1703.04541), [nonadjacent BCFW cells](https://arxiv.org/abs/2208.02262) and [the MHV construction](https://arxiv.org/abs/2512.25005). A single unweighted positive geometry would additionally need ordinary positive boundary recursion on its support. In particular a nonzero residue off that boundary, a zero form on a nonempty proposed positive region or an incorrectly normalized terminal residue obstructs that more restrictive interpretation.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
