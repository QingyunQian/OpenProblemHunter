# A reduced-area and flux reduction with hyperbolic orbits

**Partial result.** The quotient data still contain the family of reduced heights h. A comparison requires finding the quotient diffeomorphism b and the reparametrization g simultaneously. The area and phase obstructions test reconstruction once those data are supplied. I do not extract invariants deciding this remaining equivalence or give realization conditions for an independent family of glued Reeb graphs.

Use $S^1=\mathbb R/2\pi\mathbb Z$ and $\iota_{\xi}\omega=-dJ$ for the generator. We reduce the problem to comparison of smooth objects in dimension at most three and standard fixed-set models. It retains the reduced surfaces. It works with arbitrary multiplicities of critical orbits on a level and need not produce a finite list of numbers.

## 1. The reduced objects

Start with a connected, locally compact, second countable Hausdorff space $X$ and a proper real function $j$. Mark a closed locally finite collection $D$ of disjoint compact fixed components with disjoint model neighborhoods as below. On $B=X\setminus D$ give a smooth effective three-orbifold structure, a submersion $j$ and a smooth positive area form $\sigma$ on the oriented planes $V=\ker dj$. Use ordinary orbifold forms, i.e. compatible finite-group invariant forms. Each nonempty $B_c=\{j=c\}\cap B$ must be connected.

Give circle transition functions on $B$, including those for the finite groups in its charts. They satisfy the circle cocycle law and act by faithful characters on stabilizers. Write $P$ for this topological bundle datum with smooth phases. Explicitly one can use charts $U$ with local total model $U\times S^1$ and changes $(q,\theta)\mapsto(bq,\theta+a(q))$ over the chart arrows, modulo refinement and changes of section. Faithfulness means the local diagonal actions are free, so the total space is smooth. Give identifications with the specified standard bundles on the deleted fixed neighborhoods, as germs. All local restrictions and comparisons at $D$ allow shrinking.

The two allowed fixed models are as follows.

* A point at $c$, modeled on the quotient of a ball at $0$ in standard symplectic $\mathbb C^2$ with relatively prime nonzero integer weights $m,n$ and $j=c+(m|z_1|^2+n|z_2|^2)/2$.
* A connected closed symplectic surface $(S,\tau)$ at $c$ with Hermitian normal line bundle and weight $\epsilon=\pm1$. For $s=r^2/2$ choose an ordinary angular connection $A$ on its unit circle bundle. Use a small disk bundle with $\omega_D=\tau+d(s A)$ and $j=c+\epsilon s$. Take its orbit quotient. The first model uses its standard form as $\omega_D$.

The neighborhood in $X$ must be the indicated quotient, respecting $j$, the orbifold structure off $D$, the deleted bundle and the reduced form $\sigma$. The standard bundles here are obtained by deleting the zero sets in the models and taking the orbit projection. Orientations are those of the reduced forms.

Finally give a continuous height $h$ on $X$, orbifold smooth on $B$ and smooth on pullback to each standard fixed model. Use the following jet tests.

1. On $B$ require $d_V h\ne0$ almost everywhere and nonsingular two-dimensional Hessian on the slices wherever $d_V h=0$, in uniformizing charts.
2. In the fixed models apply the following test at the fixed set to the pullbacks $(j,h)$ using $\omega_D$. At rank $r$ take the symplectic normal $E^\omega/E$ to the span $E$ of the two Hamiltonian vectors. Take the Hamiltonian matrices of the Hessians there of the $2-r$ independent combinations with differential zero. Require the span to have dimension $2-r$ and to contain a matrix with $2(2-r)$ distinct complex eigenvalues.

The second test is the Cartan criterion for Williamson nondegeneracy. Commutation makes the Hessians descend by differentiating along the flows, and the centralizer of the regular semisimple matrix is the required Cartan algebra. The first test is its rank-one version with $j$ regular. The fixed set has measure zero.

## 2. The scalar obstruction

Choose a connection $\alpha$ on $P$ with $\alpha(\xi)=1$, fixed to any chosen model connection near $D$ off the zero sets. Use invariant partitions of unity on $B$ to extend it. Its curvature $K=d\alpha$ is basic. On deleted model neighborhoods write
$$
 \omega_D=dj\wedge\alpha+\beta_D.
$$
The difference is basic by contraction and invariance. Extend $\sigma$ to an arbitrary two-form $\beta_0$ on $B$ equal to $\beta_D$ near $D$. Extensions exist by splitting off a transverse direction and using cutoffs. Define a vertical two-form $R$ by
$$
 dj\wedge R=d\beta_0-dj\wedge K .
$$
A wedge with $dj$ of a vertical form means using any extension. $R$ vanishes near $D$ and has compact support over compact $j$-intervals by properness on $X$.

**Realization test.** In addition to Section 1 require exactly
$$
 \int_{B_c} R=0\quad\text{for every nonempty } B_c . \tag{1}
$$
Use orbifold integration. The critical slices here omit the fixed loci. There is no boundary condition on ends at infinity. At an ordinary compact level this compares the derivative of reduced area with the integrated curvature.

Indeed every candidate form with the prescribed reduction and model germs is uniquely
$$
 \omega=dj\wedge\alpha+\beta_0+dj\wedge\lambda ,
 \qquad \lambda\in\Omega^1_V(B),\quad \lambda=0\ \text{near }D,
 \tag{2}
$$
where $\Omega^1_V$ denotes smooth one-forms on the planes $V$. Closedness is $d_V\lambda=R$. Necessity follows by Stokes. Nondegeneracy follows from the pairing of the orbit and transverse directions and nondegeneracy on the quotient planes.

Here is why (1) suffices even across a critical value. Fix $c$ with $B_c$ nonempty. Enclose the compact support of $R|_{B_c}$ **and** the intersection of the closed support of $R$ with $B_c$ in a connected relatively compact open subset of $B_c$. Use finitely many coordinate disks connected by chains of disks. Flow a vector field with $dj(Y)=1$ to identify this neighborhood with a family in nearby slices, shrinking the time interval. One may first take a larger relatively compact set to guarantee the flow. All nearby supports lie inside the transported neighborhood, by compactness of the support over closed bounded intervals. If $B_c$ is empty, the support is absent over some interval about $c$ by the same compactness.

Split the transported densities by a finite partition of unity on these disks, using compactly supported pieces for all nearby levels. Along a spanning tree of overlapping disks move the integrals toward the root by subtracting a multiple of a fixed unit-integral bump on each overlap and adding it to the parent. All coefficients are smooth in the level. By (1) every remaining piece has zero integral. In a uniformizing disk identified with $\mathbb R^2$, lift a piece to $f(x,y)\,dx\wedge dy$, still of integral zero. For a compactly supported $\rho$ of integral one put
$$
 m(y)=\int f(x,y)\,dx,\qquad
 p=\int_{-\infty}^x(f(u,y)-\rho(u)m(y))\,du,\qquad
 q=\rho(x)\int_{-\infty}^y m(v)\,dv .
$$
Then $p\,dy-q\,dx$ is a compactly supported primitive, smooth in all parameters. Average over the chart group. The local primitives sum and transport back. Combine the interval solutions by a locally finite partition in $j$ alone. They vanish near $D$ because their supports locally stay in compact subsets of $B$ over smaller level intervals. This proves the assertion.

## 3. The last invariant and its comparison rule

Take a solution of $d_V\lambda=R$ as in (2), modulo addition of
$$
 d_V a,\qquad a:B\to S^1\ \text{smooth},\qquad a=0\ \text{near }D ,
 \tag{3}
$$
using angular differentials. Thus the choices are an affine space in the sense of a torsor for the additive group of closed vertical one-forms vanishing near $D$ modulo (3). Keeping circle-valued phases includes large gauge changes. A different $\beta_0$ or connection transports this description by equating (2). One can always make such auxiliary choices afresh after matching the model germs.

The following full comparison removes all markings.

* Match $X$ by a homeomorphism $b$ preserving $j$, the fixed components with their model types, and inducing an orbifold diffeomorphism on $B$ preserving $\sigma$. Require $h'\circ b=g(j,h)$ for **one** smooth increasing reparametrization as in the question, with $\partial_2g>0$. In particular different components over the same pair of values must agree in the comparison. If reparametrizations are required on all of the plane, use that same domain here.
* Near each fixed component $b$ must agree with the quotient of a model change described below. Choose such changes. Match the circle transitions over $b$ by smooth local phases, equal as bundle maps to those changes on the deleted neighborhoods. This is just an abelian relative cocycle test. For source and target transition angles $a_{ki},a'_{ki}$ on a common refinement, solve $u_k-u_i=b^*a'_{ki}-a_{ki}$ modulo $2\pi$, including orbifold arrows and prescribed germs. Denote this preliminary bundle identification by $L$.
* Form the vertical one-form $\eta$ on $B$ by
$$
 dj\wedge\eta=(\beta_0+dj\wedge\lambda)-
 b^*(\beta'_0+dj'\wedge\lambda')-dj\wedge(L^*\alpha'-\alpha). \tag{4}
$$
The last parenthesis is basic. Equal reduced areas imply existence and uniqueness of $\eta$. It is closed vertically by closedness of the two reconstructed forms, and zero near $D$. Require its class modulo (3) to vanish.

Existence of choices passing these tests is equality of invariants. Changing $L$ with fixed germs changes (4) by (3). Indeed a bundle automorphism over the identity is a phase function, and pullback by that phase adds $dj\wedge da$ to the form. Consequently (4) is exactly the remaining obstruction, with sufficiency given by composing $L$ with the correcting phase.

For precision, the model changes can be generated without any unknown symplectic germ of an integrable system. At points allow equivariant linear symplectic identifications. At surfaces allow symplectic identifications of the surfaces with equivariant fiberwise symplectic linear normal identifications, extended by the following fixed correction. Pull the target model form back by the bundle map. The two forms agree as tensors on the zero section. Use the radial homotopy primitive of their difference and the usual Moser flow for the straight interpolation, shrinking about the compact zero section. The primitive vanishes to second order there, so this preserves the derivative. In both cases also allow flows of arbitrary smooth time-dependent invariant Hamiltonian germs whose vector fields vanish on the fixed component. All these symplectic maps preserve $j$ by equivariance and the matched value on the fixed set.

These generators suffice. Divide a given equivariant symplectic germ by the corrected map with the same restriction and derivative. The remainder fixes the component with identity derivative. Conjugate it by fiber dilations, applying dilation by $t$ first and undoing it last. The result extends smoothly at $t=0$ to the identity by Taylor's formula. For each $t$ correct this family by the same radial Moser procedure to a symplectic isotopy. The two endpoints already preserve the form, so their corrections are identities. All operations are equivariant, uniform on the compact parameter interval. The isotopy generator contracts with the symplectic form to a closed form vanishing on the fixed component, hence exact by radial homotopy with invariant primitive. This proves the generator description.

## 4. Completeness and admissibility

For an actual system take its circle quotient. The equivariant symplectic neighborhood theorem gives exactly the fixed models, and the locally free quotient is an orbifold with the indicated bundle charts by the slice theorem. Effectiveness forces faithful local characters and the weight restrictions since an element fixing an open set fixes the connected manifold by an invariant metric. Properness gives local finiteness of the compact fixed components. The proper Hamiltonian moment map connectedness theorem gives connected $J$-levels. At a fixed surface or an isolated extremum the fixed component is open in its level, so it exhausts that level. At other fixed points the quotient of the critical level near the point is a disk with the point at its center, by the opposite-weight model. Deleting the finitely many such centers leaves a connected surface whenever nonempty. This proves the connectedness required in Section 1. Ordinary symplectic reduction gives $\sigma$. Formula (2) follows on subtracting the connection term and using basicness. Thus (1) and all the data are necessary.

Conversely construct the circle space over $B$ from the given transition phases and attach the standard fixed neighborhoods using the specified deleted identifications. Locally over $X$ the result is one of the indicated smooth models, so it is Hausdorff by separation over $X$ or within one such model, and second countable by a countable cover. Its orbit projection is proper by compactness of the group, and the space is connected by connectedness of $X$ and the circle orbits. The dense free part gives effectiveness. Forms glue by (2) and the deleted identifications. The two pulled-back functions commute since $h$ is invariant. The jet tests give precisely the rank and singularity requirements, and $J$ is proper. Every choice of the last class works.

Any equivalence preserving $J$ intertwines the circle flows and therefore induces the listed quotient and bundle comparisons. Its restrictions supply model changes by Section 3, and (4) vanishes for its own bundle map. Conversely a successful comparison gives the global symplectomorphism by the phase correction, extending by the matched model germs. This lifts a supplied quotient comparison. The remaining search for the comparison is not solved.

As a check over a fixed quotient marking, take $X=\mathbb R\times T^2$, trivial bundle, $h=\cos x+2\cos y$, $\sigma=dx\wedge dy$, and $\lambda=a\,dx$. The reduced saddles are nondegenerate. The phase criterion between two parameters is exactly $a-a'\in\mathbb Z$, by integration along the $x$-circle and the phase $(a-a')x$. This illustrates the role of the last class before taking the quotient by changes of marking.
