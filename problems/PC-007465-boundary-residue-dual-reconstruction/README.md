# Factorization duals on the subspace regular along a deformation

## Revised result

The dual Laurent rule applies after intersecting the pole space with the local ring at the generic curve point. For cuts the regularity test is applied to the summed form. An explicit five-gluon system illustrates why individual basis jets can fail.

### Correction to the domain of both jet formulas

Use the irreducible coordinate domain $R$ of the chosen generic component, a finite affine chart, and the prime $\mathfrak p$ of the closure of the test curve. All data for the algorithm are exact effective polynomials or rational functions. The tree dimension $4-n$ assumes dimensionless couplings. If all chosen denominators avoid $\mathfrak p$, the termwise formulas below apply directly. Otherwise take common denominator $D$ and numerator $N$ **on the ambient component**, before restriction. The precise test is

$$
N\in (D)R_{\mathfrak p}\quad\Longleftrightarrow\quad ((D):N)\not\subseteq\mathfrak p.
$$

Indeed a witness $h\notin\mathfrak p$ yields $hN=gD$, hence a valid restriction $g/h$. To compute the regular subspace of a finite ansatz, take a primary decomposition of $(D)$ in $R$ and intersect only components whose radicals are contained in $\mathfrak p$. This is the contraction of the localized ideal: each other component contains a power of a unit of the localization. Set the normal form of $N$ modulo this intersection to zero. These are linear conditions on ansatz coefficients. For each basis element of their kernel find the witness by ideal quotient with representations. Use this reduced basis for both the finite factorization matrix and the Laurent row. Injectivity is preserved on restriction to a subspace.

For the cut first reconstruct the tree coefficients by finite channel matching in generic variables. Pull to a generically transverse cut chart where all needed factors are rational, multiply the residue Jacobian and state/color factors there, and form a common numerator for the **sum**. Apply the same quotient test to the coefficient of the ordered differential. If the generic cut itself lies in a constituent pole, first combine on the ambient chart before taking the cut residues and require that these exist. No prescription for an undefined product of distributions is implied. A failure of the regularity test means no regular specialization by this rule. After successful restriction write the resulting differential as $w^{a-b}u(w)/v(w)\,dw$, $u(0)v(0)\ne0$, including the coordinate Jacobian in the orders. A zero numerator gives no pole. Otherwise the order is $\max(0,b-a)$ and only terms through $b-a-1$ of the unit quotient can affect a residue. Compute by triangular series division. No jet of a pole identically containing the curve is evaluated.

### Five gluons

Take $A=\langle12\rangle^4/\prod_i\langle i,i+1\rangle$ and the trial space $(A,A s_{34}/s_{12})$. This two-column example contains the MHV solution. In the holomorphic cyclic ansatz the degree-four numerator is forced by the two negative weights. On $[21]=0$ at generic angles, the factorization residue is zero (the two negative legs require the holomorphic three-point vertex, leaving a one-negative four-point amplitude). Normalize the residue of the second column to one. On $\langle45\rangle=0$ write $\lambda_4=a\lambda_P,\lambda_5=b\lambda_P$. The positive-pair splitting factor after stripping this pole is $1/(ab)$ multiplying the four-point MHV seed, exactly the first column residue by substitution. Normalize by it. At a generic sample with $s_{34}/s_{12}=r$ the rows are $(0,1),(1,r)$ and the data are $(0,1)^t$. Thus the coefficients are $(1,0)^t$.

Now use the reviewer's angle spinors $(1+z,0),(-z,1),(1,2),(1,3),(1,4)$ and square spinors $(1,0),(1,0),(-1,1),(-1,-2),(1,1)$. Here the first condition for regularity eliminates column two because $[21]$ vanishes identically. On the one-dimensional regular space the dual row for the second channel is $-3/16$, since

$$
-A(1/w)/w=-(1+w)^2/[4w^2(2+w)] .
$$

Thus the double pole and its residue are fixed even here. [Zhou and Qiao, §II and n.3](https://arxiv.org/abs/1410.5042) already reconstruct rational amplitudes by global factorization. The distinction is computing a specified functional by the transposed system and restricting that functional to a computable regular subspace. Neither uniqueness by factorization nor the MHV amplitude is claimed as new.

We give an on-shell prescription. It can use many finite channels to compute one coefficient at infinity. In particular it need not be local on a single subdiagram. It works even when **none** of the physical channels moves under the shift being studied.

## Domain and output

* Trees of pure Yang–Mills and Einstein gravity at arbitrary multiplicity and helicity, with their usual on-shell three-point seeds. We also give the extension to massless renormalizable gauge theories with matter, including QCD and $\mathcal N<4$ SYM, with three- and where needed four-point seeds. All external gluon trees there are covered by the pure gluon rule.
* At arbitrary loop order take any generalized cut opening all loops into on-shell trees, planar or nonplanar, on a generically transverse branch. The uncut propagators inside the trees are allowed. The cut must have a varying parameter. Work away from identically singular forward configurations, with a specified order of residues.
* Allow rational momentum-preserving tree deformations, including multi-line shifts, and meromorphic one-parameter ends of the above cuts in algebraic charts with the spectator coordinates fixed. Use a uniformizer on the normalization for ramified ends. Require the generic point of the deformed curve to avoid poles of the summed object. At a cut end at least one physical loop momentum must diverge. The answer includes a test to distinguish such ends from chart artifacts.

For a tree we compute the pole order and residue of $A(z)dz/z$ at infinity. For a cut we compute those of its **actual cut form** in the transverse parameter, keeping the spectator differentials in a fixed order. Where there is a higher pole, the residue refers to that specified fibration and coordinate convention. We make no assertion that the coefficient of a higher pole gives a canonical lower-degree form under arbitrary changes mixing the spectator and normal variables.

The distinction for trees is illustrated by [our earlier challenge #3493](https://github.com/OpenRSI-Foundation/physics-commons/issues/3493). Related approaches include [multi-step auxiliary shifts](https://arxiv.org/abs/1504.06306), [diagram moves at infinity](https://arxiv.org/abs/2212.06840), [NMHV gravity](https://arxiv.org/abs/2401.06114), [large-shift behavior](https://arxiv.org/abs/2512.11787) and [QCD prescriptive unitarity](https://arxiv.org/abs/2602.02783).

## 1. Finite channel data span the dual tests

For $n\ge5$ let $X$ be the affine spinor variety

$$
 \Lambda\widetilde\Lambda=0,\qquad
 \Lambda\in\mathbb C^{2\times n},\quad
 \widetilde\Lambda\in\mathbb C^{n\times2}.
$$

Take a component in a fixed color basis. Let $D$ be the product of the channel invariants $s_I$ for $2\le |I|\le n-2$, once per complementary pair. Extra channels with zero residues are harmless. Use the finite vector space of $P/D$ with polynomial $P$ modulo the four relations, little-group weights $-2h_i$ and mass dimension $\deg_{\rm mass}D+d$, where $d=4-n$ in stripped gauge theory and $d=2$ in stripped gravity. A spinor has mass dimension $1/2$. Restrict to at most a simple pole on each physical prime divisor. All of this is linear on a finite monomial list. Lorentz scalars can be imposed as well.

For each channel take the generic restrictions of $s_I P/D$ to **every** component of $s_I=0$. For a collinear channel keep both spinor branches. Call this combined map $F$. Its target data are the sum over physical intermediate states and colors of the two lower-point amplitudes with the propagator normalization stripped. We use conventions in which this is the coefficient of $1/s_I$. Obtain a numerical matrix over the constant field by expanding the functions on each divisor in independent rational functions, or by clearing common denominators and reducing coefficient vectors in its coordinate ring. The latter uses only algebraic operations. Add zero rows of data for forbidden channels as appropriate.

Here are details justifying this construction.

1. $X$ is a normal affine complete intersection. The locus of rank two in both factors is irreducible of dimension $4n-4$, by choosing the row plane and then columns in its kernel. Lower ranks are limits of this locus: extend the column space inside the kernel to dimension two and then the row space in its annihilator. The equation differential is onto if either rank is two. Both ranks at most one have dimension at most $2n+1$ by outer-product factorization and the single orthogonality condition on the two middle vectors. This gives regularity in codimension one and the complete intersection gives the depth condition. Generic smoothness also gives reducedness.
2. Physical poles are generically distinct and simple on this variety for $n\ge5$. For a split with both sides of size at least three, the generic channel point is two on-shell configurations joined by a nonzero null momentum. Each side with the extra leg has at least four legs, and over fixed nonzero internal momentum its generic configurations are irreducible (use the rank-two spinor chart, solving for two square spinors). The exceptional rank-one angle chart on a side of $m\ge3$ legs with fixed nonzero sum has smaller dimension: the angles are all proportional to the fixed angle, leaving $m+2m-2$ parameters instead of $4m-4$. The same holds for squares. At zero internal momentum the two momentum constraints separate. For $m\ge3$ the zero-sum space has dimension $4m-4$ by the same rank count, so this locus is not a divisor. For a two-leg side use $s_{ij}=\langle ij\rangle[ji]$, with either factor vanishing simply at a generic point. Its zero-sum fiber has dimension at most five. No second independent invariant is forced to vanish at the general glued point, since each side can vary generically with fixed sum, including relative little-group-preserving Lorentz transformations of the two sides for a crossing split. The sum map at a rank-two side is submersive, so a nonzero null channel is a simple equation there. At four external legs multiple collinear conditions can coincide, which is why we seed that case separately.
3. Local tree diagrams have at most these propagator poles. Polarization reference denominators can be avoided at any generic divisor by choosing fresh reference spinors. Zero external spinors have codimension at least two, by imposing the two components and using the remaining momentum equations. Therefore $DA$ is regular in codimension one and hence polynomial by normality. The physical tree belongs to the specified space.
4. If $F(P/D)=0$, every polar divisor is removable, so $P/D$ itself is polynomial by normality. Negative dimension rules this out in gauge theory. For graviton helicities the required weight needs at least four spinors per leg, giving dimension at least $2n>2$. Thus $F$ is injective. This argument needs no assumption that a particular large shift decays.

For four external gluons or gravitons use an auxiliary good BCFW shift at the **already deformed** kinematics. Either choose a good opposite-helicity orientation or a like-helicity pair. The usual [tree large-shift theorem](https://arxiv.org/abs/0801.2385) gives the finite channel sum of two three-point amplitudes divided by the unshifted channel invariant, with the auxiliary shift fixed by that channel going on shell. This is an identity at generic kinematics and so also determines the requested bad-shift expansion. Three points are input. With matter one may supply independent four-point on-shell vertices as seeds. A four-scalar contact coupling in a general theory cannot be inferred from cubic data alone.

## 2. The boundary rule

Let $\phi_i$ be any of the finite basis functions above. At a proposed infinity use $w=1/z$ and on the regular subspace described above expand each $-\phi_i(p(1/w))/w$ in the specified external data. Denote the row of coefficients of $w^j$ by $b_j$. Solve once for a left inverse $L$ of $F$ on its image by independent rows. Then the answer at each negative order is

$$
 \boxed{\quad c_j=(b_j L)\,\mathcal R,\qquad j<0,\quad} \tag{1}
$$

where $\mathcal R$ is **only the finite factorization data** in the same coefficient convention. Equivalently solve $a_j F=b_j$ and apply $a_j$ directly to the lower-point products. The solution ambiguity annihilates physical data. The universal linear systems depend on the pole space, dimensions and helicities. They use no values of the unknown tree. The proof is the dual of injectivity in §1. In particular this is a way to compute just one desired Laurent coefficient without finding a good shift of the requested type.

Start at the minimum Laurent order of the basis and end at $-1$. The first nonzero $c_j$ gives pole order $-j$, and $c_{-1}$ is the residue even if earlier coefficients are nonzero. The pole is absent precisely when every tested coefficient vanishes. The contribution to $A(0)$ from infinity is $-c_{-1}$. In #3493 all angle spinors remain constant and the Parke–Taylor function is $C$. The only nonzero negative coefficient is $-C$ even though there are no moving finite poles in that deformation.

## 3. Cut operation and location in kinematics

First take the cut residue of the scalar loop volume divided by the selected inverse propagators. In coordinates $(t,y)$ on the cut this gives $J(t,y)\,dt\wedge dy$ with the Jacobian of the solved constraints and of the remaining parameterization. For example in an ambient coordinate split $(v,x)$ solving $D_a=0$ for $v$, use $\det(\partial x/\partial(t,y))/\det(\partial D/\partial v)$ with the ordering sign. Orient each on-shell diagram consistently.

List the ends by normalizing the parameter curve over the spectator field and taking the union of polar divisors of the loop momentum components. For rational charts this is just denominator zeros after cancellation, including the reciprocal chart. For algebraic charts use the points over those zeros with their local parameters. One can equivalently close the graph of all momentum maps in a product of projective spaces and normalize. Project the relevant boundary strata to the external and spectator data if their kinematic equations are wanted.

For each such end with uniformizer $w$ and each state assignment, let $H_v(w)$ be the on-shell tree at vertex $v$. Form $H_0=J(t(w),y)\partial_w t$. The rule is

$$
 \boxed{\quad c_j=\sum_{\rm states,colors}\ \sum_{\sum k_v=j}
 \prod_{v\ \mathrm{including}\ 0}[w^{k_v}]H_v(w).\quad} \tag{2}
$$

Include statistics signs in the gluing. The coefficient tests for each tree are obtained as in (1) with $b_k=[w^k]\phi$ **without** the recursion differential, now for all orders needed, or directly from known tree data. Three-point branches use the corresponding seed. When a cut imposes special kinematics, take the rational sum before specializing through any removable auxiliary denominator. No integration, gauge choices or off-shell loop numerator enters. This proves (2) by generalized unitarity with its measure. Every factor is lower loop. A lower order bound for each factor is given by its basis expansion, so for $j\le-1$ every convolution is finite.

Equations (1) and (2) locate **actual** poles, including drops of order due to sums. For a putative order $r$ require the higher polar coefficients to vanish and $c_{-r}\ne0$, with the divergent-momentum test at a cut. These are algebraic equalities and inequations in the remaining data. On loci where a leading denominator coefficient vanishes, re-evaluate the numerator and denominator orders there before applying the tests. For a family of rational charts this stratifies by finitely many polynomial coefficients. For algebraic ends work on the normalized branches and on exceptional parameter strata recompute on the specialized curve. A zero residue by itself is not a regularity test.

## 4. A higher-pole example with the measure

Take the four-gluon pure Yang–Mills two-particle cut with tree orderings $(1^-,2^+,-A,-B)$ and $(B,A,3^-,4^+)$. In a spinor frame set

$$
 \lambda_1=(1,0),\quad\lambda_2=(0,1),\quad
 \lambda_3=(1,a),\quad\lambda_4=(1,b),\qquad
 \lambda_A=(1,x),\quad\lambda_B=(1,x+u).
$$

Solve $A+B=p_1+p_2$ for the two square spinors. They generically have simple poles at $u=0$. In this little-group chart the on-shell volume of each line is the angle slope differential times its two square differentials, up to a common constant. This follows also by eliminating one entry of a rank-one momentum matrix using its determinant. The two linear solves, one per dotted index, each give $1/u$. Use the order $du\wedge dx$ and suppress one overall orientation and normalization constant.

Exactly two opposite internal helicity assignments survive. By the four-point MHV formula the summed cut form is proportional to

$$
 \frac{du\wedge dx}{u^4}\,
 \frac{x^4(a-x-u)^4+(x+u)^4(a-x)^4}
 {(x+u)(a-x)(b-a)(x+u-b)} .
$$

Indeed the angle denominators of the two trees are $u(x+u)$ and $-u(a-x)(b-a)(x+u-b)$ up to crossing conventions. Thus the pole is fourth order for generic $x,a,b$. The residue is the third $u$ derivative of the displayed regular fraction at zero divided by $3!$, times $dx$ with the same normalization. It is generically nonzero: its fourth-order pole in $x-b$ can arise only from differentiating $1/(x+u-b)$ three times and the remaining numerator at $x=b$ is $2b^4(a-b)^4$. Dropping the cut measure would give a different derivative.

The prescription allows arbitrary multiplicities, helicities and loop orders within these cut and deformation classes. It does not reconstruct an off-shell integrand from incomplete cuts or make a universal local factorization claim at infinity.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
