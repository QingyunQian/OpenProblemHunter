# Twisted flat correspondences, boundary incidence algebras and torus kernels

**Partial result.** Morphisms in the span construction are isomorphism classes. Even the unit has distinct endomorphisms from different decorated G-spaces. No linear star category with simple unit and simple resolved lines has been constructed. The Hilbert formulas implement particular operations on specified data. The subgroup classification and locality calculation apply only to the chosen geometric boundaries and modules. The classification of arbitrary Lagrangian algebras remains open.

I use a correspondence formulation of flat SymTFT with a Hilbert realization for line fusion and exchange. Sewing boundaries precedes passage to almost-everywhere equivalence. This matters since even pointwise multiplication on a diffuse space $X$ generally fails to be a bounded map $L^2(X\times X)\to L^2(X)$.

The classification is of elementary geometric topological boundaries with transitive labels and invertible one-dimensional junction data. These include Dirichlet and all flat closed-subgroup gaugings with discrete torsion. Direct sums are allowed. I make no completeness claim about operator-algebraic boundaries with additional intrinsic sectors. The modular data are kernels on flat holonomies. Finite total quantum dimension and finite unregularized BF partition functions are not assumed.

## 1. Line labels and geometric tensor operations

There is no specified addition or complex scalar multiplication on the isomorphism classes of spans. For example, the one-point and two-point trivial spans with constant unit weight are distinct endomorphisms of the unit. Taking a Hilbert realization of selected operations does not prove simplicity in this span category. Resolved labels below refer to stabilizer representation data.

Let $G$ be compact Lie, and write $c_x g=xgx^{-1}$. Use a multiplicative $U(1)$ gerbe with associator $(gh)k\to g(hk)$, written $\omega(g,h,k)$ in Borel frames. Alternatively input any everywhere-defined normalized Borel 3-cocycle. Pointwise cochains are important here. For connected compact $G$ the multiplicative-gerbe input corresponds to the $H^4(BG,\mathbb Z)$ anomaly, as reviewed in [the operator-algebraic proposal, §4](https://arxiv.org/pdf/2604.25821). To use Borel frames choose local objects on a countable trivializing cover, taking the first available at each point, and likewise choose unitary identifications of products with the chosen objects. Comparing the triple product identifications gives $\omega$. The pentagon holds pointwise. Frame changes give coboundaries and transport the formulas below. Smooth descent data can be retained in the gerbe description.

Put
$$
 a_g(x,y)=\frac{\omega(x,y,g)\omega(c_{xy}g,x,y)}
                       {\omega(x,c_yg,y)},\qquad
 b_x(g,h)=\frac{\omega(c_x g,x,h)}
                       {\omega(x,g,h)\omega(c_x g,c_x h,x)} .
 \tag{1}
$$
A line family consists of a standard Borel $G$-space $P$ with equivariant flux $p\mapsto g_p\in G$ and a Borel Hilbert field $V_p$ with unitary transport
$$
 r_x(p):V_p\to V_{xp},\qquad
 r_{xy}(p)=a_{g_p}(x,y)\,r_x(yp)r_y(p),\quad r_1=1.
 \tag{2}
$$
Morphisms are isomorphism classes of equivariant spans $P\leftarrow Z\to P'$ over flux, decorated by a Borel intertwining field of bounded maps from the left pullback to the right. Compose by fiber product with composition of decorations. Equalities of intermediate variables are Borel and canonical rebracketing of fiber products proves associativity. Identity is the diagonal span. Graphs with invertible decorations give structural isomorphisms. This category retains continuous labels without dividing by the measures of supports.

Tensor takes cartesian product with diagonal action, ordered flux $g_p g_q$, Hilbert tensor product and transport $b_x(g_p,g_q)r_x(p)\otimes r_x(q)$. It takes products of spans. The unit is the point of flux 1 with trivial line. The associator multiplies by $\omega(g,h,k)$. Braiding and twist are the decorated graphs
$$
 (p,q;v,w)\mapsto(g_p q,p;\ r_{g_p}(q)w,v),\qquad
 (p;v)\mapsto(g_p p;\ r_{g_p}(p)v).
 \tag{3}
$$
The twist can move a parameter in an unresolved family. Its flux stays fixed.

For coherence, consider the ordinary category of graded spans with associator $\omega$. Slide a homogeneous test strand $x$ from the left of $V$ to its right by $r_x$. Sliding $(xy)$ past flux $g$ by successive slides contributes the reassociations
$$
 \omega(x,y,g),\quad\omega(x,c_yg,y)^{-1},\quad
 \omega(c_{xy}g,x,y).
$$
Thus the half-braiding axiom is exactly (2). Sliding $x$ across $(g h)$ instead gives the three factors in $b_x$. These formulas apply fiberwise to arbitrary graded test spans, since both legs preserve the test grade. The ordinary center construction gives the tensor law and both hexagons. Rebracketing three slides uses the pentagon for $\omega$. For an equivariant span in a sliding object the change of its intermediate parameter is $z\mapsto xz$, a bijection of the relevant fiber products with decorations commuting by equivariance. This checks naturality for correspondences. Balancing follows by substituting (1) into
$$
 b_{gh}(g,h)\ a_g(c_g h,g)\ a_h(g,h)=1.
$$
This argument needs no identification with all possible half-braidings on arbitrary measure-class objects.

### Hilbert realization of line operations

Give parameter spaces invariant probability measures, or finite invariant measures on summands. For compact groups one can average a finite measure when specifying a family. Use $L^2(P,V)$ with its grade spectral measure. Tensoring uses product measure. Resolve the product flux by disintegration over multiplication, taking the direct integral over each conditional measure. Fubini identifies the triple products before and after resolution. The exchange preserves product measure by invariance of the second measure at fixed first variable. For twist, disintegrate over flux and use equivariant conditional measures, obtainable by compact averaging. Each conditional measure is invariant under the stabilizer containing the flux itself. Thus the tensor associators, exchange and twist are unitary. This boundedness is not required of arbitrary boundary spans.

An elementary resolved line has flux orbit $[g]$ and an irreducible projective representation of $C_g=Z_G(g)$ with multiplier $a_g^{-1}$ on the stabilizer. Indeed transport from a basepoint along a Borel section of $G\to G/C_g$ reconstructs the field up to isomorphism by (2). Invariant subfields restrict to stabilizer subrepresentations and conversely. For gerbe twists use the compact central extension and its specified central weight. This recovers the simple-sector labels of the cited operator-algebraic work. Transparent resolved sectors are trivial: double exchange with ordinary representations at flux 1 detects nonidentity flux by Peter–Weyl. At flux 1 testing with every flux detects the remaining $G$ action. Every flux has a sector by the twisted regular representation.

## 2. Modular data without singular Haar restriction

Use the actual commuting-pair space $\mathcal T=\{(g,h):gh=hg\}$ with simultaneous conjugation. A torus section $\Phi$ transforms by $a_g(x,h)/a_g(c_x h,x)$ under $x$, as follows by transporting a projective trace in (2). At fixed $g$ the centralizer characters $\operatorname{tr}r_h$ are its twisted Fourier modes. Use normalized Haar on each centralizer and projective Peter–Weyl, equivalently expansion in the specified central weight. Retain orbit-supported data and singular centralizer strata.

The graph kernels act by
$$
 (T\Phi)(g,h)=a_g(g,h)^{-1}\Phi(g,gh),\qquad
 (S\Phi)(g,h)=a_h(g,g^{-1})\Phi(h,g^{-1}).
 \tag{4}
$$
Thus $T$ is the twist on each character and $S$ pairs with the inverse transport of $g$ on the other flux. To use a character basis expand the incoming function on $C_h$, apply (4), then integrate against the conjugate outgoing character on $C_g$. This is an explicit integral transform even at a jump in centralizer. On pointwise data use (4) before expansion. Fourier coefficients on a single Haar stratum cannot recover prescribed values on its null subsets.

For verification put $z(g,h)=[g|h]-[h|g]$ in the normalized bar complex. For $T$ the new cycle minus the old is $\partial[g|h|g]$. For $S$ it is the negative boundary of
$$
 [g|g^{-1}|h]-[g|h|g^{-1}]+[h|g|g^{-1}] .
$$
The inverse $\omega$-evaluations on the fillings give (4). Conjugating uses the bar prism inserting $x$, giving the projective trace factor. Equivalently substitute (1) and the cocycle identity to check covariance. For modular relations concatenate the fillings in the universal commuting group $\mathbb Z^2$ before evaluating on $g,h$. The matrices for $(g,h)\mapsto(h,g^{-1})$ and $(g,h)\mapsto(g,gh)$ satisfy $S^4=1,(ST)^3=S^2$. Fillings with the same final cycle differ by a 3-cycle in $B\mathbb Z^2\simeq T^2$, hence by a boundary. The cocycle gives identical phases on both sides, without assumptions on centralizers.

A simultaneous unitary version uses measure half-densities on $\mathcal T$ with these line coefficients. Represent a vector by $f\sqrt\mu$ for a finite positive Borel measure. To compare two vectors use the sum of their measures as common dominator, multiplying each coefficient by the square root of its Radon–Nikodym derivative. The chain rule gives a well-defined inner product and linear combinations. Complete and take conjugation invariants with the indicated phase. Pullback sends the measure along the inverse graph and coefficient by (4), unitarily by change of variables. This retains mutually singular sectors. For an invariant ordinary measure one can instead take the usual $L^2$ subspace. Product Haar on a non-Abelian group could assign the commuting locus measure zero.

### Continuous checks

For $G=\mathbb R/\mathbb Z$, use lifts in $[0,1)$ and
$\omega_k(g,h,l)=\exp(2\pi i k g\lfloor h+l\rfloor)$. Equation (2) gives $r_x(g)=\exp(2\pi i(n-kg)x)$. Fusion adds the angles modulo one and sends $(n,m)$ to $n+m-2k\lfloor g+h\rfloor$. The twist and the kernel in angle-charge variables are
$$
 T(g,n)=e^{2\pi i(ng-kg^2)},\qquad
 S_{(g,n),(h,m)}=e^{-2\pi i(mg+nh-2kgh)} .
$$
Indeed (4) sends the incoming character to its inverse evaluated on $g$, and the outgoing Fourier coefficient contributes the second factor. Use Haar in the angle and counting in the integer. Reversal of mapping-cylinder orientation conjugates the corresponding phases.

For $SU(2)$ each noncentral flux has a circle centralizer. A commuting pair is simultaneously diagonalizable, with diagonal angles modulo simultaneous Weyl inversion. Formula (4) is the indicated exchange and shear on this quotient with the restricted gerbe phases. At central flux use the full $SU(2)$ centralizer. For example in the untwisted case an incoming spin-$j$ central-flux sector evaluates at the exchanged variable of eigenangles $\pm u$ by $\sin((2j+1)u)/\sin u$, with the continuous endpoint values. Central support is transported as support under the graph, not assigned a regular-orbit volume. For a nontrivially twisted connected non-Abelian example take $U(2)$ and pull back the displayed $\omega_k$ along the determinant. This twist is already nontrivial on $\operatorname{diag}(z,1)$ for $k\ne0$, and (1)–(4) still use full noncommuting conjugation. General multiplicative-gerbe levels use exactly the same formulas.

## 3. Geometric boundary algebras

An elementary boundary carries local labels in a transitive compact $G$-space $X$ with invertible one-dimensional fusion junctions. A junction frame associates a phase $m(g,h;x)$ to $(gh)x\to g(hx)$. The pentagon is
$$
 m(gh,k;x)m(g,h;kx)=
 \omega(g,h,k)m(g,hk;x)m(h,k;x). \tag{5}
$$
Use unit normalization. The underlying object of the bulk boundary algebra is the incidence space
$$
             I_X=\{(x,g):gx=x\}
$$
with one line at each point, flux $g$, and action $(x,g)\mapsto(ux,c_ug)$ with decoration
$$
             r_u(x,g)=m(u,g;x)/m(c_u g,u;x). \tag{6}
$$
The product span has middle space $I_X\times_X I_X$, with left leg its inclusion in $I_X\times I_X$, right leg $(x,g,h)\mapsto(x,gh)$, and decoration $m(g,h;x)$. The unit span is $*\leftarrow X\to I_X$, $x\mapsto(x,1)$. These are actual algebra objects, including when the left leg is supported on a product-measure null set.

Here are checks. The two triple-product spans have the same middle space of three arrows at one $x$. Their phases agree by (5) with the associator. The unit fiber product forces the unique matching $x$ and identity arrow. Applying (5) to $(u,v,g),(u,c_v g,v),(c_{uv}g,u,v)$ gives (2) for (6). Applying it to $(u,g,h),(c_u g,u,h),(c_u g,c_u h,u)$ gives
$$
 m(g,h;x)r_u(x,gh)=
 b_u(g,h)r_u(x,g)r_u(x,h)m(c_u g,c_u h;ux).
$$
Braided commutativity follows since $r_g(x,h)m(c_g h,g;x)=m(g,h;x)$. Even off the product domain the braided product has exactly the same domain: $gx'=x$ when $gx=x$ is equivalent to $x'=x$. The twist is trivial.

For an integral interpretation take families over $x$ of finite complex measures in the lines on $G_x$, for instance uniformly bounded in total variation. At each $x$ multiply by pushing forward their product with weight $m$ along group multiplication. The unit is $\delta_1$ in every fiber. This twisted convolution has norm bounded by the product of variations and satisfies (5) with its associator. Base multiplication is pointwise in $x$. Haar averages on each compact stabilizer and on $X$ give integrated boundary labels. In particular the construction admits both diffuse weights and atoms without multiplying two delta distributions with respect to a fixed ambient Haar measure.

### Classification within the geometric boundary ansatz

Fix $x_0$. Its stabilizer $H$ is closed and $X=G/H$. Equation (5) restricts on $H$ to a trivialization of $\omega|_H$ with the displayed sign convention. Conversely this one condition suffices. In detail, take a Borel section $s:X\to G$ sending $x_0$ to 1 and set
$$
 h(g,x)=s(gx)^{-1}g s(x)\in H .
$$
This defines a functor from the action groupoid to the one-object groupoid $H$. Its composition with inclusion is naturally isomorphic to identity by the arrows $s(x)$. Thus restriction and this functor's pullback are inverse on cohomology. Explicitly the homotopy of bar chains is the alternating sum over the positions of a single inserted $s(x_i)$ on a composable string, using the retracted arrows before that position and original arrows after it in traversal order. Its boundary plus its application to the boundary equals identity minus retraction, by cancellation of adjacent faces. Pull back the chosen $H$ trivialization and correct by evaluating $\omega$ on this prism, with inverse if needed to give (5). This supplies the junctions, including anomaly phases away from the basepoint. The same argument in local sections with descent works for gerbe data.

Consequently the elementary boundaries are pairs $(H,\text{trivialization of }\omega|_H)$ modulo conjugation with transported cochains and junction-frame coboundaries. For fixed admissible $H$, choices up to frame form a torsor for degree-two group cohomology with $U(1)$ coefficients in the chosen category. This is also detected by the algebra with its base labels: its identity-flux part recovers $X$, and multiplication over $x_0$ recovers the stabilizer trivialization. An equivariant identification of label spaces and a line-frame change give precisely the equivalences just described. This classification uses geometric isomorphisms, not equality of numerical characters.

Restrict to the following geometric modules by assumption. They have a map of labels to $X$, identity arrows selecting the corresponding label, and invertible multiplication along the arrows $g\in G_x$ with the module associativity phases. This is the usual fiberwise graded-module meaning of the product span. Locality requires the action after double exchange to equal the original. Double exchange of the identity arrow at $y$ with a module label of flux $g$ above $x$ changes its selector to $gy$. Hence locality forces $gx=x$. Multiplication by the invertible arrow $g^{-1}$ at $x$ now identifies that component with one of flux 1. For a flux-1 label at $x$, double exchange with $(x,h)$ acts by the stabilizer transport of $h$ on that label. Since multiplication by this arrow is invertible, locality forces that transport to be trivial. Thus the flux-1 family is pulled back from a single ordinary multiplicity space or family, by transitivity. Multiplication reconstructs the module freely from this family, and conversely the regular module times any such multiplicity is local by commutativity. Within the stipulated class only the indicated multiplicities remain. No assertion about every module over an arbitrary condensable algebra follows.

Dirichlet has $X=G$, $H=1$. Its incidence object is the regular function family at identity flux, whose Haar realization decomposes into all Wilson representations with their regular multiplicities. The boundary labels form the free transitive $G$-set. Single-orbit equivariant boundary-to-boundary kernels on $G\times G$ are supported on the graphs $y=xu$, because diagonal $G$ acts freely on each such orbit. Composition multiplies $u$'s in traversal order, with the inherited junction associator (or the opposite for reversed orientation). This recovers the $G$ symmetry. For general $H$ a boundary label is a reduction to $H$. Its parallel transport around a loop of holonomy $g$ closes exactly at a fixed coset. Thus $I_X$ integrates over exactly the holonomies allowed by flat $H$ gauging. For the circle example the subgroup of order $d$ is allowed precisely when $d$ divides $k$: restriction gives $\exp[2\pi i k a\lfloor(b+c)/d\rfloor/d]$ on residue labels. Multiplying the values on $(1,b,1)$ over all $b$ gives $e^{2\pi i k/d}$, which telescopes to 1 for a coboundary. Conversely the displayed restriction is identically 1 if $d\mid k$.

## 4. Comparison with the flat Lagrangian and scope

For the BF plus anomaly prescription the adjoint multiplier imposes flatness. Use the flat-field formulation, retaining gauge transformations. A flat field on a marked piece is its fundamental groupoid transport. Sewing two pieces identifies boundary transports up to isomorphism. It is a groupoid fiber product by van Kampen, with the boundary isomorphism retained. In framed variables equality of transports is the fiber-product constraint. The Chern–Simons phase on flat data is transgression of the multiplicative gerbe. In simplicial frames a tetrahedron with consecutive transports $g,h,k$ compares the two product identifications by $\omega(g,h,k)$, or its inverse for reversed orientation. Internal faces cancel and the 2–3 move is precisely the cocycle equation. This describes the sewing phase without requiring a global smooth scalar cocycle.

A puncture has meridian $g$ and frame change by conjugation. Two incoming meridians on a pair of pants give outgoing $gh$, and crossing changes the ordered pair to $(c_g h,g)$. These are exactly the flux and span maps in §§1–2. The associator is the tetrahedron just described, so transport and exchanges acquire (1)–(3). Mapping cylinders give the bar fillings in (4). On a boundary with reduction to $H$, a boundary triangle carries the chosen trivialization and its tetrahedron consistency is (5). Thus the flat bulk, line, torus and boundary sewing data reproduce the Lagrangian dictionary. This is agreement at the level of flat correspondences and their phases. It does not turn ill-defined absolute path integrals over residual BF zero modes into finite numbers, or assert a fully dualizable finite-dimensional TQFT.

[Skyscraper models](https://arxiv.org/pdf/2509.13170), [measurable Hilbert-space lines](https://arxiv.org/pdf/2604.25821) and [BF modular kernels](https://arxiv.org/pdf/2604.25820) give related parts of this picture. The point here is a single choice of sewing category accommodating the projective Hilbert line operations, commuting-pair kernels and actual infinite incidence algebras, with the subgroup classification and a local-module test. The [verifier](verify.py) checks the phases in an anomalous non-Abelian finite example. The continuous argument uses pointwise diagrams and disintegration, independent of that test.
