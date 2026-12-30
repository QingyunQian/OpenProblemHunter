# Oriented hypersemitoric leaf data with a smooth cusp test

**Partial result.** A marked quotient, oriented partition and phase class reduce the comparison problem to isomorphism of that marked data. The gluing argument assumes a smooth scalar u inducing the partition and suitable local changes g at cusps. I have no independent test for the existence of u and g, or decision invariants for the remaining equivalence problem at focus-focus, hyperbolic, flap and pleat pieces. The general realization and classification questions remain open.

## Statement and data

Use the convention $\iota_{\xi}\omega=-dJ$ for the circle generator, with period $2\pi$. The following reduction allows arbitrary overlap of sheets in the numerical bifurcation diagram.

Take a connected, locally compact, second countable Hausdorff space $X$ over a proper real coordinate $j$ (a proper continuous map). Give it the quotient charts of Section 1. Give a partition $\mathcal P$ of $X$ with a choice of orientation on the regular sheets of $X/\mathcal P$. Impose the scalar certificate of Section 2, including the cusp equation of Section 3. Impose the two abelian obstruction tests of Section 4. The last datum is an equivalence class of solutions of the phase equation (5) there. Use the transport rule of Section 5 for all changes of these marked data.

**Conditional reconstruction.** Here passing the tests includes supplying the smooth scalar and cusp changes. The resulting equivalence is a reformulation using marked spaces. Their isomorphism classes are in bijection with the systems of PC-14441 up to the equivalence in that question. The scalar certificate is discarded on comparison. No symplectic chart of an entire singular fiber, no family of symplectic gluing maps at the cusps and no global change of the second integral are required as invariant data.

The unresolved part is substantial. Even after discarding the scalar certificate there is still a search over smooth chart identifications of the oriented partitions. The following reconstruction does not replace that search by a comparison of numerical or combinatorial invariants.

## 1. Quotient charts

These are the circle case of the Hamiltonian slice charts. Include the stabilizer and use open subsets of one of the following quotients.

* At a nonfixed orbit use $Q=I\times(\mathbb C/C_k)$, with coordinate $j\in I$ and a faithful rotation character of the subgroup $C_k\subset S^1$, including $k=1$. Its reference model is $(I\times S^1\times\mathbb C)/C_k$ with $dj\wedge d\theta+dx\wedge dy$. The subgroup acts by inverse translation on the angle and by its character on $z=x+iy$.
* At a fixed point use $Q=\mathbb C^2/S^1$ with standard symplectic reference model $\mathbb C^2$ and $j=c+(m|z_1|^2+n|z_2|^2)/2$. The integral weights are jointly coprime and one may be zero.

Mark quotient smooth functions by smoothness of their pullbacks to the reference models. Necessity of the charts follows from the Hamiltonian orbit normal form, with faithfulness by effectiveness and an invariant metric. Here are explicit compatibility tests, also used for changes of invariant.

Require preservation of $j$ and stabilizers. On the free stratum a quotient transition $b$ must be a diffeomorphism. On local sections write the reference forms as $dj\wedge d\theta+\beta$ and $dj'\wedge d\theta'+\beta'$, respectively. This follows by contraction with the circle generator. Locally around every quotient point require phases $a$ on the free part of a neighborhood solving
$$
 \beta-b^*\beta'=dj\wedge da. \tag{1}
$$
They must change by $s-s'\circ b$ when sections change by angles $s,s'$. Require the coordinate expressions $(q,\theta)\mapsto(bq,\theta+a(q))$ in the two reference models and their inverses to extend smoothly across the missing axes. This is an ordinary limit test on the displayed expressions. One may require locally relatively compact coordinate images with continuous limits of all derivatives, including order zero, in model coordinates. Sufficiency follows by translating short line segments to avoid the finite union of real codimension-two coordinate planes containing the missing set, integrating derivatives along them and passing to the limit successively in each order. At finite isotropy use local quotient covering coordinates in the smooth total model.

Thus (1) tests local compatibility directly by angles on the free quotient. The extensions are inverse and symplectic by density. Conversely any local equivariant symplectic identification has exactly this description. In free boxes it is enough that reduced areas agree, since the closed difference vanishing on slices has form $dj\wedge\gamma$ with $d_V\gamma=0$, where $V=\ker dj$. A parameter-dependent local primitive gives $a$.

## 2. The oriented partition

A certificate consists of single-valued real functions in the quotient charts, smooth in the stated sense and agreeing on overlaps. Call the resulting function $u$. Require $\mathcal P$ to consist exactly of the connected components of the joint levels of $(j,u)$. Use their quotient topology. The orientation is that of $(j,u)$ on the regular sheets, equivalently the positive transverse direction of increasing $u$ at fixed $j$ there. One can use the regular parts of local branches and carry their orientations up to the incident singular strata. The regular sheets have ordinary local coordinates by the submersion theorem on compact regular leaf components and local triviality. The conditions can also be given by listing $u$ and identifying certificates when they give the same partition and orientation.

Check rank two almost everywhere in the reference models. At each lower rank $r$ test the $2-r$ independent combinations of $j,u$ with zero differential. On $E^\omega/E$, with $E$ the span of both Hamiltonian vectors, their Hessian Hamiltonian matrices must span a space of dimension $2-r$ with a member of simple complex spectrum, or the point must satisfy the cusp test below. The matrices commute and descend by differentiating involution. The regular semisimple centralizer gives exactly the Williamson Cartan test. On ordinary reduced planes at $j$ regular this just tests a nonsingular critical Hessian.

Only the partition and orientation enter a comparison. In particular the distinct sheets of a flap are retained even when some have the same pair of values. The prescription also keeps the incidence of branches along closed or multiply connected arrangements, including pleats. No assumption that a singular level has only one singular orbit is used.

## 3. Exact cusp test

A parabolic orbit in this question must be free. Indeed the base normalization has $dj\ne0$. Its transverse Hessian has rank one with nonzero cubic on the kernel. A finite rotation preserving the Hessian preserves its kernel line, so the only possible nonidentity rotation acts by minus the identity. It would reverse that cubic. This argument uses the linear slice at finite isotropy and the invariance of the kernel cubic under smooth changes of coordinates at a critical point.

In a free box use $t=\pm(j-c)$ with the corresponding sign of the angle. Allow a smooth scalar change $p=g(j,u)$ with $g_u\ne0$. First require **ordinary** oriented plane coordinates depending smoothly on $t$, centered at the distinguished point, in which
$$
 p=P(t,x,y)=x^3+tx+y^2 .
$$
This step concerns only functions on the three-dimensional quotient. The reflection $y\mapsto-y$ allows the correct plane orientation. Write the actual reduced area in these coordinates as $\rho(t,x,y)\,dx\wedge dy$, $\rho>0$. Require solvability in smooth real germs of
$$
 \rho-1=X_P f,\qquad X_P=2y\,\partial_x-(3x^2+t)\,\partial_y . \tag{2}
$$
For a fixed scalar normalization the test is independent of the ordinary oriented coordinates. In particular it detects a stronger condition than the cusp shape of the critical values alone.

**Proof of the test.** For sufficiency interpolate from density one to $\rho$ by $\rho_s=1+s(\rho-1)$. The plane vector field $-fX_P/\rho_s$ preserves $P$, fixes the central point and transports the densities by the divergence equation, since $X_P$ has divergence zero. Its flow gives a smooth identification of germs. A family of area-preserving plane changes at fixed $t$ lifts symplectically by an angle adjustment. Indeed the difference of the full closed forms with the common $dt\wedge d\theta$ term removed has form $dt\wedge\gamma$ with $\gamma$ closed on each disk, so a smooth family of primitives supplies the required shift by (1).

For necessity a symplectic normal form induces a plane area identification at each fixed $t$, because the first component identifies the generating vector fields up to sign. Thus in any ordinary normalization as above there is an oriented family $D=(t,A,B)$ preserving $P$ and pulling the unit plane area back to the given one, after inversion if necessary. We give the isotopy argument in detail to rule out extra disconnected changes of normalization. Use
$$
 \delta_r(t,x,y)=(r^4t,r^2x,r^3y),\qquad D_r=\delta_r^{-1}D\delta_r .
$$
The Hessian of $P$ on the central slice gives $B_x(0)=0$ and $B_y(0)^2=1$. Along $t=y=0$, cubic comparison gives $A_x(0)^3=1$ because $B=O(x^2)$. Orientation gives $B_y(0)=1$. The smooth family $D_r$ thus extends to the identity at $r=0$. Indeed the numerators have vanishing Taylor coefficients in $r$ below their required weights, so smooth division with parameters applies. Each $D_r$ preserves $P$ by its weighted homogeneity.

The generator of this isotopy is a smooth multiple of $X_P$. For a tangent field $(a,b)$ the equation is $(3x^2+t)a+2yb=0$. Setting $y=0$ gives $a=0$ there, by continuity also at $3x^2+t=0$. Divide by $2y$ and substitute to obtain the assertion, also with parameters. For the plane area $\Omega=dx\wedge dy$ the Lie derivative along $v X_P$ is $d_Vv\wedge d_VP$. Pullback by $D_r$ gives $d_V(v\circ D_r)\wedge d_VP$ since $P$ is fixed. Integrating in $r$ proves (2). This proves the asserted criterion. It applies to the exact symplectic model in the question without extending that model to every topological cusp.

## 4. Phases, realizability and the two obstructions

Let $\mathcal R$ be the additive sheaf of smooth real quotient functions locally constant on the connected pieces of $j$-levels, and $\mathcal A$ the corresponding circle-valued sheaf. The condition can equally be tested as $dj\wedge da=0$ on the free stratum. Indeed in the charts the full-support part of each small model level is connected whenever present, using an interval in the squared radii and the independent rotations. Limits settle the missing axes. At an extremal fixed surface use positive radii tending to zero.

The symplectic equivariant automorphisms of a chart over the identity quotient are precisely translations by $\mathcal A$. This is clear on the free part by (1). For smooth extension at a fixed point, the phase on full support is invariant under independent rotations, since their paths are in single $j$-levels. Hence each output coordinate is equivariant of degree one in its own coordinate and invariant in the other. Divide each coordinate by its input on a real diameter, using oddness and the integral derivative formula. The result is smooth and even in both diameter variables, so it extends as a smooth function of the squared radii by the even-function lemma with parameters. Rotation gives the ratios everywhere. Those ratios lie in the image of the weight homomorphism of the circle by density. A Bézout combination recovers a smooth phase. At a finite stabilizer use a local lift to the finite covering near the orbit. Its angle gives a smooth phase representative up to a finite constant, which is fixed on the connected punctured slice by the required action on $z$. Indeed the lifted $z$-output is one of the finitely many character multiples of $z$, constant in that choice on the punctured slice. The phase thus extends there too. The converse follows by (1) and density. Conjugation by a chart comparison merely transports the phase on the quotient.

Take a locally finite refined cover and choose the angle solutions of (1) on double overlaps, in inverse pairs. Such refinement is possible from germwise compatibility. First use a locally finite shrinking with closures inside charts. Around each point take a neighborhood meeting only those shrunk sets whose closures contain it and carrying all pair comparisons of their original charts. Refine by these neighborhoods and the shrinking. Each overlap now lies where its two labels admit a comparison. Write $L_{ij}$ for the resulting model change from $j$-th to $i$-th chart, and form
$$
 L_{ij}L_{jk}=\tau_{c_{ijk}}L_{ik},\qquad c_{ijk}\in\mathcal A . \tag{3}
$$
On free patches these are sums of the known phases with signs. The lemma extends them across all strata. Associativity gives $\delta c=0$ and changing comparisons adds a coboundary.

Here are tests requiring only integer and real additive cochains. Use Čech cohomology allowing refinements throughout. The local angular logarithm gives the short exact sequence
$$
 0\longrightarrow 2\pi\underline{\mathbb Z}\longrightarrow
 \mathcal R\longrightarrow\mathcal A\longrightarrow0. \tag{4}
$$
First the integer defect in degree three of $c$ must vanish. Take real lifts $C$ locally after refinement and test $[\delta C]$ in $H^3(X,2\pi\underline{\mathbb Z})$. If zero, subtract an integer-angle two-cochain to make $C$ closed. Second, test whether $[C]$ is in the image of $H^2(X,2\pi\underline{\mathbb Z})$ in $H^2(X,\mathcal R)$. This is independent of the chosen closed lift. These two conditions are exactly $[c]=0$ by (4), or directly by subtracting a closed integer-angle representative and taking a real primitive. All cochain lifts can be made on refinements by the same locally finite shrinking argument for finite tuples. The tests yield the circle cochains $b$ solving
$$
 \delta b=-c. \tag{5}
$$
Take one such solution up to $\mathcal A$ coboundaries. The last invariant thus ranges over a torsor for $H^1(X,\mathcal A)$.

## 5. Reconstruction and comparison

Glue the specified open reference models by $\tau_{b_{ij}}L_{ij}$. Equation (5) gives precisely the cocycle rule. Over an individual quotient chart the result is the stated local model. Distinct orbits separate over the Hausdorff base and points on one orbit separate within a model. Countable refinements give second countability. Connectedness follows from the open orbit map with connected fibers. This orbit map is proper by compactness of the group. The glued form is symplectic, $J$ proper, and the action effective by its free stratum. Pullback of the scalar certificate gives $H$ commuting with $J$. The rank and local singularity tests give exactly the stipulated system.

The orbit projection on a compact joint level is a closed surjection with connected fibers. The preimage of each connected component is connected, since a separation by relatively closed sets would project to a separation. Therefore the leaf space is exactly $X/\mathcal P$ as a quotient, with its oriented sheets. If smooth functions on this space are defined by smooth pullback, they too are preserved by the local compatibility test.

Compare quotient spaces by a homeomorphism preserving $j$, the partition and its orientation, satisfying Section 1 for cross charts. On a common refinement choose cross comparisons $T_i$ by (1). For corrected transitions $D_{ij},D'_{ij}$ in the two data compute the phases of
$$
 T_iD_{ij}T_j^{-1}(D'_{ij})^{-1}.
$$
They give a one-cocycle of $\mathcal A$ on the target. Require its class to vanish. This is the affine transport of the last datum, independent of the $T_i$ because replacement adds a coboundary. Vanishing lets the $T_i$ be corrected by local phases to glue globally. Conversely an actual equivalence intertwines the circle flows by preservation of $J$, gives the required oriented partition comparison and has zero comparison class by its own restrictions. Every original system supplies compatible charts, a scalar certificate and corrected transitions by restriction, establishing necessity. This proves both directions of the theorem.
