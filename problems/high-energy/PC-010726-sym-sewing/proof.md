# Exceptional transvections from marked SYM vertices

## Operation and scope

Take the ordinary **tree**, two-derivative double copy in four dimensions. There is a useful operation on SYM amplitudes which is not a linear symmetry of a single SYM S-matrix. It consists of marking a component on each of two SYM three-point vertices, retaining their two open state indices, and composing the resulting maps with a common helicity projection. The upper and lower three-point branches are both needed. Their reduced matrices determine the noncompact generators, including the relative coefficient between vector and dual-vector blocks. Below I reconstruct the nonlinear action and derive the single-soft zero and the flavor-antisymmetric double-soft Ward identity from SYM trees. I also give a recursive prescription for higher soft limits.

Use the standard tree super-KLT identity and compact $SU(8)$ invariance of its field-theory limit. These are inputs about the usual double copy. No broken generator or supergravity soft theorem is used as input. All amplitudes are stripped of the overall momentum delta function and common coupling powers. Use complex three-point kinematics.

## Marking and sewing single-copy vertices

On each SYM leg use the exterior basis of four Grassmann variables, with positive gluon the vacuum. A component extraction is ordered differentiation followed by evaluation at zero. The two single-copy state spaces multiply as a **graded** tensor product, giving the exterior basis $e_H$ of eight labels, four left and four right. Thus multiplication and contraction by a set of variables on the combined basis factor into operations on the two separate SYM superamplitudes, with the Koszul sign for crossing the two sets. The two vector helicities have combined degrees 2 and 6, and scalars have degree 4.

For a four-subset $I$ mark at leg 1 the component $I_L$ on the left and $I_R$ on the right. This uses every split from $(0,4)$ to $(4,0)$, including fermionic markers. Use the SYM three-point vertices
\[
 A^-_3=\frac{\prod_{a=1}^{4}
   (\langle12\rangle\eta_{1a}\eta_{2a}
   +\langle13\rangle\eta_{1a}\eta_{3a}
   +\langle23\rangle\eta_{2a}\eta_{3a})}
 {\langle12\rangle\langle23\rangle\langle31\rangle},
\quad
 A^+_3=\frac{\prod_{a=1}^{4}
 ([23]\eta_{1a}+[31]\eta_{2a}+[12]\eta_{3a})}
 {[12][23][31]} .
\]
Multiply like branches after extraction. Retain combined vector slots at 2 and 3. Divide out $[23]^2$ on the square branch and $\langle23\rangle^2$ on the angle branch. Use the top-form coefficient of the wedge product to raise the last vector slot, pairing degrees 2 and 6. This is an operation on reduced three-point tensors. It never takes a soft or collinear ratio of physical amplitudes with incompatible helicities.

Write $c_I$ for exterior multiplication by $e_I$, $d_I$ for its adjoint contraction in the orthonormal exterior basis, $I^c$ for the complement and $s_I=\epsilon_{I I^c}$ for the sign of the ordered lists. With $\Pi$ the projector onto degrees 2 and 6 the resulting map is
\[
 X_I=\Pi(c_I+s_I d_{I^c})\Pi .
\]
Indeed on the square branch the two vector pairs of labels $U,V$ complete $I$ to the volume element, with coefficient $[23]^2\epsilon_{IUV}$. On the angle branch the two six-subsets must each contain $I^c$, with the remaining two labels on each side partitioning $I$. The coefficient after raising the last slot is exactly the signed removal of $I^c$. For $I=1234$ and slots $125678,345678$, for instance, the angle numerator is $\langle12\rangle^2\langle13\rangle^2\langle23\rangle^4$ with positive sign. Permuting the eight labels gives the general signed result. In particular this operation determines a map **before** postulating any exceptional algebra.

## Closure and real form

Let $N_I$ count occupied labels in $I$ and $N$ count all. Direct exterior algebra gives
\[
 [X_I,X_{I^c}]=s_I(N_I-N/2).
\]
On two-forms it has eigenvalues $s_I,0,-s_I$ according as the two labels lie in $I$, split, or lie in $I^c$. On six-forms use the missing pair and reverse the sign. If $I,J$ intersect in one label $a$ with one absent label $b$, the bracket is a signed $c_a d_b$. For larger intersection it vanishes. One way to verify the latter rules is to apply a product on degree 2. A nonzero product $X_I X_J e_H$ requires $H$ disjoint from $J$ and $I^c\subseteq H\cup J$. Thus the missing labels of $I\cup J$ must fit inside $H$. With two missing labels both product orders act on that same missing pair and give the same output sign by interchange of two even pairs. With one missing label the surviving terms replace $b$ by $a$, with the sign of the exterior replacement times the permutation sign fixed by $I,J$. Degree 6 follows by the dual pairing. The included exact check verifies both degrees for all 2415 unordered pairs.

The brackets span $\mathfrak{sl}_8$ and its natural action on the $X$'s is the fourth exterior power, by invariance of the volume tensor. Jacobi holds by matrix multiplication. Relative to the traceless diagonal Cartan, the roots are $e_i-e_j$ and the 70 vectors with four entries $+1/2$ and four $-1/2$. This is the $E_7$ root system. The off-diagonal blocks are symmetric under the two-to-six volume pairing, hence preserve its antisymmetrized symplectic form infinitesimally. Choose compact skew-Hermitian traceless matrices and the Hermitian combinations of the $X$'s, using $X_I^\dagger=s_I X_{I^c}$. These give 63 compact and 70 noncompact directions. The Killing signature is $70-63=7$ (equivalently use the trace form on the 56), giving $\mathfrak e_{7(7)}$. The latter 70 directions obey the scalar reality condition.

## From reduced vertices to nonlinear transformations

The 56 here is the electric and magnetic field-strength representation. Applying the matrices at fixed vacuum as a helicity-changing linear charge on all hard scattering states would be incorrect. Use the vacuum coordinates $v=\sum_I v^I X_I$ with the Hermitian reality condition and representative $V=e^v$. In units of the scalar decay constant, factor
\[
 e^{tX}e^v=e^{v+t\delta_Xv}e^{t h_X}+O(t^2),\quad
 A=\operatorname{ad}_v,\qquad
 \delta_Xv=A\coth(A)X,\qquad h_X=-\tanh(A/2)X .
\]
The last two formulae follow by left-trivializing the first equation. The noncompact projection is $\cosh(A)X=(\sinh(A)/A)\delta_Xv$. Substitution in the compact projection gives $h_X$. Thus the same three-point data yield the shift $X$, the correction $[v,[v,X]]/3$ and all higher terms. A compact transformation acts by conjugation on $v$. The physical field-strength doublet transforms in the 56, while after dressing by $V^{-1}$ it transforms by the compact compensator, as do the other local $SU(8)$ multiplets in their respective representations. The metric is invariant. This is the standard ungauged on-shell coset realization in exponential coordinates: the noncompact part of $V^{-1}dV$ rotates homogeneously, the compact part transforms as a connection, and the dressed twisted self-duality constraint is covariant. Closure follows from multiplication and local uniqueness of the factorization. This construction does not require doubling the propagating vector polarizations.

## Independent amplitude check from the two SYM factors

Use component amplitudes multilinear in the external state labels. For a compact matrix $H$, $R_i(H)$ means replacement of the state in hard slot $i$ by $H$ acting in its exterior representation. In a generating polynomial this is the corresponding transposed action on coefficient slots. Use the ordering of $X_I,X_J$ above and antisymmetrize the two soft flavors with weight $1/2$, keeping their momenta fixed.

First the single-scalar limit vanishes. By compact $SU(8)$ covariance choose any split with two indices in each SYM factor. For a scalar of momentum $\tau q$ a Yang–Mills tree is $O(1)$ at generic hard kinematics. Only external attachments have a possible $1/\tau$ propagator. At their three-point pole the numerator is $O(\tau)$: brackets between the two hard lines are $O(\tau)$ on the nonzero three-point branch, hard-soft brackets are $O(\sqrt{\tau})$, and the net power of hard-soft brackets is zero by scalar little-group weight. Overall bracket degree is one. Equivalently the scalar soft term in the SYM super-soft expansion is finite. Contact terms are regular. Choose a polynomial momentum kernel with the marked leg in the permuted list. Each kernel term contains a factor linear in invariants involving that leg. Both gauge amplitudes are finite and the kernel supplies $O(\tau)$. This argument applies away from exceptional lower-point kinematics and extends by the compact symmetry to all 70 scalar labels.

For the antisymmetric simultaneous double soft take $q_1,q_2$ both $O(\tau)$ with generic fixed directions. I claim
\[
 M_{n+2}^{[I,J]}=
 \frac12\sum_{i=1}^n\frac{p_i\cdot(q_2-q_1)}{p_i\cdot(q_1+q_2)}
       R_i([X_I,X_J])M_n+o(1).
\]
Use the convention in which the four-point KLT product is $-s_{12}A(1234)A(1243)$ and sewing uses $1/P^2$. The flavor-symmetric singlet exchange is not part of this Ward identity.

Here is the residue computation. On the pole $P^2=(p+q_1+q_2)^2=0$ number the two soft scalars 1,2, the hard leg 3 and the sewn leg 4. Put
\[
 F=\langle12\rangle,\quad G=\langle34\rangle,\quad
 A=\langle13\rangle,\quad B=\langle14\rangle,\quad
 C=\langle23\rangle,\quad D=\langle24\rangle .
\]
Schouten and four-point momentum conservation give
\[
 FG=AD-BC,\qquad s_{12}=h FG,\qquad s_{23}=h BC
\]
for a common $h$. Take $\lambda_4=-\lambda_3+O(\tau)$ and $\widetilde\lambda_4=\widetilde\lambda_3+O(\tau)$. Then $B/A,D/C\to-1$ and $z=FG/(BC)=O(\tau)$.

Start with complementary scalar flavors $I,J=I^c$. The ordinary four-point SYM numerators are the products of the six-term Grassmann quadratics $\sum_{i<j}\langle ij\rangle\eta_i\eta_j$ over their four labels. Their product has eight such factors. Dividing by the two Parke–Taylor denominators including the KLT multiplier gives the common factor
\[
 s_{12}/(F^2G^2ABCD).
\]
For a hard state $H$ with $a=|H\cap I|,\ b=|H\cap J|$ the numerator after sewing is
\[
 s_I(-1)^{|H|}A^a B^{4-a} C^b D^{4-b}.
\]
Indeed each label belongs to exactly one soft leg and must use either leg 3 or 4. Putting the marked coefficients first gives $s_I$ and integrating the fourth-leg complement against the hard state gives $(-1)^{|H|(8-|H|)}$. Swapping the soft flavors interchanges $a,b$. Their ratio is $(AD/BC)^{a-b}=(1+z)^{a-b}$. The antisymmetric part therefore has an extra factor $(a-b)z/2+O(z^2)$ relative to the common leading value. Since the leading numerator including the sewing sign is $s_I A^4 C^4$, the antisymmetric four-point result is
\[
 s_I\frac{a-b}{2}\,s_{23}+O(\tau^2).
\]
In obtaining this expression use $s_{12}=hFG$ and $ABCD/(A^2 C^2)\to1$. On the pole $s_{23}=p\cdot(q_2-q_1)+O(\tau^2)$. The coefficient is precisely the eigenvalue of $[X_I,X_{I^c}]$ extended to **every** hard degree by the compact exterior action. The momentum ratio follows by sewing and dividing by $P^2=2p\cdot(q_1+q_2)+O(\tau^2)$.

This one calculation fixes all pairs. Both sides are complex multilinear covariant tensors under the complexification of $SU(8)$. Every pair of decomposable four-vectors on transverse planes is obtained from the displayed complementary pair by $SL(8)$ and separate scalar multiples. These pairs are dense among pairs of decomposable four-vectors, and decomposable vectors span the fourth exterior power. Covariance, continuity and bilinearity prove the general result.

For clarity about possible regular terms, introduce independent scalar momentum scales $x,y$ and maintain momentum conservation by a regular shift of two hard spinors. For generic fixed directions the only non-removable divisors through $(0,0)$ are the above hard-plus-two-soft poles. A single soft leg with a hard leg has invariant proportional to its scale times a unit. The soft pair invariant is proportional to $xy$. Divisors $x=0$ and $y=0$ are removable by the single-soft result with the other scale fixed. The remaining simple poles have distinct tangents for generic directions. Subtract their exact residues divided by the pole factors, extending each residue analytically off its smooth divisor. The computed antisymmetric numerator starts at linear order, so choose the extension with precisely the displayed linear part. The difference is analytic by tree locality. Its constant term is zero: on $x=0$, taking $y\to0$, the sum of the displayed pole contributions is $\tfrac12\sum_i R_i([X_I,X_J])M_n=0$ by compact invariance, and the original amplitude vanishes. This proves the formula without assuming an absence of contact graphs.

## Higher insertions

Successive separated soft pairs give iterated Ward identities by applying the same operation to the remaining legs, including any as yet unscaled scalar legs. This last instruction is needed for noncommuting limits. A simultaneous limit need not equal that iteration. Here is a recursive version which also determines its singular and finite terms without imposing pairwise ordering.

Assign independent scales $x_1,\ldots,x_r$ to scalar legs as above. Factorization fixes the polar parts on every physical channel through the origin from products of lower-point SYM double copies (the ordinary supersymmetric state sum in the two factors). For generic directions discard removable individual $x_a$ factors using the single-soft identity. Let $D_0$ be the product of remaining distinct local pole factors. Tree channels are simple, and the factors are generically relatively prime in the sense of having no common irreducible factor. For channels with only soft momenta the sum-of-pairs quadratic for three or more generic directions has rank at least three, hence is irreducible. Channels with a hard momentum have a nonzero linear term. Complementary channels are counted once.

Solve for the analytic numerator $N=D_0 M$ on each divisor $d=0$ by prescribing $(D_0/d)$ times the residue in the coordinate $d$. Also impose $N|_{x_1=0}=0$. Existence follows from local tree factorization and the single-soft zero. For an explicit polynomial implementation clear any factors nonvanishing at the origin using a common denominator of the component SYM trees in KLT, keeping track of those units in the residue data. Bound the numerator degree by the sum of degrees after clearing the tree denominators. The resulting congruences are linear coefficient conditions, or one can use directly the Laurent expansion of the marked KLT products. Two solutions differ locally by a multiple of $D_0$ since the local analytic power-series ring is factorial. Their quotient difference vanishes also at $x_1=0$ as no remaining factor is $x_1$. Thus the difference of amplitudes is $O(\tau)$ on any generic simultaneous ray $x_a=\tau c_a$. This determines the multi-soft constraints through order zero including soft subchannels. Directions on additional factorization poles must be treated with their pole prescriptions.

The construction derives the coset representation from reduced SYM insertions, then recovers its bracket independently in the paired soft residues. It gives no new conserved broken charge acting linearly on either individual Yang–Mills Hilbert space, and no loop-level or higher-derivative statement.
