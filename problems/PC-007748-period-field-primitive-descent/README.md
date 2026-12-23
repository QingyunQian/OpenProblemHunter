# The two-loop eyeball primitive is transcendental over the sunrise period field

## Revised result

For the source proportional to (1+z) times the sunrise period divided by z(1−4z)^(3/2), the extra primitive is transcendental over the complete homogeneous sunrise period and derivative field, even after adjoining algebraic kinematics. The proof uses two logarithmic monodromies and a rational pole obstruction. General triangular descent still requires base-field exactness tests.

### An elliptic decision without an exactness oracle

Use the equal-mass two-loop eyeball coupled to the sunrise in [§7.1, connection and clean-up rotation](https://arxiv.org/abs/2604.25270). To avoid numbering and primitive-sign ambiguities we specify the equations. Set $z=m^2/p_{\rm ext}^2$, $p=z(1-z)(1-9z)$, $v=9z-3$ and $\varpi=z y$. The zero-regulator sunrise block gives

$$
(p y')'+v y=0,\qquad G'=f y,\qquad f=\frac{2(1+z)}{3(1-4z)^{3/2}} .
$$

Indeed substitution of $\varpi=z y$ into $\varpi''=(1-9z^2)\varpi'/p-(1-3z)\varpi/(zp)$ gives this self-adjoint equation. The order-zero off-diagonal coefficient is

$$
\frac{2\varpi-5z\varpi'}{3z\sqrt{1-4z}}
=f y-\left(\frac{5\varpi}{3\sqrt{1-4z}}\right)' .
$$

Thus reversing the sign of the primitive or including the displayed elementary period correction does not change the membership question. This coupling is lost if one keeps only the top maximal cut.

Take $k=\mathbb C(z,\sqrt{1-4z})$ and $K=k(Y)$ where $Y$ has two independent columns $(y_i,p y_i')^t$ and determinant normalized to one. Higher derivatives add nothing. We prove nonmembership for any nonzero period solution. This field does not already adjoin periods of the third kind.

**Monodromy.** At each simple zero of $p$ the indicial equation has a double zero and a unique normalized analytic solution. Its coefficients are recursively determined since the multiplier at degree $j>0$ is $p'(z_0)j^2$. Reduction of order gives the second solution as the first times the integral of $1/(p y^2)$, with nonzero logarithmic residue. The unipotent monodromies at 0 and $1/9$ have different fixed lines. In fact the solution with $y(0)=1$ remains positive and increasing on that interval since $(p y')'=(3-9z)y$ there and $p y'$ starts at zero. Its flux stays bounded below by a positive constant near $1/9$, forcing logarithmic divergence by integration of $1/p$. Both loops fix the quadratic radical. In a basis of the two fixed lines the two cyclic groups are upper and lower shears. Their Zariski closures contain all shears by polynomial interpolation, so together they are dense in $\mathrm{SL}_2$.

There are no algebraic relations on $Y$ over $k$ beyond its determinant. Indeed continue a polynomial identity around those loops and evaluate at any ordinary point away from its coefficient poles. It vanishes on a dense right orbit, hence on the determinant-one variety. Varying the point gives the claim over $k$ (one can eliminate the bottom-right entry on the top-left nonzero chart). Consequently all right translations $Y\mapsto Yg$ are differential automorphisms, with invariants exactly $k$ by transitivity. Constants are complex since we work in germs.

**Descent.** If a primitive were algebraic over $K$, the normalized trace would put it in $K$ up to a constant. Translate this primitive by two group elements to obtain a row $H$ of primitives for both independent solutions, so $H'=f(y_1,y_2)$. Replace $H$ by $(H-\sigma_{-I}H)/2$, retaining its derivative. Now $\sigma_gH-Hg$ is constant and odd under the central element $-I$, hence zero. Therefore $H Y^{-1}=(A,B)$ has entries in $k$. Differentiating forces $A=-pB'$ and

$$
-(p B')'-vB=f .
$$

Taking the odd part in the quadratic radical keeps the right hand side.

**Pole obstruction.** At ordinary finite points other than $1/4$ a pole of order $d>0$ produces a nonzero term of order $d+2$. At a simple zero of $p$ its leading coefficient is multiplied by $-p'(z_0)d^2$ at order $d+1$. Neither is possible. At $1/4$ the odd part starts at a half-integer power $r$ with derivative contribution of order $r-2$ and nonzero coefficient. Hence $r=1/2$. Therefore $B=\sqrt{1-4z}\,b(z)$ with $b$ polynomial. At infinity a nonzero such $B$ of leading degree $h=\deg b+1/2$ yields a leading term of degree $h+1$ with multiplier $-9(h+1)^2$. Yet $f=O(z^{-1/2})$. This contradiction proves transcendence, which persists under any algebraic extension of the stated base. Applying the same argument to every constant linear combination shows that primitives for **both** columns are algebraically independent: if the second were algebraic over the first, trace and the degree-zero descent below would express a nonzero combination as an element of $K$.

### Generality of the algorithm below

The general statement is conditional on knowing the relations in the supplied field and solving its finite linear primitive tests. The epsilon-dependent equations in [§4](https://arxiv.org/abs/2602.04371) are covered when the triangular sources are polynomial after preceding substitutions, either with epsilon a constant parameter or coefficientwise at a specified finite Laurent order with known initial orders. An arbitrary rational kernel in retained variables need not descend by this degree argument. The basis is algebraic, not a minimal differential generating set. For example $z_1'=1/s,z_2'=1/(s-1),z_3'=z_2/s$ gives three independent primitives over $\mathbb C(s)$. The first two are independent by residues. For the third, descent in $z_2$ would require $1/s-2c/(s-1)$ to have a primitive in $\mathbb C(s,z_1)$, forcing $c=0$ by residues and the next coefficient $z_1+d$. The constant equation then requires a primitive for $-(z_1+d)/(s-1)$, impossible by the same coefficient test at 1. Yet $z_2=s z_3'$.

The bubble below is genus zero. A diagonal epsilon rescaling of the nonconstant sector already gives a dlog system there. In the unrescaled subtraction $f\,ds/(4-s)$ carries an arctangent multiplying the pole, so epsilon factorization alone does not give a canonical simple-pole system. The same warning applies to the bubble product.

Fix the normalization in the question. Let $K$ be the differential field of the algebraic kinematics and the **specified** periods, quasi-periods and their derivatives, with constants $\mathbb C$. Use meromorphic germs on a connected ordinary patch with the chosen branches. The criterion is relative to the actual period field, so relations among periods have to be imposed. No independence of entries of a period matrix is assumed.

In subdiagonal order list the primitives $z_i$ needed in the unit lower triangular transformation. Include every subsector. The input is

$$
 dz_i=\alpha_i,\qquad \alpha_i\in\Omega^1(K(z_1,\ldots,z_{i-1})),
$$

where $d$ differentiates in **all** kinematic directions. This is also a way to read the list directly from the rotation equation. For instance $dU=B U$ with strictly lower $B$ gives $dU_{ij}=B_{ij}+\sum_{j<k<i}B_{ik}U_{kj}$. In a left and right rotation use both terms of $dU=BU-UC$. A unit triangular inverse is a finite polynomial. Order by distance from the diagonal and use the prescribed initial values. Check the closedness of each source after previous substitutions. This construction applies whenever the remaining entries are iterated primitives, as specified in the question.

## Exact classification

Keep a list $t$ of independent primitives, initially empty. In $F=K(t)$ reduce $\alpha_i$ modulo $dF$.

* For zero class, write $z_i=f+c$ with $df=\alpha_i$, fixing $c$ at the base point. Reduce $f$ as a rational function in the retained variables. Independence of **all** $t$ in that reduced expression is the exact test for reduction to the original period field.
* For nonzero class, retain $z_i$ as another independent variable. For entries with simultaneous sources in the same $F$, row reduce their classes over the **constant field**, including exact linear combinations. Each pivot adds one generator.

This distinguishes a new generator, a nontrivial expression in earlier new generators, and an original-field entry. It even tests reduction allowing algebraic extensions of $K$. There is no fourth outcome of a genuinely algebraic but nonrational primitive.

Indeed if $z$ is algebraic over $F$ with $dz=\alpha\in\Omega^1(F)$, then $f=\operatorname{Tr}_{F(z)/F}(z)/[F(z):F]$ has $df=\alpha$. Each derivation commutes with trace by separability. The difference is constant. The converse is immediate. Induction gives a purely transcendental field on the retained list, and $K$ is relatively algebraically closed in it. Substituting the triangular expressions and clearing denominators now detects **all** polynomial relations. When recording an ideal by elimination, saturate by those denominators. This proof uses no maximal-cut approximation.

## How to reduce the exactness tests

For the polynomial sources produced by a unipotent system over $K$, all the tower tests reduce to linear primitive problems **over $K$ alone**. Here are the details, also justifying the simultaneous row operation above.

At the last retained variable $t$ write $F=F_0(t)$, $dt=\beta$ nonexact in $F_0$. If $df$ is polynomial in $t$, then $f$ is polynomial. Otherwise let $p$ be a monic irreducible denominator of pole order $m$. Some derivation must have $p\nmid\partial p$. If every derivative were divisible, monicity would force all to vanish by degree, giving a new constant. For that derivation the order of the pole of $\partial f$ is $m+1$, a contradiction.

For right side $\sum_{i=0}^d a_i t^i$, the primitive has degree at most $d+1$. A higher leading coefficient would be constant, and the next equation would make $\beta$ exact. Solve downwards

$$
 df_i=a_i-(i+1)f_{i+1}\beta,\quad a_{d+1}=0,\quad f_{d+2}=0.
$$

Carry all integration constants and impose solvability on their linear combinations. For $d=0$ this says precisely that a primitive of a base form is a constant multiple of $t$ plus a base element. Iteration proves the simultaneous class test. Polynomiality is preserved in the descent by the same denominator lemma at each earlier variable. Thus, given exactness and primitives for finite constant-linear families over the supplied $K$, there are finitely many such calls. We claim no universal efficient integration oracle for arbitrary unspecified periods. If the input uses rational kernels with denominators in the new variables, the field criterion still holds but the polynomial degree bound above is not asserted for those kernels.

## An explicit subsector computation

Use unit mass and $D=2-2\epsilon$. Strip common gamma factors so that the kinematically constant pinched sector is $T=1$ and the equal-mass bubble is

$$
 B=\int_0^1[1-s x(1-x)]^{-1-\epsilon}dx,\quad H=\sqrt{s(4-s)}.
$$

Integrating the derivative of $(x-1/2)[1-sx(1-x)]^{-1-\epsilon}$ gives
$s(4-s)B'=2T+[(1+\epsilon)s-2]B$. Consequently $Y=HB$ satisfies

$$
 dY=(2\,ds/H)T+\epsilon\,ds\,Y/(4-s).
$$

The unit subtraction $J=Y-fT$ gives $dJ=\epsilon\,ds\,(J+fT)/(4-s)$ with $df=2\,ds/H$. Normalizing by continuation from $s=0$ gives $f=4\arcsin(\sqrt s/2)$. The maximal cut sets $T$ to zero and loses this entire source. For this normalization $K=\mathbb C(s,H)$, and with $s=4u^2/(1+u^2)$ the form is $4\,du/(1+u^2)$. Its residues at $\pm i$ are nonzero. An exact rational differential has zero residues, so this is one **transcendental** generator.

For a factorized two-loop family take two copies at independent $s,t$ and the four sectors $1,Y_s,Y_t,Y_sY_t$. The tensor product of the two unit rotations has a bottom-left term $f_s f_t$. The forms are independent by their separate residue divisors. Hence there are exactly two generators, while this third entry is outside $K$ but redundant. On the diagonal with identical boundary values the rank drops to one and that entry is a square. This checks both kinds of redundancy. The examples illustrate the general test rather than asserting that all elliptic systems reduce to elementary kernels.

See the [intersection-matrix question](https://arxiv.org/abs/2509.17787), [maximal-cut analysis](https://arxiv.org/abs/2608.03646), [extra cuts](https://arxiv.org/abs/2604.25270) and [sector mixing](https://arxiv.org/abs/2607.03398). The antiderivative-field principle is classical, see [Iterated Antiderivative Extensions](https://arxiv.org/abs/1002.1432). Here it supplies the full-sector test together with descending coefficient bounds and a check on actual pinched integrals.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
