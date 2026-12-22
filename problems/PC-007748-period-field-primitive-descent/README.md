# PC-7748 | A field criterion and a reduction to base-field primitives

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

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
