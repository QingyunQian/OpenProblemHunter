# PC-90129 · Open neighborhoods of every $3+5$ unitary block decomposition

**Theorem.** There is an $\varepsilon>0$ such that for every $A\in U(3)$, $B\in U(5)$ and $U\in U(8)$ with
$$
\|U-(A\oplus B)\|_{\mathrm{op}}<\varepsilon,
$$
some block-preserving row permutation $P\in S_3\times S_5$ and some diagonal unitary $D$ make the spectrum of $DPU$ antipodal. By monomial invariance the result transports to the two-sided monomial orbit of this family. The radius here is existential.

The construction starts with [Ma's six-dimensional determinant-winding loop](https://github.com/giugame/qmiep-unitaries/blob/fcc740455176377b66c8f41c4eb807994668d25a/paper/main.tex). Padding the five-dimensional block with a scalar and the three-dimensional block with its opposite would already solve the exact block center. To get stability against arbitrary couplings of the blocks, we show that a sign-changing loop can always be chosen, and that the smaller block supplies a transverse variation. We use no assumption of genericity or a simple zero.

## 1. Diagonal choices and an identity

In either block of size $n$, choose a row permutation with positive diagonal magnitudes of sum at least $\sqrt n$, then make these entries positive by constant row phases. Such a permutation exists. In a Birkhoff decomposition of the doubly stochastic matrix $(|U_{ij}|^2)$ of that block, every permutation of positive probability avoids all zero entries. Its expected modulus sum is $\sum_{ij}|U_{ij}|^3\ge\sqrt n$ by the power-mean inequality. Use these fixed choices in what follows.

With additional row phases let the resulting two unitaries be $X$ and $Y$, of sizes three and five. Arrange
$$
\operatorname{tr}X=r,\qquad \operatorname{tr}Y=-r
$$
for real $r$ near one. Put $\alpha=\det X$, $\beta=\det Y$, $b=e_2(Y)$, and take a continuous square root $q$ of $\beta$ on the parameter rectangle we use. Since $e_2(X)=\alpha r$ and $e_3(Y)=\beta\overline b$, the direct-sum identity gives
$$
H=\frac{e_3(X\oplus Y)}q=(1-r^2)\frac\alpha q+\overline{b/q}+r\,b/q.
$$
In particular,
$$
\operatorname{Re}H(1,t)=2\operatorname{Re}(b/q),\qquad
\operatorname{Im}H(r,t)=(r-1)\left[\operatorname{Im}(b/q)-(1+r)\operatorname{Im}(\alpha/q)\right].
$$
Here $t$ parametrizes the five-block phases.

## 2. A five-block loop with an isolated sign change

Write the five positive diagonal lengths in increasing order $a\le b_0\le c\le d\le e\le1$. These letters denote individual entries, with $b_0$ distinct from $b=e_2(Y)$. Suppose first $a<1$. Hold two small relative angles $\delta,\eta$ fixed and assign the five row phases, in this order, as
$$
(e^{it},\,u,\,v,\,v e^{\mathrm i\eta},\,u e^{\mathrm i\delta}).
$$
Choose $u,v$ to solve
$$
u(b_0+e e^{\mathrm i\delta})+v(c+d e^{\mathrm i\eta})=-r-a e^{it}.
$$
At $\delta=\eta=0$ the two arm lengths have sum $b_0+c+d+e>1+a$, since with $s=a+b_0+c+d+e$ we have $s-2a\ge3s/5\ge3\sqrt5/5>1$. Their absolute difference is
$$
|(e-d)-(c-b_0)|\le 1-a .
$$
If equality holds, reduce the longer arm strictly by a small nonzero internal angle. This makes the difference strictly smaller than $1-a$ while keeping the upper margin positive. In every case there is a nonempty open patch of offsets for which the triangle inequalities are strict for all $t$ and all $r$ close to one. Each arm is nonzero and the resultant stays nonzero. Choosing one of the two orientations gives real-analytic, $2\pi$-periodic solutions in $t$, analytic also in the offsets and in $r$, by the cosine rule with the positive square root of the squared height.

At $r=1$ the resulting family as $t,\delta,\eta$ vary contains a nonempty open subset of the regular trace level $\operatorname{tr}Y=-1$. Indeed the two arm directions are noncollinear, so the real Jacobian in the arguments of $u,v$ has rank two. The three free coordinates are exactly the first angle and the two phase differences. The determinant is a constant phase times $e^{it}u^2v^2$, hence has odd winding in $t$ for fixed offsets.

The lemma in §3 implies that some offsets in this patch give $e_2(Y)+e_3(Y)$ nonzero at some $t$. At $r=1$ this expression divided by $q$ equals $2\operatorname{Re}(b/q)$, a real-analytic real function on the lifted $t$-line. It reverses sign after one turn since $q$ does. Thus it has an isolated sign-changing zero $t_0$.

If $a=1$ the dephased five-block is the identity. Write $\omega=e^{2\pi\mathrm i/3}$. Use phases $\omega,\omega^2,e^{it},\omega e^{it},\omega^2 e^{it}$ at $r=1$. The trace is $-1$, the determinant is $e^{3it}$ and $e_2(Y)+e_3(Y)=1+e^{3it}$, by adjoining the extra scalar $1$ to form two regular triples. Hence the divided expression is $2\cos(3t/2)$ with a suitable lift. Near any sign-changing zero the last two individual phases can be adjusted analytically for $r$ close to one since their directions are noncollinear.

## 3. Why the five-block expression cannot vanish throughout an open patch

**Lemma.** Let $C\in U(5)$ have positive diagonal entries $a_i$. On the regular points of $\sum_i a_i z_i=-1$ in $(S^1)^5$, the polynomial
$$
F(z)=e_2(\operatorname{diag}(z)C)+e_3(\operatorname{diag}(z)C)
$$
cannot vanish on a nonempty relatively open set.

**Proof.** Near a regular point we can relabel so the fourth and fifth phased summands are noncollinear. The first three arguments vary over an open set by the implicit function theorem. Put
$$
S=1+\sum_{i=1}^3a_i z_i,\qquad T=1+\sum_{i=1}^3a_i/z_i,\qquad x=z_4.
$$
Eliminate $z_5=-(S+a_4x)/a_5$ in $F$, obtaining a polynomial $F_0$ of total degree at most three. Conjugating the trace equation on the unit circles gives $(S+a_4x)(T+a_4/x)=a_5^2$. Equivalently
$$
R=z_1z_2z_3\left[a_4Tx^2+(ST+a_4^2-a_5^2)x+a_4 S\right]=0 .
$$
This polynomial has total degree five and is irreducible over $\mathbb C$. Here are details.

* Over $K=\mathbb C(z_1,z_2,z_3)$ the quadratic inside brackets has discriminant
$$
(ST-(a_4+a_5)^2)(ST-(a_4-a_5)^2).
$$
Write $S=S_0+a_1z_1$, $T=T_0+a_1/z_1$. For each $\rho=a_4\pm a_5$, the polynomial $z_1(ST-\rho^2)$ has nonzero leading and constant coefficients over $\mathbb C(z_2,z_3)$. Its discriminant is $(S_0T_0-(a_1+\rho)^2)(S_0T_0-(a_1-\rho)^2)$, nonzero since $S_0T_0$ is nonconstant. The two quadratics have disjoint roots because $(a_4+a_5)^2\ne(a_4-a_5)^2$. Hence the original discriminant has simple zeros over an algebraic closure of $\mathbb C(z_2,z_3)$ as a function of $z_1$, and is not a square in $K$.
* The coefficients after clearing denominators are primitive in $\mathbb C[z_1,z_2,z_3]$. Indeed $z_1z_2z_3T$ is divisible by none of the three variables, and is not divisible by the linear polynomial $S$. Set $z_1=0$ and choose nonzero $z_2,z_3$ with $S=0$, giving $z_1z_2z_3T=a_1z_2z_3\ne0$ in its polynomial expression. Thus the leading and constant coefficients are coprime. Gauss's lemma proves the assertion.

If $F_0$ vanished along the open patch, it would share the quadratic factor over $K$. Otherwise Bézout's identity in $K[x]$, after clearing denominators, yields a nonzero polynomial in the first three variables vanishing on an open patch of the three-torus. This is impossible by the one-variable identity theorem applied successively. Primitivity would therefore give divisibility by $R$ in the polynomial ring. The degree bound forces $F_0=0$ identically.

It follows that $1+\sum_i a_i z_i$ divides $F$. Since $F$ is multiaffine and the divisor has degree one in every variable, the quotient must be constant if $F$ is nonzero. The zero constant term of $F$ rules this out. Hence all principal minors of $C$ of sizes two and three vanish. Divide each row by its nonzero diagonal entry to obtain a matrix $M$ with diagonal one. For distinct indices the two-minors give $M_{ij}M_{ji}=1$. The three-minors give $t+t^{-1}-2=0$ for $t=M_{ij}M_{jk}M_{ki}$, so $t=1$. Thus $M_{ij}=M_{i1}M_{1j}$ for all $i,j$. This forces rank one, contradicting invertibility. $\square$

## 4. A transverse determinant from the three-block

Write its three positive diagonal lengths as $a,b_1,c_1$. The four lengths $a,b_1,c_1,1$ obey the strict polygon inequality since their largest is one and $a+b_1+c_1\ge\sqrt3$. There is an open arc of $x\in S^1$ on which
$$
|b_1-c_1|<|1-a x|<b_1+c_1 .
$$
Use a fixed orientation to solve $b_1 y+c_1 z=1-a x$ with $y,z$ unit. The product $xyz$ varies on this arc. Otherwise write it as a constant $k$. Conjugation gives the second equation
$$
c_1 y+b_1 z=(k/x)(1-a/x).
$$
If $b_1=c_1$, the two right sides cannot agree on an arc, by their distinct Laurent coefficients. Otherwise solving the two linear equations and multiplying the solutions would give a coefficient $-b_1 c_1 a^2/(b_1^2-c_1^2)^2\ne0$ at $x^2$ in $yz=k/x$, again impossible.

Consequently at $r=1,t=t_0$ we can choose $x$ so that
$$
\operatorname{Im}(b/q)-2\operatorname{Im}(\alpha/q)\ne0 .
$$
Indeed $\alpha$ is a constant phase times the nonconstant product, and each prescribed imaginary part cuts a circle in at most two points. Fix this $x$ and adjust $y,z$ analytically for $b_1 y+c_1 z=r-a x$.

## 5. Robustness under arbitrary perturbations

On a sufficiently small rectangle in $(r,t)$ around $(1,t_0)$ the bracket in §1 has a fixed nonzero sign. Select opposite $t$-faces with strictly opposite signs of $\operatorname{Re}H$ at $r=1$, then narrow the $r$ interval to keep those signs on the entire faces. The two $r$-faces have strictly opposite signs of $\operatorname{Im}H$ by the factored formula.

For a nearby full unitary keep the selected permutation. Its diagonal entries remain nonzero, so their phases can be removed continuously. In the closure formulas replace the diagonal magnitudes by the nearby ones. All required noncollinearities and strict triangle inequalities on this compact rectangle persist. In the identity five-block case keep the first three phase directions fixed as functions of $t$ and solve for the last two near their chosen directions. These constructions produce total trace zero exactly because only diagonal entries enter the trace. The resulting full eight-dimensional matrix need no longer be block diagonal.

Divide its third elementary coefficient by the **original** continuous $q(r,t)$ of the center. This function of the two real parameters and the perturbed matrix is continuous and still has the required strict signs on opposite faces. The two-dimensional intermediate value theorem (Poincaré–Miranda) gives a common zero of its real and imaginary parts. Equivalently, the boundary map has the winding of an invertible affine map by the straight-line homotopy preserving those face signs. A nonvanishing extension to the rectangle would have zero winding. Thus the trace and third coefficient both vanish. The unitary complementary-coefficient identity then makes the characteristic polynomial even. A common phase normalizes the first diagonal phase.

This yields an open neighborhood of every block center. The centers form a compact set, so their union of solution neighborhoods contains a uniform positive-radius tube about that set. For monomial matrices $L,R$, if $MU$ has antipodal spectrum then $(R^{-1}ML^{-1})(LUR)$ is similar to $MU$. This proves the transported version with a general monomial row operation. The argument supplies no numerical lower bound for the uniform radius and leaves unrestricted $U(8)$ open.
