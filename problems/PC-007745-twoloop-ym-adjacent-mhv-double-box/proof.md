# Four-dimensional cut identities and six-point singlet symbols

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11244#issuecomment-8150357594) · [Reproduction and references](README.md)

These results concern specified branches of products of trees. I withdraw the all-multiplicity integrand and hard-function equalities. The starting double-box one-form and six-point polynomial are due to [Carrôlo et al., (4.15)–(4.18)](https://arxiv.org/pdf/2602.02783#page=26). The half-trace numerator is their [(5.11)](https://arxiv.org/pdf/2602.02783#page=37). The comparison below uses the literal stripped products and measure of the initial calculation. It does not settle the conjecture following [(5.17)](https://arxiv.org/pdf/2602.02783#page=40).

Use complex four-dimensional momenta, $p^2=\det p$, row-major bispinor coordinates, and $L(v)=(1,v)^T$, $I=(0,1)^T$. Angles and squares are two-column determinants. A black vertex is the Parke–Taylor expression with negative-pair numerator raised to the fourth power. A white vertex is the square-bracket expression for the positive pair. Read external cyclic order first, then internal legs in planar cyclic order. Strip couplings and phases and divide the glued product by the external Parke–Taylor amplitude. Each internal edge is negative at exactly one end. The results are identities at generic transverse cuts, continued rationally, with no extra factor for a loop permutation. Coordinates can be fixed by projective transformations since little-group factors cancel.

## 1. One contour for both objects

For $2<i<j\le n$ use consecutive clusters $A=(j+1,\ldots,n,1)$, $B=(2,\ldots,i-1)$, $C=(i+1,\ldots,j-1)$, with $C$ possibly empty. Take exterior slots $(A,\varnothing,B,i,C,j)$ on a hexagon numbered from 0 with chord $(1,4)$. Vertices $0,2,4$ are black. Set $(\lambda_1,\lambda_2,\lambda_i,\lambda_j)=(L(0),L(1),L(u),I)$, so $u=\langle1i\rangle\langle2j\rangle/(\langle12\rangle\langle ij\rangle)$. Define
$$
 b=c+P_A,\quad a=b+p_j,\quad e=d-P_B,\quad f=e-p_i,\quad g=c-d .
$$
Cut the squares in order $(c,b,a,d,e,f,g)$ using loop variables $(c,d)$. On this branch $a,b$ have spinor $I$, $e,f$ have $L(u)$, and $c,d,g$ have $L(t)$. Write $[ab]$ for the determinant of their dotted spinors with these scalings.

Here are the factors in the reduction. The white cyclic orders $(d,g,-c),(i,f,-e),(j,b,-a)$ give product $D=[dc][ie][jb]$. The black orders $(A,c,-b),(B,e,-d),(C,a,-g,-f)$ cancel the spectator chain factors, leaving the external denominator divided by the black denominators equal to $1/[t(1-t)(t-u)^2]$. This includes the direct $i,j$ link if $C$ is empty. The three products of negative-pair angles are, up to signs,
$$t(u-1),\qquad t(t-1),\qquad (t-1)(t-u).$$
The seven-cut Jacobian $J$ satisfies $JD=-1/(t-u)^2$. Indeed append the lower-left entry of $c$ as the last coordinate. Moving its row past four constraints gives two four-by-four determinants $[jb]\tilde c_0$ and $(t-u)^2[cd][ie]$, with coordinate derivative $\tilde c_0$ since the top row of $c$ is fixed by $A$. The full trace in the numerator is $[jb]\langle bc\rangle[cd]\langle de\rangle[ei]\langle ij\rangle=(t-u)D$.

Thus the half-trace and the stripped product give respectively
$$
 I=-\frac{dt}{2(t-u)},\qquad
 T(t,u)\,dt=
 \frac{t^4(u-1)^4+t^4(t-1)^4+(t-1)^4(t-u)^4}
 {t(t-1)(t-u)^4}\,dt .
$$
The finite poles $0,1$ of the product have residues $-1,1$. At $u$ and infinity the product has opposite residues $R(u),-R(u)$, where
$$R(u)=20u^3-30u^2+12u-2.$$
The first numerator term gives $-1$ at $u$ by its other residues. The second gives $(2u-1)^3+6u(u-1)(2u-1)$ by third-order expansion. The last is regular there. The stripped supersymmetric comparison $dt/[t(t-1)]$ has zero residue at both points.

Use positively oriented local circles divided by $2\pi i$, with local coordinate $1/t$ at infinity. The **same** contour $\Gamma=C_j-C_i=C_\infty-C_u$ gives
$$\Gamma I=1,\qquad \Gamma[T\,dt]=-2R(u),\qquad \Gamma[R(u)I]=R(u).$$
At $u=2$ these values are $1,-124,62$. A common reversal, rescaling or use of just one of the two circles leaves the ratio unchanged. For this comparison the residue coefficient of the half-trace is $-2R$ in stripped units. Obtaining $R$ would require a separate relative factor $-1/2$ multiplying the tree product, or a different identification of the amplitude and integral objects. No such factor follows from contour orientation. This corrects the earlier comparison without assigning a new normalization to the physical amplitude in the reference.

## 2. Two-flow pole data

Number outer vertices cyclically from zero, orient outer momentum $e_{ij}$ from $i$ to $j$ in increasing cyclic order, and orient chords from the smaller index to the larger. Consider first the double box with black vertices $0,1,3$, external slots $(A,B,b,C,\varnothing,c)$ and chord $(1,4)$. Take $1$ last in $A$, $2$ first in $B$ or $b=2$ when $B$ is empty. Use slopes $0,1,\infty$ for $1,2,c$, respectively. The white vertices force spinor $I$ on $34,45,50,14$ and the spinor of $b$ on $12,23$. The latter pair and $34$ are fixed by momentum conservation at 3 and 2. The remaining parameter is the slope $t$ of $01$. The top row of $01$ is fixed by $A$, so $50$ grows linearly in $t$ and there is only one infinite-momentum point.

With the cut order $(50,45,01,23,34,12,14)$ the white product times the Jacobian is one. In detail, with dotted spinors $D,V,C'$ on $50,34,23$, respectively, append the lower-left entry of $50$ to the first three cuts. Its derivative is the first dotted component of $01$, and the determinant is that derivative times $[cD]$. The last four cuts in variable $23$ give $[bC'][D+c,V]$, cancelling the other two white factors. The remaining black denominator ratio is $1/[t(1-t)]$ and the two products of negative-pair angles are $t,1-t$ up to signs. Hence the form is $-N(t)\,dt$ with
$$ N(t)=\frac{t^4+(1-t)^4}{t(t-1)} .$$
The residues of $N\,dt$ at $0,1,\infty$ are $-1,1,0$. The higher pole at infinity remains.

The same pole cancellation holds for an isolated two-mass triangle ordered $(X,b,Y)$ with white leg $b$ and one negative each at the last leg of $Y$ and first leg of $X$. Set those negatives to slopes $0,1$ and $b$ to infinity. The two edges incident to $b$ have spinor $I$, and the opposite edge has slope $t$ and fixed top row. As in the three-cut determinant just computed, its coordinate derivative divided by the Jacobian determinant cancels the white bracket up to sign. The two black orders $(X,b,-t),(Y,t,-b)$ give the same denominator and fourth powers. This proves the cancellation whenever the remaining fixed cut supplies a factor independent of $t$ and these effective external helicities.

For example in a penta-triangle with chord $(3,5)$ fix the four outer cuts $50,01,12,23$ at a transverse solution. The remaining triangle sees $-e_{23}$ prepended at 3 and $e_{50}$ appended at 5. For black vertices $1,3,4$ the white triangle corner is 5. A reversible triangle needs one external negative at 4 and one effective negative at 3. Vertex 5 must send a negative to 0, so 0 cannot itself carry an external negative. Adjacency then requires the first leg of 4 and the last of 3, with $-e_{23}$ taking the latter role for an empty cluster at 3. For black vertices $1,3,5$ the white triangle corner is 4. The negatives cannot occupy both 3 and 5 because of the intervening positive leg at 4. A negative at 3 adjacent to a negative at 2 would force a second effective negative at 3 via $23$, and likewise at 5 via $50$. Hence the triangle negatives are $-e_{23}$ and $e_{50}$. In each case the effective negatives straddle the edge opposite the white corner, as required. This argument applies to a reversible triangle with the other assignments fixed.

## 3. Ordered lower residues for the $(0,2,3)$ box-triangle

Use a pentagon with chord $24$ and slots $(A,b,B,C,\varnothing)$, black vertices $0,2,3$. Normalize the last spinor of $C$, the first of $A$ and $b$ to slopes $0,1,\infty$. Write $x$ for the first slope of $C$, $y$ for the last of $B$ (use $y=\infty$ for $B$ empty). Let $w,z$ be slopes on $40,23$. The remaining spinors are $I$ on $01,12$ and $L(w)$ on $34,24$. Take the iterated scalar cuts $(01,12,40)$ in variable $01$ followed by $(23,34,24)$ in variable $23$, with residual differential $dw\,dz$ and inner residue applied to the coefficient of $dz$ first.

Write
$$
 e_{01}=I D^T,\quad e_{12}=I(D-\tilde b)^T,\quad
 e_{40}=L(w)U^T,\quad e_{23}=L(z)S^T,\quad
 e_{34}=L(w)V^T,\quad e_{24}=L(w)(U-V)^T .
$$
From $e_{40}=e_{01}+P_A$ and $e_{23}=P_C+e_{34}$, $U$ is fixed and $(z-w)S^T$ is row two of $P_C$ minus $w$ times row one. Thus $z=w$ is inner infinite momentum. For the lower-left coordinates of $01,23$ the derivatives are $U_0,-wS_0/(z-w)$. The two Jacobian determinants are $-U_0[bD]$ and $wS_0(z-w)[UV]$. Multiplying by the white factors $[bD][UV]$ leaves $1/(w-z)^2$.

First put the two negatives at slopes $0,1$. The black orders $(A,I,-w),(B,z,w,-I),(C,w,-z)$ give denominator ratio
$$
 \frac{x-y}{(z-x)(z-y)w(w-1)(w-z)^2}.
$$
To track the order, write $W=L(w)$, $Z=L(z)$, $a=L(1)$ and $d=L(0)$. In the three flows the internal negative edges at black vertices $(0,2,3)$ are respectively $(01,\{23,24\},34)$, $(40,\{12,23\},34)$ and $(40,\{12,24\},23)$. Their angle products, up to signs irrelevant after taking fourth powers, are
$$
\begin{aligned}
 \langle a I\rangle\langle ZW\rangle\langle dW\rangle &= w(w-z),\\
 \langle a W\rangle\langle I Z\rangle\langle dW\rangle &=-w(w-1),\\
 \langle a W\rangle\langle I W\rangle\langle dZ\rangle &=-z(w-1).
\end{aligned}
$$
Combining their fourth powers with the Jacobian, white factors and black denominator ratio gives
$$
 F(w,z)=\frac{w^4(w-z)^4+w^4(w-1)^4+z^4(w-1)^4}
 {w(w-1)(w-z)^4}=T(1-w,1-z),
$$
$$
 \Omega=\left(\frac1{z-x}-\frac1{z-y}\right)F(w,z)\,dw\,dz,\qquad
 \operatorname{Res}_{z=w}\Omega=[F(w,y)-F(w,x)]\,dw .
$$
At fixed generic $w$ the other poles are $x,y$ with the displayed opposite prefactors, and the form is regular at infinity for finite $y$. For empty $B$ the kernel becomes $1/(z-x)$ and infinity contributes $-N(w)$, so replace $F(w,y)$ by $N(w)$.

The substitution $t=1-w$ gives $dw=-dt$, hence $F(w,z)\,dw$ has residue $-R(1-z)$ at $w=z$. Its residues at $0,1$ are $-1,1$ and at infinity $R(1-z)$. Consequently the next residues at $x,y,\infty$ for finite $y$ are $R(1-x),-R(1-y),R(1-y)-R(1-x)$, with cancellation at $0,1$. For empty $B$ only $R(1-x),-R(1-x)$ remain. These arguments already use the cyclically ordered pairs $(b,x),(b,y)$ since $\langle d I\rangle\langle a Z\rangle/(\langle d a\rangle\langle I Z\rangle)=1-z$. There is no extra Parke–Taylor term in this order. Reversing the pair would use $R(1-z)=-R(z)-2$ instead. This is an integer-span identity for the specified residue order.

Alternatively put the negatives on the adjacent pair $y,x$ (the first is $b$ for empty $B$). The two allowed assignments of the internal negatives give the same kernel with $F(w,z)$ replaced by
$$
 \frac{(z-y)^4(w-x)^4+(w-y)^4(z-x)^4}
 {(x-y)^4w(w-1)(w-z)^4}.
$$
At $z=x,y$ both values equal $1/[w(w-1)]$, so the inner residue vanishes, again by the rational residue theorem including infinity in the empty case. All evaluations use generic distinct slots where needed, with rational limits for empty clusters.

**Scope.** [Symbolic verification](check_box.py) checks the Jacobians, the literal contour comparison and both ordered box-triangle reductions with Python 3 and SymPy. The earlier sampling of a different coloring does not prove this calculation. No spanning claim is made for other lower cuts, other orders of composite residues, nontransverse solutions, or the effect of higher poles after integration. Four-dimensional identities alone do not show the cancellation of regulator-dependent terms after subtraction. See also the example surrounding [(4.19)](https://arxiv.org/pdf/2602.02783#page=28). The general adjacent-helicity hard-function question remains open.

## 4. Six-point finite singlet cuts and the five symbol combinations

Fix the normalizations and the **decorated** planar cuts of [Carrôlo et al., arXiv:2602.02783v2](https://arxiv.org/pdf/2602.02783v2), abbreviated C below. In particular use (5.9), (5.10), (5.12), (5.13), including the signs of their trace numerators. We use C's prescriptive identifications as input. This section concerns the six-point symbols in these conventions. It supplies neither a spanning theorem at other multiplicities nor a comparison of independently normalized double-box contours.

Write $T_m=\sum_{a=0}^{m-1}\tau^a$ for relabeling every external leg by $i\mapsto i+1$ modulo six. In the [v2 ancillary files](https://arxiv.org/src/2602.02783v2/anc/README.txt) write $A,B,F,D$ for the files with the common prefix and suffix stripped, respectively $mmpppp,mpmppp,mpmpppNf1,mppmpp$. A subscript $j$ means the symbol **paired with** $R[j]$ in the first list or with $Rf[j]$ for $F$. In particular $F_2,F_3$ are the first and second columns. The prefactors are normalized to the Parke–Taylor factor in their own helicity sector. The symbol columns are pure functions, so we extract the columns without multiplying them by those auxiliary helicity prefactors.

| Source symbols | Seed cuts with their relative signs | Copies |
|---|---|---:|
| $T_3D_{12}$ | $K_{2356}$ | 3 |
| $T_6(B_{11}+B_{13})$ | $P_{245}+P_{254}+P_{256}+P_{265}$ | 24 |
| $T_6 B_{12}$ | $P_{246}+P_{264}$ | 12 |
| $T_6(B_2-F_2)$ | $D\!P_{24}+\widetilde{D\!P}_{24}+H_{42}$ | 18 |
| $T_3(B_3-F_3)$ | $D\!P_{25}+\widetilde{D\!P}_{25}+H_{25}+H_{52}$ | 12 |

Here $K,P,D\!P,H$ are the kissing-box, penta-box, double-pentagon and hexa-box of C. The following argument establishes the table directly in those labels, avoiding any dependence on the older integral numbers.

* C (6.9) pairs the kissing-box prefactor with $+K_{2356}$. The two remaining legs are opposite singletons $1,4$. Their unordered pair determines the two boxes and a half-turn exchanges them. This gives three placements.
* C (4.14) and (6.5) give **two** distinct penta-boxes for each of the three prefactors $245,246,256$, with the same sign. The distinguished leg $j$ sits next to the internal white vertex. Both exterior intervals abutting $j$ must contain a black-vertex leg. For $j=2$ the other two marked legs must therefore be chosen from $4,5,6$. Their two orders distinguish the two cuts even when their prefactors coincide. Taking all six $j$ enumerates each ordered marking once. The intervals away from the distinguished vertex have sizes $(1,0,2),(1,1,1),(2,0,1)$ in cyclic order for the three increasing seeds. In particular the middle group has twelve placements.
* For a soft rung, C (6.5) gives $g_{2i}$ multiplying the one-loop prefactor, while (6.16) gives $g_{2i}-D\!P_{2i}-\widetilde{D\!P}_{2i}-H_{2i}-H_{i2}$ multiplying its one-flavor counterpart. The two prefactors are different. It is their **coefficient functions** that are subtracted. The missing terms are precisely the planar soft-rung attachments in the large-color argument below C (6.15). Thus the difference restores them all with plus signs. The tilde denotes reflection $a\mapsto 2+i-a$. For the two white box legs, the six unordered distance-two pairs and three opposite pairs exhaust the nonadjacent choices. For each pair two double-pentagon routings attach the rung on opposite sides. The hexa-box instead picks an ordered interval, with numerator containing its invariant mass squared in C (5.13). For $24$ the interval contains just leg 3 so $H_{24}=0$, leaving $H_{42}$. For $25$ both intervals have two legs. A half-turn exchanges the ends of an opposite pair, permuting the summands. Rotating that whole packet six times would count it twice.

**Change to adjacent helicities.** Use the planar MHV on-shell-function convention of C §4.1 and [Bourjaily et al., Tables I, III and IV](https://arxiv.org/pdf/1911.09106v3). In the orientation where the supersymmetric planar MHV cut equals the positive Parke–Taylor factor, the source integrals above have the positive relative coefficients specified by C. The helicity-independent residue orientation is held fixed when the external gluons change. On a given cut the four supersymmetric index flows obey identical incidence equations. A unique solution forces all four to use the same edges, and the gluon component equals the supersymmetric component. Thus in this normalization each of the listed cuts has coefficient $+\mathrm{PT}_{6,12}$ in the adjacent sector. The numerical spinors of the old Module 6 alone do not establish this sign convention.

The accompanying script checks uniqueness directly. An arrow points toward the negative end of each edge. Its required incoming count at each vertex is two for black or one for white, less the number of external negatives. For $K$ the cycles $01230,04560$ share vertex zero with black set $0,2,5$. For $P$ take the cycle $01234560$ and edge $36$, black vertices $1,3,5$, and exterior word $0,1^a,2,3^c,4,5^b$ or its reverse, using the three interval triples $(a,c,b)$ above. Exponents denote repetitions. Each soft contour reduces to the alternating box with word $0,1^a,2,3^b$ for $(a,b)=(1,3),(2,2)$, by C §5.2. Enumerating the two directions on each edge gives one assignment in each case. Consequently the five rows give the signed sum of **these 69 decorated terms**, stripped of their common adjacent tree. This use of the source cut normalization does not determine an overall contour factor in another prescription.

## 5. Exact projected-symbol test

Run `verify_singlets.py` with Python 3, passing the [v2 source archive](https://arxiv.org/src/2602.02783v2) or its unpacked `anc` directory. Without an argument it checks the counts and flows. The other seven columns are $A_1=f_0$ and $A_{2\ldots7}$, corresponding in order to $561,341,461,351,361,451$ for the double-boxes in C (6.4).

We replace fitted permutations of the 137 letters by direct evaluations of their logarithmic differentials. At a regular twistor point $Z$ in the ancillary parametrization, $L_v(W)=(\partial_v W)/W$ on the argument of a logarithm is additive under products and vanishes on constants. Hence each $L_{v_1}\otimes\cdots\otimes L_{v_4}$ is a linear test on symbols. For $\tau^a$ evaluate with both $Z$ and all directions cyclically relabeled. The script uses dual numbers modulo $1000003$, evaluating the two triangle square roots with the same deterministic choice for equal radicands. Cyclic relabeling either exchanges these roots or leaves them fixed. Nonzero denominators, letter values and roots ensure that differentiation and reduction are defined. In particular such a point and the chosen roots lift to characteristic zero by simple-root lifting. Any rational dependence can be cleared to a primitive integer relation, which survives as a nontrivial relation modulo this prime.

The resulting 23 by 12 matrix has rank **12**, with first row
$$
(647577,818185,941181,583549,962274,891592,804940,845529,980809,350139,68712,676474).
$$
Thus the sum of the five rows of the table has nonzero symbol outside the rational span of $f_0$ and the six double-box symbols. This is a statement about grouped symbols over the rationals. It supplies no independence claim for the 69 individual integrals. The earlier word and letter totals obtained using numerical recognition of the cyclic action are unnecessary and are withdrawn as exact claims.
