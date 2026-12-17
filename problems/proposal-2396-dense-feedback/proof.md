# Full Lie rank for two feedback signals in a complete resistor network

[Qingyun Qian](https://github.com/QingyunQian) · The Hong Kong University of Science and Technology (Guangzhou)

**Theorem.** In the network of [Zhang and Cui, Physics Commons proposal #2396](https://github.com/OpenRSI-Foundation/physics-commons/issues/2396), for every $n\ge2$ the two Euclidean voltage gradients and their iterated Lie brackets have rank
$$
                   2n+\binom n2-1
$$
outside a proper algebraic subset of the positive conductance orthant. Their values span $g^\perp$. Every common smooth first integral is locally a function of $\|g\|^2/2$ at such points.

The proof uses two successive small parameters. The [weak-link reduction of Zhang and Cui](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/39ccba78262187d5048ec045a7d79797dba035ec/feedback/limit.md) separates the two observed nodes from the hidden nodes. The key additional step is a second rescaling near equal output voltages. It gives affine vector fields on three variables per hidden node. The first apparent motion of the remaining conductances can be removed by a quadratic change of coordinates. At the next order a cubic incompatibility forces every remaining direction, including the conductance between each pair of hidden nodes.

## 1. Separate the two outputs

There are two terminals at voltages $1,0$. Each free node is linked to both terminals and every other free node. Its voltage solves Kirchhoff's equation. Write $g$ for the individual edge conductances, counting each edge once, and $X,Y$ for the gradients of the first two voltages. Use $[U,V]=DV\,U-DU\,V$. Degree-zero homogeneity means the fields and all their brackets annihilate $M=\|g\|^2/2$. The fields are rational with no poles on the positive orthant. One full-rank witness per size suffices.

Write $m$ for the number of edges. The isolated two-node core is covered by the proposers' [finite rank certificate](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/39ccba78262187d5048ec045a7d79797dba035ec/feedback/certificates.md) and [witness list](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/39ccba78262187d5048ec045a7d79797dba035ec/feedback/witnesses.json). We prove that case directly in §7, so no finite rank computation is required.

Take $h=n-2\ge1$ hidden nodes. Keep the five core edges at conductances $b$, and use $\epsilon w$ for all remaining edges. In $w$ write $a_i,b'_i,c_i,d_i$ for links from hidden node $i$ to the high terminal, low terminal, first output and second output, and $l_{ij}$ for hidden links. There are $4h+\binom h2$ such variables. Use an auxiliary core with no direct output link and the two terminal conductances at each output summing to one. Its isolated voltages will be
$$
 v=\tfrac12,\qquad u=v+\rho\delta,\qquad \rho=1/\sqrt 2
$$
for small positive $\delta$. Put
$$
 S=\operatorname{diag}(a+b'+c+d)+L(l),\qquad
 z=(1-v)a-vb'+(u-v)d ,
$$
where $L$ is the hidden weighted Laplacian. The hidden voltages with the outputs held fixed are $v{\bf1}+S^{-1}z$. Eliminate the hidden variables first with the actual output voltages. Their currents into the outputs are linear-affine in those voltages, multiplied by $\epsilon$. Hence for the two readouts one has the analytic expansion
$$
 x_i=x_i^0(b)+\epsilon f_i(b,w)+O(\epsilon^2).
$$
This holds near the auxiliary core and invertible $S$, including derivatives, by inverting the perturbed two-by-two system. At the auxiliary core the isolated grounded matrix is the identity, giving
$$
 f_1=c^TS^{-1}z,\qquad f_2=d^T(S^{-1}z-\rho\delta{\bf1}).
 \tag{1}
$$
The transformed original fields multiplied by $\epsilon$ have the form
$$
 U_i=(\epsilon \nabla_b x_i^0+O(\epsilon^2),\ \nabla_w f_i+O(\epsilon)).
 \tag{2}
$$

**Reduction.** It suffices that the **derived Lie algebra** of the two fast fields $\nabla_w f_1,\nabla_w f_2$ have full evaluation rank in $w$ at one point for the auxiliary core. Here this algebra is the real linear span of Lie words of length at least two.

Indeed, choose a finite set of such bracket words forming a basis in $w$. In (2) the same words have horizontal component $O(\epsilon^2)$ because the order-$\epsilon$ coefficient of each generator is independent of $w$. This persists inductively. At order zero their vertical components are the fast brackets with $b$ frozen. Their vertical matrix therefore remains invertible in a neighborhood. Perturb $b$ to a positive point of full isolated-core rank, possible by genericity for two nodes. Perturb zero entries of $w$ to be positive as well. Our witness will have only nonnegative entries.

Subtract from each $U_i$ the smooth linear combination of the chosen words cancelling its entire vertical component, and divide by $\epsilon$. These horizontal fields are $(\nabla_b x_i^0+O(\epsilon),0)$ with convergence of all fixed jets. All their bracket values are in the span of original bracket values by the product rule for brackets with smooth coefficients. Thus four independent core directions persist for small positive $\epsilon$. Together with the invertible vertical matrix they give $4+4h+\binom h2=m-1$ directions. This explains why full rank of the **derived** fast algebra is useful.

## 2. A second rescaling

Use orthonormal terminal coordinates $s=(a+b')/\sqrt2,\ \tau=(a-b')/\sqrt2$. Put
$$
 c=\delta C,\quad d=\delta D,\quad \tau=\delta t,\quad
 x=(C,D,t),\quad p=(s,l),\quad
 S_0(p)=\sqrt2\operatorname{diag}(s)+L(l),\quad E=\operatorname{diag}(C+D).
$$
Here $x$ denotes the new fast coordinates only. For $W=C,D$ let $\eta_C=0,\eta_D=1$. Equation (1) divided by $\rho\delta^2$ becomes
$$
 P_W=W^T(S_0(p)+\delta E)^{-1}(t+\delta D)-\eta_W{\bf1}^TD.
$$
Consequently the pushforwards of the fast gradients divided by $\rho$ are exactly
$$
                    \dot x=\nabla_x P_W,\qquad
                    \dot p=\delta^2\nabla_p P_W.              \tag{3}
$$
Fix $p_0$ with $l=0$ and distinct positive $s_i$. Thus $\Lambda=S_0(p_0)^{-1}$ is diagonal with distinct positive entries $\lambda_i$. At $p_0$ the first two coefficients in $\delta$ are
$$
 P_W^0=W^T\Lambda t-\eta_W{\bf1}^TD,\qquad
 P_W^1=W^T\Lambda D-W^T\Lambda E\Lambda t.                      \tag{4}
$$
For $p$ derivatives in these expressions replace $\Lambda$ by $S_0(p)^{-1}$ before differentiating.

The leading $x$ fields are
$$
 A=\sum_i\lambda_i a_i^*,\qquad B=\sum_i\lambda_i b_i^*-\sum_i\partial_{D_i},
\quad
 a_i^*=t_i\partial_{C_i}+C_i\partial_{t_i},\qquad
 b_i^*=t_i\partial_{D_i}+D_i\partial_{t_i}.
 \tag{5}
$$
Their derived algebra contains all translations and each $a_i^*,b_i^*$. In fact $\operatorname{ad}_A^{2k}B=\sum_i\lambda_i^{2k+1} b_i^*$ for $k\ge1$. The shift commutes with $A$ and on each triple $[a_i^*,b_i^*]=C_i\partial_{D_i}-D_i\partial_{C_i}$, whose bracket with $a_i^*$ on the left gives $b_i^*$. Vandermonde separation gives each $b_i^*$. Bracketing with $A$ and then $b_i^*$ gives the rotations and each $a_i^*$ up to nonzero factors. The sum of the $D$ translations is now in the generated algebra by (5). Its brackets with individual $b_i^*$ give individual $t$ translations in the derived algebra, and then both other translations per triple.

## 3. Removing the quadratic term

For a covector on the $p$ coordinates write $q$ for its Euclidean representative. The derivative
$$
 K=\partial_q S_0(p_0)^{-1}=-\Lambda S_0(q)\Lambda
$$
ranges bijectively over all symmetric matrices. Off-diagonal entries determine all links, after which the diagonal determines $s$. Choose symmetric $H,G$ linearly in $q$ satisfying
$$
                  H\Lambda+\Lambda G=K,\qquad H{\bf1}=0.       \tag{6}
$$
For $i\ne j$ put $H_{ij}=G_{ij}=K_{ij}/(\lambda_i+\lambda_j)$. Fix the diagonal of $H$ by the zero row sums and take $G_{ii}=K_{ii}/\lambda_i-H_{ii}$. Define a vector-valued quadratic $F$ by
$$
 q^TF(x)=\tfrac12(C^THC+D^THD+t^TGt).
$$
For either leading field in (5), differentiating $q^TF$ gives $W^TKt$, including for $B$ since $H{\bf1}=0$. Hence $DF\,\nabla_x P_W^0=\nabla_p P_W^0$ at $p_0$.

Use the invertible change
$$
                 p=p_0+\delta^2 F(x)+\delta^3 y
$$
for each $\delta>0$. In (3) the new $y$ component is $\delta^{-1}(\nabla_p P_W-DF\,\nabla_x P_W)$. Its numerator vanishes at order zero, and $p-p_0$ starts at order two. The transformed fields thus extend analytically to $\delta=0$. Their limits are
$$
 (A,R_C(x)),\quad (B,R_D(x)),\qquad
 R_W=\nabla_p P_W^1-DF\,\nabla_x P_W^1                          \tag{7}
$$
at $p_0$. The vertical polynomials have degree at most three and are independent of $y$. With $V=C+D$, the cubic part of $q^T R_W$ is
$$
       T_W=W^T\Lambda\{\operatorname{diag}(HV)-GE-EH\}\Lambda t .
       \tag{8}
$$
Indeed $\partial_q(-W^T\Lambda E\Lambda t)=-W^T(KE\Lambda+\Lambda EK)t$. Subtracting the derivative of the same cubic along $(HC,HD,Gt)$ adds
$W^T(H\Lambda E\Lambda+\Lambda\operatorname{diag}(HV)\Lambda+\Lambda E\Lambda G)t$.
Use (6) and its transpose in the first two negative terms to obtain (8).

## 4. What a missing direction would imply

Let $\mathfrak d$ be the derived Lie algebra of (7). All fields in the generated algebra have affine $x$ components and $y$ components polynomial of degree at most three in $x$ alone. This follows by the bracket rule. Projection to $x$ is a Lie homomorphism. By §2 choose in $\mathfrak d$ lifts $L_j=(\partial_{x_j},r_j(x))$ of every coordinate translation.

Suppose the evaluation of $\mathfrak d$ at $(0,0)$ is deficient. Since projection is onto, there is a nonzero covector $q$ on the $y$ space annihilating the vertical intersection of this evaluation. For any globally vertical field $(0,r(x))\in\mathfrak d$, successive brackets with the $L_j$ give all partial derivatives of $r$. Hence $q^Tr$ has every Taylor coefficient zero at the origin and vanishes identically. Applying this to $[L_i,L_j]$ yields a polynomial $f$ of degree at most four with
$$
                   \partial_{x_j} f=q^T r_j .
$$
One can integrate the closed polynomial one-form on straight lines from zero.

For either generator $(U,R_W)$ of (7), subtract $\sum_k (\partial_{x_j} U_k)L_k$ from $[L_j,(U,R_W)]$. These coefficients are constants since $U$ is affine. The result is vertical and belongs to $\mathfrak d$, which is an ideal. Pairing with $q$ now gives
$$
                 \partial_{x_j}(q^T R_W-U f)=0 .
$$
Thus both expressions in parentheses are constant.

Write $B_0=\sum_i\lambda_i b_i^*$ for the linear part of $B$. The degree-four part $f_4$ is killed by $A,B_0$. The same Vandermonde argument as in §2 without the shift shows $a_i^* f_4=0$ for each $i$. Every such polynomial is even in $t_i$. Indeed on the variables $C_i+t_i,C_i-t_i$ the two weights are $+1,-1$, so only equal powers occur. In particular the translation part of $B$ acting on $f_4$ is even under $t\mapsto-t$.

Both cubics (8) are odd under $t\mapsto-t$. Both linear fields $A,B_0$ reverse this parity. Taking the odd part at degree three therefore yields a homogeneous cubic $P$ even in $t$ (the even part of $f_3$) satisfying
$$
                      A P=T_C,\qquad B_0P=T_D .                  \tag{9}
$$
This step removes a possible quartic contribution from the translation in (5).

## 5. The cubic obstruction

The two linear fields preserve the degree in each triple $(C_i,D_i,t_i)$. We show (9) forces $q=0$.

**One triple.** Retain degree three in triple $i$ alone. Put $(c,d,t)=(C_i,D_i,t_i)$ locally. From (8) the right sides are $-\lambda_i^2 G_{ii}(c,d)(c+d)t$, as the two $H_{ii}$ terms cancel. The cubic has the form $p_3(c,d)+t^2(\alpha c+\beta d)$. The $t^3$ coefficients in (9) force $\alpha=\beta=0$. The two required derivatives of $p_3$ are now $-\lambda_i G_{ii}c(c+d)$ and $-\lambda_i G_{ii}d(c+d)$. Their mixed derivatives agree only if $G_{ii}=0$.

**Two triples.** Fix $i\ne j$ and suppose $H_{ij}=G_{ij}\ne0$. Keep multidegree two at $i$ and one at $j$ with zero elsewhere. Set $\lambda=\lambda_i$, $\mu=\lambda_j$ and continue to write $c,d,t$ for triple $i$. Divide this piece of $P$ by $H_{ij}$ and write it as
$$
            p(c,d,t)C_j+q_1(c,d,t)D_j+r(c,d,t)t_j
$$
with quadratic coefficients. Here $p,q_1$ are even in $t$ and $r$ is odd. Denote $a=t\partial_c+c\partial_t$ and $b=t\partial_d+d\partial_t$.

For either $W$, the selected part of $T_W/H_{ij}$ is
$$
 \lambda^2 W_i(C_j+D_j)t
 -\lambda\mu W_j(c+d)t
 -\lambda\mu W_i(c+d)t_j .
$$
Thus the $D_j$ coefficient of the first equation and the $C_j$ coefficient of the second give
$$
                  a q_1=\lambda c t,\qquad b p=\lambda d t .
$$
Neither $p$ nor $q_1$ has a $cd$ term. In particular $ap$ has no $dt$ term and $bq_1$ has no $ct$ term. The complementary coefficients give
$$
 \lambda a p+\mu r=\lambda^2ct-\lambda\mu(c+d)t,\qquad
 \lambda b q_1+\mu r=\lambda^2dt-\lambda\mu(c+d)t .
$$
As $r$ is odd, these two comparisons force $r=-\lambda(c+d)t$. Finally the $t_j$ coefficient of the first equation requires
$$
                    \lambda a r+\mu p=-\lambda\mu c(c+d).
$$
Its $cd$ coefficient gives $-\lambda^2=-\lambda\mu$, impossible since the entries are positive and distinct. Thus every off-diagonal entry of $H,G$ is zero.

Now $H{\bf1}=0$ implies $H=0$, and the one-triple calculation gives $G=0$. By (6), $K=0$, hence $q=0$, contradicting §4. This proves full derived rank of the limit, including when $h=1$ where the two-triple test is unnecessary.

## 6. Return to the positive network

Choose finitely many derived words with a nonzero determinant at $(x,y)=(0,0)$ in (7). Convergence of the fixed jets in §3 preserves that determinant for sufficiently small positive $\delta$ in the rescaled coordinates. For fixed such $\delta$ the changes in §§2–3 are invertible, and constant rescalings of generators preserve the derived span. The stated origin maps back to $a=b'=s/\sqrt2>0$ and $c=d=l=0$, with $S$ invertible. This is exactly the nonnegative auxiliary witness required in §1. Apply that reduction, fixing $\delta$ before taking $\epsilon$ small. The perturbations there give bona fide strictly positive conductances. No assertion about a uniform size of the perturbations or a single bracket chain is needed.

## 7. A direct proof for the two-node core

Write $s_i=(a_i+b_i)/\sqrt2,\ t_i=(a_i-b_i)/\sqrt2$ and let $k$ be the output link conductance. The centered voltages are $w/\sqrt2$ with
$$
 w=K^{-1}t,\qquad K=\sqrt2\operatorname{diag}(s)+
 k\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.
$$
This coordinate change is orthogonal. Take the linear combinations of the two gradients of $w$ with coefficients in the rows of $K$. From $K\,dw=dt-(dK)w$ one obtains fields
$$
 F_1=\partial_{t_1}-\sqrt2 w_1\partial_{s_1}-(w_1-w_2)\partial_k,
 \qquad
 F_2=\partial_{t_2}-\sqrt2 w_2\partial_{s_2}+(w_1-w_2)\partial_k .
$$
Their bracket values are in the original evaluation span by the product rule.

At $k=0,t=0$, take distinct positive $\lambda_i=(\sqrt2s_i)^{-1}$. Then the two fields are the $t$ translations and $[F_1,F_2]=(\lambda_1-\lambda_2)\partial_k$ at this point. The $s_2$ component of $\operatorname{ad}_{F_1}^3 F_2$ is $-\sqrt2 F_1^3 w_2$ since $F_1s_2=0$. Along the $F_1$ flow from this point at time $\xi$, we have $t=(\xi,0)$, $k=-\lambda_1\xi^2/2+O(\xi^3)$ and
$$
             w_2=\xi k/\det K=-\tfrac12\lambda_1^2\lambda_2\xi^3+O(\xi^4).
$$
Thus the fourth direction has nonzero $s_2$ component. Rank four persists at positive $k$ by continuity. This proves the core assertion independently of the finite checks.

Finally each original bracket field annihilates mass. The nonzero rational minor proved above yields generic rank $m-1$ for every size. A smooth common first integral is annihilated by all brackets. Its differential therefore vanishes along each mass level near any full-rank point. Since mass is a submersion there, the integral is locally a smooth function of mass. This proves the claim.

## 8. Extension to arbitrary links within the hidden set

**Corollary.** Keep the five core edges, and join every hidden node to both terminals and both outputs. Allow any fixed subset of the hidden-to-hidden links, including none. Train exactly the retained edges with equal mobility. The generic rank is again the number of trainable edges minus one.

Use $l$ only for the selected edges, omitting all other coordinates from the outset. The weak-link formulas, the diagonal base point and the affine fields (5) are unchanged. In §3 the map $q\mapsto K$ is now injective into the symmetric matrices. Each retained link can still be read off from an off-diagonal entry and the terminal sums from the diagonal. Surjectivity is unnecessary. The construction (6) works for every matrix in the image and (8) holds on pairing with each retained covector. Sections 4–5 force $K=0$ and thus $q=0$ by injectivity. The perturbation of §6 uses only retained edges. This proves the corollary with $4h$ plus the number of retained hidden links in place of the earlier fast dimension. Deleting a coordinate changes the gradient system, so this argument explicitly performs the rescaling in the smaller edge space.
