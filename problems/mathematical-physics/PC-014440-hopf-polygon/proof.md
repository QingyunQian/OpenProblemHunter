# A single Hopf quotient for the marked polygon

**Answer.** Yes. A space with explicit equations and a polar quotient at its boundary suffices. The Hamiltonians on it are just
$$
                         J=t,\qquad H=y .
$$
The vertical coordinate $y$ is **not** the polygon action. Allowing those two coordinates to differ is important at every pinch.

I give the construction in detail. It uses neither the abstract semitoric existence theorem nor gluing of independently chosen focus and elliptic systems. There is one global set of constraints, a global two-form to restrict and descend, and an explicit collapse rule. The local coordinates below verify smoothness of this quotient. As usual a closed form for the Hamiltonians does not imply an algebraic presentation of the manifold. Smooth cutoffs in the equations can all use $B(s)=e^{-1/s}$ for $s>0$, zero otherwise, and $B(s)/(B(s)+B(1-s))$ as a step.

## 1. Input and parameter choices

Take upward cuts, by changing representatives if necessary. Write the vertical sections of the polygon as $[l(t),u(t)]$. Properness of $J$ corresponds to compact sections over compact $t$ intervals. The ordinary Delzant condition holds on the lower boundary and away from cuts. At a wall $t=T$ of total pinch multiplicity $k$ the upper boundary becomes smooth affine or Delzant after **adding** $k(t-T)_+$ locally to its ordinate. This is the fake or hidden condition in unfolded coordinates. The convention is that a unit positive shear adds $t$ to the second coordinate. See [Le Floch and Palmer, Definitions 2.7–2.8](https://arxiv.org/pdf/1810.06915) for the simple convention and [Palmer, Pelayo and Tang](https://arxiv.org/pdf/1909.03501) for wall indices and multiple pinches. With multiple values on one vertical line, the all-up convention means zero shear discontinuity below the lowest mark, increasing by each multiplicity as one moves up. An admissible representative has exactly the indicated smooth or unimodular boundary after undoing the accumulated shear.

List individual pinches $j$, repeating a mark $(T_j,h_j)$ according to its multiplicity. Here $h_j$ is the polygon ordinate, including the lower intercept. Choose disjoint small open intervals about the distinct $T$'s, strictly interior to the horizontal range. Within one interval choose the same nonnegative smooth bump $a(t)$ for all $k$ pinches there, identically $a>0$ near $T$, zero off that interval. Use $a_j(t)$ for this function and set
$$
 d_j(t)=\frac{\sqrt{(t-T_j)^2+a_j(t)^2}-|t-T_j|}{2}.
$$
Write $m$ for the multiplicity of the particular mark, $b$ for the number of individual pinches strictly below it on that wall. Define its **Hamiltonian** height and a step
$$
 Y_j=h_j-\frac{ba}{2}-\frac{ma}{2\pi},\qquad R_j(y)=R(y-Y_j).
$$
$R$ increases from 0 to 1 in a small strip about zero, with $R(0)=1/2$ and $R'(0)>0$. Different mark heights have disjoint strips on the same wall. Choose distinct angular offsets $\theta_j$ modulo $2\pi$ at each repeated mark. The band for $(t,y)$ is
$$
                 l(t)\le y\le u(t)-\sum_j d_j(t). \tag{1}
$$

All strips are strictly inside this band throughout their bump supports. For explicit choices let $g$ be the least vertical separation of consecutive distinct marks and endpoints at $T$. Shrink the interval until both endpoints vary by less than $g/8$, take $a=g/[32(k+1)]$, and use step half-width $g/8$. This works since $0\le d_j\le a/2$. Disjointness of different horizontal intervals makes the choices independent. Unmarked polygons use no factors.

## 2. Global equations

Start with the closed band (1), two angles $\theta,\psi$ of period $2\pi$, and a complex pair $(p_j,q_j)$ per pinch. Impose
$$
 \begin{split}
 (|p_j|^2-|q_j|^2)/2 &= t-T_j=:s_j,\\
 p_jq_j&=Z_j=a_j(t)\left[1-R_j(y)+R_j(y)e^{i(\theta-\theta_j)}\right] .
 \end{split} \tag{2}
$$
Divide by the product of circles
$$
 (p_j,q_j)\mapsto(e^{i\beta_j}p_j,e^{-i\beta_j}q_j),\qquad
 \psi\mapsto\psi-\sum_j\beta_j .
$$
Use the restriction and descent of
$$
 \omega= dt\wedge d\psi+dy\wedge d\theta+
       \sum_j(\omega_{\mathbb C}(p_j)+\omega_{\mathbb C}(q_j)),\qquad
 \omega_{\mathbb C}(z)=d\Re z\wedge d\Im z . \tag{3}
$$
Contraction with each circle generator is minus the differential of the corresponding real constraint, so descent is literal. The residual rotation of $\psi$ has moment $t$, with $\iota_{X_f}\omega=-df$.

Here is the remaining equivalence relation on boundary points. In a boundary collar use the angular frames in §4. In its two local action coordinates $A$ and dual angles $\varphi$, collapse at a facet the circle $\varphi\mapsto\varphi+\beta n$ for the primitive inward normal $n$ in action space. At a vertex collapse both incident circles. Give the quotient its polar smooth structure specified in §4. This completes the definition of the manifold.

If the convention admits infinitely many locally finite marks on an unbounded polygon, (2) has a direct locally finite meaning. Off a bump support its pair has just one nonzero entry, of modulus $\sqrt{2|s_j|}$. Use representatives in which all but finitely many of those entries are positive real and the group of finite-support angle changes. Over any bounded $t$ interval eliminate all inactive factors by setting the nonzero entry positive real and transferring its phase to $\psi$ by the prescribed circle action. Only finitely many pairs remain because critical walls are locally finite for a proper semitoric system. The discarded real entries contribute zero to (3). These finite-coordinate descriptions define the topology and smooth structure, independently of retaining extra inactive factors. The same prescription handles locally finite facets. For the usual finite data no such convention is needed.

## 3. The interior and its pinches

Away from a zero pair, one nonzero coordinate of each pair may be made positive real. Equations (2) then determine both entries smoothly, since
$$
 |p_j|^2=r_j+s_j,\quad |q_j|^2=r_j-s_j,\qquad
 r_j=\sqrt{s_j^2+|Z_j|^2}.
$$
At most one pair can vanish at a point. This requires $t=T_j$, $y=Y_j$, $\theta=\theta_j+\pi$. The angle adjustment on $\psi$ makes the full quotient free even there. At all other points the reduced form on a fixed $t$ slice modulo the remaining circle is
$$
 \left(1+\sum_j
 \frac{a_j(t)^2R_j'(y)R_j(y)[1-\cos(\theta-\theta_j)]}{2r_j}\right)
 dy\wedge d\theta . \tag{4}
$$
Indeed a Hopf pair contributes $d\Re Z_j\wedge d\Im Z_j/(2r_j)$ at fixed $t$, by differentiating its polar primitive in either gauge. The displayed Jacobian is nonnegative. Thus (3) is symplectic there. In these coordinates $t,y$ have independent differentials and commute.

At a zero pair first fix the other pairs and then fix $\psi=0$ using the exceptional circle. The map $(y,\theta)\mapsto Z_j$ at fixed $t$ is locally invertible by its positive Jacobian at the zero. Hence $p_j,q_j$ themselves are smooth coordinates using (2) to recover $t,y,\theta$. The differentials of all three recovered functions vanish at the center. There (3) is exactly the standard symplectic form of the exceptional pair. The quadratic parts of $J-T_j,H-Y_j$ are
$$
 (|p_j|^2-|q_j|^2)/2,\qquad c\,\Re(p_jq_j),\qquad c\ne0 .
$$
The bump is constant near the wall and at the zero the $y$ and $\theta$ derivatives of $Z_j$ point respectively along the real and imaginary axes. These are the focus-focus quadratics. For example the first flow rotates the two variables oppositely, while the second on $(p_j,\bar q_j)$ has real opposite eigenvalues, so a generic real combination has the four distinct eigenvalues $\pm\lambda\pm i\mu$ with both parts nonzero. There are exactly $m$ such centers in the fiber of a multiplicity-$m$ mark. The fiber is connected, being a circle family over $\theta$ with the remaining circle collapsed at the indicated angles.

## 4. Boundary frames, smooth quotient and ellipticity

Use the remaining angle $\psi$ after making one entry per pair real as above. At the bottom all active steps vanish and the products are real. The form is
$dt\wedge d\psi+dy\wedge d\theta$. Near a vertical end facet all bumps vanish, so the same statement holds. At the top each active product equals $a_j(t)e^{i(\theta-\theta_j)}$. For $s_j>0$ use $p_j$ real and for $s_j<0$ use $q_j$ real. The angular primitive of that pair is then $d_j(t)\,d\theta$. Thus the boundary coordinates
$$
 A=(t,y+\textstyle\sum d_j),\quad \varphi=(\psi,\theta)
$$
at the top straighten the form to $\sum dA_i\wedge d\varphi_i$ away from a wall. Across the wall use $q_j$ real on **both** sides for its active pairs, possible since $a_j>0$ there. Their primitive coefficients become $(r_j+s_j)/2$, so the second action coordinate adds $k(t-T)_+$. It is smooth and the boundary now has exactly the unfolded condition of §1. Overlaps differ by an integral shear with the dual change of angular frame, up to constant angle translations. This also proves that the facet equivalence relation is independent of choices.

In such a collar take the primitive normal as the first row of a unimodular matrix, using both incident primitive normals at a genuine vertex. Transform actions by this matrix and translate so that the defining affine functions are $r_i\ge0$. Transform angles by the inverse transpose. For each vanishing facet coordinate replace $(r_i,\varphi'_i)$ by
$$
                   \sqrt{2r_i}\exp(i\varphi'_i).
$$
This gives the promised quotient coordinates. Their standard area form is $dr_i\wedge d\varphi'_i$. Changing the unimodular complement multiplies a collapsing polar coordinate by a smooth unit phase in the noncollapsing angle and changes the other action by an integral multiple of $r_i$. Thus the smooth structure and symplectic form are well-defined. In these coordinates $t,y$ are smooth functions of the actions with invertible derivative in action variables, because $y=A_2$ minus a smooth function of $t$. The only new singularities are nondegenerate elliptic blocks. An unfolded fake corner is an ordinary edge point.

The polar descriptions separate boundary points, and the interior free quotient is Hausdorff. More explicitly, above a compact horizontal interval the equivalence relation is closed on a compact parameter space: facet circles vary in the given smooth frames and are contained in the full collapsed torus at each vertex. The pair moduli are bounded by (2). Hence $J$ is proper including in the noncompact case. The interior regular locus is connected by the circle and band description, and its closure is the whole manifold. The remaining circle has period exactly $2\pi$ on an open set, so is effective.

## 5. Verification of the marked polygon

For $t$ off the walls the above choice of a real coordinate works on the entire vertical cylinder. The second action with the bottom normalization is
$$
 I(t,y)=y+\sum_j\frac1{2\pi}
 \int_0^{2\pi}
 \frac{\Im(\bar Z_j\,\partial_\theta Z_j)}
 {2(r_j+|s_j|)}\,d\theta . \tag{5}
$$
This integral verifies the invariant. It is **not** used to define either Hamiltonian or the space. To see that it is an action, lift the loop at fixed $t,y,\psi$ winding once in $\theta$ in the real-entry gauge. The restricted polar primitive is $t\,d\psi+y\,d\theta+\sum (r_j-|s_j|)d\arg Z_j/2$, whose loop integral divided by $2\pi$ is (5). This cycle and the residual circle are an integral basis of the regular torus. Equation (4) gives strict vertical increase. For a wall and a regular height distinct from the focus heights, each affected loop has nonzero $Z_j$. Passing to the smooth $q_j$ gauge changes (5) on the right by $s_j$ times the winding of $Z_j$. That winding is zero below $Y_j$ and one above it, by the circle in (2). This gives precisely the upward cut shear, including stacked marks. At a focus (5) extends continuously by dominated convergence, since the absolute value of the integrand is bounded by $|\partial_\theta Z_j|/2$ and each exceptional angle is isolated.

At the bottom the integral terms vanish. At the top each is $d_j(t)$, so (1) gives exactly the vertical section $[l(t),u(t)]$. At an individual mark the fully traversed lower steps each contribute $a/2$ and the higher ones zero. For its own steps put $v=\theta-\theta_j$. At $t=T$, $Z_j=a(1+e^{iv})/2$. Except at the zero, $|Z_j|=a|\cos(v/2)|$ and $\partial_v\arg Z_j=1/2$. The action contribution is therefore $a/(2\pi)$. Consequently
$$
             I(T_j,Y_j)=Y_j+ba/2+ma/(2\pi)=h_j .
$$
This proves the whole marked polygon assertion. No Taylor or twisting choice was needed.

## Context and reproducibility

[Earlier explicit families and surgeries](https://arxiv.org/abs/2307.10670) motivate the distinction between an abstract realization and a formula on a prescribed space. The additional construction here is the simultaneous Hopf constraints, the smooth band correction and the exact action-height calibration. The companion answer to PC-14439 concerns additional local data. The proof here is independent of it.

Run [verify.py](verify.py) with standard Python 3. The script checks both gauges, Jacobian signs, an angular integral with a zero, multiple marked heights on one wall and example shear conventions. The proof of smoothness and realizability does not rely on numerical quadrature.
