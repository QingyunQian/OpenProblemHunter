# Analytic periods of the five-point massless-internal tardigrade

I use the propagator cut in momentum space. Projection from two points at infinity gives a **four-nodal quartic**. Its resolved periods can be read at a regular point of a square-root continuation of an explicit gamma series. The Jacobian of the projection fixes the multiplier required for cut matching.

## 1. From invariant data to the quartic

Use complex orthonormal coordinates, $`v^2=v\cdot v`$ without conjugation. Let $`K`$ enter one end vertex and let the three path momenta $`x,y,v=K-x-y`$ change to $`x-p_1,y-p_2,v-p_3`$ after the three insertions. This fixes the fifth cluster by conservation. Input is the Gram matrix of $`K,p_1,p_2,p_3`$ formed from external invariants. Use any factorization into four complex vectors. A common orthogonal frame change contributes determinant squared to the two-loop volume. Choose algebraic roots and paths consistently for cycle labels.

For the scalar form take $`d^4x\wedge d^4y`$ over the product of the six squared momenta in this routing. Each small residue circle is divided by $`2\pi i`$. Take the following ordered equations, obtained by unit differences of denominators and a choice of orientation:


```math
L_i=p_i^2-2p_i\cdot x_i,\quad i=1,2,3,\qquad
 q_1=x^2,\quad q_2=y^2,\quad q_3=v^2,\qquad (x_1,x_2,x_3)=(x,y,v).
```



Homogenize the linear slice by $`h`$, writing $`v=hK-x-y`$ and $`L_i=hp_i^2-2p_i\cdot x_i`$. This vector space has dimension six. Choose null directions


```math
Y\in p_1^\perp\cap p_3^\perp,\qquad Z\in p_2^\perp\cap p_3^\perp.
```


There are two choices for each. Choose nonzero representatives, with $`Y\cdot Z\ne0`$. In the slice take $`(Y,0,0),(0,Z,0)`$ as two basis directions in $`(x,y,h)`$, and a complementary four-space with coordinates $`X=(X_0,X_1,X_2,X_3)`$, $`X_3=h`$. Thus


```math
x=x_0(X)+tY,\qquad y=y_0(X)+sZ .
```


On $`h=1`$ extend the affine coordinates $`X_0,X_1,X_2,t,s`$ off the slice by any affine extensions. Put


```math
J=\left(\det\frac{\partial(L_1,L_2,L_3,X_0,X_1,X_2,t,s)}
                 {\partial(x,y)}\right)^{-1}
```


where the inverse means the reciprocal of the whole determinant. Changing extensions adds linear combinations of the first rows to the others.

Write


```math
q_1=A+\alpha t,\quad q_2=B+\beta s,\quad
 q_3=C+\delta t+\epsilon s+\gamma ts .
```


Here $`A,B,C`$ are quadratics in $`X`$, $`\alpha,\beta,\delta,\epsilon`$ linear and $`\gamma=2Y\cdot Z`$. Form


```math
F=C\alpha\beta-\delta A\beta-\epsilon B\alpha+\gamma AB .
 \tag{1}
```


Indeed the next two residues set $`t=-A/\alpha,\ s=-B/\beta`$, with denominator $`\alpha\beta`$ which cancels that in $`q_3`$ after substitution. The desired form is exactly


```math
\boxed{\quad J\,\operatorname{Res}_{F=0}\frac{\Omega}{F},\qquad
 \Omega=-\iota_{X\cdot\partial_X}(dX_0\wedge dX_1\wedge dX_2\wedge dX_3).\quad} \tag{2}
```


For example solve for $`X_2`$ in $`X_3=1`$ to obtain $`J\,dX_0\wedge dX_1/F_{X_2}`$. External-only numerators multiply (2). This computation is on the generic chart, with no assumption on how a Feynman-parameter model normalizes its volume form.

There is no missing affine surface supported on $`\alpha\beta=0`$ for generic data. For example $`\alpha=0`$ gives $`Y\cdot x=0`$. Together with $`x^2=0`$ and $`p_1\cdot x=p_1^2/2`$ this leaves finitely many translates of the direction $`Y`$ (pass to $`Y^\perp/\langle Y\rangle`$). On each, the two linear conditions on $`y`$ from $`L_2,L_3`$ are independent of $`t`$ and cut out an affine plane. Its $`y^2=0`$ conic is smooth for generic $`K`$ since the restricted quadratic part is nondegenerate and the critical value is generically nonzero. The last equation imposes a further linear constraint on the conic unless $`K-x`$ belongs to the span of $`p_2,p_3`$. Even for a single $`t`$ this exceptional inclusion is absent generically because $`K`$ is free in dimension four. The locus thus has dimension at most one. The other case is symmetric.

## 2. The singularities and an exact certificate

At infinity the projective slice of quadrics contains the six points


```math
(0,Z_\pm,0),\quad (Y_\pm,0,0),\quad
 (U_\pm,-U_\pm,0),\qquad U_\pm^2=0,\quad U_\pm\perp p_1,p_2,
```


with subscripts indicating the two null directions. The first two pairs supply the two projection centers, one from each. The other four project to singular points of (1). For example at the unused $`(0,Z',0)`$ shift the linear representatives $`x_0,y_0`$ by linear multiples of $`Y,Z`$ to make $`t=s=0`$ there. This leaves (1) unchanged by substitution. Then $`A=B=C=\alpha=0`$, $`dA=0`$, forcing $`dF=0`$. The unused $`Y'`$ case is identical with labels interchanged. At the last two points $`A=B=C=\delta=\epsilon=0`$ and $`dC=0`$. The projections are generically distinct.

Here is a small certificate that the four points are ordinary and exhaust the singularities generically. Take


```math
p_j=e_j\ (j=1,2,3),\quad K=(1,2,3,4)^t,\quad
 Y=(0,1,0,i)^t,\quad Z=(1,0,0,i)^t,\qquad i^2=-1.
```


With $`X=(k,m,n,h)`$ take $`x_0=(h/2,0,k,m)^t`$, $`y_0=(0,h/2,5h/2-k,n)^t`$. This gives $`J=1/8`$. The projected points are


```math
(0,0,1,0),\ (0,1,0,0),\ (1,i,-i,0),\ (1,-i,i,0).
```


The program `example.py` verifies zero gradient and homogeneous Hessian rank three at each, then computes the rank of the degree-nine space spanned by the four first derivatives times all degree-six monomials. Modulo 101 with $`i=10`$ it is 216 out of 220. Thus the rank in characteristic zero is at least 216. Five distinct projective common zeros would give five independent evaluation conditions already in degree four (multiply separating linear forms), hence in degree nine, a contradiction. This excludes even a positive-dimensional singular locus.

The rank and ordinary-node lower bounds are open conditions. The choice space is irreducible generically. For a fixed nonisotropic $`p_3`$, choose two distinct directions on the smooth null conic in its orthogonal space, then $`p_1\perp Y,\ p_2\perp Z`$ and $`K`$ freely. Varying $`p_3`$ gives the same irreducible family by orthogonal frames and scaling. The calculation therefore applies at generic kinematics with the indicated choices. A quartic with just these nodes is irreducible, since two surface components would meet on at least a curve. It is normal, with K3 minimal resolution by adjunction and the crepant resolution of ordinary double points. The generic chart of Section 1 identifies its function field with the cut. In particular compact cycles below refer to the smooth K3 model.

## 3. A marked basis including the endpoint

Take $`G=X_0^4+X_1^4+X_2^4-X_3^4`$, $`P=F-G`$ and the family $`G+zP`$. Use a generic complement coordinate choice if necessary so $`G`$ avoids the four nodes. The preceding example already satisfies this. In the chart $`X_3=1`$ let $`S`$ be the nonnegative real patch $`\sum_{j<3} X_j^4=1`$ oriented by $`d(X_0^4)\wedge d(X_1^4)`$. Use rotations $`g_j:X_j\mapsto iX_j`$. Start at $`z=0`$ with the hyperplane class and


```math
\Gamma_r=\prod_{j=0}^2 g_j^{r_j}(1-g_j)\,S ,
 \qquad 0\le r_j\le 3.
```


Each coordinate face cancels against its rotate, making the indicated chains closed. Take the following values of $`16r_0+4r_1+r_2`$:


```math
0,1,2,4,5,6,8,9,10,16,17,18,20,21,22,24,25,26,32,33,34.
```



Use the parameter $`\tau`$ with $`z=1-\tau^2`$. Transport from $`\tau=1`$ to $`\tau=0`$ along any marked path avoiding all other singular parameters. **Include the resolved endpoint.** To justify this, at a node the smoothing parameter has simple zero in $`1-z`$ since $`G`$ does not vanish there. The holomorphic Morse lemma with parameter, absorbing a nonzero analytic unit, gives the local form


```math
uv=(w-\tau)(w+\tau).
```


Blow up the ideal $`(u,w-\tau)`$ locally. The two charts have


```math
w-\tau=u b,\quad v=b(w+\tau)
 \qquad\text{or}\qquad
 u=c(w-\tau),\quad w+\tau=cv .
```


They are smooth over $`\tau`$ and resolve the central node by a projective line. Away from the node this is an isomorphism, so these four modifications glue analytically to the unmodified family outside. They are proper locally on the target. The relative residue is a holomorphic unit times $`du\wedge dw/u`$, which on the two charts becomes $`du\wedge db`$ or $`dc\wedge dv`$, respectively. Thus smooth proper transport through the endpoint exists and the periods of (2) really are the continued values. This also specifies how to mark cycles that would otherwise collapse in the singular model.

## 4. Gamma series for the periods

For each of the 21 labels set $`A_j'=(a_j+1)/4`$ for the exponent vector $`a`$. The answer is the continuation from $`\tau=1`$ evaluated at $`\tau=0`$ of


```math
\boxed{\quad
 \frac{J}{64}
 \sum_{k\ge0}\frac{(\tau^2-1)^k}{k!}
 \sum_{|a|=4k} [X^a]P^k\,
 \frac{\prod_{j<3} i^{r_j(a_j+1)}(1-i^{a_j+1})\Gamma(A_j')}
      {\Gamma(1-A_3')}
 \quad} . \tag{3}
```


An inverse gamma at a pole means zero. The hyperplane period is zero. For a series-only prescription for the continuation, isolate the roots of the homogeneous gradient resultant in $`\tau`$, omit zero by Section 3, and use Taylor translation in disks of radius less than the distance to the remaining finite set. Choose steps shorter than half that distance, including the terminal step. A compact path of positive clearance takes finitely many such steps. There are no free integration constants. This gives analytic expressions with algebraic input from the external invariants, allowing multivaluedness from cycle continuation.

Here is a derivation and basis check, using the Fermat method of [Sertöz, Section 4](https://arxiv.org/pdf/1803.08068). On a fixed tube of each starting cycle expand $`1/(G+zP)`$ by its uniformly convergent geometric series for small $`z`$. In the unrotated patch use $`X_j^4=\lambda t_j`$, $`\sum_{j<3}t_j=1`$, $`\lambda`$ circling 1. For each monomial the simplex integral is


```math
\frac1{64}\frac{\prod_{j<3}\Gamma(A_j')}{\Gamma(B')},
 \qquad B'=\sum_{j<3} A_j'.
```


The radial residue is $`[(\lambda-1)^k]\lambda^{B'-1}=\Gamma(B')/[k!\,\Gamma(B'-k)]`$, with $`B'-k=1-A_3'`$. Rotation and face cancellation supply the remaining factors in (3).

To see independence test the starting tubes with the closed complement forms $`X^a\Omega/G^{k+1}`$ for $`a_j\in\{0,1,2\}`$ and $`|a|=4k`$. The preceding integral is a nonzero multiple of the character $`i^{\sum_{j<3}r_j(a_j+1)}`$. There are 21 such characters, since the three exponents modulo four are nonzero with nonzero sum. The listed square minor is invertible modulo 101 with $`i=10`$, as verified by `example.py`, so is invertible over $`\mathbb Q(i)`$. Tube integration factors through surface homology. These 21 independent cycles avoid the hyperplane at infinity and are orthogonal to its class, whose square is four. This gives a rational basis of $`H_2`$ of rank 22, preserved by the smooth transport. Independence here is homological. Algebraic classes, including the exceptional curves, necessarily have zero holomorphic period.

For cut matching, use (3) for the unit scalar numerator on each marked compact contour in the orientation of (2). A loop measure convention different from the coordinate volume multiplies every period by the corresponding common factor. If residue circles are used without normalization, restore $`(2\pi i)^6`$. The formula concerns compact periods of this specific form. It does not treat compact cycles as a complete set of probes for forms with additional poles.

## 5. Continuation to the actual cut

### Point, scale and marking

Use precisely the momenta, null vectors and chart of Section 2, including $`J=1/8`$. In new homogeneous coordinates use $`X=T Z`$ with $`T=\operatorname{diag}(1,1,1,1/4)`$ and take


```math
F_*(Z)=F(TZ)/4,\qquad m=J\det(T)/4=1/128.
```


Thus $`m\operatorname{Res}(\Omega_Z/F_*)`$ is (2) pulled back to the scaled coordinates. The nodes remain the same and the Fermat form is nonzero at all four. The scaling improves conditioning. In what follows the symbol $`X`$ for the polynomial variables refers to the new coordinates.

For the table, replace $`P`$ in (3) by $`P_*=F_*-G`$ and replace the prefactor $`J`$ by $`m`$. This chooses a particular pencil and marking. The two straight segments in the $`z`$ plane are


```math
0\quad\longrightarrow\quad (1+i)/2\quad\longrightarrow\quad 1,\qquad F_z=G+zP_* .
```


Take the continuous lift $`\tau=\sqrt{1-z}`$ starting at $`+1`$ and ending at zero. On the last segment $`z=1-(1-i)t`$ it equals $`\sqrt{1-i}\sqrt t`$ with positive real part for $`t>0`$. At each node use the simultaneous resolution of Section 3. A change of small resolution can reflect cycles in exceptional classes, whose holomorphic periods vanish. The cycles in the table are the images of the specified Fermat cycles under this transport. No equality of period vectors for nonhomotopic paths is assumed. In particular the numbers below are obtained by continuation, with no substitution of $`z=1`$ into the starting power series.

At general kinematics, fix the chart and scales first, use the same waypoint if possible, and otherwise test waypoints $`(a+ib)/c`$ with $`a,b`$ integral, $`c`$ a positive integer, ordered by $`|a|+|b|+c`$ and then lexicographically. Use the first for which neither straight segment meets a zero of the homogeneous gradient resultant except at the final point. Exclude waypoints 0 and 1 and paths passing through an endpoint in their interior. The forbidden set of waypoints is contained in finitely many lines, since $`G`$ is smooth. For local analytic functions keep a valid path fixed under small changes in the inputs. Changing charts or paths can change the marking.

### Exact path certificate

[path.py](path.py) makes a $`336\times220`$ matrix $`A_0+zA_1`$ of the coefficients of $`X^u\partial_j F_z`$ in degree nine, $`|u|=6`$. Multiply on the left by the fixed integer matrix $`U`$ of size $`220\times336`$ generated by `RandomState(4663).randint(-5,6,(220,336))` in NumPy. This just chooses linear combinations of rows. Define


```math
D(z)=\det\left(I+z(UA_0)^{-1}UA_1\right).
```


Nonvanishing implies smoothness since evaluation at a singular point would give a nonzero right null vector. At $`z=1`$ the four node evaluations are linearly independent, so the determinant has a factor $`(1-z)^4`$ by multilinearity in a basis with these four null directions. Set $`D_0=D/(1-z)^4`$. The modular calculation verifies that $`D_0(1)\ne0`$. This removes precisely the endpoint obstruction from this test.

On the two lines set $`z=(1+i)t`$ and $`z=1+(-1+i)t`$ respectively, $`0\le t\le 1/2`$. For each substitution take the resulting polynomial $`D_0(z(t))`$ and its coefficientwise conjugate. A real root would be common to both. Reduce the pair modulo 65537 using the two images $`i\mapsto 256,-256`$ throughout the construction, including the substitution. The program checks invertibility at the start, computes $`D`$ by Hessenberg similarity and the characteristic polynomial recurrence, and checks the leading coefficients and gcds. All denominators are units. Both polynomials retain degree 216 on both lines and each gcd has degree zero. Thus the resultants of these pairs are nonzero in characteristic zero. This certifies the specified paths without estimating the locations of nearby singularities.

### Period transport

Here is the finite system implemented in [gm.py](gm.py). For $`k=0,1,2,3`$ let $`Y_k`$ have the 21 cycle columns and one row per $`|a|=4k`$, the normalized tube periods of


```math
w_a X^a\Omega/F_z^{k+1},\qquad w_a=\sqrt{|a|!/\prod_j a_j!}.
```


At zero take the monomial integral from (3), including $`1/(64 k!)`$ and the phases and gamma factors. Multiply by $`w_a`$ and omit the outer volume multiplier and the power-series factor $`(-z)^k[X^a]P_*^k`$. Use $`mY_0`$ for the physical periods at the end. Differentiation on locally fixed tubes gives


```math
Y_k'=-(k+1)M_{P_*,4k}Y_{k+1},\qquad k=0,1,2 .
```


Here a row of $`M_{P_*,d}`$ expands $`w_aX^aP_*`$ in weighted monomials of degree $`d+4`$. To close the system, use every $`|u|=9`$ and index $`j`$. Let $`B(z)`$ expand $`w_uX^u\partial_j F_z`$ in the weighted degree-twelve basis, and $`R`$ expand $`\partial_j(w_uX^u)`$ in degree eight. The pole reduction is


```math
B(z)Y_3=R Y_2/3 .
```


This is integration by parts on the tubes. In homogeneous coordinates differentiate the contracted form $`(w_uX^u/F_z^3)\iota_{\partial_j}\Omega`$, whose total weight is zero. The derivative of the rational coefficient contributes the two terms of the identity after the Euler terms cancel. Along the smooth segments $`B`$ has full column rank by the certified degree-nine span multiplied by all cubics.

At each expansion point $`z_0`$ use a QR left inverse $`L`$ of $`B(z_0)`$. Brackets denote Taylor coefficients about $`z_0`$. Set $`Y_3[-1]=0`$ and iterate


```math
\begin{aligned}
 Y_3[\ell]&=L\left(RY_2[\ell]/3-B'(z_0)Y_3[\ell-1]\right),\\
 Y_k[\ell+1]&=-\frac{k+1}{\ell+1}M_{P_*,4k}Y_{k+1}[\ell]\quad (k=0,1,2).
\end{aligned}
```


This avoids inversion on a selected square subsystem with possible extra poles. The matrix $`L`$ is held fixed within each Taylor step.

### Accuracy and independent checks

The two runs use Taylor degrees 25 and 30, with maximum steps 0.23 and 0.18 times an empirical radius, clipped at the next target. For degree $`d`$ use the minimum of $`(\|Y_2[0]\|_\infty/\|Y_2[\ell]\|_\infty)^{1/\ell}`$ over $`d-4\le\ell\le d`$, using entrywise maxima. The second run also rescales both sides of the pole reduction by row factors running linearly from 0.6 to 1.4 before computing the left inverse. For the nodal endpoint each run finishes on the final segment at


```math
z_j=1-(1-i)(j\delta)^2,\qquad j=N,N-1,\ldots,1 .
```


Use $`(N,\delta)=(10,0.0015)`$ and $`(9,0.001)`$ respectively. By Section 3 each such period is holomorphic in $`\tau`$ at zero. These are equally spaced samples in $`\tau`$, so interpolation of degree $`N-1`$ gives the endpoint estimate


```math
\sum_{j=1}^N(-1)^{j-1}\binom Nj mY_0(z_j).
```


For fixed $`N`$ this cancels all terms of degrees 1 through $`N-1`$, with truncation error $`O(\delta^N)`$ as $`\delta\to0`$. In both runs dropping the farthest sample and reinterpolating changes the result by less than $`5\times10^{-9}`$ in maximum norm.

For an independent topological check, set $`h(0),h(1),h(2),h(3)=1,-1,0,0`$ respectively, with arguments read modulo four. The primitive intersection matrix in these labels is


```math
C_{rs}=-\prod_{j<3} h(r_j-s_j)-\prod_{j<3} h(s_j-r_j).
```


Indeed the [Pham intersection formula in Looijenga, p. 6](https://webspace.science.uu.nl/~looij101/fermatperiod4.pdf#page=6) gives the coefficients of $`-\prod_{j=0}^3(1-g_j)`$ with $`g_3=(g_0g_1g_2)^{-1}`$. Expanding gives the two terms above. The matrix has signature $`(2,19)`$, with the orthogonal hyperplane supplying one further positive direction. With $`p`$ the column of 21 periods, the cup product uses $`C^{-1}`$ since $`p`$ is a covector on homology. Both runs give


```math
p^\dagger C^{-1}p\simeq 0.0265332509,\qquad
 \frac{|p^tC^{-1}p|}{p^\dagger C^{-1}p}<10^{-10}.
```


These are the positivity and isotropy tests for a K3 holomorphic form. They use unrounded complex values. The code also tests the Fermat period against all first derivatives and checks nontrivial pairing at second order. The largest absolute change in any complex entry under refinement is below $`2\times10^{-8}`$. I estimate absolute accuracy of order $`10^{-7}`$ conservatively from these checks. This is a numerical estimate, with no claim of rigorous rounding. The path certificate and the analytic formulas are independent of this estimate.

### Periods of (2)

The second run gives the following values in the stated orientation and normalization. Imaginary parts below $`10^{-10}`$ in magnitude are printed as zero. Full reproduction instructions are in [README.md](README.md).

| Cycle label | Real | Imaginary |
|---:|---:|---:|
| 0 | 0.08071583 | -0.00394990 |
| 1 | 0.08626828 | -0.05641035 |
| 2 | -0.12962089 | 0.16191078 |
| 4 | 0.04391772 | -0.10155053 |
| 5 | -0.08927999 | 0.22511620 |
| 6 | -0.03207543 | -0.11392542 |
| 8 | -0.08728303 | 0.12072049 |
| 9 | 0.05191677 | -0.12356567 |
| 10 | 0.03452202 | -0.04514018 |
| 16 | 0.07583535 | 0.00000000 |
| 17 | -0.08628099 | 0.14274081 |
| 18 | -0.10537003 | -0.10155053 |
| 20 | 0.04252106 | 0.05356517 |
| 21 | -0.07826924 | -0.15511570 |
| 22 | 0.11401741 | 0.05356517 |
| 24 | -0.12615955 | -0.05356517 |
| 25 | 0.04007447 | 0.01522007 |
| 26 | 0.12363151 | -0.07558031 |
| 32 | -0.12135542 | 0.10550043 |
| 33 | 0.08129365 | -0.08633046 |
| 34 | 0.03225864 | -0.01916996 |
| H | 0 | 0 |

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
