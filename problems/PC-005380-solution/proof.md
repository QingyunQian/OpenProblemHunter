# Orthotoric coordinates and magnetic potentials for the complex Wu saddle

**Yes.** On the generic supersymmetric branch, a shift of the squared radial variable and a *constant rescaling* of the spheroidal latitude suffice. The shift and scale depend on the parameters. The result is local on the complexified solution, with the thermal identification described in Section 7. Neither a real positive-definite base on the Euclidean section nor a regular Lorentzian extremal horizon is required. This distinction matters for the horizon exclusion theorem of [Lucietti, Ntokos and Ovchinnikov (LNO)](https://arxiv.org/abs/2311.06124).

I use $`g_{\rm gauge}=1`$ (all lengths in AdS units), nonrotating asymptotic angles $`\varphi_1,\varphi_2`$ and the branch with supersymmetric vector $`V=\partial_t+\partial_{\varphi_1}+\partial_{\varphi_2}`$. The sign conventions below give $`E=J_1+J_2+\sum Q_I`$ in [Wu's charges](https://arxiv.org/abs/1108.4159). The solution uses one scalar relation on the **original** rotation and boost parameters. I derive that relation from the electric part of the spinor conditions and verify sufficiency, including the angular equation for the time fibration. No regularity relation between the mass and the other parameters is imposed.

## 1. Input and an interpolation identity

Put

```math
M=2m,\quad A=a^2,\quad B=b^2,\quad X=1-A,\quad Y=1-B,\quad p=XY,
```


```math
x=r_{\rm BL}^2,\quad y=A\cos^2\theta+B\sin^2\theta,\quad s=x+y,\quad
 W=(A-y)(y-B),\quad H=W(1-y).
```

Here $`x`$ without a subscript is a radial variable, distinct from the moment maps. Write

```math
z_i=\sinh^2\delta_i,\quad q_i=M z_i,\quad
 P=\prod_i(s+q_i)=s^3+e_1s^2+e_2s+e_3,\quad
 D_i=\prod_{j\ne i}(q_i-q_j).
```


Use $`i=1,2,3`$ for the gauge fields. Assume distinct $`q_i`$, $`A\ne B`$, $`Mp\ne0`$, and work off the coordinate divisors. Use the analytic sheets of the input square roots. With

```math
h=\frac{A-y}{(A-B)X},\qquad k=\frac{y-B}{(A-B)Y}
```

one has $`Xh+Yk=1`$ and $`h+k=(1-y)/p`$. Define the triples $`t_i,u_i,v_i`$ to be the coefficients of **$`M K_i`$** in Wu (10) in the basis $`((h+k)dt,h\,d\varphi_1,k\,d\varphi_2)`$. To make the prescription explicit, let $`s_i=\sinh\delta_i`$, $`c_i=\cosh\delta_i`$, $`l_i^2=1+A z_i`$, $`r_i^2=1+B z_i`$, and $`S,C,L,R`$ be the products over $`i`$ of $`s_i,c_i,l_i,r_i`$, respectively. Then


```math
\begin{aligned}
 t_i/M &= c_i s_i LR/(l_i r_i)-ab CS l_i r_i/(c_i s_i),\\
 u_i/M &=-a CR s_i l_i/(c_i r_i)+b SL c_i r_i/(s_i l_i),\\
 v_i/M &=-b CL s_i r_i/(c_i l_i)+a SR c_i l_i/(s_i r_i).
 \end{aligned}\tag{1}
```


Let $`K_i^*=M K_i`$ and $`\Delta(x)`$ be Wu (11). Equivalently use [Hong and Roychowdhury, (2.8)–(2.14)](https://arxiv.org/abs/2611.14688). The input potential up to a flat term is $`A^W_i=K_i^*/(s+q_i)`$ and the upper-index scalar is $`X^i=P^{1/3}/(s+q_i)`$. It is the reciprocal of the subscript convention for the dilaton factors in Wu (6).

Brackets $`[w]`$ mean $`\sum_i w_i/D_i`$, with products taken componentwise. They give the leading quadratic coefficient of the interpolant in $`q`$. The key identity is

```math
[(t,u,v)^T(t,u,v)]={\rm diag}(p,(B-A)X,(A-B)Y). \tag{2}
```

Here and below the bilinear form uses no complex conjugation. For instance with $`\{i,j,k\}=\{1,2,3\}`$,

```math
\frac{t_i^2}{M^2}
 = z_i(1+z_i) l_j^2 l_k^2 r_j^2 r_k^2
 +AB l_i^2 r_i^2 z_j z_k c_j^2 c_k^2-2ab CSLR .
```

The last term is constant in $`i`$. Interpolate the rest using $`z_j+z_k=\sum z-z_i`$ and $`z_j z_k=\sum_{h<l}z_hz_l-z_i\sum z+z_i^2`$, reducing powers modulo $`\prod_j(z-z_j)`$. The quadratic coefficient is $`p`$. All six products are expanded and reduced exactly in `frame` in [check.py](check.py).

The time and double-angle block of the input, divided by $`P^{1/3}`$, simplifies to

```math
{\cal B}=-(h+k)dt^2+h\,d\varphi_1^2+k\,d\varphi_2^2
 -\left[\frac{(K^*)^2}{s+q}\right]. \tag{3}
```

Indeed Wu (7) contributes $`[q(K^*)^2/(s+q)]/s`$. Formula (2) cancels the constant-in-$`s`$ part of the original diagonal block inside its overall $`1/s`$. The radial and latitude block divided by $`P^{1/3}`$ is $`dx^2/(4\Delta)+dy^2/(4H)`$.

## 2. One BPS equation

For the LNO ansatz I use the **opposite orientation and opposite gauge potentials** relative to the convention $`\epsilon_{t r\theta\varphi_1\varphi_2}>0`$ of Hong and Roychowdhury with $`A^W_i`$. These changes together preserve the field equations, including the Chern–Simons term. In particular one can simply negate my split field strengths to get those in the input convention.

Define two triples and their rescaled difference

```math
b_1=(t+u)/X,\qquad b_2=(t+v)/Y,\qquad n=(b_1-b_2)/(A-B).
```

A scalar relation on the original parameters for this spinor branch is

```math
\boxed{[n]=0.} \tag{4}
```

Use (4) on the sheet specified below. The equation may have multiplicity. No squaring of (1) to solve for boosts is needed.

**Necessity.** In the timelike ansatz the potential evaluated on $`V`$ is $`f X^i`$ up to a constant, by LNO (15). For the chosen component, $`f\to1`$ at infinity. This also follows from (3) since $`[K^*(V)^2]=1`$ by (2). Thus $`1-A^W_i(V)=f X^i`$, which says that $`q_i-K^*_i(V)`$ is independent of $`i`$. Since $`K^*(V)=Xh b_1+Yk b_2`$, its endpoint values require $`b_1=q-\delta(B)`$ and $`b_2=q-\delta(A)`$ for a single affine function $`\delta(y)`$. In particular (4) holds.

**Reduction to the electric data.** By (2) we have $`[b_1^2]=[b_1 b_2]=[b_2^2]=1`$. Hence $`n`$ is null, nonzero, orthogonal to both, and $`[tn]=1`$. The constant vector is null too. In a nondegenerate ternary symmetric space two mutually orthogonal null lines must agree. Thus (4) says that $`n`$ is constant, say $`g_1\ne0`$.

Both $`b_j`$ now belong to the span of $`1,q`$. Their common slope has square one. The sign is positive with the usual Wu square roots. In fact the determinant of the three columns $`t,u,v`$ in the evaluation basis $`1,q,q^2`$ is $`(A-B)p`$. Its square follows from (2) since the bracket matrix of $`1,q,q^2`$ has determinant $`-1`$. The sign can be checked for $`b=0`$ by factoring out $`t_i`$ in each row, leaving $`1,-a(C/L)l_i^2/c_i^2,aS/z_i`$. The elementary Vandermonde determinant gives the stated sign, then continue analytically. To see how this selects the slope, $`[t b_1]=Y`$, $`[t b_2]=X`$ and $`[tn]=1`$. If the slope is $`\varepsilon`$, expansion of $`\det(t,b_1,b_2)`$ gives $`\varepsilon (A-B) g_1[t]=\varepsilon(A-B)`$, proving the claim.

I use the following notation for the remaining calculation.

```math
\ell=1/g_1,\quad c=1+g_1,\quad r=q_i-(b_1)_i-g_1 B,\quad
 \delta(y)=r+g_1y,\qquad d=s+\delta(y)=x+r+cy .
```

Here $`r`$ is a **constant**. In particular $`K_i^*(V)=q_i-\delta(y)`$. The quadratic interpolant $`t(q)`$ of the time coefficients is

```math
t(q)=\mathfrak t_0+\mathfrak t_1 q+\ell q^2,\quad \mathfrak t_1=1+\ell(r-e_1),\quad
 \mathfrak t_0=\frac{p-(1+\ell r)^2+\ell^2 e_2}{2\ell}. \tag{5}
```

These follow from $`[t]=\ell`$, $`[tq]=Y+\ell\delta(B)`$ and $`[t^2]=p`$. The rest of the proof verifies that this one relation suffices for supersymmetry.

## 3. Time split and base metric

Pass to $`\phi^i=\varphi_i-t`$ for the two angles, so $`V=\partial_t`$ in the new chart. Define

```math
m=h\,d\phi^1+k\,d\phi^2,\quad m'=\partial_y m,\quad
 N=Xh\,d\phi^1+Yk\,d\phi^2=v_*m+Wm',\quad v_*=1+y-A-B .
```

The italic $`m`$ as a one-form below is independent of the mass notation in $`M=2m_{\rm Wu}`$. In particular $`N'=m+(1-y)m'`$. Write $`K_i^*=(q_i-\delta)dt+L(q_i)`$. In terms of (5),

```math
L(z)=(z-\delta)N-g_1 W N'-t(z)m,
 \qquad L(-s)=L_m m+L_n m',
```


```math
L_m=-d v_*-g_1 W-t(-s),\qquad L_n=-W(s+r+g_1). \tag{6}
```

This follows by solving for $`u_i,v_i`$ from $`b_1,b_2`$. Let

```math
f=d/P^{1/3},\qquad e=1+\ell,\qquad
 \omega=U m+Z m'=-L(-s)/d-eP m/d^2,\qquad \nu=d m'-c m .
```

Juxtaposition $`d m'`$ here means scalar multiplication by $`d`$, and $`\mathrm d`$ on a one-form denotes exterior differentiation. Then the metric is

```math
ds_5^2=-f^2(dt+\omega)^2+f^{-1}ds_B^2,
```


```math
\boxed{ds_B^2=d\left(\frac{dx^2}{4\Delta}+\frac{dy^2}{4H}\right)
 +\frac{1}{d}(\Delta m^2+H\nu^2).} \tag{7}
```


Here is some algebra establishing (7). The identity $`[1/(s+q)]=1/P`$ and polynomial division in (3) give

```math
{\cal B}_{tt}=-d^2/P,\qquad
 {\cal B}_{t\phi}=e m+d L(-s)/P.
```

This fixes $`f,\omega`$. For the angular block, completing the square gives
$`d\,{\cal B}_{\phi\phi}+P{\cal B}_{t\phi}^2/d`$ on the base. The coefficients of the bare diagonal angular metric in (3) in basis $`(m,m')`$ are $`(v_*,W,H)`$ in matrix order $`(11,12,22)`$. In $`[L(q)^2/(s+q)]`$ the remainder $`L(-s)^2/P`$ cancels in the completed square. The three polynomial quotient coefficients after applying the brackets are

```math
\big(\ell^2(e_1-s)-2\ell(v_*-\mathfrak t_1),-\ell W,0\big).
```

Thus the $`22`$ entry is $`dH`$, the cross entry $`deW+eL_n=-cH`$. The angular determinant of the base in this basis is $`\Delta H`$ by Wu (12). Indeed the full three-Killing-field determinant is minus this determinant and the factor for changing angular covectors is $`\det(m,m')=1/((A-B)p)`$. This fixes the remaining entry. Explicitly the $`11`$ calculation gives the useful identity

```math
\Delta=d^2[v_*+2\ell(v_*-\mathfrak t_1)-\ell^2(e_1-s)]
      +2e d L_m+e^2 P-c^2H. \tag{8}
```

It simplifies to a function of $`x`$ alone. These divisions give the time and angular split of Wu's actual solution and do not require identifying integration constants by asymptotic fits.

## 4. Coordinates and magnetic potentials

Take the two-form

```math
J=-\tfrac12(dx\wedge m+dy\wedge\nu).
```

It is closed since $`\partial_y m=\partial_x\nu`$, and compatible with (7). To see integrability explicitly let $`m=m_0+y m'`$ and use the constant angular coframe $`(m_0,m')`$. Its complex-structure transforms, up to a common sign, are the closed forms

```math
\tfrac12((x+r)dx/\Delta-y\,dy/H),\qquad
 \tfrac12(c\,dx/\Delta+dy/H).
```

Indeed the matrix taking this angular coframe to $`(m,\nu)`$ has rows $`(1,y),(-c,x+r)`$ and determinant $`d`$. Pairing the closed forms with the angles gives local complex coordinates before complexification. The orientation with $`dx\wedge dy\wedge m\wedge m'`$ positive makes $`J`$ anti-self-dual and agrees with the stated opposite orientation, since $`dy/d\theta=-2(A-B)\sin\theta\cos\theta`$.

For $`c\ne0`$ put

```math
\boxed{\xi=x+r,\qquad\eta=-cy.} \tag{9}
```

The orbit metric is diagonal, $`d=\xi-\eta`$ and the moment maps in $`J=\sum dx_i\wedge d\phi^i`$ are fixed by

```math
\boxed{\sum x_i\,d\phi^i=-\tfrac12[(\xi+\eta)m_0-\xi\eta\, m'/c].}
```

This is an invertible constant change of moment coordinates up to translations. It proves the orthotoric assertion in the actual $`2\pi`$ angles, without requiring an arbitrary real change of angle basis to preserve the lattice.

For $`P_i=P/(s+q_i)`$ the complete gauge split reads

```math
-A^W_i+dt=fX^i(dt+\omega)+{\cal A}^i,\quad
 \boxed{{\cal A}^i=\sum_j\mu^i_j d\phi^j=-N+T_i m,\quad
 T_i=\mathfrak t_1+\ell(q_i-s)+eP_i/d .} \tag{10}
```

In fact the magnetic one-form is $`-(L(q_i)+d\,\cdot\,\omega)/(s+q_i)`$. Substituting (6) immediately gives (10). In the thermal gauge replace the flat $`dt`$ term as specified below. Define

```math
a_i=\partial_x T_i,\qquad b_i^*=(T_i-1+y)/d.
```

Differentiating gives

```math
\partial_y T_i-1=-c b_i^*,\qquad
 a_i+b_i^*=(2s+e_1-q_i)/d=:\Phi^i .
```

For example, use $`\partial_s P_i=2s+e_1-q_i`$ and $`c\ell=e`$. Hence

```math
\partial_x{\cal A}^i=a_i m,\qquad \partial_y{\cal A}^i=b_i^*\nu.
```

The two moment-map derivatives are $`-m/2,-\nu/2`$ in the same notation. This proves **both** requested determinants vanish, separately for every gauge field. Also $`F^i=\mathrm d{\cal A}^i`$ has exactly one angular leg.

## 5. Check of the supersymmetry conditions

This step distinguishes a spinor branch from a purely formal separable metric. I use LNO (10)–(25) with $`\zeta_i=1`$, $`X_i=1/(3X^i)`$. By (10)

```math
F^i=\Theta^i-\Phi^i J,\quad
 \Theta^i=\tfrac12(a_i-b_i^*)(dx\wedge m-dy\wedge\nu).
```

These $`\Theta^i`$ are self-dual, and the $`\Phi^i`$ are precisely $`3 f^{-1} C^{ijk}\zeta_j X_k`$. The Ricci form potential computed from LNO (44) is

```math
{\cal P}=\frac{\Delta' m+H'\nu}{d}
 =\sum_i{\cal A}^i+d\phi^1+d\phi^2 .\tag{11}
```

Indeed the angular determinant is proportional to $`\Delta H`$, and application of minus one half the angular matrix times its logarithmic derivative in moment coordinates gives the first expression. In the second equality the $`m'`$ coefficient uses $`H'+3W=A+B-2AB-(2-A-B)y`$, and the $`m`$ coefficient follows by differentiating (8). The constant angle terms are locally exact. The scalar curvature $`-4(\Delta''+H'')/d=-8(3s+e_1)/d`$ agrees with $`-4\sum_i\Phi^i`$.

It remains to check $`G^+=f(\mathrm d\omega)^+=-3 X_i\Theta^i/2`$ (sum over $`i`$). Write the two rows of $`\mathrm d\omega`$ against columns $`(m,\nu)`$ as

```math
\begin{pmatrix}
 u_x & Z_x/d\\
 U_y+c u_y & u_y
 \end{pmatrix},
 \quad u_x=U_x+c Z_x/d,\qquad u_y=(U+Z_y)/d ,
```

where the lower-case $`u_x,u_y`$ here denote entries and the upper-case subscripts are derivatives.
 The dual of $`dx\wedge\nu`$ is $`(\Delta/H)\,dy\wedge m`$, and the dual of $`dx\wedge m`$ is $`-dy\wedge\nu`$. The two needed identities are

```math
U_y+c u_y+\frac{\Delta Z_x}{Hd}=0,\qquad
 2d(u_x-u_y)+\sum_i(s+q_i)(a_i-b_i^*)=0. \tag{12}
```

For a direct check use $`Z_x=-g_1H/d^2`$ and (8) for the first identity. For the second, insert (5), (6) and (10) and expand the sum using

```math
\sum_i (s+q_i)=3s+e_1,\qquad
 \sum_i (s+q_i)P_i=3P,\qquad
 \sum_i (s+q_i)\partial_s P_i=2\partial_s P.
```

The terms in $`P`$ cancel, then the polynomial terms cancel using $`c\ell=e`$. Equations (8), (10)–(12) are also checked as exact identities with formal parameters in the program. Bianchi is automatic. For completeness I verify Maxwell analytically, without relying on a numerical check of the general nonextremal field equations. LNO (32) uses $`\Phi^i+\mathrm{Scal}/8=-(s+q_i)/d`$ and $`\lambda_1=48(u_x+u_y)`$ by LNO (23) with this sign of $`J`$. Let $`w_i=s+q_i`$, and in this paragraph $`(i,j,k)`$ permutes the gauge labels. Put

```math
Z_*(w,v)=-2\ell d^2+(2e-1)(w+v)d-2ewv .
```

Then $`d^2(a_i-b_i^*)=Z_*(w_j,w_k)`$. The other product is $`\Phi^j\Phi^k=(w_i^2+P')/d^2`$. The invariant scalar Laplacian is $`4(\partial_x\Delta\partial_x+\partial_yH\partial_y)/d`$ in divergence notation. Multiplying each equation (32) by $`d^4`$ gives the polynomial identity

```math
\begin{aligned}
 0={}&4(d\Delta'-2\Delta)(d-w_i)+4(dH'-2cH)(d-cw_i)\\
 &-2Z_*(w_i,w_j)Z_*(w_i,w_k)+4d^4(u_x+u_y)+2(w_i^2+P')d^2 .
 \end{aligned}
```

It follows by expanding (8) and using

```math
d^4(u_x+u_y)=-\partial_x L_m\,d^3
 -(eP'+c\partial_x L_n+\partial_y L_n)d^2+(eP+2cL_n)d .
```

The final cancellation is included in [the symbolic checker](check.py) with three independent roots. This verifies the local timelike system, which continues analytically. In particular sufficiency does not rest on a complexified energy equality alone.

## 6. Charge relation and genericity

Here is a direct charge check. Work in units $`\pi/(4G_5 p)`$ for all conserved quantities. Wu (19)–(22) give $`Q_i=t_i`$ and, by the same interpolation as in (2),

```math
J_1=-[qtu]/X,\quad J_2=-[qtv]/Y,\qquad
 E-(1/X+1/Y)[qt^2]=
 \tfrac12(\Delta'(0)-A-B-AB-e_2-2e_1).
```


For example the last right side using the input radial function is
$`-(M+2 e_1+(A+B+AB)e_2/M+4AB e_3/M^2)/2`$.
By (8) the same expression on the branch is

```math
\mathfrak t_0+(2r+g_1(A+B)-e_1)(1+\ell r).
```

Add $`[qt(b_1+b_2)]`$ and use $`[tq^2]=\mathfrak t_0+e_1(1+\ell r)-e_2\ell`$ to obtain

```math
E-J_1-J_2=[t(3q^2-2e_1 q+e_2)]=\sum_i t_i,
```

as required.

In particular (4) is not the imposition of the second, horizon-extremality constraint. To exhibit a germ of its five-dimensional locus, take $`s_1=b=0`$, $`s_2=\sqrt2`$, $`s_3=\sqrt3`$, $`a=1/\sqrt6`$, interpreting (1) by continuity. Direct substitution gives $`r=0`$, $`g_1=-6M`$ and $`c=1-6M`$. At $`M=1`$, $`\Delta=x(x^2+37x/6+25/6)`$ has simple roots. The analytic equation $`[n]=0`$ in the rotation $`a`$ has an isolated zero there with the other data fixed. Indeed, if it held identically then $`b_2=q-\delta(A)`$ would require $`\sqrt{(1+z_2)(1+A z_3)}=\sqrt{z_2}+a\sqrt{z_3}`$ throughout a neighborhood, whereas squaring forces $`(1-a s_2 s_3)^2=0`$. By local analytic preparation the zero locus therefore projects onto a neighborhood in the other five complex parameters, with finite fibers locally. The formulas were derived throughout (4), independently of this example. The stronger statement for five **physical** charges, including ramification of the projection, is proved in [the charge appendix](physical.md) by an exact nonsingular minor and a second-order calculation at fixed charges. It also checks three nonzero simple roots on the same component. The equal-rotation, coincident-boost and $`c=0`$ limits need other charts.

## 7. Finite-temperature continuation

Take a simple root $`x_+`$ and evaluate $`d`$ there as $`d_+(y)`$. Define $`\Lambda=(d U+c Z)|_{x_+}`$. It is constant on the bolt by (12), since $`\partial_y(d U+c Z)=g_1\Delta/d^2`$. Take $`\Lambda\ne0`$ and work on the ordinary analytic patch of the saddle with regular scalars. Put

```math
j=-1/\Lambda,\qquad
 \Omega_1=1+jX d_+(B),\qquad
 \Omega_2=1+jY d_+(A).
```

For the two-component vector $`w=(\Omega_1-1,\Omega_2-1)`$,
$`m(w)=j d_+(y)`$ and $`m'(w)=jc`$. Thus $`\nu(w)=0`$ at the root and $`\omega(w)=-1`$. The shrinking generator is $`\chi=V+\sum w_i\partial_{\phi^i}`$, which generally differs from the spinor vector. Equation (7) gives $`g(\chi,\chi)=P^{1/3} j^2\Delta+O((x-x_+)^2)`$ near the root. With $`t=-i\tau`$ and co-moving bolt angles, the radial plane is therefore, to leading order,

```math
P^{1/3}\left[\frac{dx^2}{4\Delta}-j^2\Delta\,d\tau^2\right].
```

The regular thermal identification and one choice of orientation are

```math
\beta=\frac{2\pi i}{j\Delta'(x_+)},\qquad
 (\tau,\varphi_i)\sim(\tau+\beta,\varphi_i-i\beta\Omega_i).
```

In the orthotoric chart this simply winds the angles $`\phi^i`$ by $`-i\beta w_i`$. All data above are analytic under this substitution.

Use $`\Psi_i=A^W_i(\chi)|_{x_+}=1-{\cal A}^i(w)|_{x_+}`$ for the electric potentials in input signs. They are constant since $`\partial_y{\cal A}^i(w)=b_i^*\nu(w)=0`$ there. Subtract $`\Psi_i dt`$ in each input potential, as in Hong and Roychowdhury (2.16)–(2.19). This flat shift does not change the magnetic two-forms. Evaluating (11) on $`w`$ now gives the twist

```math
\beta\left(\sum_i\Psi_i-1-\Omega_1-\Omega_2\right)=-2\pi i .
```

The opposite orientation changes the overall sign. As a local sign check, in the regular gauge the phase change of the complex two-form in LNO (13) relative to the angle-independent Ricci frame is given by $`\sum_i\phi^i-\sum_i(\Psi_i-1)t`$, with two angles and three gauge terms. This follows by subtracting the exact angle terms in (11) and shifting (10) by the regular flat potential. Its change around the thermal circle is $`i\beta(\sum_i\Psi_i-1-\Omega_1-\Omega_2)=2\pi`$. The half-phase has the expected minus sign in a polar frame. These statements concern the analytic continuation and regularity at a simple bolt. They do not assert that every choice of complex chemical potentials admits a preferred global integration contour.

## Reproduction

`python3 -IB check.py` runs exact rational identities for the frame, charges, angular reduction, radial polynomial, magnetic potentials, Ricci form, self-dual projection thermal identity and Maxwell equations. It then runs the charge appendix and the numerical cross-check. In its geometry section `a` stands for $`\ell`$ and `r` for the constant shift. The first section uses the original squared rotations $`A,B`$. A separate [90-digit check](sample.py) goes back to (1) and Wu (7), (11), (19)–(22) with $`M=1.13+0.18i`$, $`b=0.053`$ and boost sines $`0.09,\sqrt2,\sqrt3`$. It solves for $`a\simeq0.294016345468165`$, checking the full branch conditions, the metric and gauge splits at nine points and the thermal identity at all three simple roots. See [output](output.txt). The numerical example is a cross-check. The polynomial reduction is what gives the generic result.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
