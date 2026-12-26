# Two exceptional points of the charged Reissner–Nordström radial problem

**Yes for both fields.** The following is an existence and mode-exchange proof with a computer-assisted step. It encloses the infinite continued fraction itself. In particular a near double zero of a chosen truncation would not suffice.

Use $`M=1`$, $`w=M\omega`$, $`p=qQ`$, $`d=\sqrt{1-(Q/M)^2}`$. Each of the following four-dimensional real boxes contains exactly one simultaneous zero of the resonance function and its frequency derivative defined below. The half-width is $`10^{-11}`$ in **each** coordinate.

|spin weight $`s`$|$`\Re w`$|$`\Im w`$|$`p`$|$`d`$|
|---|---:|---:|---:|---:|
|0|0.2390492931933092|−0.08221101567061569|0.2162281668033655|0.07846474402619087|
|−1/2|0.6525057718348659|−0.03872887825973976|0.6427452485341413|0.02779231871419895|

The respective $`Q/M`$ values are within $`10^{-9}`$ of $`0.996916889`$ and $`0.999613719`$. These refine the bifurcations of [Cavalcante and Carneiro da Cunha, (24) and Fig. 4](https://arxiv.org/pdf/2109.06929). The exceptional point statement is for a fixed separated angular mode, without counting the trivial magnetic degeneracy.

## 1. An analytic test for the two boundary conditions

Use $`e^{-i\omega t}`$ and the separated equation (2.9) of [Richartz and Giugno](https://arxiv.org/pdf/1409.7440). Put $`r_\pm=1\pm d`$, $`\Delta=(r-r_+)(r-r_-)`$, $`K=wr^2-pr`$, $`\lambda_s=(\ell-s)(\ell+s+1)=-2s`$ for $`\ell=|s|`$ here. Thus

```math
\Delta R''+2(s+1)(r-1)R'
 +[(K^2-2is(r-1)K)/\Delta+4iswr-2isp-\lambda_s]R=0 .
```

The ingoing expansion, (3.1) there, is

```math
z=(r-r_+)/(r-r_-),\qquad
 R=e^{iwr}(r-r_-)^\epsilon z^\delta\sum_{n\ge0}u_nz^n,
\quad \epsilon=-ip+2iw-2s-1,\quad\delta=-s+v/2,
```

where $`v=i r_+(p-r_+w)/d`$ and $`y=2i(p-2w)`$. Normalize $`u_0=1`$. Substitution gives

```math
\alpha_n u_{n+1}+\beta_n u_n+\gamma_n u_{n-1}=0,\quad
 \alpha_n=(n+1)(n+1-s+v)=n^2+an+b,
```


```math
\beta_n=-2n^2+cn+g,\qquad
 \gamma_n=(n+y)(n+s+v)=n^2+en+f,\qquad u_{-1}=0.
```

Here $`(a,b,c,g,e,f)`$ are given in `co` in [check.py](check.py), i.e. (3.3)–(3.5) divided by $`2d`$. One direct check is to replace $`\partial_r`$ acting on a single series term by its logarithmic derivative $`iw+\epsilon(1-z)/(2d)+(\delta+n)(1-z)^2/(2dz)`$, adding the derivative of this expression in the second derivative. The resulting multiplier is $`\alpha_{n-1}/z+\beta_n+\gamma_{n+1}z`$. The imaginary parts of $`v`$ and $`y`$ are strictly negative on the neighborhoods tested. Thus the horizon exponents do not resonate, $`\alpha_n\ne0`$ for $`n\ge0`$ and $`\gamma_n\ne0`$ for $`n\ge1`$. In particular the ingoing subspace is a line.

For $`n\ge1`$ form the ratios of a decaying solution by backward iteration,

```math
t_n=\frac{u_n}{u_{n-1}}
 =\frac{-\gamma_n}{\beta_n+\alpha_n t_{n+1}},
 \qquad F(w,p,d)=g+b t_1. \tag{1}
```

Section 2 constructs this branch holomorphically on the tail and Section 3 checks all remaining denominators near the boxes. Its coefficients decay as $`O(\exp(-c_0\sqrt n))`$ for a $`c_0>0`$. Every independent solution of the recurrence for $`n\ge1`$ has unbounded coefficients. Indeed the two-solution Casoratian $`u_n\tilde u_{n+1}-u_{n+1}\tilde u_n`$ changes by the nonzero factor $`\gamma_n/\alpha_n=1+O(1/n)`$ each step. Its absolute value cannot decay faster than every power, as it would for a bounded independent solution.

Here are details of the infinity condition, since outgoing waves grow on the real radial ray at these complex frequencies. The outgoing solution after division by $`e^{iwr}(r-r_-)^\epsilon z^\delta`$ tends to a constant in the large-$`r`$ right half-plane. To see this, call the quotient $`Y`$. The equation there reads

```math
Y''+(2iw+A(r))Y'+B(r)Y=0,\qquad A=O(1/r),\quad B=O(1/r^2).
```

The $`1/r`$ coefficient in $`B`$ cancels with the displayed $`\epsilon`$. Along $`r+\eta u`$ with $`\eta=e^{i\pi/4}`$, $`u\ge0`$, the exponential $`e^{2iw\eta u}`$ decays uniformly here. For the solution with constant one solve

```math
Z(r)=\int_0^\infty e^{2iw\eta u}(AZ+BY)(r+\eta u)\,\eta\,du,\qquad
 Y(r)=1-\int_0^\infty Z(r+\eta u)\,\eta\,du .
```

Use $`\Re r>1`$ with the entire forward ray outside a sufficiently large disk of radius $`R_0`$. This domain is forward invariant and contains all points with $`\Re r>1`$ and $`|r|`$ sufficiently large, since $`|r+\eta u|\ge c(|r|+u)`$ for a uniform $`c>0`$. Substitution of the second equation into the first gives a contraction on analytic $`Z`$ in the norm $`\sup |r|^2 |Z|`$, with contraction constant $`O(1/R_0)`$. Indeed the second integral for differences is bounded by the difference norm times $`C/|r|`$, and the first has an exponentially integrable weight. Differentiating along the ray gives $`Y'=Z`$ and the stated equation. This selects the outgoing exponential, equivalently the continuation of the decaying outgoing condition from positive imaginary frequency with positive real part, keeping $`\Im(w\eta)>0`$. A second independent quotient cannot be bounded together with its derivative along this ray, by the Wronskian $`\mathrm{const}\cdot\exp(-2iwr-\int A)`$.

For real physical parameters the disk $`|z|<1`$ corresponds to $`\Re r>1`$. The normalized ingoing series is analytic inside that disk by the equation after factoring out the horizon power. If it is outgoing, the preceding construction bounds it near $`z=1`$, and the other points of the unit circle are ordinary. Its coefficients are therefore bounded. Conversely the decaying coefficients constructed in (1) give a bounded quotient and derivative along the rotated ray by absolute series convergence, provided $`F=0`$ imposes the missing $`n=0`$ equation. The Wronskian argument then identifies the solution as outgoing. This proves the desired local equivalence.

## 2. An infinite-tail enclosure

For each center $`(w,p,d)`$ above take the complex polydisk of radius $`10^{-8}`$ in all three variables. Choose fixed numbers $`h,l`$ in each case:

|$`s`$|$`h`$|$`l`$|
|---|---|---|
|0|$`0.16361237-0.22928513i`$|$`-0.92732336-0.29938430i`$|
|$`-1/2`$|$`0.18487941-0.19617813i`$|$`-1.32961049-0.69853559i`$|

For $`n\ge128^2`$ put $`x=n^{-1/2}`$ and $`T_n=1-hx+l x^2`$. The target disk for $`t_n`$ has center $`T_n`$ and radius $`x/20`$. Section `check_tail` proves on the entire parameter polydisk

```math
|a|,|b|,|c|,|g|,|e|,|f|\le 2,2,5,2,4,4\quad\text{respectively},
 \qquad \Re h\ge0.15,\quad |h|\le0.3,\quad |l|\le2,
```


```math
|a+c+e+h^2|\le10^{-4},\qquad
 |h(2a+c+2l-1/2)|\le10^{-3}. \tag{2}
```

The centers approximate the first two asymptotic coefficients. The following estimates prove the inclusion without assuming a formal asymptotic expansion holds.

Write $`A=1+ax^2+bx^4,\ B=-2+cx^2+gx^4,\ C=1+ex^2+fx^4`$, and $`D=-(B+A T_{n+1})`$. From the explicit center,

```math
T_{n+1}=1-hx+l x^2+\tfrac h2 x^3+E x^4,\qquad |E|\le2.01.
```

Indeed the Taylor error in $`(1+x^2)^{-1/2}`$ after the linear term in $`x^2`$ is at most $`3x^4/8`$, and $`|1/(1+x^2)-1|\le x^2`$. Multiplication gives

```math
D=1+hx-(a+c+l)x^2+h(a-1/2)x^3+E_1x^4,\quad |E_1|\le12 .
```

For instance $`|E_1|\le 2+2.01+2(2+0.15x+2.01x^2)+2|T_{n+1}|`$. It follows that

```math
|DT_n-C|\le(10^{-4}+10^{-3}x+45x^2)x^2<0.003x^2.
```

Here the degree-two and degree-three coefficients are those in (2) up to sign. From degree four onward use $`12|T_n|+9\cdot2+0.75(0.3+2x)+4<45`$. The same bounds and $`x\le1/128`$ give

```math
|D|\ge1+0.072x,\quad |A|\le1+0.016x,\quad |T_n|\le1-0.13x,
```

using $`|1-hx|\le 1-\Re(h)x+|h|^2 x^2/2`$.

For $`t_{n+1}=T_{n+1}+z`$ with $`|z|\le x/20`$, (1) gives $`C/(D-Az)`$. Its denominator has modulus at least $`1+0.02x`$. The image lies in the claimed disk, since

```math
|DT_n-C| \ \le\ (x/20)(|D|-|A|(|T_n|+x/20)).
```

The derivative in $`z`$ has modulus $`|A t_n|/|D-Az|\le1-0.06x`$. Start at any higher index with its disk center. The products of these Lipschitz bounds go to zero, since $`\sum n^{-1/2}`$ diverges. Thus the iterates at each fixed tail index converge uniformly to holomorphic functions in the polydisk interior, with $`|t_n|\le1-0.08/\sqrt n`$. Multiplication proves the decay used in Section 1.

## 3. Certification on the finite part

Run `python3 -IB check.py`. It requires no input files, numerical libraries or external service. All tests use integers and exact rational arithmetic. The displayed floating-point contraction and residual estimates are for readability.

* `B` stores a complex center and a Euclidean radius in units of $`1/S`$ with $`S=10^{48}`$. Integer square root bounds the modulus. Multiplication uses the bound $`r_1(|z_2|+r_2)+|z_1|r_2`$ for the error in a center product. Division checks $`|z_2|-r_2>0`$ and bounds the quotient error by $`(r_1+|z_1/z_2|r_2)/(|z_2|-r_2)`$. Rounding each center coordinate downward costs less than two units in the plane, covered by adding three units to the integer floors of the bounds. All literal complex constants in the formulas are integer multiples of $`i`$ and the only noninteger binary constants are exact halves.
* `Jet` carries the Taylor coefficients of $`1,\delta w,\delta p,\delta d,\delta w^2,\delta w\delta p,\delta w\delta d`$. The omitted monomials form an ideal. Division solves the triangular product equations. At $`n=128^2`$, the analytic remainder $`t_n-T_n`$ has modulus at most $`1/(20\cdot128)`$ throughout the large polydisk. On each parameter disk of radius $`2\cdot10^{-11}`$ about its center, Cauchy's estimates on radii $`5\cdot10^{-9}`$ therefore bound the coefficients of degree $`j=1,2`$ by $`(2\cdot10^8)^j/(20\cdot128)`$. Those disks contain the real boxes including the two frequency coordinates. The script propagates from $`n=128^2-1`$ to $`1`$, checking the denominators by disk division. It does this once with the enlarged boxes and once at the center.
* The real map is $`\mathcal F=(\Re F,\Im F,\Re F_w,\Im F_w)`$ in the table coordinates. The two complex Jacobian rows are $`(F_w,iF_w,F_p,F_d)`$ and $`(F_{ww},iF_{ww},F_{wp},F_{wd})`$. Let $`J`$ be the midpoint matrix, $`P=J^{-1}`$ by exact rational elimination. Each row radius sum bounds that row's error in the induced maximum norm. The final checks certify with $`r=10^{-11}`$,

```math
\sup_{\mathrm{box}}\|I-P\,D\mathcal F\|_\infty<1/2,\qquad
 \|P\mathcal F(\mathrm{center})\|_\infty<r/2 .
```

Thus $`X\mapsto X-P\mathcal F(X)`$ is a contraction into the box. The zero exists, is unique there and has invertible real Jacobian. The conversion from $`d`$ to $`Q/M`$ is checked by squaring both endpoints.

## 4. The loop and the radial functions

At the zero $`F_w=0`$. Invertibility now forces $`F_{ww}\ne0`$ and real linear independence of $`F_p,F_d`$ as complex numbers, by the two rows above. By holomorphic preparation in $`w`$ in a neighborhood of the root,

```math
F=U(w,p,d)\left[(w-w_*)^2+c_1(p,d)(w-w_*)+c_2(p,d)\right],
```

with $`U\ne0`$ and $`c_1,c_2`$ vanishing at the critical point. The real differential of $`c_1^2/4-c_2`$ is $`-(F_p\,dp+F_d\,dd)/U_*`$ there. It is invertible, so a sufficiently small simple loop about the point in the physical plane has discriminant winding number $`+1`$ or $`-1`$. The coordinate change to $`(Q/M,p)`$ is regular here. The two frequencies are $`w_*-c_1/2\pm\sqrt{c_1^2/4-c_2}`$, hence they interchange. No assertion about the size of a loop centered at rounded input values is needed.

For each frequency the ingoing Frobenius line with $`u_0=1`$ fixes the radial function. These functions depend analytically on the frequency and parameters on compact exterior intervals, by ordinary ODE dependence from the horizon expansion. At the merger both converge to the same normalized solution. They exchange on the loop with the frequencies. For the Dirac field the other radial component follows from the separated first-order system with nonzero angular coupling ($`\ell+1/2=1`$), so it has the same property. This proves local coalescence and permutation without a global assumption on the numbering of overtones.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
