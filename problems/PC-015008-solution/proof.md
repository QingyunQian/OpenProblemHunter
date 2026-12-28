# PC-15008 · A prescribed Möbius transformation in a random word

## 1. Result

Use $`dd^c=(i/\pi)\partial\bar\partial`$, so that $`dd^c\log|z|`$ has unit mass at zero. In the setting of the question put $`M=M_n(\lambda)=\rho_\lambda(g_1\cdots g_n)`$, $`\chi=\chi(\lambda)`$ and $`T=dd^c\chi`$. Then **for Haar-almost every fixed $`h`$ and almost every walk**,

```math
\frac{12}{n^3}[M_n=h]\ \longrightarrow\ T^3.
```

Here and below convergence is local weak convergence of currents. Genericity is in the smooth measure class. No uniform assertion over targets is intended. The factor twelve is for the Lyapunov exponent of a determinant-one lift on vectors, with the displayed convention for $`dd^c`$.

See [the pathwise refinement](exceptional.md) for Hausdorff dimension bounds on the exceptional targets and the result for real projective transformations.

This answers [Dujardin, Question 4.16](https://arxiv.org/pdf/1111.3989) in that sense. A difficulty is that the three incidences for the same word are strongly dependent. Taking powers after weak convergence of the first incidence would already miss the factor one half on the second incidence. I will keep track of the signed expansion along the word on the first incidence, and of an additional scalar layer on that incidence.

All arguments can be made in relatively compact coordinate balls, enlarging the balls slightly as needed. Matrix lifts of the generators exist there, and signs of the lifts are immaterial. Norms on vectors are Hermitian. Write

```math
R_C=n^{-1}\log\|C\|_{\rm HS},\quad
f_C(v)=n^{-1}\log\|Cv\|,\qquad F_C(v)=dd^c f_C(v)
```

for any segment product or inverse $`C`$ and unit representative of a line $`v`$. Always divide by the original $`n`$. Write $`R=R_M`$. Switching from Hilbert–Schmidt to operator norm for a height costs at most $`(\log 2)/(2n)`$. With $`\omega`$ the Fubini–Study probability form, $`F_C(v)`$ is the pullback of $`\omega/n`$ by $`[Cv]`$, so $`F_C(v)^2=0`$.

A segment is indexed in the order of **application** to vectors, from right to left in the written product. For the split $`M=BA`$ at time $`t`$, the length of $`A`$ is $`\lfloor nt\rfloor`$. The basic notation is

```math
f=f_A(v),\quad g=f_{B^{-1}}(w),\quad F=dd^cf,\quad G=dd^cg,
\quad D=\frac1n[Mv=w].
```

Incidence of lines is projective. On $`D`$ the signed end height $`s=f_M(v)`$ is pluriharmonic, and

```math
s=f-g.
\tag{1}
```

Indeed, $`Mv`$ is a nonvanishing holomorphic multiple of $`w`$. We also use

```math
S=dd^c(s)_+\wedge D,
```

meaning differentiation along the incidence. This positive current is supported on $`s=0`$. Variables $`v,w`$ and subsequent pairs of lines are independently generic for smooth probability area on the sphere. Almost surely all incidences used for intersections are proper and transverse when nonempty, by Sard applied successively to the output lines. The divisor notation also gives the analytic multiplicities.

## 2. Local estimates

Here are technical details of the probability and current estimates used in the proof. All statements will be used for countably many fixed rational splits, including splits of subwords with endpoints at fixed fractions. Rounding by a bounded number of letters makes no difference. We may also use independent auxiliary lines for these subwords.

### 2.1. Exponential estimates

On each compact parameter set, $`\chi`$ is continuous, plurisubharmonic and strictly positive. A segment $`C`$ of relative length $`l>0`$, forward or inverse, satisfies for every fixed $`\epsilon>0`$

```math
\Pr(|f_C(v)-l\chi|>\epsilon)+
\Pr(|R_C-l\chi|>\epsilon)\le C_\epsilon e^{-c_\epsilon n}
\tag{2}
```

at a fixed parameter, uniformly in that parameter and the initial line. Here the group assumptions give non-elementarity throughout. For clarity, the only random matrix inputs needed are positivity, continuity and uniform convergence of the expected log expansion per step to $`\chi`$ on compact parameter sets, uniformly in the starting line. See [Deroin and Dujardin, Sections 2–3, especially Remark 2.12 and Propositions 3.1 and 3.8](https://arxiv.org/pdf/1011.1365). Uniformity in the line also follows directly by compactness. The averaged distributions of the first $`m`$ successive positions from any sequence of starting lines and converging parameters have only stationary subsequential limits for the limiting parameter, by telescoping. The stationary probability is unique. Integrate the continuous one-step expected log expansion, using the moment bound for continuity. For the inverse law the exponent is the same by the determinant and reversal of independent steps.

For (2), choose a fixed block length large enough for the conditional expected expansion per step from **any** preceding line to be within a prescribed tolerance of $`\chi`$. Center the block increments by their conditional means. Their conditional exponential moments near zero are bounded by $`1+C u^2`$ at argument $`u`$, by the exponential word-length moment, uniformly for this fixed block length. Iteration and Chernoff give (2), absorbing one incomplete block. Use two fixed coordinate vectors for the norm estimate.

We also need for chordal distance $`d_{\rm ch}`$ and any fixed lines $`v,y`$

```math
\Pr\big(d_{\rm ch}(Cv,y)<e^{-\epsilon n}\big)\le C_\epsilon e^{-c_\epsilon n}.
\tag{3}
```

Use a final independent block $`L`$ of small fixed positive fractional length $`b<l`$ with $`2b\sup\chi<\epsilon`$. Condition on the preceding line $`u`$. Except with exponentially small probability $`\|Lu\|,\|L^{-1}y\|`$ both grow exponentially and $`\|L^{-1}\|\le e^{3\epsilon n/4}`$. If the event holds, choose the phase of $`y`$ to be within $`2e^{-\epsilon n}`$ of $`Lu/\|Lu\|`$ in vector norm. Applying $`L^{-1}`$ contradicts the two expansions.

The total word length of the steps is $`O(n)`$ and the maximum individual length is $`o(n)`$ almost surely, with the failure of a sufficiently large linear bound for the total exponentially unlikely. On the linear-bound event the heights are locally uniformly bounded, with smooth densities and any fixed finite number of derivatives bounded by $`e^{Cn}`$ on smaller balls, by Cauchy estimates and the inverse norm bound. The heights are psh. By (2), Fubini and the psh submean inequality,

```math
R_C\le l\chi+o(1)
\tag{4}
```

locally uniformly almost surely. Indeed first get local $`L^1`$ convergence, average on small balls and then use continuity. Equicontinuity in the time endpoints in the limiting sense follows by subdivision on arbitrarily fine fixed rational grids, since total word length on grid intervals divided by $`n`$ is at most a constant times the grid spacing in the limit, by exponential tails. This also works for the reversed order in each row of length $`n`$. Independence between rows is never needed.

### 2.2. Bounded mass and independent factors

Write $`E_u=du\wedge d^cu`$ for a real smooth height. All wedge estimates below are on smaller balls against smooth forms, with absolute masses measured by a fixed Euclidean Kähler form of complementary degree. We use the usual bounded psh calculus (Bedford–Taylor products for continuous potentials). For convenience, a wedge of finitely many curvatures of uniformly bounded psh functions has bounded local mass: move one $`dd^c`$ at a time onto a cutoff. The same estimates hold for energies since

```math
E_u=dd^c(u^2/2)-u\,dd^c u
\le dd^c((u+C)^2/2)
```

when $`u+C\ge0`$. Mixed first derivatives are handled by Cauchy–Schwarz with the remaining positive factors. These estimates apply with any positive closed background of bounded local mass. Smooth coefficients depending on bounded heights, with a bounded number of derivatives as functions of their scalar arguments, are allowed when expanding derivatives by the chain rule.

We record the rule for an independent factor. Against a positive measure of bounded local mass made from other, independent blocks, $`f_C(v)`$ or $`R_C`$ can be replaced in $`L^1`$ by $`l\chi`$ almost surely. Indeed (2), conditioning, Markov's inequality and summability give the assertion, first for a countable set of tolerances. One can work on linear word-length bounds on the separate blocks. This rule includes deterministic measures. It permits replacing $`F_C(v)`$ by $`lT`$ in pairings against independent smooth forms whose $`dd^c`$ has variation bounded by such measures, by integration by parts. Continuous coefficients in limits of bounded measures can always be handled by uniform approximation. A fixed continuous psh curvature used as background can be approximated by local smooth regularizations: integration by parts costs the uniform potential error times the indicated derivative masses.

### 2.3. An angular replacement

By Poincaré–Lelong,

```math
D=F+G+dd^c e,\qquad
e=n^{-1}\log d_{\rm ch}(Av,B^{-1}w)\le0 .
\tag{5}
```

The identity uses the determinant of the two lifted vectors and determinant one for $`B`$. We specify the estimates for moving $`dd^c`$ from $`e`$ onto a test. The unweighted incidence has bounded local mass almost surely. Indeed at the unsplit end the error is the log distance to an independent uniform line divided by $`n`$, tending to zero locally in $`L^1`$ almost surely by its exponential tails. Use (5) with a cutoff. Consequently bounded-potential and energy estimates also work on $`D`$.

Very deep errors can always be discarded in the following smooth integrals. On the linear word-length event their densities are at most $`e^{C n}`$. Conditional on the word, parameter and $`v`$, the line $`B^{-1}w`$ has density at most $`e^{C' n}`$, by the projective Jacobian bound. Thus $`\Pr(-e>x)`$ for the remaining endpoint is bounded by $`C e^{C'n-2nx}`$. Integrating tails for $`x>K`$ with a sufficiently large fixed $`K`$ and using summability proves the assertion even for densities depending on both lines. The same argument applies to the unsplit potential of $`D`$ truncated below a sufficiently large negative constant.

For the bounded error $`\min(-e,K)`$, the integral tends to zero against products of $`F,G,E_f,E_g`$ of total degree up to two (also degree zero), with fixed smooth background. Here and below degree counts $`(1,1)`$ factors. The following details will also explain the use of extra independent weights.

* If one segment is absent from the positive factors, condition on the other and use (3) with bounded mass. The same works with positive factors built from independent words. In an unsplit pairing the unused uniform line gives this directly.
* If an energy occurs and both segments are present, for example $`E_f`$ and $`G`$ or $`E_g`$, delete the last $`\beta n`$ letters applied in $`A`$ to obtain $`f'`$. Then $`\|f-f'\|_\infty\le C\beta+o(1)`$ by (4) and inversion. Against the other factor and a cutoff, the energy of $`f-f'`$ is $`O(\beta)+o(1)`$ by integration by parts on the square using the curvature mass bounds. For a nonclosed energy as the other factor use its positive closed majorant above. Thus replacing $`E_f`$ by $`E_{f'}`$ costs $`O(\sqrt\beta)+o(1)`$ for bounded multipliers. Keep the full word in $`e`$. The deleted independent terminal block now gives (3) against the shortened weights. Let $`\beta`$ decrease through a countable sequence.
* For $`F G`$ use the map to the two projective lines. For any smooth weight $`b`$ there, $`b\,\omega\boxtimes\omega`$ minus its mean times $`\omega\boxtimes\omega`$ is $`dd^c`$ of a smooth $`(1,1)`$ form bounded in both signs by a constant times the sum of the two Fubini–Study forms. This follows for example by solving the scalar Poisson equation for the product metric. Pull back and divide by $`n^2`$. Integration against a fixed cutoff gives error $`O_b(1/n)`$ by the first-degree mass bounds. Bound an arbitrarily thin diagonal neighborhood by a fixed smooth majorant with arbitrarily small mean. Outside it the normalized log tends uniformly to zero.

For equal-segment products supported on just one of the words the first bullet suffices. Mixed derivatives follow by Cauchy–Schwarz. In particular we can replace $`D`$ by $`F+G`$ against a smooth function of $`f,g`$ times a test form, and also against

```math
H(f,g)\,d(f-g)\wedge d^c(f-g)
\tag{6}
```

with smooth $`H`$. Indeed after moving $`dd^c`$, differentiation of the first derivatives in (6) uses only $`F-G`$ by the $`\partial,\bar\partial`$ rules. For the first replacement (no energy in the test), one can additionally insert a weight $`W=\psi(h)dd^c h`$ from an independent segment with height $`h`$ and smooth $`\psi`$. In the differentiated test every positive product then involves at most one of $`f,g`$ in addition to the external factors, or is controlled by these products by Cauchy–Schwarz. Thus only the first bullet and the deep-tail bound are required in this use. All statements concern the listed pairings, without any assertion that arbitrary self-products commute with taking limits.

## 3. How many times can the expansion turn down?

We need a pathwise fact about the local mass carried by $`D`$ and $`S`$. Put $`x_n(t)=f_A(v)`$ for the prefix in application order, linearly interpolating between indices. Also retain the normalized log operator norms $`r_n(i,j)`$ for all subintervals, interpolated in the two time arguments. In this section it is convenient to index by times in $`[0,1]`$. Both profiles are precompact on sequences of parameters in a compact set by the word-length bounds. For a limit profile at a limiting parameter, write $`c=\chi(\lambda)>0`$. By (4)

```math
|x(t)-x(u)|\le r(t,u)\le c(u-t),\qquad t\le u.
\tag{7}
```

On an incidence, the inverse expansion of $`w`$ from time 1 back to $`t`$ is $`x(t)-x(1)`$.

Call an interval deficient if $`r(t,u)<c(u-t)`$. At the left endpoint also count $`x(u)<cu`$ as a deficiency of $`[0,u]`$, and at the right endpoint count $`x(t)-x(1)<c(1-t)`$ on $`[t,1]`$.

**Loss bound.** In limiting local mass on $`D`$ there cannot be two separated deficient intervals. On $`S`$ there cannot be three. In the assertion for $`D`$ we can insert an independent positive closed background of the form $`dd^c h`$ for a smooth bounded segment height from another word, or a fixed smooth positive form.

Here is a detailed justification. One can take subsequential weak limits of the trace measures with a compact cutoff, retaining the parameter and profiles as extra variables. To exclude strict deficiencies it suffices to test rational intervals, with positive gaps, and smooth nonnegative cutoffs $`b_j\le1`$ in the corresponding segment heights, supported on strict shortfalls with fixed margin. Localize the parameter in a small ball so constant thresholds suffice. For endpoint intervals use the specified forward or inverse vector. These smooth cutoffs can use the Hilbert–Schmidt height in place of operator height. Condition on the independent endpoint lines when applying (2) to the disjoint segments.

The integral of the product of $`k+1`$ such cutoffs against $`k`$ positive closed bounded-potential factors tends to zero, allowing also a positive closed background of bounded mass independent of the tested segments. For this assertion the $`k`$ factors may depend on all the segments. When $`k=0`$ this is (2) with independence. In general use fourth powers of cutoffs, move one $`dd^c`$ onto the smooth test and cutoffs, and use boundedness of the potential. A term differentiated in just one cutoff sacrifices at most that cutoff. Its derivatives are bounded in the integral by a constant times smooth background, curvature or energy of that segment, with energies dominated by positive closed forms as in Section 2.2. These can be put in the background of the induction for the remaining segments. For a cross term in $`i,j`$ use

```math
b_i^3 b_j^3 |db_i|\,|db_j|
\ \le\ \tfrac12\left(b_j^4 |db_i|^2+b_i^4 |db_j|^2\right)
```

in the corresponding positive form pairing, by Cauchy–Schwarz. The same induction applies. Extra cutoffs may be dropped. The induction is for the finitely or countably many indicated backgrounds, with the base estimate conditional on the unused segments and lines. No independence is required of the factors moved by parts.

For $`D`$ take its potential first in this argument. Its bounded truncation suffices **after** moving $`dd^c`$, since the discarded part has exponentially small integral by the deep-tail estimate of Section 2.3, even if a reverse cutoff depends on $`w`$. For $`S`$ first replace $`(s)_+`$ by a smooth convex soft maximum of $`f_M(v)`$ and zero with uniform error $`O(1/n)`$, for example $`(2n)^{-1}\log(1+\|Mv\|^2)`$. The cost after differentiation of the test is $`O(1/n)`$ by the bounded mass estimates on $`D`$. Now move the divisor first as before. The soft maximum has at most exponentially large smooth derivatives, as required for that step. This proves the loss bound. Fixed smooth multipliers or bounded densities relative to the positive backgrounds preserve this zero-mass assertion.

**Shape of the profile.** On an interval of full norm growth $`r(t,u)=c(u-t)`$, at any interior $`z`$,

```math
x(z)=\max\{x(t)-c(z-t),\,x(u)-c(u-z)\}.
\tag{8}
```

The lower bound is (7). For the upper bound split the input at $`t`$ in the two right singular directions of the full interval. The contracting component at $`z`$ is bounded using its final norm and the inverse of the remaining segment. Its exponential height is at most $`x(t)-c(z-t)`$. The expanding input coefficient including input amplitude has height at most $`x(u)-c(u-t)`$, by orthogonality at the end. Propagating to $`z`$ gives the second bound.

Mark a point if arbitrarily small neighborhoods contain deficient subintervals, using the endpoint convention. There are at most $`k`$ marked points for the respective $`k=1,2`$. Off those points (8) holds locally, so the height is locally convex and made of straight pieces of slopes $`-c,+c`$, with only an upward switch possible. On an unmarked initial neighborhood the slope starts at $`+c`$, and on an unmarked final neighborhood it ends at $`-c`$. Equivalently, include the incoming slope $`+c`$ before zero and the outgoing slope $`-c`$ after one. Every downward switch then uses a mark. Local convexity on each intervening interval implies convexity there, so this description includes all possible switches.

It follows that on $`D`$ in the above limiting sense,

```math
x(t)=\min\{tc,(1-t)c+s\},\qquad s=x(1).
\tag{9}
```

For $`S`$ the endpoints are both zero. There are at most two peaks including endpoints and at most one intervening valley. Negative heights, if present, occupy a single interval.

### 3.1. The end norm on these profiles

Use moving unitary determinant-one frames with first column the normalized transported vector. Each step in these frames is upper triangular with diagonal $`a,a^{-1}`$, $`a>0`$. Write its upper entry as $`a b`$. Under composition the shear $`b`$ for the entire word is the sum of step shears multiplied by the inverse squared amplitude accumulated before each step. In particular the shear of a subproduct inserted after time $`t`$ contributes its own shear times $`e^{-2nx_n(t)}`$. Single-step shear magnitudes are at most $`e^{o(n)}`$, uniformly. The triangular norm formula gives

```math
\lim R\le \max\{|s|,\,s-2\min x\}.
```

On $`D`$ the minimum in (9) is $`\min(0,s)`$ and the opposite bound is immediate from the diagonal. Thus

```math
R-|s|\longrightarrow0 \quad\text{in local }L^1(D).
\tag{10}
```

Here integration means against the trace of the normalized divisor. On $`S`$ we claim in the marked limiting measures

```math
\lim R=-2\min x=c\int_0^1{\bf1}_{\{x(t)<0\}}\,dt.
\tag{11}
```

If the minimum is zero the upper bound proves this. If negative, the interior minimum is flanked by two peaks, which exhaust the marks. Take a short interval $`[t,u]`$ around the valley bottom, separated from those peaks, with each side having positive length. Its norm has full growth, strictly larger in exponent than the absolute diagonal log growth $`|x(u)-x(t)|`$. Its off-diagonal entry therefore gives the norm exponent. Its contribution to the full shear has exponent

```math
c(u-t)-(x(u)-x(t))-2x(t)=-2\min x .
```

The two outside sums have strictly smaller upper exponents by the unique minimum. No cancellation changes the exponent. The last equality in (11) follows from the two slopes. The compactness argument allows retaining $`R`$ as one more bounded coordinate, so (10) and (11) hold for every subsequential limit in the stated sense.

## 4. The uniform signed-height law

For a word of relative length $`l`$ let $`D_l`$ denote a projective incidence with independent generic endpoints, divided by $`n`$. Its signed end height is denoted $`s_l`$. We prove

```math
H(s_l)D_l\ \longrightarrow\
\frac{1}{2\chi}\int_{-l\chi}^{l\chi} H(z)\,dz\ T .
\tag{12}
```

More precisely we can pair the difference between the two sides with a fixed smooth test times $`W=\psi(h)dd^ch`$, where $`h`$ is a normalized log expansion from a disjoint block with independent initial line and $`\psi`$ smooth. The right side then still uses this varying $`W`$. It is enough to show the case $`l=1`$ since one can rescale all heights and currents. We give the argument with the optional weight understood. Dropping $`W`$ means using a fixed test only.

First the unweighted-in-height assertion $`D\sim T`$ follows from (5) at the end, and Section 2.2 with the independent weight. Here $`\sim`$ denotes errors tending to zero in the specified pairings. We need the signed first moment. By (1) and (5),

```math
sD\ \sim\ f F-g G+f G-g F\ \sim\ f F-g G .
\tag{13}
```

Indeed the two crossed terms both give $`t(1-t)\chi T`$ in these pairings. First replace the scalar height against the independent curvature and background, then the curvature, approximating the continuous coefficient uniformly. The angular replacement for this linear test is covered by Section 2.3.

For a subword, $`f F`$ in these pairings equals up to $`o(1)`$ its signed moment on the incidence with the same input line and an auxiliary generic output. Use (5) at the unsplit end with test $`f`$ and the unused uniform output. The term $`-gG`$ gives the corresponding **forward** signed moment on the second subword: use an auxiliary generic input and the same output, then invert the word and use (1). Hence (13) is additive under splitting, with the two endpoints at the split chosen the same independent generic line. For any fixed integer $`m`$ subdivide into $`m`$ equal pieces. On each, the absolute signed height is at most $`\sup\chi/m+o(1)`$ by (4). The sum of the positive masses against a common cutoff and the positive background is bounded independently of $`m`$ in the limit, by the unweighted-in-height assertion on each subword ($`lT`$), with optional background $`dd^ch`$. Consequently the signed moment vanishes by sending $`m`$ to infinity.

Now (5), tested with $`f`$, gives

```math
fD\sim t(1-t)\chi T,
```

since $`f F`$ has vanishing signed moment. By (9) we may replace $`f`$ on this incidence by $`\min(t\chi,(1-t)\chi+s)`$. This is true also with $`W`$ by the independent-background version of the loss bound. The mean of this minimum under the uniform law on $`[-\chi,\chi]`$ is $`t(1-t)\chi`$. As $`t`$ runs through the rational splits, the kinks run densely through the interval after division by $`\chi`$. Piecewise linear approximation, using the mass and first moment already proved, gives (12) for every continuous height test, including continuous dependence on the parameter. This argument uses only uniform approximation on compact sets, since $`\chi`$ is bounded below there. In particular

```math
S\longrightarrow dd^c(\chi T/4)=T^2/4.
\tag{14}
```


The same law (12) holds with $`s_l,D_l`$ replaced by $`f_C(v), F_C(v)`$ for a word of relative length $`l`$. Indeed use the unsplit replacement with test $`H(f_C(v))`$ and an auxiliary uniform output line. Smooth $`H`$ suffices by approximation. This also works with the optional $`W`$ since the unsplit output is independent of all differentiated factors. As a consequence for the two independent parts of the original split, the joint limiting measure of $`f,g`$ against $`FG`$ is

```math
{\bf1}_{[-t\chi,t\chi]}(z){\bf1}_{[-(1-t)\chi,(1-t)\chi]}(y)
\ \frac{dz\,dy}{4\chi^2}\,T^2 .
\tag{15}
```

To see the last passage explicitly, use a separated height test and apply the weighted assertion to the first factor. For the second factor the fixed curvature $`T`$ in the resulting pairing is allowed by smooth regularization: moving the error in potential onto $`\psi(g)G`$ and the test costs a bounded multiple of that error by Section 2.2. Continuous scalar coefficients are approximated first. Apply the unweighted assertion to this second factor, then use uniform approximation by sums of separated tests.

## 5. The negative height distribution on the vector layer

Fix $`0<t<1`$ rational. On $`S`$ we have $`f=g`$. For the common value $`z<0`$ the local limiting measure is

```math
{\bf1}_{-\min(t,1-t)\chi<z<0}\,
\frac{\chi+2z}{4\chi^2}\,dz\, T^2 .
\tag{16}
```


To prove it, let $`a`$ be a smooth height test compactly supported in the negative half-line. Smooth the positive part by a convex function $`p_\epsilon`$ within $`\epsilon`$ of it, with $`p_\epsilon''`$ a probability mollifier supported in $`(-\epsilon,\epsilon)`$. Replacing $`S`$ by $`dd^c p_\epsilon(s)\wedge D`$ in the pairing with $`a(f)`$ costs $`O_a(\epsilon)`$ uniformly, by moving derivatives and using the mass bounds on $`D`$. Since $`s`$ is pluriharmonic there, the new expression is

```math
a(f)p_\epsilon''(f-g)\,E_{f-g}\wedge D .
```

For fixed small $`\epsilon`$ use (6) to replace $`D`$ by $`F+G`$. Both heights are now restricted to compact subsets of the negative half-line. The terms $`E_f F`$ and $`E_g G`$ vanish in the limit with these cutoffs by (2) applied to the missing independent height against bounded masses. The cross terms vanish by Cauchy–Schwarz. The two remaining terms are $`F E_g`$ and $`G E_f`$.

For the first, use separated smooth tests $`a_1(f)b(g)`$ supported at negative heights and put

```math
P(x)=\int_x^\infty(y-x)b(y)\,dy.
```

Then $`P''=b`$, and $`P`$ vanishes above a strictly negative threshold. In the pairing,

```math
a_1(f)b(g)F E_g
= a_1(f) F\,dd^c P(g) - a_1(f)P'(g) F G .
```

The first term tends to zero by moving derivatives, because $`P(g)`$ is atypical against all those independent derivative masses. The second is given by (15). Thus on the negative quadrant, with $`a_0=t\chi`$, $`b_0=(1-t)\chi`$, the density of $`F E_g`$ in $`(z,y)`$ is

```math
{\bf1}_{-a_0<z<0,\,-b_0<y<0}\frac{b_0+y}{4\chi^2}\,T^2.
```

For $`G E_f`$ the numerator becomes $`a_0+z`$. Bounded masses extend this computation to the joint test at fixed $`\epsilon`$. Add and pass to the diagonal by sending $`\epsilon`$ to zero. The boundaries of the intervals affect only a null set of $`z`$ for every parameter. This proves (16).

We can now integrate (11). For completeness take any subsequential limit with the profiles and parameter retained, initially against a smooth positive test form. The negative-height marginal (16), first proved at rational times, extends to every interior time on continuous tests supported at negative heights, by path continuity and continuity of the right side. Monotone approximation then permits the indicator of negative heights. Hence, using $`v_0=\min(t,1-t)`$ for the inner integration,

```math
\begin{aligned}
\lim R S
 &=\chi T^2\int_0^1\int_{-v_0}^0 \frac{1+2x}{4}\,dx\,dt\\
 &=\frac{\chi T^2}{4}\int_0^1 (v_0-v_0^2)\,dt\\
 &=\frac{\chi T^2}{4}\left(\frac14-\frac1{12}\right)=\frac{\chi T^2}{24} .
\end{aligned}
\tag{17}
```

The two integrals of the minimum and its square are twice the integrals of the first and second powers on the left half-interval, respectively. Here the change of variable is $`z=\chi x`$. The equality holds against every smooth test by linearity, and all subsequences give the same answer.

### A distributional check of (17)

Here is a further consequence of (11), (14) and (16). It also checks the coefficient without assuming the value of the integral in (17). For continuous $`H`$ on the nonnegative half-line one has locally

```math
H(R/\chi)S\ \longrightarrow\
 \left(\frac{H(0)}8+\frac14\int_0^1 H(r)(1-r)\,dr\right)T^2 .
\tag{17a}
```

Indeed, in any subsequential limit of the marked measures for a positive test form, write $`r`$ for the limit of $`R/\chi`$. We have $`0\le r\le1`$. Write $`y=-x(t)/\chi`$ for the normalized depth when the height is negative. By (11) and the two slopes, a nonempty negative interval consists of a descent and an ascent and reaches depth $`r/2`$. For each profile its time measure at strictly positive depths is therefore $`2{\bf1}_{0<y<r/2}\,dy`$. This remains true for $`r=0`$ with zero density.

On the other hand (16) gives, after integrating in time, the current-valued depth density

```math
\frac{1-2y}{4}\int_y^{1-y}dt\,T^2
 =\frac{(1-2y)^2}{4}T^2,\qquad 0<y<1/2.
```

Here the change of variables $`z=-\chi y`$ can be made inside each parameter fiber by using continuous tests in parameter and height, first away from zero. Hence twice the mass of profiles with $`r>2y`$ equals this coefficient times the pairing with $`T^2`$, initially for almost every $`y`$. Right continuity of the tail gives the identity throughout that open interval. The tail at $`r>u`$ is $`(1-u)^2 T^2/8`$ for $`0<u<1`$, so there is no atom at one and the positive part has density $`(1-r)T^2/4`$. By (14) the remaining mass is $`T^2/8`$ at zero. This proves (17a) by uniqueness and linearity. At $`H(r)=r`$ the coefficient is $`(1/2-1/3)/4=1/24`$. Multiplication by the continuous $`\chi`$ recovers (17).

## 6. The second and third projective constraints

Add independent generic pairs $`(v_2,w_2),(v_3,w_3)`$ to $`(v_1,w_1)=(v,w)`$. Let $`D_j`$ denote the intersection of the first $`j`$ incidences divided by $`n^j`$, so $`D_1=D`$. On $`D_{j-1}`$ the next normalized divisor has potential

```math
u_j=n^{-1}\log|\det(Mv_j,w_j)| .
```

For a fixed matrix the probability over the new pair of $`|u_j-R|>\epsilon`$ is exponentially small, uniformly in that matrix. Indeed use the component of $`v_j`$ in the top right singular direction, then the chordal distance to $`w_j`$. The deterministic upper error is zero. Integrating the tails and using the same bound with an exponential moment of $`n|u_j-R|`$ of sufficiently small order shows that

```math
\int |u_j-R|\,d\mu_n\ \longrightarrow 0
\tag{18}
```

locally almost surely for any of the bounded-mass positive measures $`\mu_n`$ below formed before the new pair. For example condition on all preceding data, normalize the measure on the compact set to a probability if nonzero, and apply Jensen and the exponential tail. Uniform boundedness of the masses then suffices. Use this first on $`D`$, giving by cutoffs the bounded local mass of $`D_2`$ and $`D_2\to dd^c(\chi T/2)=T^2/2`$ from (10), (12). It applies also on $`S`$ and on $`D_2`$ for the next pair. All these assertions hold simultaneously on a countable exhaustion.

On $`D_2`$, $`R=|s|+O(1/n)`$ uniformly: in the two fixed input and output bases the matrix is diagonal with entries of moduli $`e^{ns}`$ and a fixed positive constant times $`e^{-ns}`$, by determinant one. Consequently we need the limit of $`|s|D_2`$. On the first incidence

```math
|s|D_2=|s|\,dd^c(u_2-|s|)\wedge D
```

since $`dd^c|s|\wedge D=2S`$ is carried by $`s=0`$. In the pairing, move $`dd^c`$ onto $`|s|`$ and the test. The principal term is $`2u_2 S`$, which gives $`2RS+o(1)`$ by (18). We justify the cross terms and the integration by parts at the corner next.

For a fixed $`n`$ first use smooth approximations $`b_\eta(s)`$ to $`|s|`$ on the **weight** side, with $`|b_\eta'|\le1`$, and with $`b_\eta''`$ a nonnegative approximate identity of mass two. The measures $`dd^c b_\eta(s)\wedge D`$ converge weakly to $`2S`$ and have bounded mass by the cutoff estimate. In integrating $`u_2`$ against these measures for fixed $`n`$ one can indeed pass to the limit for almost every new pair along a subsequence. Truncate the logarithm below. The truncated integrand is continuous on each compact set. The discarded integrals tend to zero in mean over the new pair uniformly in $`\eta`$ by the same angular tail estimate used in (18). Thus convergence holds in mean, and a subsequence works almost surely. A countable set of $`n`$ and tests suffices. The part on the differentiated-weight side involving continuous $`|s|`$ vanishes in this limit. The terms on the original side converge by uniform approximation and local finiteness.

For the cross terms it is enough that $`u_2-|s|`$ tends to zero in local $`L^2(D)`$ and that $`ds`$ has bounded local energy on $`D`$. The first follows from (10) and boundedness for $`R-|s|`$, and from (18) also with the square of the error, by integrating the stated exponential tail (the expected squared error against a normalized measure is $`O(n^{-2})`$, summable). The second follows from $`s=f_M(v)`$ with the mass estimates. Apply Cauchy–Schwarz with the uniform slope bound. Terms with both derivatives on the test vanish as well. Thus the slope jump contributes exactly twice the value in (17). We obtain

```math
R D_2\ \longrightarrow\ \chi T^2/12 .
```

Finally $`D_3=dd^c(u_3 D_2)`$, so (18) gives $`D_3\to T^3/12`$.

A Möbius transformation is specified uniquely and holomorphically by the images of three distinct lines when those images are distinct. Consequently $`D_3=n^{-3}[M=h]`$ with the same multiplicities. For almost every fixed input triple the output triple has smooth positive density on the space of distinct triples, which identifies with the group. Fubini therefore gives the claimed order of the two generic quantifiers. This completes the proof.

## References and conventions

* R. Dujardin, [Bifurcation currents and equidistribution in parameter space, Question 4.16](https://arxiv.org/abs/1111.3989).
* B. Deroin and R. Dujardin, [Random walks, Kleinian groups, and bifurcation currents](https://arxiv.org/abs/1011.1365). The one-word trace theorem is context. The probabilistic input is specified in Section 2.1.
* The psh products here use the continuous-potential case of Bedford and Taylor's local complex Monge–Ampère theory. All products on the transverse projective incidences can equivalently be taken in their smooth local charts. The tightness and differentiation estimates needed above are included in the proof.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
