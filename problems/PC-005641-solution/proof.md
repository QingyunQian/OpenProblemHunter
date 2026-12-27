# Transport without an imaginary boundary frequency

**The jump rule does not extend in general.** I take the proposed diagnostic to be a loss of stability of the followed frozen configuration through a localized Bogoliubov mode becoming imaginary, with the displacement obtained by composing the ensuing jumps. This is the mechanism at issue in [Bestler and Zilberberg](https://arxiv.org/abs/2508.12101). In two nonlinear pumps below, even a search over **all** modes finds no such event. An empty jump list would give zero. The actual adiabatic displacements are 1 and 1/2 cell per cycle respectively. Both pumps have trivial linear bands. I also give a certified strong-Kerr finite-rate example in which the same empty list is compatible with both complete transport and severe loss of quantization. The finite-rate criterion is oscillatory.

## 1. The test on off-diagonal Aubry–André–Harper pumps

I use two cases from [Tao, Zhang and Xu, Eqs. (1)–(3) and Figs. 2–3](https://arxiv.org/pdf/2502.06131). They already reported stability of the instantaneous solitons and agreement of slow dynamics with the adiabatic prediction, as well as both transport effects. I use those results as prior work. My addition is a finite-ring certificate and the implication for the proposed instability mechanism. I certify stability **between** samples, including a narrow soft part of the fractional branch, and establish the adiabatic limits on specified rings. The instantaneous energy Hessian also gives a useful positive prediction by continuation even when the jump rule fails.

Use sites $`j`$ starting at zero and reduced time $`a=t/T`$, one cycle per unit of $`a`$. In the gauge of a unit-norm field the equation is


```math
i\dot\psi=H(a)\psi+g|\psi|^2\psi,\quad
 H_{jj}=m_j,\quad H_{j,j+1}=H_{j+1,j}=-1-0.05\cos[2\pi(a-qj/p)] .
```


Products with $`g`$ are componentwise. The arrays below repeat every $`p`$ sites. I absorbed the source norm into $`g`$.

* $`p=3,q=1`$, ring of 30 sites, $`m=(-.2,-.2,.04)`$, $`g=(-1.84,-1.84,-2.3)`$.
* $`p=5,q=2`$, ring of 40 sites, $`m=(-.2,-.2,.2,-.02,.2)`$, $`g=(-1.474,-1.474,-2.926,-2.596,-2.926)`$.

For both, contracting the cosine amplitude to zero keeps all the linear bands separated. Indeed away from periodic and antiperiodic Bloch conditions a double eigenvalue is impossible. It would require the real two-dimensional transfer matrix to be a nonreal scalar times the identity. At the two edges I checked a mesh of 128 phases and 33 amplitudes from zero to full strength. The minimum spacings exceed $`0.05-0.0002-10^{-11}`$, as verified below. Between nodes the operator norm changes by at most $`0.1(\pi/128+1/64)`$ by row sums. Twice this still leaves a positive gap. All linear Chern numbers thus vanish since the contracted problem has no time dependence.

### Continue the stationary solution and test its entire spectrum

For real $`u`$ and frequency $`\mu`$ write


```math
L_-=H+\operatorname{diag}(gu^2)-\mu I,\quad
 L_+=H+3\operatorname{diag}(gu^2)-\mu I,\qquad
 R(z,a)=\binom{L_-u}{(1-u^Tu)/2},\quad z=(u,\mu).
```


Then $`J=R_z`$ is $`L_+`$ bordered by $`-u`$ on the right, $`-u^T`$ below and zero in the corner. On the norm sphere modulo overall phase the two real Hessian blocks, up to a common factor, are $`A,B`$ given by $`L_+,L_-`$ restricted as forms to $`u^\perp`$. With a common orthonormal basis there, the linearized equations are $`\dot X=B Y,\ \dot Y=-A X`$. Thus $`A>0`$ implies $`B\ge A>0`$ and positive squared frequencies, the spectrum of $`B^{1/2}AB^{1/2}`$. There is no nontrivial soft zero or complex instability either. The discarded zero pair belongs to phase and normalization.

The stationary branch is the one near the normalized sech profile centered at $`j=1/2`$ in the sense specified by the initial Newton solve in [check.py](check.py). Its exact initial root is isolated by the tests below. Continue it for $`P=1`$ cycle at $`p=3`$, $`P=2`$ at $`p=5`$. Here are the results. The frequencies and minima in the last two columns are mesh estimates at spacing $`1/1024`$ cycle. The strict positivity test uses the entire parameter intervals.

| sites | center at integer cycles, in sites | number of validated intervals | smallest sampled eigenvalue of A | smallest sampled frequency |
|---:|---|---:|---:|---:|
|30|0.5, 3.5|1024|0.027306|0.100342|
|40|0.5, 3, 5.5|3158|0.001635|0.030790|

The circular position is the unwrapped phase of $`\sum_j u_j^2 e^{2\pi i j/n}`$ times $`n/(2\pi)`$ on an $`n`$-site ring. Its argument in this definition never becomes singular. At the final cycle the full profile is the exact translate by $`p`$ sites. On the second ring, the endpoint after just one cycle has the inequivalent center 3. It takes two cycles to return modulo cell translations. Thus the continuing branch, or permutation of translates and distinct stationary profiles, predicts the displacement. The derivative $`dz/da=-J^{-1}(\partial_aH\,u,0)^T`$ is one way of making the local continuation prediction. For the two pumps here the transition between cells is smooth.

### Why the adiabatic prediction is dynamical

Consider a fixed finite number of cycles and $`\epsilon=1/T`$. Start at the stationary state. The phase-reduced finite-dimensional Hamiltonian has a smooth branch of uniformly strict minima with positive Hessians by compactness. In smooth Darboux charts centered on the branch its slow frame adds a smooth $`O(\epsilon)`$ term to the Hamiltonian. To see this locally, use a fixed Darboux chart and translate its origin by the moving minimum. The extra constant velocity is generated by a linear Hamiltonian. Denote the resulting Hamiltonian by $`K(y,a,\epsilon)`$.

By the implicit function theorem its instantaneous minimum $`y_*(a,\epsilon)`$ lies at $`O(\epsilon)`$ with $`a`$-derivative also $`O(\epsilon)`$. Along a true trajectory the excess energy $`E=K(y,a,\epsilon)-K(y_*,a,\epsilon)`$ is comparable to $`|y-y_*|^2`$. Only explicit time derivatives contribute to $`\dot E`$. Taylor expansion of $`\partial_a K`$ gives


```math
|\dot E|\le C\epsilon E+C\epsilon^2\sqrt E ,
```


since $`\partial_a\nabla_y K(y_*)=-K_{yy}(y_*)\partial_a y_*=O(\epsilon)`$. Gronwall on $`\sqrt E`$ gives a tracking error $`O(\epsilon)`$, which closes the local estimate and propagates through finitely many chart changes. This proves the stated adiabatic displacements and explains why the soft but positive Hessian matters.

At finite rates I integrated the full equations using DOP853 with the initial frequency subtracted as a global phase. Selected results are cumulative displacements in cells and final squared overlap with the adiabatic translate.

| T | three-site pump, one cycle | overlap | five-site pump, cycles 1 and 2 | overlap |
|---:|---:|---:|---|---:|
|50|1.1232|0.9842|0.4376, 1.0339|0.9832|
|200|1.0486|0.9975|0.4329, 1.1140|0.9607|
|1000|1.0009|0.99999|0.4894, 1.0308|0.9971|
|3000|1.0008|0.999999|0.4944, 0.9951|0.99987|

The errors need not decrease monotonically. At $`T=200`$ tightening both tolerances by 100 gives the same displayed displacements. Doubling ring lengths gives 1.0508 and (0.4347, 1.0637). Finite-rate radiation and recurrences are size sensitive, particularly for the second fractional cycle. On the larger rings sampled minimum frequencies remain about 0.1003 and 0.0308. [Output and controls](output.txt) distinguish the numerical dynamics from the validated stationary branches. No infinite-chain extrapolation is used.

## 2. A finite-rate test with a quantitative breakdown criterion

To resolve changes with speed without a time mesh, consider a two-stroke nonlinear Rice–Mele pump, in the limit of alternating active bonds. Label sites $`A_j,B_j`$ at $`j,j+1/2`$ in cell units. On each active ordered pair $`z=(z_1,z_2)`$ use the Hamiltonian


```math
{\cal H}=z^\dagger K(s)z-\frac12(z^\dagger z)^2-
              \frac\eta2(|z_1|^4+|z_2|^4),\qquad
 K(s)=-\cos(\pi s)\sigma_z-\sin(\pi s)\sigma_x .
```


Use $`i\dot z=\partial_{\bar z}{\cal H}`$ and $`s\in[0,1]`$ in a stroke of duration $`\tau`$. First activate all $`(A_j,B_j)`$, then all $`(B_j,A_{j+1})`$. Repeat. The single-particle matrix joins continuously. The switched pair-density interaction gives a piecewise smooth pump. At the join the stationary compact solution occupies one site and matches on the two sides. Start with one unit of norm at $`A_0`$. The full empty lattice is included.

At $`\eta=0`$ the localized lower stationary branch has frequency $`-2`$, below the surrounding empty-pair bands at $`\pm1`$. Its nontrivial internal Bogoliubov frequency is 2, those on the other dimers are 1 and 3. The nonlinear shift isolates the compact excitation. Yet along the active pair trajectory the density nonlinearity is a scalar phase. In the rotating frame $`e^{-i\pi s\sigma_y/2}`$ the effective traceless generator is $`-\sigma_z-\pi\sigma_y/(2\tau)`$. Thus either input site transfers to the opposite site with probability


```math
p_{\rm tr}=1-\frac{\pi^2}{4y^2}\sin^2 y,\qquad
 y=\sqrt{\tau^2+\pi^2/4}.
```


In the second stroke the two populated pairs have just one incoming occupied site each. Writing $`p=p_{\rm tr}`$, the final populations at $`(B_{-1}, A_0, B_0, A_1)`$ are $`(p(1-p),(1-p)^2,p(1-p),p^2)`$. The exact displacement and the target probability are both $`p^2`$.

For loss of quantization defined as a deficit greater than $`\delta\in(0,1)`$ after one cycle, the exact condition is


```math
\frac{\pi^2}{4y^2}\sin^2 y>1-\sqrt{1-\delta}.
```


There are finite-speed returns to perfect transfer at $`y=k\pi`$. The same frozen stability test predicts none of the losses or returns. The relevant dynamics is a **forced** excitation of stable modes. In general the deviation from a moving stationary state has a source proportional to minus its time derivative. Even before large deviations, the response includes integrals with dynamical phases, information absent from a count of instabilities.

This example persists when the nonlinearity also affects populations within each active bond. For $`0<\eta\le0.003`$ and pair mass $`m\le1`$, the stationary lower spin direction $`r`$ on the unit Bloch sphere aligns with


```math
d+(\eta m/2)r_z e_z,\qquad d=(\sin\pi s,0,\cos\pi s).
```


The map to the normalized right side has Lipschitz constant at most $`(\eta m/2)/(1-\eta m/2)`$ by differentiating along the ball. The constrained energy per norm has positive tangent curvature at least $`1-\eta m`$ there. For $`m=1`$ the occupied frequency is $`-1-\eta/2-|d+(\eta/2)r_z e_z|\le-2`$, so the other dimers remain gapped. No instability is introduced.

Removing pair scalar phases, Duhamel bounds the change of a normalized pair state over a stroke by $`\eta m\tau`$ in norm. This bounds the absolute change of either site probability by the same amount, by pure-state trace distance. Let $`P_1`$ be the first transfer probability, $`R,L`$ the second conditional transfers to the right and left. The displacement is $`[P_1(1+R)-(1-P_1)L]/2`$. Consequently


```math
|\Delta x-p_{\rm tr}^2|\le 2\eta\tau .
```


This supplies a guaranteed breakdown region and a guaranteed success region with a buffer at the threshold. For a 10% tolerance and $`\eta=0.003`$, the bounds already imply failure at $`\tau=1`$ and success at $`\tau=\pi\sqrt3/2`$ and 10. Direct integration gives displacements 0.1204672, 0.9999994 and 0.9801737 respectively. For the initially upper state the code conjugates and applies $`i\sigma_y`$, interchanging the sites and reversing the sign of the residual Kerr term, up to a scalar phase. The finite-rate formulas concern an initially prepared soliton over one cycle. For an imperfect output, later cycles can also depend on phases between populated inputs.

### Strong Kerr test and a certified change of outcome

The $`\eta=0`$ calculation above is a linear transport control after rephasing. The tiny positive $`\eta`$ examples only test continuity from that control. Now take **$`\eta=1.8`$**. This is close to softening of the symmetric dimer at 2. It changes the populations substantially.

To see there is still no jump, put $`\kappa=\eta m/2\le.9`$. The constrained energy per particle, apart from a constant, is $`-d\cdot r-\kappa r_z^2/2`$. Its lower solution satisfies $`(\lambda I-\kappa e_z e_z^T)r=d`$, where


```math
\frac{\sin^2\pi s}{\lambda^2}+
 \frac{\cos^2\pi s}{(\lambda-\kappa)^2}=1,\qquad
 \lambda\ge1.
```


The left side is at least one at 1 and strictly decreasing thereafter. The uniquely defined branch is smooth, connects the two sites and has constrained Hessian bounded below by $`1-\kappa\ge.1`$. Indeed, for any other unit vector the energy difference is half the quadratic form of the displayed positive matrix on the difference of the two vectors. The internal frequency at the midpoint is $`2\sqrt{1-\kappa}`$ by linearizing the Bloch equation. For unit mass the carrier frequency $`-1-\eta/2-\lambda`$ also stays below the empty-pair bands. The switch preserves the followed state and each one-sided gap. The usual slow limit follows here stroke by stroke from tracking a smooth uniformly elliptic minimum (or the positive Hessian estimate in Section 1). The mass left on the wrong pair after the first slow stroke vanishes and the right pair has the same lower-branch gap uniformly in its mass.

The finite-rate calculation has a simple prediction algorithm. Integrate the normalized Bloch vector on $`0\le s\le1`$ via


```math
r'=-2\tau(d+\kappa r_z e_z)\times r .
```


For the first and right strokes start at $`e_z`$ and return $`(1-r_z(1))/2`$. On the left start at $`-e_z`$ and return $`(1+r_z(1))/2`$. The three masses are $`1,P_1,1-P_1`$, so the first stroke changes the nonlinearities seen in the second. Use the displacement formula above, counting the residual $`B`$ sites with their signed half-cell positions. The table reports displacements. Radii from the integer certificate are below $`10^{-10}`$ before rounding.

|$`\tau`$|linear population control|$`\eta=1.8`$|
|---:|---:|---:|
|2.4|.956797|.641576|
|2.7|.999838|.702977|
|5.5|.957459|.700732|
|6|.999161|.714884|
|16|.997518|.899394|
|16.1|.996159|.900798|
|17|.983846|.906820|
|20|.989279|.914683|

At 6 the lower-branch transfer on the first stroke is .84735, the right transfer .86711 and the left transfer .99792. The partial reflection and the leftward stroke are both significant. By continuity there is a 10% tolerance crossing between 16 and 16.1 for this strongly nonlinear pump. No uniqueness of that crossing is assumed. A frozen imaginary-frequency criterion gives identical empty lists on both sides, also at 2.7 and 6 where the linear answer misses the nonlinear displacement by more than a quarter of a cell.

### How the error bounds are verified

[kerr.py](kerr.py) uses 288 equal subintervals. In each local coordinate $`v\in[0,1]`$ build degree-40 polynomials for the three components and $`(\sin\pi s,\cos\pi s)`$ by coefficient recursion with denominator $`10^{82}`$. End values initialize the next segment exactly. Use the two linear differential equations for sine and cosine, and the rational approximation from $`16\arctan(1/5)-4\arctan(1/239)`$ with 92 terms of each alternating series. The first omitted terms and rounding give error below $`2\cdot10^{-82}`$ in $`\pi`$.

For every segment sum absolute coefficients of the residual **through degree 80**, including the discarded terms from products. Summed over segments, call these bounds $`B_r,B_d`$ for the spin and trigonometric equations. They bound the integrated Euclidean norm of each defect since $`|v|\le1`$ and integration uses the local equation with the local step factor. The trig generator is skew, so its uniform error is bounded by $`\epsilon_d=B_d+2\cdot10^{-82}`$. An approximate spin trajectory $`\tilde r`$ and mass $`\tilde m`$ with mass error $`\epsilon_m`$ obey


```math
\sup\|r-\tilde r\|\le
 3^{\lceil\eta\tau\rceil}
 [B_r+\tau(2\epsilon_d+\eta\epsilon_m)].
```


Indeed use the **approximate** effective field crossed with the error (zero contribution to norm growth), plus the difference of fields crossed with the **exact** unit spin. Since $`0\le\tilde m\le1`$ the feedback Lipschitz factor is at most $`\tau\eta`$. Integrate the scalar inequality and use $`e<3`$. Halve each spin radius for transfer probabilities, rounding outward, and use the first probability radius as the next mass uncertainty. On the probability cube the displacement error is bounded by twice the first probability radius plus the two conditional radii and rounding. The decisions use only integers. Independent direct complex-amplitude integration, retaining scalar phases, is also included in [the output](output.txt).

## 3. Reproducible continuation certificate

This section specifies the checks in `certify` and `linear` in [check.py](check.py). Run with assertions enabled. The stationary certificates use integer and rational inequalities. Floating solves provide candidate vectors and inverse matrices. The tests do not assume they are accurate.

### Branch existence, continuity and stability

On an interval of length $`h`$ cycles let $`s\in[0,1]`$ and let $`\bar z(s)`$ be the quadratic interpolating the two endpoint vectors and their midpoint. Write it as $`v+s(y-v)+s(s-1)e`$ with $`e=2(v+y-2w)`$, $`w`$ the midpoint vector. The certificate uses upper bounds


```math
V=\|y-v\|+\|e\|,\quad B=2\|e\|,\quad
 U=\max(\|v_u\|_\infty,\|y_u\|_\infty)+\|e\|/4+r,
 \qquad r=10^{-5}.
```


Here $`V,B`$ bound first and second derivatives, $`U`$ bounds site amplitudes in the tube of radius $`r`$. For $`G=\max|g|`$ the Jacobian is Lipschitz in $`z`$ with constant $`\ell=6GU+2`$. The $`s`$-derivatives of $`H`$ of order $`k=1,2,3`$ have norm at most $`0.1f^k`$, $`f=44h/7`$. The third derivative of $`R(\bar z(s),a+hs)`$ has norm bounded by


```math
M=\frac{f^3(1.000001+\|e\|/4)+3f^2 V+3fB}{10}
       +6G(V^3+3UVB)+9VB.
```


The last term bounds the derivatives of $`-\mu u`$ and $`-u^T u/2`$. Hence the residual is at most $`10^{-10}+0.0081 M`$ by quadratic interpolation. The three knot residuals are checked below $`10^{-10}`$ and $`\max|s(s-1)(s-1/2)|/6<0.0081`$. The scalar remainder bound applies by projection onto any unit vector.

Let $`K`$ be the rounded candidate inverse of $`J`$ at the midpoint, $`F`$ an upper bound on its Frobenius norm, and $`r_K`$ an operator upper bound on $`\|I-KJ_{\rm mid}\|`$. At each $`s`$ use the fixed point map $`z\mapsto z-KR(z,a+hs)`$. On the radius-$`r`$ ball about $`\bar z(s)`$ an upper Lipschitz bound is


```math
Q=r_K+F\left((\ell V+0.1f)/2+\ell r\right).
```


Bisect until $`F<1000`$ and $`Q+F(10^{-10}+0.0081 M)/r<0.81`$. This proves contraction, containment, invertibility of $`K,J`$ and a unique smooth root in the ball. Neighboring intervals use exactly the same vector at the join. Their unique roots agree. At each knot the root is within $`1000\cdot10^{-10}/0.19`$ of its candidate. At the final endpoint the candidate differs from the translated first one by less than $`10^{-8}`$. The translated exact root therefore belongs to the final ball. The same argument with reflections about the listed centers proves the endpoint symmetries, including the intermediate integer cycle. These reflections preserve the frozen coefficients at integer $`a`$.

At the first candidate the program checks $`L_++10uu^T-0.001 I>0`$ with rational matrix entries by fraction-free symmetric elimination. The margin covers the tiny trigonometric error below and perturbation to the true initial vector. Indeed the norm change in the unshifted matrix on this ball is below $`(6GU+2+21)r<0.001`$, using $`G<3`$ and $`U\le1.001`$ at this knot. Thus $`A>0`$ initially. A zero constrained eigenvalue anywhere would make the bordered $`J`$ singular. Its invertibility proves positivity throughout.

For position, use the moving reference $`c=1/2+pa/P`$. At every accepted left endpoint the candidate rms wrapped distance weighted by squared amplitudes is below $`n/8`$. Through the interval it is at most


```math
n/8+(n/2)(V+r)+ph/P < 0.135 n
```


by the triangle inequality, with the reference shift evaluated on the unit true state. Hence the circular moment relative to $`c`$ has strictly positive real part by $`\cos x\ge1-x^2/2`$. This fixes the winding and selects the correct centers at the reflection points.

### Arithmetic

The solution candidates have denominator $`Z=10^{14}`$. Each hopping is rounded with error $`<2/Z`$. To see this, `off` reduces the angle by symmetry to $`[0,\pi]`$, uses $`\pi`$ rounded on scale $`10^{20}`$ and sums the cosine series through degree 40 with integer flooring. The bound on $`\pi`$ follows from the alternating Machin series checked in the code, allowing a further $`10^{-20}`$ for truncation. For the Taylor terms each flooring error is below one scaled unit. From the second update on the multiplier has magnitude below $`0.83`$, so accumulated series rounding, angle error and Taylor tail together cost less than $`10^{-15}`$ before the final hopping rounding. The resulting matrix norm error is below $`4/Z`$. Exact residual checks allow less than $`10^{-12}`$ per component with those rounded hoppings.

For the inverse test, $`K`$ has denominator $`10^6`$ and $`J`$ is floored on scale $`10^7`$, incurring total entry error below $`2\cdot10^{-7}`$ including hopping rounding. The script bounds the residual of their product by the maximum absolute row or column sum plus $`2(n+1)F\cdot10^{-7}`$. The signed 64-bit product is safe by the asserted entry bounds, since $`41\cdot10^9\cdot10^8<2^{63}-1`$. Row and column sums are taken after reducing to residuals of magnitude below $`10^{13}`$. Other large integer operations use arbitrary precision.

For the separate linear gap check, the two Bloch edge matrices have rational approximations at each mesh point. For a cyclic Jacobi matrix with off-diagonals $`b_1,\ldots,b_p`$, expand the characteristic determinant of $`H-tI`$ as the open determinant minus $`b_p^2`$ times the interior open determinant plus $`2(-1)^{p-1}\prod b_i`$. Integer sign changes in disjoint windows of radius $`10^{-4}`$ around the trial roots account for all $`p`$ roots. The floor in the amplitude homotopy adds at most $`1/Z`$ to the hopping error.

The conclusion is limited to the predictive content of the imaginary-mode jump mechanism. It may still work for models with actual loss of metastability. Stable transport and forced finite-rate errors require additional information even in nearest-neighbor nonlinear pumps.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
