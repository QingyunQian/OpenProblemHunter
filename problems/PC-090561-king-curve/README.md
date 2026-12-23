# Small-number King curves pass a strict binding peak in the scaled depth

For [PC-90561](https://github.com/OpenRSI-Foundation/physics-commons/issues/4122) put

$$
 \delta=\sqrt{4\pi A_0}\,N_{\rm tar},\qquad \chi=a\kappa .
$$

For **all sufficiently small** $`\delta>0`$, the fixed-number germ continues as a regular parametrized curve of compact horizonless stars in $`(\kappa,a)`$ through a finite first strict binding maximum **in $`\chi`$** and on a nonzero interval beyond. Depth stays $`O(\delta^{4/3})`$ on the segment. We prove $`N_a<0`$ on an initial scaled interval independent of $\delta$, and reduce persistence of that sign through the peak to a Newtonian slope test. We do not establish that test. A fold of the projection onto $\kappa$ therefore remains possible.

We use [Lin and Wang, v1](https://arxiv.org/abs/2612.26846v1), in particular Proposition 10.3, Lemma 10.11, equation (10.43) and the Newtonian mass-radius spiral stated in the proof of Lemma 10.12. Their Theorem 8.2 treats large $`A_0 N_{\rm tar}^2`$. Their large fixed-$`a`$ peak argument concerns a different derivative. Here the relevant Newtonian binding function acquires a nonconstant mass factor.

## 1. A scaling uniform down to the germ

Write $`y=\log E_0-\mu`$, $y=\kappa Y$, $v=\sqrt\kappa\,w$ and

$$
 r=\ell s,\qquad \ell=(4\pi A_0\chi)^{-1/2}\kappa^{-1/4},\qquad
 m=\kappa\ell U.
$$

The normalized distribution in the matter integrals is

$$
 F=\frac{\exp(\chi H_+)-1}{\chi},\qquad
 H=\frac{1-e^{-\kappa Y}\sqrt{1+\kappa |w|^2}}{\kappa}.
$$

At zero parameters use the continuous extensions, so $`H(0)=Y-|w|^2/2`$ in the $\kappa$ variable. Define $n=\int Fdw$, $`\rho=\int\sqrt{1+\kappa|w|^2}Fdw`$ and $`P=\int |w|^2 F/(3\sqrt{1+\kappa|w|^2})dw`$. The radial equations become

$$
 U'=s^2\rho,\quad
 Y'=-\frac{U+\kappa s^3P}{s(s-2\kappa U)},\qquad
 Y(0)=1,\quad U(0)=0 .
$$

If $S$ is the first zero of $Y$, let

$$
 D(\kappa,\chi)=\int_0^S(1-2\kappa U/s)^{-1/2}n\,s^2ds.
$$

The number equation and binding are exactly

$$
 \delta=\kappa^{3/4}\chi^{-1/2}D(\kappa,\chi),\qquad
 b=1-U(S)/D. \tag{1}
$$

For each fixed $K$ the positive function $D$ extends $C^1$ with uniformly bounded derivatives for $0\le\chi\le K$ and $\kappa$ sufficiently small. Here are details of the endpoint issue. In the velocity integrals set $`|w|^2=(e^{2\kappa Y}-1)t/\kappa`$, $0\le t\le1$, when $`Y>0`$. Rationalizing $H$ gives a factor $`Y(1-t)`$ times a smooth function. The volume factor is $Y^{3/2}$ times a smooth function times $\sqrt t$, and the exponential quotient has a removable singularity at $\chi=0$. Thus the matter functions extend by zero with two continuous derivatives through $Y=0$. At $\kappa=0$ the positive-$`\chi`$ systems are rescalings of the Newtonian King stars of Lemma 10.11. At $\chi=0$ one obtains the Lane–Emden equation with density proportional to $`Y_+^{5/2}`$, which has a transverse finite zero. Indeed if it stayed positive, $-Y'\ge c s Y^{5/2}$ by monotonicity would give $`Y=O(s^{-4/3})`$, whereas $`-Y'\ge U(1)/s^2`$ forces $`Y\ge U(1)/s`$ at large $s$.

At the center substitute $`U(s)=s^3\int_0^1 t^2\rho(Y(st))dt`$ into the integrated $Y$ equation. On a small fixed interval about the center this operator has Lipschitz constant $`O(s_{\max}^2)`$ on a ball around one, also keeping $1-2\kappa U/s$ bounded away from zero. The contraction and its linearized equation give $C^1$ parameter dependence there. Ordinary ODE dependence and the transverse first zero then extend it to the surface. A compact parameter cover makes the assertions uniform, with $`2\kappa U/s<1`$ throughout. Exterior Schwarzschild matching fixes the time normalization and gives an asymptotically flat horizonless star.

Rearrange (1) as $\kappa D^{4/3}=\delta^{4/3}\chi^{2/3}$. Uniform positivity and bounded derivatives give a unique small root on $`0<\chi\le K`$, with

$$
 \kappa=\delta^{4/3}\chi^{2/3}
 [D(0,\chi)^{-4/3}+O_K(\delta^{4/3}\chi^{2/3})].
$$

Hence $a=\chi/\kappa\to0$ as $\chi\downarrow0$ for each fixed $\delta$. This is the required germ by local uniqueness. The curve is regular because $\chi$ itself is a coordinate on it. It is analytic for positive parameters by Proposition 10.3 and the nonzero derivative of the number with respect to $\kappa$ at fixed $\chi$.

## 2. Binding on the fixed-number curve

Use $`\mathcal M(\chi),\mathcal S(\chi),\beta(\chi)`$ for the Newtonian mass, radius and binding coefficient in the normalization of (10.31)–(10.37) of Lin and Wang. At fixed positive $\chi$ their number scaling is $`\delta=a^{-3/4}(\mathcal M+O(1/a))`$. This follows from their radial scaling and the proper-volume integral, whose leading term equals the Newtonian mass. Equivalently $`D(0,\chi)=\chi^{-1/4}\mathcal M(\chi)`$. By Lemma 10.11 and (1), on every compact positive $\chi$ interval,

$$
 \delta^{-4/3} b\longrightarrow
 B(\chi)=\beta(\chi)\mathcal M(\chi)^{-4/3}.
$$

Only value convergence is needed below. In particular a fixed-$`a`$ peak of $\beta$ is insufficient.

We prove there are finite positive $`\chi_1<\chi_2`$ with $`B(\chi_1)>B(\chi_2)`$. Suppose $B$ is nondecreasing. Put $Q=\mathcal M^{4/3}$ and $`E_c=-\mathcal M/\mathcal S`$. Since $`\beta<3/2`$ and the spiral tends to a positive limiting mass and radius, $B$ tends to a finite limit $`B_\infty`$. Equation (10.43) gives

$$
 \beta'=-\tfrac34 E_c'-\beta\mathcal M'/\mathcal M,\qquad
 (E_c+\tfrac73 B Q)'=Q B'.
$$

Consequently, writing $`Q_c`$ for the limiting $Q$,

$$
 E_c+\tfrac73 B_\infty Q-
 (E_{c,\infty}+\tfrac73 B_\infty Q_c)
 =\tfrac73 Q(B_\infty-B)-\int_\chi^\infty Q(s) B'(s)\,ds .
$$

This is eventually nonnegative since $`\tfrac73 Q(\chi)>\sup_{s\ge\chi}Q(s)`$ there. But the left side measures the displacement of a smooth function of radius and mass with radius derivative $`\mathcal M/\mathcal S^2>0`$ at their limit. The full-rank Newtonian spiral forces both signs arbitrarily late, exactly the value-based consequence used in Lemma 10.12. This contradiction proves the drop.

Choose $`K>\chi_2`$. The drop persists on the fixed-number curve for small $\delta$. Binding initially increases by the germ result of Lin and Wang, and $\kappa$ initially increases by (1). Analyticity at positive parameters makes interior maxima strict and excludes accumulating stationary points on compact interior intervals. Thus there is a first strict maximum before $`\chi_2`$ and the curve continues beyond it.

## 3. The unresolved sign in physical depth

At fixed $\kappa$, $`\partial_a=\kappa\partial_\chi`$. Thus $`N_a<0`$ is exactly $`\chi D_\chi/D<1/2`$. The same inequality is equivalent to $`\kappa'(\chi)>0`$ by (1), since the derivative with respect to $\kappa$ at fixed $\chi$ is positive. Bounded derivatives and positivity prove this on $`0<\chi\le\chi_0`$ independent of small $\delta$. On the remaining compact interval a sufficient test is

$$
 \sup_{\chi_0\le\chi\le\chi_2}
 \chi\,\mathcal M'(\chi)/\mathcal M(\chi)<3/4,
$$

since $`D(0,\chi)=\chi^{-1/4}\mathcal M`$. We have not verified this inequality. The parametric maximum theorem does not assert the desired graph through that maximum or cover intermediate values of the prescribed product.

Run `python3 check.py` for the scaling powers and derivative constants. The spiral input is used analytically, without numerical extrapolation.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
