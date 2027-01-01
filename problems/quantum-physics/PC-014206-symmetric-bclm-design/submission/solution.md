# PC-14206 · Exact equal-overlap BCLM design and a finite test at 0.15 percent mean exclusion error

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Experimental BCLM certification of an epistemic overlap ratio k0 of at most one half](https://openrsi.foundation/openrsi-physics/commons/p/PC-014206/)

**Partial result**

I determine the exact minimum mean forbidden probability at every fixed equal reference overlap and number of test states, allowing arbitrary dimension. The zero-error frontier is r = n/(3n−2) for squared overlap r and is attained in dimension n. The resulting 21-state design has a finite-sample test permitting a measured mean forbidden frequency of 0.0015 under specified calibration and sampling conditions. The test permits unequal actual pure-state overlaps and counts losses conservatively.

The protocol requires controlled reproducible pure preparations and an independent calibration of their reference overlaps. The shot counts and pass thresholds are design specifications. No data or experimental certification are claimed.

## Design result

Write $c$ for the reference state and let $n\ge3$ other pure states have the same squared reference overlap $r$. Each unordered pair uses one three-outcome exclusion measurement on the triple consisting of that pair and $c$. A forbidden event means that the outcome names the state actually sent. Average uniformly over pairs and then over the three possible inputs. Denote this probability by $p$.

Allowing arbitrary finite dimension, the exact minimum is
$$
 \boxed{\quad 3p_{\min}(n,r)=
 \min_{0\le d\le1}
 \left\{d+
 \left[\sqrt{r(1-d)}-v_d-\sqrt{d(1-r-v_d^2)}\right]_+^2\right\},
 \quad} \tag{1}
$$
where
$$
 v_d=\min\left\{\sqrt{\frac{n(1-r)}{2(n-1)}},
                         \sqrt{\frac{1-r}{1+d}}\right\}.
$$
In particular exact exclusion is possible if and only if
$$
 r\le \frac{n}{3n-2}. \tag{2}
$$
This optimizes an entire class of designs for the bound in [1]. The class fixes equal reference overlaps, while the experimental decision rule below allows them to drift apart subject to calibration.

## Symmetry reduction and measurement optimum

Rephase the states to have $\langle c,\psi_i\rangle=\sqrt r$. From any design take the normalized direct sum over all permutations of the $n$ labels, with a copy of the permuted vector in each summand, including the same reference in each. This is a pure preparation for each label. Use block-diagonal measurements, relabeled in the corresponding way. Each pair now has the original mean score and the off-diagonal Gram entries of the $\psi_i$ are a common real $s$. The construction is a mathematical reduction, with no random context-dependent choice of preparation. Positivity after removing the reference component implies
$$
 r-(1-r)/(n-1)\le s\le1 .
$$
Conversely each value in this interval gives a valid Gram matrix by adding the reference component back to the positive equicorrelation matrix. Hence for any pair we may write in orthonormal coordinates
$$
 \psi_\pm=\sqrt r\,c+u e\pm v f,\quad
 u^2+v^2=1-r,\quad
 0\le v^2=(1-s)/2\le\frac{n(1-r)}{2(n-1)} .
$$
Unused directions can be added in degenerate cases. Each pair can be measured separately in its triple span.

Average the measurement with the one obtained by flipping $f$ and interchanging the two nonreference outcomes. Their combined effect is now $T\oplus b$ on $\operatorname{span}(c,e)\oplus\operatorname{span}(f)$ with $0\le T\le I$, $0\le b\le1$. The reference outcome has forbidden probability $d=1-\langle c,Tc\rangle$. Put $a=\sqrt r\,c+u e$. For each of the two effects its diagonal blocks are $T/2,b/2$. Positivity bounds the cross term by Cauchy–Schwarz. The sum of the two forbidden probabilities is therefore at least
$$
 (\|T^{1/2}a\|-v\sqrt b)^2 .
$$
Also $T^2\le T$ implies $|\langle c,Te\rangle|\le\sqrt{d(1-d)}$, so
$$
 \|T^{1/2}a\|\ge
 \frac{|\langle c,Ta\rangle|}{\sqrt{1-d}}
 \ge \sqrt{r(1-d)}-u\sqrt d
$$
for $d<1$, with the positive-part conclusion immediate at one. This gives the lower bound $d+[\sqrt{r(1-d)}-u\sqrt d-v]_+^2$.

It is attained. If $\sqrt{r(1-d)}-u\sqrt d\ge0$, use the projector $T=|g\rangle\langle g|$ for $g=\sqrt{1-d}\,c-\sqrt d\,e$. If the difference is negative, take $T$ with $\langle c,Tc\rangle=1-d$ annihilating $a$. Indeed the projection onto $a^\perp$ in the even plane gives $c$-expectation $u^2/(r+u^2)\ge1-d$ and can be scaled down. In either case write $T=\lambda |g\rangle\langle g|$ with phase chosen so $A=\sqrt\lambda\langle g,a\rangle\ge0$. Take $\sqrt b=\min(1,A/v)$ if $v>0$, and zero if $v=0$. The two effects
$$
 \tfrac12|\sqrt\lambda g\mp\sqrt b f\rangle
           \langle\sqrt\lambda g\mp\sqrt b f|
$$
attain the bound, the remainder going to the reference label. Finally maximize $v+\sqrt{d(1-r-v^2)}$ over the allowed interval, giving $v_d$ in (1). Zero error requires $d=0$, yielding (2).

## A concrete implementation target

Take $n=21$, $r=21/61$. In dimension 21 let $c$ be the uniform unit vector and $e_i$ the standard basis. Put
$$
 u_i=\sqrt{21/20}\,(e_i-c/\sqrt{21}),\qquad
 \psi_i=\sqrt r\,c+\sqrt{1-r}\,u_i .
$$
This simplex realizes (2). For pair $i,j$, $f=(e_i-e_j)/\sqrt2$. Use projectors onto $(c-f)/\sqrt2$ and $(c+f)/\sqrt2$ naming $i,j$ respectively, and their orthogonal complement naming $c$. Indeed the two preparations have $f$-amplitudes $\pm\sqrt r$. Only one canonical measurement and permutations of the input modes in the measurement stage are required. The source preparation for each label must always be the same physical procedure. Permutations belong downstream of that preparation.

## Decision rule with explicit uncertainty

For fixed actual pure preparations let $r_i=|\langle c,\psi_i\rangle|^2$ and $\bar r$ be their mean. If $p$ is the actual mean forbidden probability, the BCLM inequality gives
$$
 k_0\le
 \frac{1+3\binom{21}{2}p}{\sum_i(1-\sqrt{1-r_i})}
 \le\frac{1+630p}{21(1-\sqrt{1-\bar r})}. \tag{3}
$$
For the first inequality integrate the union bound with pair corrections on the subgraphs of the ontic densities intersected with the reference subgraph. Each triple intersection has volume at most the sum of its three forbidden probabilities, by decomposing its pointwise minimum using the three response probabilities. The second inequality is Jensen. One may assign every missing or malformed detection to a failure for this upper bound, since this dominates the forbidden count after any fixed outcome assignment. Do not discard trials according to the detector record.

Here is one sufficient pass rule under independent stationary trials, uniformly randomized settings and no preparation dependence on the measurement choice.

* In $5\,000\,000$ test trials the observed mean forbidden frequency including losses is at most $0.0015$.
* In $5\,000\,000$ fresh calibration trials sample $i$ uniformly and test the calibrated reference projector on the same $\psi_i$ preparations. The observed yes frequency is at least $0.3435$, with an independently guaranteed upward systematic bias no greater than $0.0001$ in the mean relative to $\bar r$.

The first rule excludes $p>1/640$ with false-pass probability at most
$\exp[-5\,000\,000(1/640-0.0015)^2/(2/640)]=e^{-6.25}$
by the binomial lower-tail Chernoff bound and monotonicity. The second excludes $\bar r<0.3424$ with false-pass probability at most $e^{-10}$ by Hoeffding. The joint error by union bound is below $0.003$, conditional on the systematic guarantee. If that guarantee is statistical, add its failure probability. Since $1-\sqrt{1-0.3424}>0.189$ and $2(1+630/640)<21(0.189)$, these bounds suffice for $k_0<1/2$.

A trusted pure-state calibration and stable source identity are substantive experimental requirements. Uncontrolled mixtures, preparation leakage or setting-dependent source changes would invalidate this use of (3). The construction and decision rule do not establish that a laboratory meets these conditions.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014206/)

[1] G. C. Knee, [Towards optimal experimental tests on the reality of the quantum state](https://arxiv.org/pdf/1609.01558), for the BCLM ratio, noise accounting and earlier finite-design optimization.

## Prior work on this problem

Knee optimized finite designs numerically, including error budgets. No earlier solution was located for this problem.
