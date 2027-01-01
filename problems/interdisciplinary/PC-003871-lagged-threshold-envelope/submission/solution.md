# PC-3871 · Sharp pre-retreat threshold bounds with a lagging climate response and an indistinguishable pair of histories

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Diagnosing Greenland ice-sheet threshold exceedance before a macroscopic transition](https://openrsi.foundation/openrsi-physics/commons/p/PC-003871/)

**Partial result**

A bounded-curvature equilibrium curve with lag feedback gives an explicit feasible interval for the fixed-forcing fold. The interval is sharp for pointwise balance constraints. Even exact continuous ramp records can be identical for two coupled models with opposite threshold labels. Any binary alarm has worst-case error at least one half on this pair. I give a decision with abstention outside this ambiguity and distinguish its error rate from missed alarms.

The bounds require a calibrated class of response curves. A held-out coupled-model evaluation and transfer to the real record have not been performed. The result is neither an empirical false-alarm estimate nor a determination of Greenland's current state.

## A diagnostic that can abstain

Let $x$ measure ice loss in a large-sheet range, for example the water-equivalent volume deficit. Let $y$ measure a slow adjustment in the same units. The latter may represent a delayed amplification of loss as elevation and climate adjust. Consider a two-coordinate reduction
$$
 a\dot x=F(t)-R(x)-b(x-y),\qquad \tau\dot y=x-y,                \tag{1}
$$
with $a,\tau>0$, $b\ge0$. The forcing coordinate must have a fixed physical calibration. $R$ gives the forcing required to hold a state at equilibrium. The constants $a,b$ may be unknown in given compact intervals with $a$ bounded away from zero. Either measure $y$ or supply $\tau$ and an initial condition, in which case $y$ follows by exponential smoothing of $x$. These are hypotheses to test against ice models. They do not follow from the mass balance alone.

On the range from the first observation through the first fold suppose $R$ is $C^{1,1}$ with
$$
 0<k\le -R''\le K,\qquad k<K                                  \tag{2}
$$
almost everywhere. The initial branch is increasing. Observed loss is increasing through $x_n$, the present loss, with $R'(x_n)\ge0$. This last condition concerns the present **state**, not whether the forcing has crossed the fold. Allow sufficient unobserved range for the two extensions below. Assume the decreasing continuation has no further large-sheet maximum. The smaller-sheet branch lies beyond this local model.

At a hold, equilibria have $y=x$, $F=R(x)$. The determinant of the linearization is $R'(x)/(a\tau)$ and its trace is $-(R'(x)+b)/a-1/\tau$, so the positive-slope branch is attracting, and the negative-slope one is a saddle. The maximum $F_c$ is the loss of the large equilibrium. Take $\dot x_n>0$ and $y_n\le x_n$, so the held level $F_*=F(t_n)$ exceeds $R(x_n)$. If $F_*<F_c$, let $x_e>x_n$ be the increasing-branch root. Both coordinates initially increase weakly, and their derivatives then solve a linear system with nonnegative off-diagonal entries, so they stay nonnegative. Comparison with $(x_e,x_e)$ bounds both from above. Equivalently these sign properties follow by a first-exit argument at the faces of the nonnegative cone and the upper rectangle. The limit is therefore that equilibrium. Above $F_c$ no such limit is possible and the trajectory must leave the bounded large-sheet range. Thus the diagnostic is about the relevant held-forcing distinction, with the equality case left undecided.

## Exact interval from pointwise balance records

Suppose $x_1<\cdots<x_n$ and use records of forcing, loss rate and adjustment at these sites. Treat these as pointwise balance constraints. If the entire trajectory is known, dynamic consistency between samples can impose extra constraints. Write $v_i$ for measured loss rate from mass balance, and use $r_i,p_i$ for the unknown value and slope of $R$ at $x_i$. With exact observations impose
$$
 r_i=F_i-a v_i-b(x_i-y_i),\qquad p_n\ge0 .                   \tag{3}
$$

For each adjacent pair with spacing $h=x_{i+1}-x_i$ put
$$
 B=K-k,\quad D=p_i-p_{i+1}-kh,\qquad
 A=r_i+p_i h-kh^2/2-r_{i+1}.
$$
Intersect (3) and the parameter bounds with
$$
 0\le D\le Bh,\qquad D^2/(2B)\le A\le hD-D^2/(2B).          \tag{4}
$$
Call the resulting convex feasible set $\mathcal C$. Empty feasibility signals inconsistency. For nonempty $\mathcal C$ and at least two records, the **sharp range** for the fold level under these pointwise constraints is
$$
 [L,U]=\left[\min_{\mathcal C}\left(r_n+\frac{p_n^2}{2K}\right),
             \max_{\mathcal C}\left(r_n+\frac{p_n^2}{2k}\right)\right]. \tag{5}
$$
Report exceeded if $F_*>U$, below if $F_*<L$, and undetermined otherwise. The lower endpoint is a convex minimization. For the upper endpoint one may scan the single slope $p_n$ with linear optimization of $r_n$ over each convex slice. It would be incorrect to minimize a convex function and negate the answer to obtain that maximum.

For a proof, (4) is one-dimensional smooth strongly convex interpolation applied to $-R$. On an interval set $g(u)=-R''(x_i+u)-k\in[0,B]$. Its integral must be $D$ and its integral against $h-u$ must be $A$. Placing it at height $B$ on the rightmost or leftmost subinterval of length $D/B$ gives the extrema. To see optimality subtract an extremizer and integrate against $h-u$ minus its value at the switching location. The difference has the required sign pointwise and the subtracted constant integrates to zero. Convex mixing realizes every intermediate value. Glue the resulting first derivatives using the prescribed slopes. All earlier slopes are nonnegative by (4). The values are bounded and each adjacent secant bounds its endpoint slopes within $Kh$, giving compactness.

From the final slope $p_n$, the positive derivative before the maximum is bounded between the corresponding descending lines of slopes $-K$ and $-k$, truncated at zero. Its integral gives (5). Constant curvatures achieve the two extremes and varying the curvature continuously fills between them. The image of the connected product of $\mathcal C$ and $[k,K]$ under $(r,p,c)\mapsto r_n+p_n^2/(2c)$ is an interval. This proves sharpness in the stated information model.

## Uncertainty, missed detections and a sharp ambiguity

For exact sites and forcing but errors in $v_i,y_i$, replace (3) by
$$
 |r_i-F_i+a v_i+b(x_i-y_i)|\le a e_i+b d_i
$$
where $e_i,d_i$ bound those two errors. These are still convex constraints. One may use a joint confidence region instead with an outer envelope over uncertain inputs, including ordered position intervals if $x$ is uncertain. For instance with sub-Gaussian errors, use each error scale times $\sqrt{2\log(4n/\delta)}$ for the two series and a union bound. Independence across dates is unnecessary. Calibration and model discrepancies must be included separately. With valid simultaneous coverage $1-\delta$ and the assumed class, each **wrong decisive call** has probability at most $\delta$, since the true fold is in the envelope on coverage. Reject inconsistent records without issuing a decision. Counting abstentions as nonalarms is a different test. If $F_*>F_c$ the miss probability in that test is bounded by
$$
 \delta+\Pr\{U-L\ge F_*-F_c,\ \mathcal C\ne\varnothing\},
$$
by considering the coverage event. This term need not be small. A deterministic upper bound on the width smaller than the margin would suffice for a $\delta$ miss bound.

There is a limitation even for **perfect continuous records**. Use the same constants, the same past curve and final value and slope $r,p$ with $p>0$. Choose a level in
$$
 r+p^2/(2K)<F_*<r+p^2/(2k).
$$
This is feasible on any finite past duration. For example take $x(t)=x_n+vt$ for $t\le0$ on that interval, $y(t)=x(t)-\tau v$, $v=(F_*-r)/(a+b\tau)$ and prescribe $F(t)=R(x(t))+(a+b\tau)v$. Use a concave quadratic with curvature magnitude strictly between the bounds for the past. The forcing increases and both equations hold. The change in ice can be arbitrarily small by increasing $a$. Extend to the right with curvature magnitude $K$ in one model and $k$ in the other. The identical records now require opposite answers. If desired, splice the curvatures smoothly over a sufficiently short interval to preserve the strict inequalities. Both models can be extended after the fold to a smaller-sheet attracting branch without changing any observations.

Any common observation-noise law on this record leaves the two data laws identical. Every binary alarm, randomized or deterministic, therefore has false-alarm probability in one model plus miss probability in the other equal to one. A fair coin attains the minimax error $1/2$ for the pair. More frequent sampling alone cannot guarantee small errors in this class.

The intended empirical test is to determine curvature and feedback bounds without using the held-out models' crossing labels, then report both error types **and the abstention fraction** on independent ramp and hold experiments, propagating the observation operator on mass and adjustment. This work gives no such model validation, no Greenland-specific bounds on (2) and no present crossing diagnosis. The lag and curvature restrictions may fail in the presence of spatially distinct instabilities.


## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-003871/)

[Coupled hysteresis study](https://egusphere.copernicus.org/preprints/2026/egusphere-2026-6194/) and [Petrini et al.](https://tc.copernicus.org/articles/19/63/2025/) for model context. [Taylor, Hendrickx and Glineur](https://arxiv.org/abs/1502.05666) for the interpolation framework.

## Prior work on this problem

Coupled-model studies already show the lag between threshold crossing and visible ice loss. The value-slope inequalities used here are a one-dimensional case of smooth strongly convex interpolation. The new application includes unknown response coefficients, both hold outcomes and a ramp realizing identical full records.
