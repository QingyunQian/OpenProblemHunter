# PC-9616 · Continuous torsion bounds and loss of localization under larger measurement errors

**Partial result.** A semialgebraic inference procedure with a synthetic one-torsion demonstration. Recovery from real macromolecular data is open.

The support argument uses Richter and is related to Owhadi et al. The contribution is the geometry-specific rational certificate and the new inner and outer population bounds.

## Answer and interpretation

Use a **set** of ensembles, reporting a representative together with sharp feasible ranges for user-chosen structural events and populations. The number of true conformations need not be known. Here is a finite reduction that includes the unknown atom coordinates themselves, an exact decision procedure for semialgebraic observation models, and a continuous-torsion test with noise certificates. It allows both explicitly specified finite state models and a continuum of possible conformations. An observed average cannot in general determine a unique collection of atoms in the probability measure.

The stated physical constraints matter. Suppose the equilibrium object has a specified atom list, geometric constraints and allowed external conditions. Quotient translations and proper rotations, retaining inaccessible reflections as separate states when appropriate. Let $X$ be the resulting compact coordinate set and $f(x,\theta)\in\mathbb R^d$ the joint vector of calibrated responses of a single structure. Parameters $\theta$ include any shared nuisance parameters, for example contrast, scale or background. Work on a domain with bounded responses, excluding singular collisions. Use the same $\theta$ for the entire ensemble. Measurements genuinely nonlinear in a few averages can be handled by including those averages and moving the nonlinear transformation to the observation constraint.

Write $C(y)$ for a simultaneous confidence or deterministic error set of pairs $(m,\theta)$, with $m=\int f(x,\theta)d\mu(x)$. For example impose
\[
 (y-m-b)^T\Sigma^{-1}(y-m-b)\le c,\qquad b\in B
\]
with common calibration offsets in a specified bounded set $B$. Use joint coverage for all channels, e.g. a calibrated Gaussian ellipsoid plus the model-error set, and project out nuisance variables only after fitting. For a conformation-dependent model discrepancy with pointwise independent admissible errors one can enlarge each state to include its error vector. Correlations across states instead require common constraints. Inconsistent data give an empty set.

Here $\mu$ is the distribution at the stated temperature. If the free energies of coarse states are unknown, positive weights $w_i$ can be written $w_i\propto\exp[-F_i/(k_BT)]$ and only free-energy differences can be inferred. Probability zero omits that state. This parametrization does not infer a molecular force law. A specified thermodynamic family, hard geometric prior, or simulator library restricts the model and must be stated. A soft prior used to rank feasible solutions should not remove witnesses from the data-only ranges.

## A finite inference and identifiability procedure

The positive finite-support reduction is an application of Richter's theorem. See also [Owhadi et al., Theorem 4.1](https://arxiv.org/pdf/1009.0679) on reductions of uncertainty optimization. Neither the existence of finite moment witnesses nor the idea of optimizing a probability over moment constraints is claimed here. What I add for this inverse problem is the shared geometry and mirror-state formulation, a set of separating rational signatures for the synthetic chain, and verifiable continuous-domain certificates and adverse ensembles at specified errors. The exact decision procedure requires a semialgebraic input model with effectively represented coefficients.


Let $g=(g_1,\ldots,g_r)$ be any finite list of bounded measurable structural tests. Include indicators of coordinate neighborhoods or disjoint geometric basins, distances, and basin indicators times atom coordinates in a fixed frame, as needed. Compute the following projected set, with $K=d+r+1$:
\[
 \boxed{
 \mathcal Z=\left\{z:
 \begin{array}{l}
 x_i\in X,\quad w_i\ge0,\quad\sum_{i=1}^K w_i=1,\\
 (\,\sum_i w_i f(x_i,\theta),\theta\,)\in C(y),\\
 z=\sum_i w_i g(x_i)
 \end{array}
 \text{ for some }x_i,w_i,\theta\right\}.}
\]
This is **exact**, including on exposed faces and for discontinuous basin indicators. The finite bound is a witness bound, and puts no cardinality prior on the ensemble. For a proof fix $\theta$, and take the expectation of the bounded vector $(f,g)$. It belongs to the closure of the convex hull of the range. If it is in the relative interior, it belongs to the hull itself, by enclosing it in a small simplex of the closure and approximating the vertices by hull points. On a relative boundary a supporting linear functional is saturated almost surely, so restrict to that hyperplane and induct on dimension. Affine dependence eliminates redundant atoms until at most $K$ remain. Conversely each displayed witness is an actual probability measure. This is the measurable finite-moment result usually attributed to Richter.

This gives several concrete outputs.

1. Obtain one atomistic ensemble by feasibility and keep its coordinates and weights. Report which additional criteria were used to select it. If the physical hypothesis specifies at most $k$ states, take $\min(k,K)$ slots. A lower bound on the number of feasible structures follows by testing smaller values.
2. To decide whether a structural basin $D$ is required with weight at least $a$, test feasibility of $z_D<a$ for $g_D=1_D$. For exact point masses use singletons. For an **unknown** possible state, include its coordinates $u$ as additional projected variables and use $g_D(x)=1_{\{\operatorname{dist}(x,u)\le\delta\}}$. Projecting onto $(u,z_D)$ gives the complete possible location versus population relation, including zero-radius atoms. Multiple disjoint neighborhoods can be queried jointly to avoid inconsistent combinations of marginal endpoints. Conditional coordinate means are ratios with positive denominator, and uncertainty in each atom can be queried by coordinate or distance events. Alignment by minimizing over proper rotations is also a quantified constraint.
3. A feature is uniquely determined exactly when its projection is a singleton. At finite resolution test the diameter, or supply extremizing witnesses for both ends. Retain open endpoints. For two conditions use two weight lists, with shared calibration variables where justified. A population shift is resolved only if the attainable differences exclude zero. All such projections inherit simultaneous coverage whenever the true joint observation lies in $C(y)$, without treating different fits as independent resamples.

For semialgebraic $X,f,g,C$ with algebraic input numbers these instructions are a terminating algorithm by real quantifier elimination, including strict inequalities, joint sublevel tests and witnesses. No nonlinear local optimizer is required. For a finite library at fixed calibration with polyhedral errors this reduces directly to linear programming with all library weights. The general procedure can be expensive.

For other continuous forward models the same witness reduction holds. For instance on bounded distance and scattering ranges, polynomial enclosures of $\sin(qr)/(qr)$ with the Taylor remainder give constructive error bars. With a certified uniform approximation error $\epsilon$, enlarge the observation set by $\epsilon$ in moment coordinates for an outer test, or erode it by $\epsilon$ for an inner test. For continuous test functions the nested outer ranges converge by compactness and continuity for a closed observation set and compact calibration domain. Inner convergence follows if strictly feasible witnesses approximate each extremum, for example by mixing with a strict feasible point at the same calibration in a convex error set. Without a margin, interval tests may remain undecided at a boundary. The exact algebraic procedure and the example below require no such assumption.

## Direct certificates

For fixed calibration and box errors $|m_j-y_j|\le e_j$, any pointwise majorant $a_0+a\cdot f(x)\ge g(x)$ proves
\[
 \int g\,d\mu\le a_0+a\cdot y+\sum_j|a_j|e_j .
\]
A minorant gives the lower bound with the opposite error sign. This follows just by integration and respects dependent observables if one uses the support function of their joint error set instead. Nonnegative combinations with zero measured expectation constrain the entire support to their zero set. These tests can certify a continuum of states without discretizing their positions.

## Synthetic test with an unknown continuous torsion

Take a nonbiological oligomer in a united-atom model with fourteen labeled equal scatterers, rigid zigzag halves, fixed temperature and one unknown central torsion. Use unit bond length. For $j=0,\ldots,6$ put $a_j=\lceil j/2\rceil,\ b_j=\lfloor j/2\rfloor$, $l_j=a_j/3+b_j,\ u_j=\sqrt{8}\,a_j/3$. The coordinates are
\[
 L_j=(-l_j,u_j,0),\qquad
 R_j=(1+l_j,u_j\cos\theta,u_j\sin\theta)
\]
in chain order $L_6,\ldots,L_0,R_0,\ldots,R_6$. Distances determine $t=\cos\theta$ but cannot distinguish the two signs of $\sin\theta$ after proper alignment. Allow **any** distribution on the torsion circle. This benchmark uses a fixed physical geometry and synthetic signals, with no state library, population fit or biological sample.

For equal point scatterers the small-angle intensity normalized at zero has coefficient $-R_g^2/3$ at order $q^2$, by expanding the pairwise sinc functions. The squared gyration radius is $\sum_{i<j}d_{ij}^2/14^2=5651/588-64t/49$. Thus one calibrated scattering moment gives $\langle t\rangle$. Take three idealized inverse-sixth-distance averages, in the short-time dipolar averaging model, for pairs $(L_1,R_2),(L_1,R_3),(L_1,R_1)$. Normalize each inverse sixth power to one at $t=0$. The full signature, including normalization, is
\[
 h=(1,t,(1-t/5)^{-3},(1-32t/121)^{-3},(1-16t/41)^{-3}).
\]
The synthetic observation is $y=\frac25 h(-1/2)+\frac35 h(1/2)$. The algorithm receives these five numbers, not the underlying support constraint. Its search domain is $[-1,1]$ with either mirror. A representative inverse is the pair $t=-1/2,1/2$ with positive sine in each and the indicated weights. The coordinates follow from the displayed equations.

To certify this answer independently of that representation, use the unique linear combinations $Z,P$ of the five signatures specified by
\[
\begin{array}{c|ccccc}
 & -1/2 & 1/2 & \text{derivative at }-1/2&\text{derivative at }1/2&0\\\hline
 Z&0&0&0&0&1\\
 P&1&0&0&0&1/2
\end{array}
\]
where the last column is function value at zero. Alternatively one can discover the two support locations by the two-slot feasibility test before constructing the certificate. The verifier inverts the rational interpolation matrix and proves
\[
 Z(t)>0\quad(t\ne\pm1/2),\qquad
 |P(t)-1_{\{t\le0\}}|\le\tfrac34 Z(t)
\]
on the whole interval, as well as $8Z(t)\ge1$ outside the two open intervals of radius $1/8$ around the roots. For replication it multiplies each inequality by the positive product of the three cubed denominators, divides out the indicated double zeros, and checks that every Bernstein coefficient on the relevant intervals is positive. Bernstein basis elements are nonnegative and sum to one. Thus the finite rational tests are a proof between as well as at sample points.

At zero error $\langle Z\rangle=0$ enforces exactly the two cosines, and $\langle t\rangle=1/10$ enforces the two weights. **All** compatible measures split the mass $2/5$ arbitrarily between the two signs at $t=-1/2$ and independently split $3/5$ at $t=1/2$. The two-state representative has no privileged status within those splits. A different prior favoring equal mirror populations would give four states with the same data. At equilibrium the basin free-energy difference $F_--F_+$ is $k_BT\log(3/2)$ in this noiseless model.

With deterministic combined error $10^{-6}$ on each of the four normalized measurements and exact normalization, integrate the upper and lower envelopes $P\pm3Z/4$ and the tail envelope $8Z$. Outward rounding gives
\[
 0.39618\le\Pr(t\le0)\le0.40280,\qquad
 \Pr\big(\min_{\pm}|t\pm1/2|\ge1/8\big)<0.03525 .
\]
The intervals are certified enclosures, with no optimality claim for these particular dual choices. The exact joint decision procedure above remains available for sharper endpoints. Exact point masses cease to be forced at positive error, since both roots can be replaced by sufficiently narrow continuous arcs by continuity of all four measurements. The identifiable conclusion at this resolution concerns conformational neighborhoods and their populations, not a count of isolated states.

## Losing localization at larger errors

Let $p=\Pr(t\le0)$. Each tolerance applies separately to all four normalized readings. Normalization itself remains exact. The following outward-rounded enclosures are global, and the inner intervals consist entirely of feasible probabilities by convex mixing of two explicit endpoint witnesses.

| error | necessary range for p | contained feasible interval | possible outside mass |
|---:|---:|---:|---:|
| $10^{-6}$ | [.39618,.40280] | at least .40000 | less than .03525 |
| $10^{-4}$ | [.22674,.52270] | [.22776,.52258] | 1 |
| $10^{-3}$ | [.11933,.64232] | [.12034,.64221] | 1 |

The last column concerns the complement of the two radius-$1/8$ neighborhoods. Its witness can differ from the endpoint witnesses. Both signs still have positive probability at the two larger errors. Even the majority sign and the presence of mass in the target neighborhoods are no longer identified.

The LP on 4001 grid points is only a proposal mechanism. In the primal I round nonzero weights to rationals, renormalize and recheck each moment exactly. In the dual let $h$ include the constant and let $d$ be the exact central data. A proposed rational majorant $c^Th+\delta\ge\sigma\,1_{t\le0}$, $\sigma=\pm1$, implies $\sigma p\le c^Td+\delta+\epsilon\sum_{i>0}|c_i|$. After clearing the positive denominator the inequality is checked on each entire closed half by exact Bernstein coefficients, subdividing if needed. Requiring both one-sided inequalities at zero is sufficient. The numerical optimizer need not have found an exact optimum. The logged fractions and the check of signs are the certificates.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009616/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13419#issuecomment-8203458275) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/31222ffcd1ef9ecdf8f43ca311281cf35a0a67a7/problems/biophysics/PC-009616-ensemble-certificates) · [Sources and checks](README.md)
