# A support-sensitive projective simulation bound for every positive Bell payoff

[PC-8560](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8560)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For local support rank r in ambient dimension d every finite POVM on the support is dominated effect by effect, with factor d/(d+r−1), by a randomized projective measurement on the given space. Thus each nonnegative Bell score of a projective-local state is at most the local value times the product of the two reciprocal factors. No outcomes are discarded. The possibility of strict separation remains open.

## Argument

The comparison below concerns arbitrary residual POVMs, not white measurement noise or heralded simulation. See [projective simulations](https://arxiv.org/abs/2501.09339) and the [locality problem](https://arxiv.org/abs/1405.7321). We first prove a dimension-sensitive approximation for positive linear objectives and then derive a common effectwise bound by separation.

### Random frame optimized for the payoff

On an r-dimensional support, take positive matrices $A_i$ on a finite outcome alphabet. The unrestricted maximum M of $\sum_i{\rm Tr}(A_i E_i)$ over POVMs has dual
$$
 M=\min\{{\rm Tr}Y:Y\ge A_i\text{ for all }i\}.
$$
Both attain by strict feasibility and finite-dimensional semidefinite duality. Refine optimal effects into columns $v_j v_j^*$ with label $i(j)$, omitting zeros. Thus $\sum_j v_jv_j^*=I_r$. Complementary slackness gives $A_{i(j)}v_j=Yv_j$ termwise since each gap operator is positive.

Independently sample d columns with replacement with probabilities $\|v_j\|^2/r$. For each sampled column use $u_\ell=\sqrt{r/d}\,v_j/\|v_j\|$ retaining its label. Write U for this rectangular matrix and $F=UU^*$. We have
$$
 {\mathbb E}F=I,\qquad {\mathbb E}F^2=(1+(r-1)/d)I .
$$
Indeed each rank-one summand squares to $r/d$ times itself, while different summands multiply to $I/d^2$ in expectation. Since $d\ge r$, write $U=\sqrt F W$ where $WW^*=I_r$ even in the singular case, by completing orthonormal rows in a singular value decomposition. Complete W further to a d-dimensional unitary with these top rows in a basis adapted to the support. Its column measurement compressed to the support has effects $w_\ell w_\ell^*$ for columns of W. Assign the sampled labels, grouping repeated labels. There are no failure outcomes.

Let S be its payoff. Cauchy–Schwarz in the direct sum of the semidefinite forms $A_{i(\ell)}$ gives
$$
 {\rm Tr}(Y\sqrt F)=\sum_\ell u_\ell^* A_{i(\ell)}w_\ell
 \le \sqrt{{\rm Tr}(Y F)\, S}.
$$
Here the sum is real by the polar identity. Take expectations and apply Cauchy–Schwarz again to bound the right by $\sqrt{M\,{\mathbb E}S}$. For $M>0$ average the spectral measure of F weighted by $Y/M$, obtaining a scalar probability law of mean one and second moment $1+(r-1)/d$. Hölder in the form $1\le({\mathbb E}\sqrt x)^{2/3}({\mathbb E}x^2)^{1/3}$ now yields
$$
 {\mathbb E}S\ \ge\ \eta M,\qquad \eta=d/(d+r-1).
$$
Zero M is trivial. This use of the maximizing frame allows arbitrary positive objectives, including effects with different kernel directions.

### Simultaneous domination and locality

Let C be the compact convex hull of the grouped compressed projective measurements for this alphabet. The set C minus the product positive cone is closed by compactness. If some $\eta(E_i)_i$ were outside it, strict separation would give a linear objective bounded above on that downward-closed set, necessarily with every $A_i\ge0$. Its maximum on C would be strictly below $\eta\sum{\rm Tr}(A_i E_i)\le\eta M$, a contradiction. Hence one common randomized projective measurement has compressed effects $D_i\ge\eta E_i$ simultaneously. For $\eta<1$ the residual effects $(D_i-\eta E_i)/(1-\eta)$ form a POVM. There is no requirement that this residual be known white noise.

Apply independently at every setting to the two reduced-state supports, containing the joint state in their tensor product by positivity. Finite convex mixtures of local projective families stay Bell local by including their random seeds in the hidden variable. Every resulting joint probability dominates the target by $\eta_A\eta_B$, using positivity of tensor products. It follows that every nonnegative game payoff is bounded on the original POVMs by the classical optimum divided by $\eta_A\eta_B$. More precisely the resulting local behavior is the target with weight $\eta_A\eta_B$ plus a quantum residual behavior. Each setting-pair total variation from that local behavior is at most $1-\eta_A\eta_B$. This statement also controls shifted signed inequalities in additive units. It does not give the same ratio for signed scores.

For $d\ge r^2$ one can replace the factor by one on that side. At an extremal POVM the Hermitian spaces supported on the individual effect ranges form a direct sum inside the real Hermitian space of dimension $r^2$, since any dependence gives opposite small feasible perturbations. Thus the sum of ranks is at most $r^2$ and column completion implements it exactly. Convexity handles general POVMs. The earlier estimate provides a quantitative interpolation even when only linear rather than quadratic ambient dimension is available.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
