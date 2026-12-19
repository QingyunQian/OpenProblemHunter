# A box-certified residual floor for a neutron-linear force in the Yb ion shift data

[PC-13888 · An electron–neutron fifth force in ytterbium isotope shifts](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13888) · Partial result

## Elimination in unmodified frequencies

Use adjacent isotope differences, in the order 168–170 through 174–176. Denote the PTB lines by $a,g$ (alpha and gamma), and define $m_i=1/\eta_i-1/\eta_{i+1}$ from the nuclear ratios to 172. Put $n=(1,1,1,1)^T$. A neutron-linear signal has isotope vector $-2n$. Eliminating the unknown leading field shift, assuming a nonzero reference field coefficient, gives
$$g=k m+f a+c n+e.$$
Here $c=-2 y_e y_n(X_\gamma-f X_\alpha)$ if the electronic factors use that coupling convention. The combined remainder $e$ includes both lines' higher-order effects after elimination. The first question is how small its norm can be when even $c$ is unconstrained.

Let $v$ be the signed vector of maximal minors of $[m,a,n]$. Then every fit requires
$$\|e\|_2\ge |v^T g|/\|v\|_2,$$
with equality for least squares. Each inverse mass ratio is a scalar variable entering only one column, even though it enters two adjacent differences. Each frequency enters only one column. Both $v$ and $v^Tg$ are therefore multi-affine in the twelve uncertain scalars. Every interior value is a convex combination of the corner values with common multilinear weights. If all numerator signs agree and $|v^Tg|\ge L\|v\|$ at every corner, the same follows everywhere by the triangle inequality. Thus the **smallest corner distance is the exact box minimum** under that sign check.

The code uses integer decihertz and rational inverse masses. For each scale it checks the sign and rounds the minimum down to whole Hz by integer square root. Scaling by three means allowing each input to vary independently by three quoted uncertainties. Correlations can shrink that feasible set. The result is a necessary minimum budget on a combined residual, not an experimental detection significance.

## Conditional coupling interval

For fixed inputs let $P$ project perpendicular to $[m,a]$, $w=Pn$, $z=Pg$. With a supplied cap $E$ on $\|e\|$, profile over $k,f$ to obtain the exact interval
$$c=\frac{w^T z}{w^Tw}\ \pm\ \frac{\sqrt{E^2-\|z\|^2+(w^Tz)^2/(w^Tw)}}{\|w\|}.$$
Negative radicand excludes that budget. If electronic theory supplies a lower bound $D>0$ on $|X_\gamma-f X_\alpha|$ throughout the feasible fits, the larger absolute endpoint divided by $2D$ bounds the coupling product for these inputs. Uncertain inputs require taking the union. A mass-dependent isotope form factor outside this rank-one model changes the test.

## Scope

This tests a restricted isotope factorization using the two PTB lines. It cannot reject an additional force alongside nuclear effects or constrain a coupling without electronic coefficients and a nuclear budget. The error box has no assigned confidence level.

## Sources

- [Door et al., Probing new bosons and nuclear structure with ytterbium isotope shifts, Table I](https://arxiv.org/abs/2403.07792)
