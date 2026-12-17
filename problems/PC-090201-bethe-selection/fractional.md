# Fractional allocations of the filters

This strengthens [the two local tests](proof.md). The graph, state, weights and operators have the same meanings as there.

## Convexification theorem

At vertex $v$ let $\mathcal A_v$ consist of the exponent vectors in $[0,1]^{\partial v}$ that satisfy either local test. For this local definition the exponents at the other vertices are irrelevant. **It suffices that at one maximizing fixed point the following system is feasible**
$$
 a_v\in\operatorname{conv}(\mathcal A_v),\qquad
 a_{ve}+a_{ue}=1\quad(e=uv).
$$
In particular a finite menu of certified vectors at each vertex reduces this condition to linear feasibility. A menu can include the indicators of all leg subsets with joint product marginal. Different vertices can mix different subsets, without having a single consistent orientation.

To prove the theorem consider two vectors $b,c$ at one vertex for which (3) in the proof holds with constants $\epsilon_b,\epsilon_c>0$. Fix a unitary tuple and put
$$
 S(z)=\bigotimes_{e\ni v}\sigma_e^{-((1-z)b_e+zc_e)/2},\qquad
 F(z)=\operatorname{Tr}\rho_v S(z)W_v S(z)^{-1}.
$$
This is analytic and bounded on the closed vertical strip $0\le\Re z\le1$ since every imaginary power is unitary. On either boundary the imaginary factors just conjugate the individual unitaries, preserving their normalized traces. Put $q=1-\prod_{e\ni v}u_e$. Both boundary moduli are bounded by $1-\min(\epsilon_b,\epsilon_c)q$. The three-lines theorem gives the same bound throughout. Induct on finite convex combinations. Apply (1) and (3) of the proof at the resulting consistent split. In particular for the dimension sum $h=\sum_e(D_e^2-1)$ we get $Z_n\ge c_0 b^n n^{-h}$ for all sufficiently large $n$ and some $c_0>0$. The upper result of Zhang and Cui proves convergence to $b$.

## A strict separation between the local tests and their convexification

Use two vertices joined by four labeled binary edges. Take $m=\operatorname{diag}(2/3,1/3)$, $z=\operatorname{Tr}m^2=5/9$, $\sigma=m^2/z$ and let $X$ be the Pauli flip. At vertex $v$ let $P_v$ be the pairing $\{12,34\}$ and at the other vertex $u$ let $P_u=\{13,24\}$. Write $E_i$ for the other four unordered pairs at vertex $i$. For $i=u,v$ take
$$
 T_i=I+\tfrac18\sum_{ab\in E_i}X_aX_b,\quad
 \rho_i=(\sqrt\sigma)^{\otimes4}T_i(\sqrt\sigma)^{\otimes4},\quad
 G_i=(m^{-1/2})^{\otimes4}\rho_i(m^{-1/2})^{\otimes4}.
$$
Both $T_i$ lie between $I/2$ and $3I/2$. The $\rho_i$ have trace one and each single-leg marginal is $\sigma$. Thus the common message $m$ is a fixed point with vertex factors one, edge factors $z$ and $b=(9/5)^4$. The basis is already the filtered Schmidt basis.

Here this fixed point is unique. Write $D=\sigma m^{-1}=m/z$. For each incoming message $M$ define $x=\operatorname{Tr}(X\sqrt D M\sqrt D)/\operatorname{Tr}(DM)$. Write $r$ for the largest absolute $x$ at a fixed point, so $r\le1$. Each output is proportional to $\sqrt D(I+tX)\sqrt D$. In the contraction for an output slot $j$ we have
$$
 t=\frac{\sum_{a:aj\in E_i} x_a}{8+\sum_{ab\in E_i:\ j\notin\{a,b\}} x_a x_b}.
$$
The notation $aj$ denotes an unordered pair. There are two terms in each sum, hence $|t|\le r/3$. The next incoming score is $2D_{00}D_{11}t/(D_{00}^2+D_{11}^2)$, whose modulus is at most $r/3$. It follows that $r=0$ and all outputs are $m$. The common-value result of the proposers already determines the limit in this illustration. The purpose of the example is to distinguish the sufficient tests and to illustrate the polynomial lower estimate.

Exactly the two pairs in $P_i$ have product marginal at each vertex. Each forbidden pair in $E_i$ carries a nonzero $X_aX_b$ coherence after filtering, and every triple contains such a pair. Thus no integral assignment of every edge to one end can use only product-marginal sets. Each vertex would need two edges, and the complement of either pair in $P_v$ also belongs to $P_v$, disjoint from $P_u$. Nevertheless at each vertex average the two indicator vectors of the pairs in $P_i$ with equal weights. The resulting vectors assign $1/2$ to each endpoint on every edge.

In fact **no consistent split passes the original two tests without convexification**. At a vertex where a component $a_j>0$, choose a forbidden pair containing $j$. Its two-leg marginal has a nonzero matrix element between $00$ and $11$. If these two legs are in the tested set together, commutation in test 1 fails after partial trace to that pair. Thus the positive support of a test-1 vector is contained in a pair of $P_i$.

For test 2 consider any component $a_j\ge1/2$. On a forbidden pair $j,k$ the $00,11$ entry of the difference after conjugation, in the direction with growing magnitude, has absolute value
$$
 \frac{(4/5)(1/5)}{8}(2^{a_j+a_k}-1)\ \ge\ (\sqrt2-1)/50 .
$$
Tracing out the other legs commutes with this similarity on the retained ones. The trace norm dominates the absolute matrix entry after partial trace, by trace duality against a matrix unit tensored with identity. Since $C_i=24$ and $\delta_i\le16/625$ from the $1111$ diagonal entry, test 2 fails. If one vertex used test 2 it would therefore have all components below $1/2$, forcing the opposite vertex to have four components above $1/2$ and fail both tests. Two test-1 vectors would require the impossible integral allocation by their supports. This proves the separation.
