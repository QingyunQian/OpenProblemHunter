# PC-015726 | A thermodynamic obstruction in the Gaussian model of the polaron–cluster transition

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Result.** At any strictly positive impurity and bath densities, for the natural finite-density extension of the source's pair potentials with no direct impurity interaction, **there is no equilibrium polaron–cluster line or critical endpoint**. In three dimensions, even for spin-polarized fermionic impurities, the ground energy is negative of order volume squared at every nonzero attractive depth. For the equal ranges of the source's Fig. 1 the leading coefficient is explicit and the order of the subleading Fermi correction is sharp. This refutes an inference from the single-impurity instability to a ground-state phase transition. A physical gas restricted to a metastable dilute sector or stabilized by extra short-range physics is a separate question.

## Hamiltonian and theorem

Take $N$ impurities of mass $M$ and $B$ bosons of mass $m$ in Dirichlet cubes of volume $V$, with $N/V,B/V$ tending to positive constants. Include ordinary kinetic energies $-\hbar^2\Delta/(2m_s)$ and all pair interactions
\[
 V_{BB}=u K_{L_B},\qquad V_{IB}=-v K_{L_I},\qquad
 V_{II}=0,\qquad K_L(x)=\exp(-|x|^2/L^2).
\]
Here $u,v>0$ are actual potential heights including the range factors in Christianen, Cirac and Schmidt, Eqs. 10–11. There is no Born replacement. A sweep through the first two-body scattering pole stays on $v>0$ on **both** sides. Take any fixed positive masses, including $M/m=6/133$, arbitrarily small fixed impurity fraction and arbitrarily weak positive boson repulsion. No homogeneity constraint on states is imposed.

Write $b=\min(B/N,v/u)$ and $c=vb-ub^2/2$. For $L_I\le L_B$, with fermion impurities,
\[
 E_0=-cN^2+\Theta(N^{11/6}).
\]
For bosonic impurities without direct interactions the correction is $\Theta(N^{3/2})$. For any other fixed ranges $E_0=-\Theta(N^2)$ still holds. Thus even the change at $B/N=v/u$ in the curvature of the leading coefficient describes bath exhaustion in a collapsed state. It cannot be a bulk quantum critical point.

## Bounds

For the upper bound confine all impurities and $\lfloor bN\rfloor$ bosons to one cube of side $h$ in fixed length units. Fill the lowest available product sine states with each index at most $\lceil N^{1/3}\rceil$ for fermions, and use the ground orbital for bosons. Put any remaining bosons in the ground orbital of a separate macroscopic subcube at distance of order $V^{1/3}$ and symmetrize the disjoint occupations. Its kinetic and interaction costs are $O(N)$ by the orbital density bound $O(1/V)$ and integrability of $K$. Between the cubes repulsion is exponentially small. Within the small cube $K_I\ge \exp(-3h^2/L_I^2)$ and $K_B\le1$. Hence
\[
 E_0\le -cN^2+O(N+N^2h^2+N^{5/3}h^{-2}).
\]
Choose $h=N^{-1/12}$, or $N^{-1/4}$ for bosonic impurities when $N^{5/3}$ is replaced by $N$. These estimates include full impurity antisymmetry where required. The crude lower bound $-vNB$ suffices for arbitrary ranges.

For the matching estimate take $K=K_{L_B}$ and $L_I\le L_B$. For any fixed configuration represent each particle at $x$ by a unit vector $e_x$ with $\langle e_x,e_y\rangle=K(x-y)$, using translates of the normalized Gaussian proportional to $\exp(-2|x|^2/L_B^2)$. Let $p,q$ be the norms of the sums of the bath and impurity vectors divided by $N$, respectively. The potential $W$ satisfies
\[
 \frac{W+uB/2}{N^2}\ge u p^2/2-vpq\ge
 f(q)=\min_{0\le t\le B/N}(ut^2/2-vtq).
\]
By concavity $f(q)\ge -cq\ge -c+c(1-q^2)/2$. In particular
\[
 W\ge -cN^2-uB/2+\frac c2\sum_{i,j=1}^N
 [1-K(y_i-y_j)]
\]
where $y_i$ are impurity positions. Equality to leading order forces concentration of almost all impurity pairs within every fixed positive distance, in probability. Translation of the whole cluster need not be fixed.

For clarity the last positive term cannot be dropped if one wants the correction. Average over a tagged impurity $j$. For each tag bound the kinetic energy below by the kinetic energy of the remaining impurities, extend by zero to all space and condition on the tag and the bath coordinates. The remaining particles see a sum of copies of
\[
 H_j=-D\Delta+A N[1-K(x-y_j)],\qquad D=\hbar^2/(2M),\quad A=c/2,
\]
since averaging over $j$ restores the pair term. The remaining particles retain their statistics. Both $A$ and $D$ are bounded away from zero.

For fermions count eigenvalues below $E=\epsilon N^{5/6}$. Outside a cube centered at $y_j$ of half-side $R=C\sqrt{E/N}$ the potential exceeds $E$ for a sufficiently large constant $C$ and large $N$. Split at this cube with Neumann conditions and drop the inside potential. Product cosine levels give at most
$(1+2R\sqrt{E/D}/\pi)^3$ levels below $E$, fewer than $(N-1)/2$ for fixed sufficiently small $\epsilon$. Exclusion gives a lower bound of order $N^{11/6}$. For bosons rescale $x-y_j=N^{-1/4}z$. The scaled operator $H_j/\sqrt N$ dominates $-D\Delta_z+a\min(|z|^2,1)$ for some fixed $a>0$. The latter has strictly positive infimum by Neumann splitting at the unit ball (on the ball a zero eigenstate would have to be constant and have zero potential energy). This gives order $N^{3/2}$. The $O(N)$ self term is negligible in both cases.

## Which microscopic input changes the answer?

For equal ranges add a direct repulsion $wK_L$ between impurities. Stability of the second kind holds exactly for $uw\ge v^2$. Sufficiency follows by completing the square on the two vector sums, leaving only $-(uB+wN)/2$. For necessity put a positive fraction of impurities and $v/u$ times as many bosons together, taking the fraction small enough to fit either population. Disperse the rest in distant macroscopic boxes. The leading coefficient per squared clustered impurity count is $(w-v^2/u)/2$ by the same trial function. So even interactions invisible in the one-impurity sector can decide stability.

With one impurity the negative quadratic term is bounded independently of volume. Passing to positive density before minimizing changes the conclusion. The collapse is ultraviolet and involves many impurities. It need not be an Efimov bound state. Realistic cores, multi-channel forces, recombination, or a prescribed constraint excluding high local densities can invalidate the trial state or change its cost. The theorem makes no claim about transition lines under those changes.
