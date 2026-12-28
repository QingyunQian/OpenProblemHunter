# Saddle equilibria and the sharp boundary at log d

This supplement uses the [localization and common-component proof](proof.md). Write $`L=\log d`$, denote by $`m`$ the maximal entropy measure, and put

```math
J^*=\overline{\{\text{saddle periodic points of }f\}} .
```

All measures below are invariant probabilities on $`K`$, unless a different system is indicated. A saddle measure means an **ergodic** measure with one strictly positive and one strictly negative complex Lyapunov exponent.

## 1. The saddle part of the variational problem

**Theorem 1.** For each real Hölder potential there is at most one saddle measure attaining the pressure. Whenever it exists, that measure has support $`J^*`$, is Bernoulli, and has positive entropy. In particular among ergodic equilibrium measures the saddle condition and positivity of entropy are equivalent.

First consider any saddle measure $`\nu`$, whether or not it attains the pressure. Section 4 of the main proof approximates $`\nu`$ by periodic saddle probabilities. Indeed choose the exponent threshold strictly below both moduli, use the ergodic lift and close returns in the restricted graph. The determinant argument there uses only the two signs and the double real multiplicities. If the selected lift is periodic one can simply repeat its period. Thus

```math
\operatorname{supp}\nu\subset J^* .
```

For two saddle equilibrium measures the same common threshold, bridge, transfer and pressure comparison of Sections 2–5 give uniqueness. To clarify the finite-alphabet step in Section 3, the locally compact graph used there has finite incoming and outgoing valencies [BCS1, Section 3.1]. Even if the covering cylinders from the Pesin block specify symbols at different times, they allow just finitely many symbols at time zero. This remains true in the higher-block graph.

Now take any saddle equilibrium measure $`\mu`$. In choosing the threshold we may additionally include the exponent moduli of any **one prescribed saddle orbit**. By the same argument the component that carries an equilibrium lift of $`\mu`$ contains a periodic lift of this orbit. The equilibrium measure of a bounded Hölder potential with finite pressure on a transitive countable Markov shift has full support. This is the symbolic full-support assertion used in [BCS1, proof of Corollary 3.3, paragraph “Support”]. Equivalently, pass to the mixing cyclic classes for the period power as below and use the positive eigenfunction and conformal measure description in [S, Sections 3.1–3.2]. On a mixing class a cylinder of zero conformal mass would have all of its injective forward images null. After shifting to the last symbol and following finite connecting words this would force every symbol cylinder to be null. The positive density and natural extension preserve full support.

By continuity of projection every neighborhood of every phase of the prescribed orbit has positive $`\mu`$-mass. Vary the orbit, allowing the threshold to vary. This gives $`\operatorname{supp}\mu=J^*`$. In particular it holds for $`m`$, since Ruelle's two inequalities make $`m`$ a saddle measure and $`m`$ is an equilibrium measure for the zero potential. Thus $`J^*`$ carries a measure of entropy $`L>0`$.

### Removing the period

For $`k\ge1`$, $`f^k`$ is again a complex Hénon map and has the same $`K`$. For the latter equality use the finitely many intermediate images of a bounded set. For any $`f^k`$-invariant $`\rho`$, put $`\bar\rho=k^{-1}\sum_{j=0}^{k-1}f^j_*\rho`$ and $`S_k\phi=\sum_{j=0}^{k-1}\phi\circ f^j`$. Then

```math
h_\rho(f^k)+\int S_k\phi\,d\rho
 = k\left(h_{\bar\rho}(f)+\int\phi\,d\bar\rho\right).
```

Indeed the translates are isomorphic for $`f^k`$ and entropy is affine. In particular $`P(f^k,S_k\phi)=kP(f,\phi)`$ and $`\mu`$ is an equilibrium measure for the iterate. Almost every $`f^k`$-ergodic component is an equilibrium measure and has the same two exponent signs, by restriction to the full set of Lyapunov-regular points and multiplication of the exponents by $`k`$. By saddle uniqueness already proved, all these components coincide. Thus $`\mu`$ is totally ergodic. This use of uniqueness only needs the Hölder property of the finite sum on $`K`$.

Let the irreducible component carrying the equilibrium lift have period $`p`$. Its cyclic classes, with $`\sigma^p`$, are mixing countable Markov shifts in the presentation by consecutive disjoint $`p`$-blocks. On each class the conditional lift is an equilibrium measure of the summed potential. To check this, a competitor on one class can be averaged over the $`p`$ translates, and the preceding entropy calculation works verbatim. The conditional measures are translates of each other and their average is the original lift. The summed potential is bounded Hölder in the block metric and the pressure is finite. The mixing-shift Bernoulli theorem [S, Section 3.3] applies. Projection of each conditional measure is $`\mu`$, since their average projects to $`\mu`$ and this is an extreme probability for $`f^p`$. By the factor and root theorems of Ornstein, first $`(f^p,\mu)`$ and then $`(f,\mu)`$ are Bernoulli. See [S, Section 4, p. 10] for these two measure-theoretic inputs. We use no surface hypothesis on our map.

A Bernoulli probability of zero entropy is a point system. That would contradict support $`J^*`$, which carries $`m`$. This proves Theorem 1.

## 2. A pressure test

Write $`\beta(\phi)=\max_\rho\int\phi\,d\rho`$. If even one ergodic measure attaining $`\beta`$ is a saddle measure, then $`P(f,\phi)>\beta(\phi)`$. Otherwise that measure must have entropy zero and attain the pressure, contradicting Theorem 1. Whenever $`P>\beta`$, every ergodic equilibrium measure has positive entropy, giving uniqueness, full support on $`J^*`$ and the Bernoulli property. This criterion permits arbitrary oscillation.

On the open set $`P>\beta`$, pressure is continuously Fréchet differentiable on each Hölder space $`C^\alpha(K)`$, $`0<\alpha\le1`$, with derivative $`u\mapsto\int u\,d\mu_\phi`$. In fact both $`P`$ and $`\beta`$ are 1-Lipschitz in the uniform norm. Entropy upper semicontinuity and uniqueness imply weak continuity of $`\mu_\phi`$ there, since any subsequential limit still maximizes. The unit ball of $`C^\alpha`$ is precompact in the uniform norm, hence weak continuity gives continuity in the dual Hölder norm by finite approximation. The two variational comparisons bound

```math
0\le P(f,\phi+u)-P(f,\phi)-\int u\,d\mu_\phi
 \le \int u\,d(\mu_{\phi+u}-\mu_\phi)
```

and give the assertion.

## 3. Exact alternatives at the endpoint

**Theorem 2.** Suppose $`\max\phi-\min\phi=L`$. There is more than one equilibrium probability if and only if both conditions hold.

1. $`\phi`$ takes its minimum on all of $`J^*`$.
2. Some invariant probability is supported on the maximum set of $`\phi`$.

In that case the full set of equilibrium probabilities consists of the convex combinations of $`m`$ and invariant probabilities supported on the maximum set.

Subtract the minimum so $`0\le\phi\le L`$. Two distinct equilibrium probabilities imply at least two distinct ergodic ones by ergodic decomposition. By Theorem 1 and Ruelle's inequalities, one of them has zero entropy. Thus

```math
L+\int\phi\,dm\le P(f,\phi)\le L .
```

Here the right bound uses that particular zero-entropy equilibrium. Hence it lives on the maximum set, and $`\phi`$ vanishes on $`\operatorname{supp}m=J^*`$. Conversely, with both conditions in force, every positive-entropy ergodic probability is carried by $`J^*`$ by the periodic approximation above. Its free energy is at most $`L`$, with equality only for $`m`$. Ergodic zero-entropy probabilities attain $`L`$ exactly when supported on the maximum set. The assertions follow by decomposition.

### Optimality for fixed maps and across degrees

For a fixed map, equality of oscillation with $`L`$ permits a counterexample exactly when there is a nonempty compact invariant subset of $`K`$ disjoint from $`J^*`$. Necessity follows from Theorem 2. Conversely, separate that compact set and $`J^*`$ by a smooth function with range $`[0,L]`$, maximal on the former and minimal on the latter, and use existence of an invariant probability on the former.

For example, take

```math
f(x,y)=(x^d-by,x),\qquad 0<|b|<1 .
```

The origin is attracting since the eigenvalues solve $`z^2+b=0`$. A ball in its basin contains no saddle point, so the origin lies outside $`J^*`$. A smooth bump supported there, with unique maximum $`L`$ at the origin, gives precisely the line segment joining $`m`$ to the atom at the origin as equilibrium probabilities. Thus the universal open oscillation radius cannot be enlarged at **any** degree.

There is also a distinction between failure at the endpoint and optimality as an open radius. Assume only that some invariant probability charges $`K\setminus J^*`$. By ergodic decomposition and invariance of $`J^*`$ there is an ergodic probability giving $`J^*`$ mass zero. Put

```math
u_j(x)=\min\{1,j\operatorname{dist}(x,J^*)\},\qquad
 \phi_j=L u_j/\beta(u_j).
```

For large $`j`$ we have $`\max u_j=1`$ and $`\beta(u_j)\to1`$ by bounded convergence against that ergodic probability. Each $`\phi_j`$ vanishes on all positive-entropy ergodic supports and has maximal invariant average $`L`$. Therefore its pressure equals $`L`$ and is attained by $`m`$ and by every measure maximizing its average. None of the latter is $`m`$. This proves optimality of the open radius $`L`$ for every such fixed map. No claim about optimality for all individual maps is needed.

## References and scope

* [BCS1] J. Buzzi, S. Crovisier and O. Sarig, [Measures of maximal entropy for surface diffeomorphisms](https://arxiv.org/pdf/1811.02240), Sections 3.1 and 3.5. We use the symbolic facts. The ambient coding and the saddle connection references are given in the [main proof](proof.md).
* [S] O. Sarig, [Bernoulli equilibrium states for surface diffeomorphisms](https://arxiv.org/pdf/1107.3711), Sections 3–4. The theorem for mixing countable shifts is in Section 3.3. Section 4 gives the cyclic-class argument and references for factors and roots of Bernoulli automorphisms.
* For another use of a zero-entropy state see Yixiong Chen's [PC-10246, #7807](https://github.com/OpenRSI-Foundation/physics-commons/issues/7807) and its [invariant-circle construction](https://github.com/Schuture/physics-commons-solutions/blob/994c0500d4d2e8b0a6b07bb58bf2c18e1bcc8569/swarm/PC-010246/solution.md). That question concerns local large deviations under a uniqueness hypothesis. The statements here concern uniqueness itself and the equality case. No large-deviation or strong positive recurrence estimate is used.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
