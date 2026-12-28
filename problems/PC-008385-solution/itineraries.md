# Prescribing the saddles and the visits

This supplement to [the independent tangency theorem](proof.md) separates two extensions. The first uses exactly the hypotheses in PC-8385. The second enlarges the Jacobian range and uses additional continuation results. The proof of the original statement is unchanged.

## 1. Statement in the regime of PC-8385

Let $`\lambda_0`$ be any bifurcation parameter in the full normalized family of the main proof, $`0<|J|<d^{-2}`$, and $`m=\dim_{\mathbb C}\Lambda`$. Choose **in advance** any list of $`m`$ saddle cycles of $`f_{\lambda_0}`$. Repetitions are allowed. Write $`J^*(f_{\lambda_0})`$ for the closure of the saddle points. For each index $`i`$ choose a finite ordered list of open sets

```math
O_{i,1},\ldots,O_{i,k_i}\subset\mathbb C^2,\qquad
 O_{i,j}\cap J^*(f_{\lambda_0})\ne\varnothing .
```

Then arbitrarily close to $`\lambda_0`$ there are bifurcation parameters with $`m`$ independent quadratic homoclinic tangencies, the $`i`$th for the continuation of the $`i`$th chosen cycle, with the following extra property. Its orbit visits $`O_{i,1},\ldots,O_{i,k_i}`$ in that order. One can require the visits strictly before the marked contact, separated by any prescribed finite number of iterates, and similarly prescribe another finite list after the contact. All $`m`$ orbits are distinct.

In particular the maximal number of independent contacts is possible **on a single prescribed saddle**, or on $`m`$ different prescribed saddles. One can require contact points in prescribed open sets intersecting $`J^*`$ by marking the corresponding iterates of the contacts.

## 2. Transport of a branch with finite visits

We give the parameter details, since approximating the curves at a single parameter would not retain the independence condition. The dynamical input is the availability of transverse heteroclinic intersections between any pair of saddle points, as used in [Dujardin and Lyubich, proof of Theorem A′, p. 49](https://arxiv.org/pdf/1305.2898#page=49).

Fix a reference map and finitely many saddle phases at it. Near each saddle a branch of an unstable manifold means here a small disk obtained by finitely many forward iterates of part of a local unstable disk. Its holomorphic continuation in the parameters uses this finite representation. Take two saddles $`r,p`$ and a chosen phase at each. A transverse intersection of the unstable of $`r`$ with the stable of $`p`$ gives, after a finite transition, a disk on the unstable of $`r`$ crossing the local stable axis of $`p`$. This crossing and all its finite transitions persist on a parameter ball. If the saddles agree, one may use a transverse homoclinic intersection, or the original branch when no transition is needed. For different phases, finite iterates along the periodic orbit are understood.

In the coordinates of Section 4 of the main proof the crossing disk is a graph $`y=M(x)`$ near $`x=0`$, where $`M(0)=\beta`$. After $`N`$ periods of $`p`$ its restriction near the local unstable axis is a graph

```math
y=s_p^N(\beta+o(1))
```

on a fixed smaller disk of unstable coordinates, by (4) there. Specifically the entrance height is found from $`Y=M(U_N(X,Y))`$ and the outgoing height is $`V_N(X,Y)`$. The graph converges holomorphically also in the parameters. Its points, followed back through the passage, land as close as desired to the transverse crossing disk's center. Any prescribed finite transition leading to that center can therefore be followed backwards within fixed open neighborhoods. Apply the same fixed finite forward iterate as for the desired branch of $`p`$. After shrinking the disk in phase space we have approximated that branch by branches of $`r`$ on a common parameter ball. The same statements for stable branches follow by inversion.

Here is the concatenation for the past visits. For each desired set in chronological order choose a saddle point in the set. Form a chain starting with the prescribed source saddle, then all visit saddles in order, then the saddle of the target branch. At each successive saddle approximate the required local unstable disk by a forward image of the disk already constructed. This uses the previous paragraph and transverse intersection with the stable manifold of the next saddle. Transversality persists under the preceding approximation because the crossing is in the interior of a fixed finite image. An arbitrarily long stay inside a small return chart around the current saddle can be inserted before the next crossing, by taking $`N`$ large. At the desired phase choose that chart inside the desired open set. If a consecutive saddle repeats, the passage on the same local disk can just be prolonged, using finite phase iterates as needed.

For clarity about uniformity, choose the finitely many unperturbed transverse transitions and their neighborhoods first, taking the parameter ball small enough for all of them. Restrict at each step to slightly smaller chart disks on which the next finite transition is defined. Fix all preceding stays sufficiently long for the final incoming disk to cross the stable axis of the target saddle transversely. Every point of this small crossing disk has the specified past visits. Now let just the last stay tend to infinity. Pullback to the crossing disk guarantees the visits for every point of the outgoing disk in use. This yields convergence to the target unstable branch in phase **and parameter** on fixed smaller neighborhoods. The future visits on the stable branch are arranged independently in reverse time.

## 3. Recovering simultaneous tangencies

Choose the visit saddles at the original map, and a parameter ball where they remain in the open sets and all prescribed saddles continue. Inside that ball take a parameter $`\lambda_*`$ with $`m`$ independent quadratic contacts by the main proof. In each tangency box use a common graph direction for the two branches. Apply Section 2 separately to the unstable and stable graphs, with the same prescribed saddle cycle on both sides for each index.

On a common smaller parameter ball about $`\lambda_*`$ the graph differences converge holomorphically with derivatives. Each original difference has a simple critical point as a function of the curve coordinate. Its nearby critical point, and hence its critical value, depend holomorphically on the parameter. The new critical values converge with first derivatives to the original ones. Their joint map thus has a nearby simple zero. Indeed on a small ball in the old critical-value coordinates the new joint map is $`z+e_N(z)`$ with $`e_N`$ small in $`C^1`$. The map $`-e_N`$ is then a strict contraction into that ball. Quadratic contact, full differential rank and all the open visit conditions follow. The unfolding puts the parameter in the bifurcation locus as in the main proof.

Independence itself excludes any repeated homoclinic orbit. If two marked contacts were related by an iterate, that iterate would identify their two pairs of germs, up to reversing the order of the pair. At a homoclinic point the stable and unstable germs for that orbit are unique by injectivity of the stable and unstable parametrizations, with phases determined by the two asymptotic tails. The identification continues holomorphically to nearby parameters since the germs come from finite iterates of the corresponding local manifolds. The two local persistence hypersurfaces would agree, contradicting independence of their defining differentials. The same reasoning permits marking a different iterate on each orbit without changing independence.

## 4. Additional range using dissipative continuation

The preceding conclusion also holds near **any** bifurcation parameter in the full normalized family with $`J\ne0`$, with the approximating parameters chosen off $`|J|=1`$. This paragraph uses two further arguments written separately. No assertion about density relative to a fixed-Jacobian fiber is intended.

* [PC-13467, Section 1](https://github.com/QingyunQian/OpenProblemHunter/blob/938ad87bf5697721337a7f87fc8003c7a8eee8b7/problems/PC-013467-solution/proof.md) reduces the initial search to a bifurcation off $`|J|=1`$. The key is that the occurrence of a *specified* unit multiplier is a holomorphic equation. Its hypersurface cannot be trapped in $`|J|=1`$, since $`J`$ would be constant on each such component and the equation does not hold identically on any fixed nonzero Jacobian fiber. The latter is tested by large constant coefficients. The argument there uses only periodic-point continuation and hyperbolicity density for this step.
* On the dissipative side use the [continuation theorem for PC-13466](https://github.com/QingyunQian/OpenProblemHunter/blob/938ad87bf5697721337a7f87fc8003c7a8eee8b7/problems/PC-013466-solution/proof.md). On the expanding-Jacobian side apply it to the inverse family, which has the same saddle bifurcations and interchanges the invariant manifolds. The resulting tangency cannot persist on a full neighborhood by [Buzzard, Hruska and Ilyashenko, Theorem 1.1](https://www.math.purdue.edu/~buzzard/papers/ks29sep03.pdf). Apply [Dujardin, Corollary A.2](https://arxiv.org/pdf/2306.08160) on a parameter disk where the contact unfolds to get a quadratic contact of positive speed. For the use of the Kupka–Smale input in each multidegree see also Section 5 of that paper.

This supplies the starting contact for the main proof. Sections 1–2 there concern the full algebraic coefficient model. In Section 3 the constant-ratio argument uses only $`\log|J|\ne0`$. Indeed if $`r=-\log|u|/\log|s|`$ is constant for a saddle marked at iterate $`n`$, then $`r\ne1`$ and $`(1-r)\log|s|=n\log|J|`$. This works with either sign of $`\log|J|`$. The passage estimates in Section 4 use $`|s|<1<|u|`$, and the count and induction in Section 5 after obtaining the starting contact use only these facts, the saddle asymptotics and the full parameter space. Thus all $`m`$ independent contacts can be obtained in an open region off $`|J|=1`$. Apply Sections 2–3 of this supplement there. No limiting argument about the persistence of rank on the conservative hypersurface is needed.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
