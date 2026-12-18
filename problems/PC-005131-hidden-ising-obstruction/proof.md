# A six-layer obstruction in global trace distance

There is no general vanishing-error Gibbs approximation with uniformly bounded dimensionless local strength and uniformly summable spatial tails, **even allowing noncommuting Hamiltonians**. This is a negative answer for fixed microscopic locality and finite inverse temperature at fixed depth and noise. I give an explicit finite-size tradeoff, so one can also read off what is required if locality or inverse temperature is allowed to deteriorate. I do not exclude ranges increasing polylogarithmically with system size.

## Circuit

Represent computational bits as signs. Use disjoint square boxes of coarse vertices $[-m,m]^2$ at spacing two, a qubit at every vertex and bond midpoint, with the unused grid sites filled. Include boxes of every integer radius from 2 through an increasing cutoff, separated by padding. This fits a growing square lattice, e.g. in a strip of length $O(m_{\max}^2)$. Each box runs independently. Each layer ends with the prescribed site depolarization. On diagonal states this is independent sign noise of mean $q=1-p$ per site and step.

1. Completely mix every vertex, leaving the initial positive edge signs alone.
2. In four successive layers, one per compass direction, use each vertex as CNOT control into its adjacent midpoint in that direction if present. The pairs in each layer are disjoint. Each midpoint accumulates the product of the signs at the two control times.
3. In the sixth layer completely mix all vertices except the center and boundary vertices. Retain all edge bits. The one-site channels here and in the first layer are products on a nearest-neighbor matching padded to an even rectangle. All operations are unital.

Condition on every midpoint being positive and on the boundary outputs all being $+$ or all being $-$. The other reset and unused spectator bits can be fixed identically in the two events. Write the two complete box environments excluding the center as $E_\pm$. Each has probability at least $\alpha_m=(p/2)^{b_m}$ where $b_m$ counts conditioned bits, by the last noise layer.

## The hidden magnet

Keep a hidden spin per vertex for its sign just after each of layers 1 through 5. The first layer gives independent fair inputs. Consecutive spins are linked by factors $1+q ss'$ up to constants. A positive observed midpoint gives a link $1+q^6 ss'$ between the corresponding two control spins, because that edge accumulates six independent noise signs. A positive terminal boundary output gives a link $1+q s$ to a fixed positive ghost. No other factors depend on these spins. Thus the posterior is a ferromagnet, and reversing all boundary outputs reverses its magnetization. The observed center magnetization is $q$ times the final hidden one.

Here are explicit loose constants. Set $p=10^{-6}$. For each link with parameter $a$ use the expansion $1+a ss'=1-a+2a\,\mathbf1_{s=s'}$. Summing spins gives weight two per free connected component. The conditional open probability of each bond given all others is at least $a$ (the worst case joins two components). Sequential uniforms therefore couple the open set above independent bonds of probabilities $a$. Magnetization equals connection probability to the ghost by the free cluster signs.

In the independent process assign four vertical bonds, at most two positively directed outgoing spatial bonds and any ghost bond to each vertex. A vertex is good if all assigned bonds are open. These events are independent with failure at most $\delta=17p$ by the union bound. A nearest-neighbor good path from center to boundary guarantees connection. If the center is good but no such path exists, the exterior site boundary of its finite good cluster contains a surrounding star-connected circuit of bad vertices (trace the outside perimeter of the union of unit squares, recording adjacent exterior sites and removing loops not surrounding the center). The cluster does not meet the box boundary, so these sites are in the box. A circuit of length $l$ has a start within sup distance $l$ and at most eight choices per step. Thus failure is at most
$$\delta+\sum_{l\ge1}(2l+1)^2(8\delta)^l<.01.$$
In particular the two conditional center probabilities for $+$ are respectively above $.75$ and below $.25$ at **every** size.

## Why a quantum Gibbs approximant also fails

Let $\sigma=e^{-K}/Z$, $K=\sum_X K_X$ dimensionless and
$$J=\sup_i\sum_{X\ni i}\|K_X\|,\qquad
u(r)=\sup_i\sum_{X\ni i,\ \mathrm{diam}(X)\ge r}\|K_X\|.$$
For a partial flip $A=|-\rangle\langle+|\otimes\mathbf1_{E_+}$, identity elsewhere, put $x=\mathrm{tr}\,\sigma A^\dagger A$, $y=\mathrm{tr}\,\sigma A A^\dagger$. In the energy basis use weights $\sigma_i |A_{ji}|^2/x$. The expectation of $\exp[-(K_j-K_i)]$ is $y/x$, so Jensen gives
$$\mathrm{tr}\,\sigma A^\dagger[K,A]\ge x\log(x/y).$$
With global trace distance $\eta\le .01\alpha_m$ from the circuit output $\rho$, $x\ge .74\Pr_\rho(E_+)$ and $y\le .26\Pr_\rho(E_+)$. Thus the right side exceeds $.7\Pr_\rho(E_+)$. Replacing $\sigma$ on the left by $\rho$ costs at most $4\eta (b_m+1)J$ by the commutator norm.

Because $\rho$ is diagonal, the resulting left side is exactly the probability of $+,E_+$ times the conditional mean of the diagonal energy difference for the center flip. Terms not containing the center cancel even if they overlap the environment projector. All terms containing the center with diameter below $m$ have the same signed difference $D$ in both environments, since the nearby signs coincide and lie within the box. Other terms contribute at most $2u(m)$ in either conditional mean. Now use the **reverse** flip in $E_-$, which changes $D$ to $-D$. If both
$$u(m)<.1,\qquad\eta<\alpha_m\min\{.01,\ .05/[(b_m+1)(1+J)]\},$$
the first inequality forces $D>0$ and the second experiment forces $D<0$. This proves the finite obstruction. For any uniform tail tending to zero and bounded $J$, choose one sufficiently large fixed box. Its positive trace-distance lower bound persists as the lattice grows. The rare conditioning is why the bound is small, and why a single growing box alone would not prove the claim.

## Temperature and a positive regime

For arbitrary circuits relative entropy to uniform contracts by at least a factor $q$ each layer. Unital gates cannot increase it. For site replacements condition on the retained random subset, use convexity, and write subset entropy by the chain rule. Strong subadditivity bounds each retained conditional entropy below by conditioning on all preceding sites. Averaging gives the claim. Hence the infinite-temperature state is within $\sqrt{n q^d\log 2/2}$ in trace distance at depth $d$. At $p=1$ it is exact after one layer. At $p=0$ even a pure product output needs a zero-temperature limit for exact Gibbs representation.

There is no general monotonicity of the exact inverse temperature under a fixed strength convention. For diagonal examples normalize by the maximum over sites of the sum of absolute nonconstant Walsh coefficients incident on the site in $-\log\rho$ (then normalize H to unit strength). After many identity layers two independent signs have small mean $z=q^d$ and inverse temperature $\operatorname{atanh} z$. Add CNOT and noise. The first sign has mean $qz$, the second $qz^2$, and the product $q^2z$. The new strength is $(q+q^2)z+O(z^2)$ by expanding the log, hence increases for $q=.9$. Even noise monotonicity fails: prepare a diagonal pair with probabilities $(1/4,1/2,1/4,0)$ in order $++,+-,-+,--$ by a mixture of bit flips on the input. Its first and product means are $1/2,-1/2$. After noise use a unital classical channel outputting a first sign of conditional mean $(s_1+s_1s_2)/2$ and a fresh fair second sign (uniform inputs give uniform outputs). After noise again the first mean is $q(q-q^2)/4$, nonmonotone in $p$. These examples concern a fixed log-Hamiltonian normalization. Effective temperatures assigned to different approximate fits need not be unique.

## Check

The code tests the Peierls margin, both exact temperature examples, and the Jensen sign on a noncommuting two-level Gibbs matrix.
