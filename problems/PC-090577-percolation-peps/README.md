# A site-percolation criterion for deterministic PEPS estimation

For [PC-90577, proposal #4154](https://github.com/OpenRSI-Foundation/physics-commons/issues/4154), the required algorithm exists whenever
$$1-\delta^2<p_c^{\rm site}(\mathbb Z^2).$$
In particular this covers every $\delta\ge 2/3$ by the [van den Berg–Ermakov bound](https://ir.cwi.nl/pub/4915/) of 0.556. The algorithm is deterministic, with no translation invariance requirement. It gives exponential insensitivity to arbitrary exterior tensors. Local Gram operators need not be diagonal or real. The remaining weak-injectivity regime is open.

[Harley, Witteveen and Malz, Lemma 5 and Section 3](https://arxiv.org/pdf/2509.19963) explain a sufficient threshold of 0.982 from a parent-gap method. Our sufficient threshold comes from a direct comparison of normalized expectations. We use the classical [subcritical exponential decay theorem](https://www.cambridge.org/core/books/abs/percolation/exponential-decay-and-critical-probabilities-theorems-of-menshikov-and-aizenman-barsky/1F06166D0E0AA9629212C1AC27F339CF). Even just counting nonbacktracking paths gives the self-contained range $3(1-\delta^2)<1$.

## Cutting the influence of an exterior

Write $E_v=A_v^\dagger A_v$, $a=\delta^2$ and $p=1-a$. The denominator is the expectation of $\bigotimes_v E_v$ in a tensor product of normalized bond pairs. On the observable patch $K$ write $T=\bigotimes_{v\in K} A_v$, $E_K=T^\dagger T$, $H_K=T^\dagger O T$. In the numerator substitute $H_K$ for $E_K$. In particular $-E_K\le H_K\le E_K$.

Compare two networks agreeing on $K$ and on a surrounding annulus of sites $U$, allowing different exterior weights. The exterior can contract to an arbitrary positive operator on its interface with the common region, with positive overall denominator. Only within $U$ expand each weight as
$$E_v=aI+(E_v-aI).$$
Label these two choices inactive and active. Each complete assignment has nonnegative denominator weight because factors are positive on disjoint legs of the bond Hilbert space. Normalize the weights to probabilities. **Under any partial revelation**, the conditional probability of activation of a new site is at most $p$. Indeed the inactive term is $a$ times the weight with identity there, whereas the sum is no larger than the weight with identity there, by $E_v\le I$. This holds also after summing any unrevealed labels.

Explore from the exterior towards the patch in both networks together. Start with all adjacent annulus sites queued. For each queued site not yet revealed use the same independent uniform number in both conditional trials, activating below the respective conditional probability. If either trial activates, queue all its unrevealed neighbors in the annulus and declare a hit if the site neighbors $K$. Use a fixed tie rule. Preassigning the uniform variables gives a coupling in which the union of the explored active labels lies in independent site percolation of parameter $p$. This procedure needs no oracle in the algorithm below.

At a stop, take in each network the conditional ratio with all unrevealed sites summed. Each ratio stays in $[-1,1]$. Its expectation is the original ratio by successive conditioning, also for this joint choice of exploration order, since the next independent uniform has the correct marginals given the full joint past. If no hit occurs, the two ratios agree exactly. The inactive frontier in both networks is a product of identities on individual legs. Contracting each incident bond therefore leaves separate maximally mixed legs. All factors on the exterior side cancel between numerator and denominator, and the remaining component containing $K$ is identical. Thus
$$|\langle O\rangle_1-\langle O\rangle_2|\le 2\Pr_p(\text{a path across }U).$$
In particular there is no need to assume a spatial Markov property for the active labels or to compare exponentially small unnormalized denominators.

## Algorithm and bit complexity

Keep a square neighborhood of thickness $R$ around $K$ and replace all weights beyond it by identity. The crossing probability is at most a constant times $|\partial K|\exp(-c_p R)$ by a union bound starting at the patch. Choose $R=O_{p,k}(1+\ln(1/\epsilon))$. If the neighborhood touches itself periodically, contract the entire torus, then $L=O(k+R)$. Otherwise the exterior gives a product of maximally mixed legs on the boundary.

For explicit selection of a radius without a decay constant, one can use the following finite test. Let $u_b$ be the probability from a fixed forced-open origin of an occupied path reaching graph distance $b$ in the square lattice. Find $b$ with $4b u_b<1/2$ by exact enumeration. This terminates by exponential decay. To justify iteration, expose the connected cluster within distance $b-1$ and its closed neighbors there. There are at most $4b$ possible exit sites on the next sphere. Expose their labels when adjacent to the reached cluster. The expected number of reached exits is at most $4b u_b$. For any longer open path, consider its **last** visit to the exposed open set. The continuation goes through unexamined sites, whose labels are independent. Only the reached exits can be the last visited open sites since the other exposed open sites have no untested neighbors. Union bounding from the exits gives $u_{b+j}\le4b u_b u_j$ for $j\ge1$. Hence a logarithmic radius follows using a finite cost depending only on fixed $p$. In the actual annulus, first allow each possible starting site next to $K$ to be open and bound paths by the corresponding full-lattice event with this forced origin.

Contract column by column. The number of open legs at any step is $O(k+R)$, including the periodic seam if present. The fixed patch insertion can be kept as one tensor throughout. This costs $\exp(O_{D,k}(R+1))$ arithmetic operations. Each double-layer bond contributes rational matrix entries (including $1/D$), so clearing denominators at each site gives bit lengths polynomial in input size and the number of sites retained. The exact ratio of the truncated contractions has the required additive error. No spectral-gap promise or success-probability amplification is needed.

## Checks

Run `python3 check.py` on Python 3.10+. It contracts a diamond graph with off-diagonal positive weights, checks the conditional activation bounds under several boundary changes, and verifies the cancellation on the closed frontier in rational arithmetic. The argument above is independent of finite tests.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
