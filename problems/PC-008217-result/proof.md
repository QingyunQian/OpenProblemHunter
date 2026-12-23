# Randomized bounded-degree reduction at every fixed energy-density tolerance

[PC-8217](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8217)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For fixed dimension, locality and any fixed δ>0, a classical randomized polynomial-time map gives degree O_(δ,k,d)(1), unchanged locality and dimension, and normalized minimum energy within δ with probability at least 2/3. The output has O_(δ,k,d)(m) terms. This gives the frustrated constant-gap version under randomized reductions. It does not preserve exact frustration freeness or give a deterministic reduction.

## Argument

Use terms as in PC-8217. Write d for local dimension and discard isolated sites. The restriction here is only on the lowest energy density. We need neither preservation of eigenvectors nor simulation of the rest of the spectrum. We use the informationally complete measurement idea of [Brandão and Harrow](https://arxiv.org/abs/1310.0017). The central issue is that sites of large degree can be strongly entangled with one another, even at constant energy density when repeated terms are present. We retain arbitrary joint states **within** a degree band.

### Separating two groups

Let A consist of h sites, B the remaining sites of the current system, of incidence at most D each in the original list. There may be already separated exterior systems, in product with AB conditionally on a classical branch. Let w count original terms meeting both A and B, including terms also meeting exterior sites. We may replace the state on AB by a mixture of A versus B products with total energy increase at most
$$
 kuD + C_{k,d}w\sqrt{h/(u+1)}
$$
for any integer $u\ge0$. If w is zero take marginals. Otherwise fix a finite informationally complete POVM on each site. There is a constant depending just on k,d bounding the trace norm on at most k sites by the measured vector's 1-norm times that constant, by inversion in fixed dimension.

Imagine measuring every site, with joint classical outcome law. Choose successively independent uniform crossing terms and reveal the B outcomes on their supports, reusing revealed results. The sum over $u+1$ steps of the conditional mutual informations between **all A outcomes** and the next revealed tuple, averaged over choices and past outcomes, is at most $h\log d$ by the chain rule and the Holevo bound for a measurement on A. Equivalently fix the entire independent choice list first and use the A versus B measurement mutual information bound. Choose a prefix length between zero and u for which the next average is at most $h\log d/(u+1)$. Actually measure just that prefix on B, keeping the branch. Retain the A and B conditional marginals in product.

At most $kuD$ terms touch measured sites and their entire change is charged. Other terms are unchanged on average by the measurement before taking products. Among untouched crossing terms the average cost of taking products is bounded using data processing to the A sites of the next term, classical Pinsker, fixed-dimensional inversion and Jensen. Touched terms need no inversion and their nonnegative information costs may be included on the upper side. Uncrossed untouched terms do not change in the product step. The argument also works branchwise after contracting any already separated systems. This proves the estimate without an assumption on overlaps of crossing terms.

### Choosing bands

Take a small constant e and large integers R and l. Bin degrees in $[R^j,R^{j+1})$ for $j\ge0$. Choose a residue of j modulo l carrying at most $km/l$ total incidence. Remove all terms touching its sites, replacing them by zero in the same list. The energy-density change is at most $k/l$. Group consecutive retained bins into bands between these gaps. Each has maximum-to-minimum degree ratio at most $R^l$. Here degrees refer throughout to the original input.

Starting from the highest band, separate it from all lower bands on each branch using the preceding argument. Write $h_i$ for its size, $D_i$ the maximum degree below it and $w_i$ the number of remaining original terms touching the band and something below it. Omit trivial splits. Use $u_i=\lfloor e w_i/D_i\rfloor$. This costs in total at most
$$
 k e\sum_i w_i+C_{k,d} e^{-1/2}\sqrt{\sum_i w_i\sum_i h_i D_i}
 \ \le\ (k^2e+C_{k,d}k/\sqrt{eR})m.
$$
Indeed $\sum w_i\le km$ and $D_i$ is at most the minimum degree of band i divided by R. This sum bound is why the number of distinct scales incurs no logarithmic factor. In particular there exists a state product over the bands within this total error of the truncated minimum, by taking a branch of no greater than average cost. It need not be found computationally.

### Copying and sampling

For a band whose lowest bin starts at $d_i$, make $d_i$ copies of the **whole band** on distinct sites. Use all i independently. The number of output sites is at most $km$. The ideal normalized Hamiltonian samples one of the m terms uniformly and one independent uniform copy per band it meets. All sites from a common band use the same copy. Its minimum is at least the truncated energy density, since equivalently one first selects an entire embedding of the old system, then averages the old list. Conversely a product over bands can be repeated independently on their copies and achieves its former density. This yields the upper estimate from the preceding paragraph. No quantum state is copied by the algorithm.

Sample Bm independent terms of this law for a large fixed integer B. With probability at least $11/12$ the empirical Hamiltonian in average normalization differs in operator norm by at most e from its expectation. Here are elementary details. Use the tensor informationally complete POVM on all copied sites. Each term expectation is the average of a real function of the outcomes on its support bounded by a constant C depending just on k,d, by the dual frame. For a fixed global assignment use Hoeffding, then a union bound over at most $s^{km}$ assignments for s POVM outcomes. The failure bound $2s^{km}\exp(-Bm e^2/(2C^2))$ suffices. Uniformity on assignments implies uniformity over all quantum states by averaging their joint measurement law.

A copied site has expected load at most $BR^l$. Replace by zero every sampled term touching a site of load exceeding a fixed threshold D*. Given one sampled term, each of its sites has expected load at most $1+BR^l$ including that term. By Markov and a union bound, the expected discarded fraction is at most $k(1+BR^l)/D_*$. Take D* large enough that the fraction is at most e except with probability $1/12$. These zero terms have empty support. This step preserves the list length and bounds every degree on every outcome. The sampler uses only polynomial work, including when the constants are large. Uniform integer draws by binary rejection can be capped after logarithmically many attempts per draw so that total failure probability is below $1/12$, outputting a trivial bounded-degree list on failure.

Choose e small, then l and R large, then B and D* so that $k/l+k^2e+C_{k,d}k/\sqrt{eR}+2e<\delta$. All constants may be chosen effectively using rational upper bounds for the finite frame inverse. The success probability is at least $3/4$. For a fixed promise gap g take $\delta<g/4$ and shift the output thresholds inward by δ to retain more than half the gap. We leave derandomization and the inverse-polynomial, zero-energy-preserving question open.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
