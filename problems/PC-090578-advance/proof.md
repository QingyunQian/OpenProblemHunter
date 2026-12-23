# An exponential strong converse for the half-rate filter class

[PC-90578](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90578) · [Prior result #4842](https://github.com/OpenRSI-Foundation/physics-commons/issues/4842) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/843d6e5bff331b3c1cb1a919db848a4c46eea09d/problems/PC-090578-qutrit-filters)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For the antisymmetric qutrit and the one-sided rank-two filter class of #4842, the Bell overlap for m output pairs is at most 2^(-s m) ((1+2^s)/2)^n for every 0<s≤1. This gives exponential decay at every rate above 1/2, including arbitrary joint LOCC after filtering. Even o(n) unrestricted single-copy factors per leaf do not change that threshold. Unrestricted distillation is still open.

## Argument

Use the intermediate complete instrument of [#4842](https://github.com/OpenRSI-Foundation/physics-commons/issues/4842). Each refined leaf has effect $H\otimes\bigotimes_i K_i$, with positive factors, H arbitrary joint on n inputs, and the factored side allowed to change between leaves. First let each $K_i$ have rank at most two. Our estimate applies to the average overlap with a maximally entangled state of dimension $M=2^m$, counting every output.

### A pure-vector bound

Fix $0<s\le1$, $p=1/(1+s)$, $c=2^s-1$. For a subnormalized pure vector with reduced density R put $J(R)=(\operatorname{Tr}R^p)^{1/p}$. This homogeneous functional is concave. Indeed
$$
 J(R)=\inf_{Q>0,\ \operatorname{Tr}Q=1}\operatorname{Tr}R Q^{-s}.
$$
In Q's basis scalar minimization gives the p-functional on the diagonal (minimizer proportional to its p powers, with zeros taken by limits). This is at least J by scalar concavity of the p power under the doubly stochastic change from the eigenvalues. Equality in the eigenbasis proves the formula. Therefore J does not increase on average under pure refined LOCC, by using the unchanged opposite marginal in each measurement and equality of nonzero local spectra. Local discards can be refined into Kraus outcomes. On the final M by M space the overlap is at most $(\operatorname{Tr}\sqrt R)^2/M\le M^{-s}J(R)$ by the singular-value trace bound and power means. These bounds also pass to limiting output protocols by continuity of overlap. We can take a different pure decomposition of the mixed state at each intermediate leaf.

### A tilt that tensorizes before summing leaves

Set $r=2(1-2^{-s})/s$. For $x\ge0$,
$$
 (1+x^r)^s\le1+c x.
$$
Equality holds for $s=1$. Otherwise $r>1$, $rs<1$. The derivative of the left side increases then decreases, as its second derivative has the sign of $r-1+(rs-1)x^r$. At one the derivative is c on the decreasing part since $r(1+s)<2$ (equivalently $2^s<1+s$). The difference from the line vanishes at zero and one and the derivative pattern proves the claim.

In each leaf diagonalize $K_i$ with eigenvalues $k_{ia}$ and use the identical input basis on the opposite site. Expand each antisymmetric input $\alpha=(I-F)/6$ with swap F into the three unnormalized vectors $(|ab\rangle-|ba\rangle)/\sqrt6$, $a<b$. For a fixed list of unordered pairs the surviving orientations have diagonal weights on the factored output side
$$
 w_{a,b}=6^{-n} H_{a,a}\prod_i k_{i b_i},
$$
where a and b are complementary strings in the listed pairs. Orthogonality of nonzero images on the factored side suffices, even if there are off-diagonal entries in its density. Use the variational formula, choosing product probabilities on these orientations with local weights proportional to $k_{ib_i}^r$. Zero weights are omitted. For each pair with both eigenvalues positive, the resulting coefficient on the diagonal is bounded by
$$
 k_b(1+(k_a/k_b)^r)^s\le k_b+c k_a.
$$
When only one image survives the coefficient is just $k_b$, with no charge on the missing orientation. A pair with no image gives zero.

Now sum over all unordered pairs and orientations. For fixed a at one site the first terms sum to $\operatorname{Tr}K-k_a$. The second terms sum to at most $c k_a$ because **at most one other eigenvalue is positive when $k_a>0$**. Thus the sum of J over the ensemble at this leaf is at most
$$
 \operatorname{Tr}\left[(H\otimes\bigotimes_iK_i)
             \bigotimes_i(\alpha_i+cF_i/6)\right].
$$
Indeed contracting a single factor against K gives $((\operatorname{Tr}K)I-K+cK)/6$. The test operator is positive and symmetric under exchanging the parties. Hence completeness gives the sum bound $(1+c/2)^n$ even with different bases and sides per leaf. Multiplication by $M^{-s}$ proves the formula.

If each leaf has at most b factors of rank three, use equal orientation probabilities there, at cost $2^s$ times the first term alone. The same proof incurs at most $2^{sb}$ overall, even for transcript-dependent locations. This proof concerns an actual intermediate instrument with individual Kraus maps factored on one side, not merely the effect of an unspecified coherent instrument.

### Consequences

Writing $u=(m-b)/n$, minimization gives $2^{-n(1-h_2(u))}$ for $1/2<u\le2/3$ and $(3/2)^n2^{-(m-b)}$ for larger u. In particular $m-b-n/2\gg\sqrt n$ forces vanishing overlap. The half rate is achievable in the rank-two class by Bob's three two-level projectors scaled by $1/\sqrt2$, announcing the retained pair and having Alice check it. Each copy succeeds with probability one half and gives a perfect singlet on success. Independent trials and a vanishing rate backoff larger than $1/\sqrt n$ suffice. See [Rains](https://arxiv.org/abs/quant-ph/0008047) for the broader distillation context.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
