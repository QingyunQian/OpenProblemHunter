# A coarse oracle on nearly maximal coherent information suffices for uniform LOCC rates

[PC-90574](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90574) · [Prior result #4841](https://github.com/OpenRSI-Foundation/physics-commons/issues/4841) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/b7f80b5bfbd9465bef684e65fac1ebec2489e1d1/problems/PC-090574-locc-rate)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

Uniform computability is equivalent to an oracle returning a rational within sqrt(log₂ d) of the two-way rate on rational full-rank square states of dimension d per party with exactly uniform marginals and coherent information at least log₂ d − (log₂ d)^(2/3). One oracle query suffices at each precision. This reduces the required precision and state class simultaneously. It does not supply the oracle.

## Argument

Use bits. Write D for the operational two-way rate. We use continuity with an effective dimension-dependent modulus from [Schmitt and Sutter](https://arxiv.org/abs/2610.35722), as in [#4841](https://github.com/OpenRSI-Foundation/physics-commons/issues/4841). Only the implication from the restricted approximation to general computability needs proof. The reduction has no efficiency claim.

### Paying for a known entangled offset

$D(\rho\otimes\Phi_{2^m})=D(\rho)+m$. The lower bound is direct. If $D(\rho)>0$, suppose a joint rate $m+r$ with $r>0$ is achievable. Distill the initial mn ebits from $O(n)$ copies of the original state at a fixed positive rate. On each of J further n-copy blocks use the joint protocol, reserving mn output pairs for the next step. For fixed J the total error vanishes by contractivity and the triangle inequality. This achieves a rate tending to r as J increases. Integer rounding can be absorbed by slack. Hence the upper bound.

To pass to zero D, embed each local space in a larger one with an orthogonal two-level flag sector. Mix the embedded state with a Bell state in the new sectors with probability $\delta>0$. This has positive yield by locally reading the sectors, so the identity holds for this state. Take $\delta\to0$ by continuity in fixed dimensions, also with the m pairs attached. Local embeddings preserve D. Thus no unproved assumption about activation is needed.

### Exact masking and scaling

For requested width $2^{-b}$ take a large integer k. The rate of $\rho^{\otimes k}$ is k times D by grouping and ignoring bounded remainders. Embed each side in a common dimension $L=2^\ell$ just large enough. Use independent uniform Pauli masks on each side, with joint classical index i in a group of size $L^4$. Put an additional uniform label j at Alice and $j+i$ at Bob. The resulting rational state has local dimension $L^5$ and is exactly maximally mixed on each side, since either label alone is independent of i. It is LOCC equivalent to the input block by communicating the labels and undoing both masks. Pauli conjugations preserve complex rational entries.

Set $m=(12\ell+12)  \lceil\sqrt{12\ell+12}\rceil$ and tensor on m Bell pairs. The new local dimension is $d=2^s$, $s=5\ell+m$. This state has D equal to $kD(\rho)+m$, uniform marginals, and joint entropy at most $10\ell$ since the attached pairs are pure. Mix in a positive rational amount t of the full maximally mixed state. Choose it sufficiently small by the effective continuity bound to change D by less than one and impose $2st+h_2(t)<1$ by an elementary upper bound on binary entropy. This preserves the marginals and makes the state full rank. Its coherent information is at least $s-10\ell-1\ge s-s^{2/3}$ by the mixing entropy bound. It is a legal input.

From a rational oracle response y return the interval centered at $(y-m)/k$ of radius $(\lceil\sqrt{s}\rceil+1)/k$. Search for k with twice this radius at most $2^{-b}$ before constructing the state. The search terminates since $\ell=O_\rho(k+1)$ and $s=O_\rho((k+1)^{3/2})$. The argument works for any valid oracle answer. The lower scores of #4841 are still only one-sided. There is no inference of a finite time bound for the restricted task.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
