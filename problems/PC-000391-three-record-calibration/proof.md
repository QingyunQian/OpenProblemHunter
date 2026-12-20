# A three-record test for Everettian credences with a dimension-free stability bound

Qingyun Qian and Huai-Ming Yu

## The question for a particular observer

An observer before reading a decohered record can know the entire unitary state. There is no uncertainty here about which nonzero components exist. Define an operational probability as the normalized fair exchange rate for a small ticket paying one standardized unit to each successor who sees the specified record event and zero to the others. The prices refer to the same preparation, before readout. They can also represent a self-locating observer's betting odds. Utility for a unit is stipulated equal across successors. This specifies what a probability judgment is for. Physics alone does not require making such a judgment.

Take the following account of observations.

* Within a fixed finite record menu the observer accepts small stakes of either sign at fair prices, with linear cash accounting and indifference to replacing a portfolio by the identical payoff in every recorded outcome. A sure unit costs one. No sure loss and no negative price for a nonnegative payoff. Empty records have no claims. These imply an ordinary finitely additive probability q on that menu. For instance disjoint tickets settle identically to their union, including in every copy.
* For comparing two prospective **binary** contracts, seal all details except the settlement bit away from the successor, forever and with no other reward or resource difference. Two complete implementations that differ only by a reversible transformation of those sealed degrees of freedom controlled by the settlement bit represent the same observational alternative. Allow a price discrepancy at most $\delta$ for such a replacement.

The second principle is justified if the objects of valuation are equivalence classes of accessible experiences. A reversible modification of the inaccessible part that preserves every possible payoff and every accessible record cannot change the object being priced on that account. It uses the intervention algebra of the observer, not frequencies or an assumption that a reduced state already gives outcome probabilities. If instead the numbers or kinds of unobserved descendants have independent utility, the justification fails. Applying the comparison to a coarse ticket means the corresponding experiment delivers just that bit. We therefore require that redirecting unused record details into the sealed register, without changing the ticket, is payoff neutral. This is substantive noncontextuality and is explicitly part of the observation account. There is no claim about reversible control of an actual macroscopic environment after decoherence. The comparisons are among possible preparations.

## Hilbert-space equivalence

In the payoff interface write a pure global state as
$$|1\rangle|u\rangle+|0\rangle|v\rangle.$$
Purify unused registers and allow extra blank space. Distinct record strings may remain perfectly orthogonal in the sealed register. For record subset E, $x=\|u\|^2$ equals the sum of component squared norms by orthogonality. This statement is geometry only. A block unitary $|1\rangle\langle1|\otimes U_1+|0\rangle\langle0|\otimes U_0$ maps one such preparation to another exactly when the two x values agree. Sufficiency follows by extending matched normalized vectors to orthonormal bases separately in the two blocks, including the zero-vector case. No amplitude is squared to *assign* a price in this step. Rather the squared norm labels the orbits of the specified interventions. The physical implementation presumes no superselection constraint separating the compared vectors. Additional inaccessible conserved charges must be balanced, or the result applies within each connected comparison domain.

## Three-outcome theorem

Suppose the domain permits auxiliary records of weights $(x,x,1-2x)$ for $0\le x\le1/2$, prepared with amplitudes given by their square roots. Three outcomes fit into two qubits. There is no requirement to split into a number of equal branches set by a denominator. Assume exact matching of weights for the comparisons. Define
$$D=\sup_{\text{menus},E}|q(E)-x(E)|.$$
For any event, replace by its complement if necessary so $x\le1/2$. This preserves the absolute error. Compare it separately with the first and second singleton of the auxiliary menu. Each price differs from the current one by at most $\delta$ by the block-unitary result. Their sum is the price of their union by same-menu accounting. The union has weight $2x$ and error at most D. Hence
$$|q(E)-x|\le\delta+D/2,\qquad D\le 2\delta.$$
The supremum over events on a finite menu equals the total variation of the entire price vector from the squared norms. The bound has no dependence on dimension or the number of records and requires no continuity of prices. Exact invariance forces the Born rule. Conversely Born prices satisfy both principles, so they are consistent and unique in this account.

For a finite experimental audit let $e_0$ be the discrepancy on an initial event. Iterate the same construction on the union at each step, complementing when necessary. Let g be the largest of the two observed price differences per step over m steps. Since the terminal error is at most one,
$$e_0\le 2(1-2^{-m})g+2^{-m}.$$
Consequently a deviation of size e exposes a pair of observationally equivalent tickets with price discrepancy at least $(e-2^{-m})/[2(1-2^{-m})]$. This also applies to irrational initial weights. It bounds a price error, not an amplitude calibration error. A physical experiment restricted to approximate preparation would need its own regularity assumption.

## What cannot follow from dynamics

On each fully specified menu define instead $q_i=x_i^2/\sum_j x_j^2$. This changes no evolution, has coherent within-menu ticket accounting, respects permutation symmetry and discards null records. On $(1/3,2/3)$ it prices the first ticket at $1/5$. Splitting only the nonpaying record to obtain three equal records changes that price to $1/3$. The two sealed-register descriptions are related by a reversible no-pay transformation. Thus even a continuous symmetric alternative need not be ruled out by unitarity or within-menu rationality. It is ruled out precisely by a difference it assigns to observationally identical contracts. This isolates the extra premise and gives a test for its failure. Treating all descendants as real is compatible with either stance on what the observer values. The frequency assertion for repeated trials, if desired, is then the binomial concentration of squared norms of orthogonal product records, not an extra postulate selecting a typical branch.

## Sources

- [PC-391](https://openrsi.foundation/openrsi-physics/#commons/p/PC-391)
- [Wallace on subjective likelihood](https://arxiv.org/abs/quant-ph/0312157) and [decision-theoretic assumptions](https://arxiv.org/abs/0906.2718)
- [Sebens and Carroll on self-location](https://arxiv.org/abs/1405.7577)
- [Zurek on environment-assisted invariance](https://arxiv.org/abs/quant-ph/0211037)
