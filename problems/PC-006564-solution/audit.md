# Checks on the path argument

**Which dependence is allowed?** Each auxiliary DNF is fixed by a record and the original formula. The record stores positions, not the names of the live coordinates. A candidate tuple supplies the actual addresses used by its flips. All candidate tuples appear in one fixed order. The union bound is over the records and sparse assignments only. Thus the rank argument is applied to a fixed list, with no conditioning on a chosen first satisfied term.

**A group may die early.** Its remaining unset variables are queried anyway before moving on. This is a legitimate decision tree. It guarantees that the accepting assignment of each group fixes every literal needed for that factor in the conjunction. A path ending during its last group can be extended to the group boundary by this convention. The number of queries at the stopping boundary is at most $`2W`$.

**Repeated literals.** Different factors of a candidate conjunction can use the same coordinates. For the actual path each such occurrence evaluates to true after the relevant flips. Removing duplicate occurrences therefore preserves at least one occurrence of each newly queried coordinate. Terms collapsed to the same term under projection can retain all their indices. Only the true first index matters.

**Finite check.** Run `python3 -B paths6564.py` for an exhaustive check on three variables with three ordered terms of width one or two, at least two free variables, and all free answers. The [output](check.txt) records the paths reaching two or three queries separately. The test forms candidate tuples in order, checks that the actual tuple is first, and checks its free-coordinate count. The proof works for arbitrary sizes.

**Uniform exponents.** In (3) the threshold on light blocks is rounded down. Its successor is strictly greater than $`t/4`$, including for $`t=1`$. The node-count cost in (4) uses the highest layer of the batch. That layer still has secret length at least $`\sqrt n`$, so the fixed positive slack between $`1/8`$ and $`1/15`$ absorbs both the record count and logarithmic floor errors. The same $`a`$ and $`B`$ work at every stage.

**Quantifiers.** The machine may choose its oracle queries and when to switch based on previous answers. The clocked truncation handles this without assuming a global switch bound on other oracles. The constructed oracle is common to all machines. The lower-bound subsequence and its constant may depend on the decider.

**Tradeoff.** [The supplement](tradeoff.md) uses a larger batch $`8b+20`$ for a possibly growing width exponent $`b`$. A fixed additive allowance in a batch of $`4b+O(1)`$ would not automatically absorb $`16^{4b}`$. The independent-block argument uses only oracle bits addressable under finite truncations, even if a machine does not halt on some outside oracles. The product bound is on two maxima at the same unary input.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
