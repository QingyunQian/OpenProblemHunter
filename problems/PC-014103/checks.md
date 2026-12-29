# Verification notes

* Half the sum of two singleton cuts minus half the pair cut counts exactly one face. Reconstructing pairs does not guarantee consistent singletons.
* The three-input four-output bit map is distance nonincreasing along all hypercube edges, so the inequality holds when the four constructed cuts are admissible, with any number of hidden cells. The GHZ discrepancy is one bit over seven terms.
* The linear system for each filling checks every competitor at the same area parameters. It retains ties. In the approximate test entropy continuity is used on both marginals separately.

* verify.py checks all 64 ordered label pairs, the four terminals and all fourteen nontrivial cuts for both examples in exact arithmetic.
