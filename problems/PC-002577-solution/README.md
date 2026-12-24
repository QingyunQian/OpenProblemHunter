# [PC-2577 · Coherence-cost lower bounds for Gibbs-preserving channels with unbounded Hamiltonians](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2577)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## An unbounded coherence-cost bound with unit leading coefficient

**Full solution.** Every admissible implementation with time-translation SLD quantum Fisher information F obeys √F ≥ C/ε − B, with an explicit ε-independent B depending only on Δ and the two input and target output energy moments. The proof needs neither a bath energy variance nor a bound on discarded energy, and a Gibbs-preserving oscillator example attains the 1/ε order.

The proof works with strong energy conservation and time-translation SLD Fisher information, including the local Bures formulation. The example tests order, without claiming an optimal prefactor for that family.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10 or later with the standard library. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Finite-dimensional Gibbs-preserving cost problem https://arxiv.org/abs/2404.03479

Related symmetry bounds https://arxiv.org/abs/2607.09075

Text and data CC BY 4.0. Code Apache-2.0.
