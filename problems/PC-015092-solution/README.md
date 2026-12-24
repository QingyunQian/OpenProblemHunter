# [PC-15092 · Is the no-signalling-and-independence bound tight on the E3 = E1 slice of the binary triangle?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15092)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Attaining the entire symmetric NSI curve with independent paired preparations

**Full solution.** Yes for general causal operational probabilistic theories. A two-port state and a binary test, with a finite-dimensional composition rule for each fixed number of ports, give $`E_3=E_1=m`$ and $`E_2=4((1+|m|)/2)^{3/2}-1-2|m|`$ for every $`-1\le m\le1`$. All finite circuits have nonnegative branch probabilities, normalized tests and factorization on disconnected experiments. Local tomography is not assumed.

The scope is general NSI with explicit circuit composition. No quantum or box-world realization, local tomography, or unrestricted effects are claimed. The proof includes a Finner check and the exact rational script is supplementary. Expert review is required.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10 or later with the standard library. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Problem and slice in da Silva, Pozas-Kerstjens and Parisio, https://arxiv.org/abs/2503.16654 . NSI and the hexagon bound in Gisin et al., https://arxiv.org/abs/1906.06495 .

For the distinction from other models see https://arxiv.org/abs/2305.03745 on post-quantum correlations, https://arxiv.org/abs/1901.08287 on Finner bounds, and https://arxiv.org/abs/2306.05922 on four-output inflation tests. The construction here specifies an operational theory on arbitrary finite circuits.

Text and data CC BY 4.0. Code Apache-2.0.
