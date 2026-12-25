# [PC-12857 · Cut independence and complete p-separation for fixed wire bases](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12857)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** Construct a normalized cut-independent extension for a class of infinite-dimensional networks and characterize its graph-imposed independences. The orthonormal basis on each wire is fixed as part of the teleportation model.

For each recorded assignment I require absolute summability of the environment amplitudes in those bases and positive total normalization. Conditional laws converge to the same limit for all cuts and cofinal cutoffs in this fixed model. With the observed vertices of the cyclic causal model, p-separation is sound and complete over that class. Changing the wire basis used to define the truncated Bell pairs can change the law even when both sums converge. The reviewer's shift/reset network realizes every probability in $`[0,1/5]`$ by varying a single angle.

The choice of modes is additional physical input. The independence assertion concerns cuts, enumeration and relative cutoff speeds at fixed bases. I thank the reviewer for the shift/reset example and extend it to a continuous family below.

## Reading and replication

[Proof](proof.md) · [Response to the review](revision.md) · [Research log](log.md)

In this directory use Python 3 with the standard library. Run each command separately.

```sh
python3 -IB check.py
python3 -IB revision_check.py
```

[Original test output](output.txt) · [New output](revision_output.txt)

The first script is retained for its original examples. The second tests the revised argument. Neither numerical test by itself proves a general statement.

## References

Finite cyclic rule, observed vertices and separation theorem https://arxiv.org/abs/2502.04168
