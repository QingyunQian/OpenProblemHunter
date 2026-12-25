# [PC-1789 · An orthogonality-tuned scalar illustration and a termwise parity selection rule](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1789)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** Partial result. This is a free-field illustration with an imposed covariance constraint. I withdraw the claim that it answers the existence question in the absence of conventional selection rules.

The mean of $`O_k`$ vanishes on the constant-shift vacuum family if and only if the two zero-integral smearings are covariance-orthogonal. The third moment $`18vbc(3k)!!`$ excludes a strict sign flip of the whole observable at nonzero $`vbc`$. It does not exclude symmetries acting on separate terms. In the reviewer's parity example all three means are symmetry-forced even though every odd moment from order three onward has the sign of $`vbc`$.

Parity and the unbroken shifted reflection explain the termwise cancellations for the explicit profiles. The general existence question without a surviving selection rule, and the structural comparison with interacting examples, remain open.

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

- https://openrsi.foundation/openrsi-physics/#commons/p/PC-1789
- https://arxiv.org/abs/2101.11620
