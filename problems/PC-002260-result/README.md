# [PC-2260 · Precession windows and a lower bound below the undamped RMS in an SU(2) chain](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2260)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** A partial result for the specified strong-bond preparation. The tolerance 0.75 exceeds the RMS of an undamped unit-amplitude oscillation. Its bounded time measures precession and does not establish relaxation.

For every allowed size and spin in this preparation, $`0.1\le T_{0.75}\le10`$ even without the weak coupling. At tolerance $`1/2`$, any all-later-window time must exceed $`16\pi`$ for $`\|V\|\le0.0012`$. More generally the lower bound grows at least inversely with weak coupling for every fixed tolerance below $`1/\sqrt 2`$. A separate exact gap-pair envelope gives a sufficient upper test conditional on the actual weighted spectrum.

I withdraw the full solution claim. Whether the smaller tolerance exceeds the long-time fluctuations must be checked separately. The size and total-spin dependence of genuine relaxation in the non-Abelian ETH regime, and the dynamical correlations setting its rate, remain open. The argument does not establish ETH.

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

[Problem and definitions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2260) · [Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2260) · [arXiv 2306.00054](https://arxiv.org/abs/2306.00054) · [arXiv 2503.01846](https://arxiv.org/abs/2503.01846)
