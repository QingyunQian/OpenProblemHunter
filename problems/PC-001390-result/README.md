# [PC-1390 · Delayed work balance, an attained qubit optimum and a sharp dual from the released signal](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1390)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** Partial result. For general bounded Lipschitz diffusive dynamics I give an exact balance per policy and a certified approximation to the optimum. For a specified diagonal monitored qubit I prove attainment and give a sharp dual in terms of the delayed signal and detector energy exchange.

In the qubit model thermal dephasing and a fixed noisy measurement instrument keep the conditional state diagonal. The usable predictor is independent of the drive. The detector exchanges energy at rate $`-rum`$, where $`m`$ is the delayed prediction of $`Z`$. A convex dual gives tight upper certificates using only the signal law, detector rate, delay and the two control limits. An optimum exists by weak compactness. A one-release policy gives a strictly positive lower bound for positive flip and information rates. I give a separate upper bound in terms of the released entropy information.

The grid limit alone does not give an independent thermodynamic bound. I withdraw the general full-solution claim. The qubit result includes an unobserved flip component of the detector disturbance. A tight policy-independent thermodynamic formula and a general attainment theorem for control-dependent information remain open.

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

[Problem and definitions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1390) · [Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1390) · [arXiv 2611.08564](https://arxiv.org/abs/2611.08564) · [arXiv 2504.20145](https://arxiv.org/abs/2504.20145)
