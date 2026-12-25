# [PC-2500 · Engineered dyadic drag with a temperature-dependent electronic attempt rate](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2500)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** A partial result giving an engineered existence example. Equal limiting slopes are imposed through $`E_j=\Omega/2^j`$ and limiting weights $`W_E^{(\infty)}=AE^2`$ with the same $`A`$ in the optical and electronic channels.

Take a common ratio $`\Gamma(T)/\gamma=R_7 T/(7\,{\rm K})`$ with $`R_7\ge35`$ throughout the construction. For ten electronic levels and $`\Omega/k_B=731`$ K, the relative deviation of the slope from $`A`$ is below 0.087 percent uniformly from 7 to 700 K, including the derivative of the rate. The optical share grows to about 91.39 percent. I give an exact curvature and a mismatch test. Scaling only electronic weights by $`r`$ gives a slope near $`rA`$ in the low-temperature window and near $`A`$ well above the optical scale.

The construction assumes a flat elastic phase-space density and a common large rate ratio. The level spacing, weights and common amplitude are design inputs. There is no fit to Bi-2201 and no claim that real electronic and optical slopes must coincide.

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

[Problem and definitions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2500) · [arXiv 2107.07802](https://arxiv.org/abs/2107.07802) · [arXiv 2403.09890](https://arxiv.org/abs/2403.09890) · [arXiv 2603.11176](https://arxiv.org/abs/2603.11176) · [arXiv 2611.10124](https://arxiv.org/abs/2611.10124)
