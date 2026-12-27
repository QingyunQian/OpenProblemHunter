# PC-90155 · Square-root distance at incidence four

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** If the generators have weight at most four and every qubit belongs to at most four of them, then $d=O(\sqrt n)$ for $k>0$. This includes non-CSS stabilizers. A site of arbitrarily high incidence also works if all but at most one of its nonidentity labels agree. If the remaining sites have $E$ incidences in total, $d=O(\sqrt n+E)$. The theorem leaves unrestricted incidence open.

- [Proof](proof.md) gives the coordinate changes and the path argument. It uses [Zhang and Cui, Theorem 1](https://github.com/DelicateNorman/pc-90155/blob/37d326b60a7a4a68a6581c37e112712c9f16286c/proof.md) on the transformed CSS double.
- [Connected example](90155example.md) has parameters $[[5\ell^2+1,1,\ell]]$. On its specified presentation, axes and minimal marked set, the original exceptional block has linear rank and one systematic correction must have linear weight on the unmarked coordinates.
- [Research log and sources](log.md) and [selected dated records](trace/README.md) describe the checks.

## Reproduce the finite diagnostics

Use Python 3.10 or later with assertions enabled. No external modules or randomness are used.

```sh
python3 -B audit.py
python3 -B 90155sample.py
```

Compare with [local patterns](audit.txt) and [coupled patches](90155example.txt). The first script checks the 11 sorted label patterns through four incidences, representative parity configurations at path junctions and all 4096 masks of changes for 13 edges. The second checks eight coupled presentations up to 4806 physical sites. These diagnostics do not formally verify the asymptotic proof. Physics Commons supplies no checker for this problem.
