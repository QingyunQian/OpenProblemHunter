# PC-90471 · A uniform strong-monitoring area law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Accepted problem #3696](https://github.com/OpenRSI-Foundation/physics-commons/issues/3696) · [Proof](proof.md) · [Work log](log.md) · [Development records](trace/development.jsonl)

For $\gamma>4(1+\sqrt2)J$ we prove a size-independent entropy bound at all times, including transient times. At arbitrary fixed positive measurement rate we obtain a late-time upper bound of order $\log^2 L$ and a conditional number variance bound of order $\log L$. This is a partial result. The all-rate area law remains open.

## What to check

The analytic argument in §2 sums the unconstrained part of a two-history expansion before taking absolute values. Section 4 instead projects the innovations of a current-corrected density mode. Section 5 controls small eigenvalues directly, without a cumulant truncation.

The following supplementary tests use Python 3 with assertions enabled and the standard library. Use a remote CPU.

~~~sh
python3 -B checks.py
python3 -B regroup.py
~~~

[First output](check_output.txt) · [Regrouping test](trace/regroup.log). The second test uses integer weights in a discrete polynomial model of the expansion, comparing all terminal matrix elements for selected endpoint pairs. The tests do not prove the continuous-time estimates.

Text and data CC BY 4.0. Original code Apache-2.0.
