# Selected task record

This is a redacted, task-specific record of the search, including exploratory code and outputs. It is not a verbatim conversation. Private account and machine details and unrelated work are omitted. Times are UTC+8 on 26 December 2026, grouped by the [work log](../log.md).

**Task excerpt.** “先攻克PC-1739、PC-90922和PC-5032，保证解答质量，尽量完整解决” (this directory concerns PC-5032 only).

**Sources and search.** Consulted the [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5032), the [source paper](https://arxiv.org/pdf/2309.12125) including the radial-operator definitions, and the all-state Physics Commons issue search for PC-5032 and photon radial position. Numeric search collisions on other topics were discarded.

**Exploration.** The following are historical exploratory files. They use Python, NumPy and SciPy. Use one BLAS thread and run them in this directory if reproducing the experiments. Some scripts read the initial part of `radial.py` as source.

- Around 21:09, [radial grid](radial.py) and [output](radial.log). The outer boundary and large wave numbers can dominate extremal eigenvalues.
- Around 21:10–21:11, [inner window](r2.py), [results](r2.log), [smooth packets](r3.py), [results](r3.log). For example, at angular index 1 and outer radius 32 the apparent minimum for the helicity-average difference on the chosen packets went from about −0.00424 at 520 points to −0.00103 at 1040. This did not establish a counterexample.
- Around 21:17–21:20, [weighted trial](evalD.py), [logarithmic grid](logm.py), [output](logm.log), [squared-order diagnostic](logB.py), [output](logB.log), [stronger auxiliary test](logC.py), [output](logC.log). These experiments include tests stronger than the target inequality. The [modified weights](logD.py) were run again around 21:34, with [output](logD.log).
- The exact scope was settled by analytic arguments. The final [supplementary check](../verify.py) has [separate output](recheck.txt).

**Public progress excerpt.** “直线态这部分已经可以统一处理。把纵向动量缩放后，任意偏移都会归结到同一个径向检验，能排除两种螺旋度的本征方程。” The detailed test and its integrability proof are in Section 5.
