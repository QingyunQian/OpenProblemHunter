# PC-15668 · Bond oscillators generate Kitaev exchange with no new spin operator through fourth order

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Engineering Kitaev honeycomb exchange using local thermal baths](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15668)

**Full solution**. A strong spin-scale construction on arbitrary finite honeycomb patches using gapped, independent thermal environments.

With $`g_e=\Omega t c_e`$ the leading exchange is $`2g_e^2/\Omega`$. Its first relative correction is $`-2\sum_{f\sim e}g_f^2/\Omega^2`$ over other incident bonds. New interactions are bounded by $`O(\Omega t^6)`$ at fixed volume.

The design has large coupling and reorganization energy relative to temperature or bare spin scales but small displacement relative to the bath gap. It requires no exchange-cancelling counterterm. It gives neither an infrared continuum limit nor a uniform thermodynamic-limit estimate.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
