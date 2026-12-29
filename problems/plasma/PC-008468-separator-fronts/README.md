# PC-8468 · Propagation and skipped sites in a connected magnetic separator network

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008468/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

An exact resistive-MHD family gives both sequential and nonsequential activation at identical null positions, connectivity and initial separator voltages. A flux budget distinguishes longitudinal transfer from the end contributions. The model supplies measurable propagation and detection tests for a coronal eruption.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[UK reconnection white paper](https://arxiv.org/pdf/2512.11631) for the multi-scale setting. [Parnell](https://arxiv.org/abs/2403.04076) discusses separators as sites of parallel electric fields. [The 2012 June 3 multiple-null event, especially Figs. 9–11 and the shock hypothesis](https://arxiv.org/pdf/2507.08469) supplies the topology and timing comparison.

Text and data CC BY 4.0. Code Apache-2.0.
