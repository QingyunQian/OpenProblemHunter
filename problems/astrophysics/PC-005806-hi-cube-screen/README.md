# PC-5806 · A calibrated cube residual for inner dwarf rotation curves

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-005806/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A normalized H I cube residual predicts the 15% RMS speed criterion over 0.35–1.55 kpc for a specified mixture of analytic snapshots. With a frozen cutoff, 72 additional disks at four angles fixed to the line of nodes give 451/1492 false accepts and 365/1964 false rejects. At 90° the counts are 144/576 and 0/288. Mode 5 fails badly, with 288/288 false accepts. The pooled skill is mixture dependent. A separate matched visual comparison uses 48 original views.

Run `python3 -B verify.py` using Python 3.12 with NumPy and SciPy in a writable directory. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Confronting the Diversity Problem](https://arxiv.org/abs/2404.16247), section 4.1, discusses visual indicators and their failures. The two-map baseline is specified here.
* [Dado et al.](https://arxiv.org/abs/2512.11033) examine disequilibrium using dynamical quantities. This benchmark instead computes selection features directly from synthetic measured cubes.

Text and data CC BY 4.0. Code Apache-2.0.
