# PC-4620 · Pinned-line response and a relaxation-spectrum exclusion for helium onset

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004620/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

I compare all 42 plotted critical velocities and error bars with the measured resonance frequencies and tabulated mutual friction. A half-micron pinned filament responds nearly statically. Even an arbitrary positive spectrum of overdamped relaxations with fixed thresholds cannot fit the Jet or Grid data. The Corner device is consistent through 1.85 K with a fitted static scale. Including its 1.95 K point excludes that fit too.

Run `python3 -B verify.py` with NumPy and SciPy. [onsets.csv](onsets.csv) contains the extracted figures and mutual-friction values, so no download is needed. To reproduce the extraction, place the linked paper PDF under the name `pub.pdf` and the three files named below in one directory. Run `python3 -B extract.py DIRECTORY > reproduced.csv` with NumPy and Poppler pdftocairo 24.02.0. [extract.py](extract.py) checks all input SHA-256 digests and reads the vector figures. The archived plotting script is checked as a source and is never executed.

The paper and archive script disagree on the numerical threshold. The comparison targets the actual plotted points. See [the audit](proof.md) before interpreting this as an absolute density threshold.

## Sources and scope

- [Novotný et al., Sec. III A and Figs. 3 and 8](https://arxiv.org/html/2406.08566v2) and [the PDF used for extraction](https://arxiv.org/pdf/2406.08566).
- [Deposited data and plotting code, Zenodo 14824085](https://zenodo.org/records/14824085), including Fig3_vcs.pdf, Figure3a_critical_velocities.py and mutual_friction_coeff.txt.
- [Donev, Hough and Zieve](https://arxiv.org/abs/cond-mat/0010240) discuss Kelvin-wave depinning. [Kondaurova et al.](https://arxiv.org/abs/1405.5177) discuss mutual-friction damping of Kelvin waves in a different temperature regime.

Text and data CC BY 4.0. Code Apache-2.0.
