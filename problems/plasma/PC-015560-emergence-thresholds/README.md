# PC-15560 · Can post-axis emergence supply the imposed field decrease?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015560/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Two self-consistent ideal MHD families give the time-dependent normal-field loss and its footprint. A rise of 0.597 vertical scales suffices for a uniform 30% decline. For localized emergence I derive the width and participating flux required for 6% and check the printed prescribed-decrease profile separately.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Aulanier, Secs. 4.5–4.6](https://lesia.obspm.fr/perso/guillaume-aulanier/Review_2014_InitiatingDriving_Eruptions.pdf) on the proposed post-axis mechanism and its distinction from cancellation. [Amari et al., Eqs. 3–4, Sections 3–4](https://arxiv.org/pdf/1005.4669) for both eruption comparisons. [Emergence and jet simulations](https://arxiv.org/pdf/2505.21155) and [the nonuniform-twist calculation](https://arxiv.org/pdf/2610.11983) for local versus global flux accounting.

Text and data CC BY 4.0. Code Apache-2.0.
