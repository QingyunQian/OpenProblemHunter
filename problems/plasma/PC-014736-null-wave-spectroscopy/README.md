# PC-14736 · Which signatures of an oscillating null survive optically thin projection?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014736/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A forward calculation from published spine cuts predicts a strong half-period brightness band in a late window. A symmetry of the initial-value problem forces exact Doppler nulls for a family of views. A causal incoming/outgoing test specifies what could distinguish local power release from passive conversion.

Run `python3 -B verify.py` using Python 3.12, NumPy 2 and Poppler’s pdfimages. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Schiavo et al., setup and wave proxies](https://arxiv.org/html/2601.21520v1) and [numerical source, Fig. 8 on PDF page 8](https://arxiv.org/pdf/2601.21520). The script verifies the PDF hash. For offline use set `WAVE_DATA_DIR` to a directory containing that PDF as `wavecor.pdf`.
* [Kumar et al., observed conversion](https://arxiv.org/abs/2403.02250) and [oscillatory reconnection at a bright point](https://arxiv.org/abs/2505.13859). The predicted amplitudes are for the simulation and explicit response templates. They are not fitted solar event amplitudes.

Text and data CC BY 4.0. Code Apache-2.0.
