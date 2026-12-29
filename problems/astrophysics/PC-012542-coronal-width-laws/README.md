# PC-12542 · Multiresolution limits on a characteristic coronal strand width

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012542/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Nine published synthetic histograms, three passbands and three grid spacings constrain the apparent width distribution. Even the central 80% of the two fine-grid samples cannot be matched by any one multiplicative width factor, allowing for binning. An equal-image construction separates what can be inferred about the emitting plasma from what can be inferred about its heating history.

Run `python3 -B verify.py` using Python 3.12 with NumPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Breu et al., arXiv:2501.16293v1](https://arxiv.org/pdf/2501.16293), Figure 11 and §§2.3 and 3.1.6, supply the binned synthetic measurements and resolution definitions. [On the complex nature of coronal heating](https://arxiv.org/pdf/2512.17880) discusses magnetic connectivity, past heating and emitting versus current structures. The histogram reanalysis and equal-image construction address the limits of a single-scale interpretation.

### Independent re-extraction

The default check reads the [measured counts](table.dat). To check these against the original PDF, download the linked arXiv:2501.16293v1 paper locally on the verification machine and run `python3 -B verify.py /path/to/2501.16293.pdf`. [extract.py](extract.py) checks the SHA-256 digest and uses Poppler pdftocairo 24.02.0. The SVG path selection is version specific. The original paper and images are not redistributed. Its authors retain their rights. The licensing below covers original contributions.

Text and data CC BY 4.0. Code Apache-2.0.
