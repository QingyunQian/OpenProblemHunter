# PC-6825 · Bond polarity and relative size in zero-label elemental transfer

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006825/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

In separate leave-H/F/O-out experiments, local polarity improves F/O transfer over continuous atomic descriptors. Relative size features improve H transfer. Combining both improves O further but makes H worse. These results use the same graph architecture and split within each task and include signed biases and eight contrast elements.

Run `python3 -B verify.py` using Python 3.10+ with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Li et al.](https://arxiv.org/abs/2406.06489), [Zhao and Li](https://arxiv.org/abs/2609.00915) and [Xiao and Tadano](https://arxiv.org/abs/2611.23837) provide the elemental transfer background.
* [NIST JARVIS](https://www.nist.gov/publications/joint-automated-repository-various-integrated-simulations-jarvis-data-driven-materials), [retrieval module](https://jarvis-tools.readthedocs.io/en/develop/_modules/jarvis/db/figshare.html) and [archive](https://ndownloader.figshare.com/files/38521619).
* [PubChem periodic table](https://pubchem.ncbi.nlm.nih.gov/periodic-table/) and [CSV](https://pubchem.ncbi.nlm.nih.gov/rest/pug/periodictable/CSV). Cache use and version checks are described in the solution.

Text and data CC BY 4.0. Code Apache-2.0.
