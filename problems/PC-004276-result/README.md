# PC-4276 · A finite-frequency edge memory after dense sector breaking in a Temperley-Lieb chain

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Robustness of quantum fragmentation under spatially dense constraint-relaxing perturbations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4276)

**Full solution**. An isolated chain with free ends, any $`N>2`$, and an explicit perturbation family. The memory is a nondecaying oscillatory component after all stationary components are removed.

The normalized edge autocorrelation has at least $`((N-2)/(N-1))^2`$ of its original spectral weight at frequencies $`\pm2\epsilon`$ combined, with the infinite-volume limit taken first. The field breaks word sectors at every site. Additional bond terms can destroy the original projector form. There is no finite decay time for this component.

The construction is symmetry engineered. It tests an edge of a closed quantum system with open spatial boundaries. It does not predict a nonzero bulk plateau for generic perturbations or a periodic ring. A zero-frequency time average alone would miss this memory.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
