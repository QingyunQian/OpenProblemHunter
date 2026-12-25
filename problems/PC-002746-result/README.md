# PC-2746 · Phase-resolved ion heating from marked electron cascades and coherent motional sidebands

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Electric-field noise spectrum and ion heating from RF-correlated field-emitted electron space charge](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2746)

**Full solution**. Periodic covariance, all cyclic spectra, heating functional and a quantitative test of the stationary white approximation, with a worked ballistic gap.

Average the outer product of the whole cascade waveform at frequencies separated by an RF harmonic. Cross terms survive both between parent and secondary electrons and between micromotion sidebands. In an example with a flat diagonal spectrum, changing RF phase takes the rate from 7.858 to 8.514 quanta/s.

This is weak classical force noise, independent Poisson primaries and a stable linear motional mode. The example uses specified idealized surface laws and trajectories. It is not a measured yield or a self-consistent discharge simulation.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
