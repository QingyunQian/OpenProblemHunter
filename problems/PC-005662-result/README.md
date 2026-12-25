# PC-5662 · A rank-one quantile degeneracy for elastic and Clifford circuits with a Pauli probe

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Concentration of operator Schmidt component norms in integrable and chaotic spin chains](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5662)

**Partial result**. Degenerate rank-one comparison only. The random circuit matches Haar in averaged two-copy quantities. The many-component concentration problem for a chaotic local operator is open.

For the chosen $`X_s X_t`$ each realization of either evolution has a single nonzero Schmidt value. Its one-point norm distribution has median one and zero width even with ballistic spread. This gives no bound when many Schmidt values are present. In the same elastic circuit $`X_u`$ alone already gives rank two after one collision and streaming across the cut. No local-operator chaos claim follows from a two-copy average.

This comparison only tests an inference from averaged two-copy scrambling. It leaves growing Schmidt rank, non-Clifford dynamics, fixed Floquet spectra and XXZ open.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
