# PC-11350 · Exact frame cancellation for x-confined ancillary factors decorating 3D toric codes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Spurious-free entropy partitions for three-dimensional stabilizer order](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11350)

**Partial result**. Decoupled copies of the cubic three-dimensional Z_p toric code tensored with stabilizer factors each confined to at most w consecutive x coordinates, up to on-cell Clifford changes of basis. The A to C separation is along x.

The frame conditional mutual information is h log p for h cubic toric codes, including arbitrary independent ancillary factors of bounded x width. The gauge value is known. The added result is the exact cancellation of the aligned ancillary factors.

This class does not cover the Williamson-Dua-Cheng BCC cluster example, layers confined only in y or z, X-cube or Haah codes. Alignment and factorization matter.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
