# PC-6216 · Longitudinal visibility and a coherent radiation bound for a pair of 200 keV ring paths

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Longitudinal wave-packet walk-off and synchrotron-radiation decoherence in electron storage-ring resonators](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6216)

**Full solution**. A specified two-path ring in the lossless electron-optical and prescribed-current vacuum radiation approximation. Both branches are propagated for the same number of laps.

For 100 one-metre turns, 0.10 eV rms spread, 20 as differential delay per turn and 0.10 fs/eV differential slope, the longitudinal visibility is 0.95044. At 100 nm separation the radiation trace changes it by less than 0.00177, including arbitrary coherence between turns.

The bound is for the bending arcs, with ideal phase optics. It excludes material excitations, fields from the specimen, beam-splitter radiation, impedance, recoil, jitter and transverse mismatch. A different path geometry need not have this cancellation.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
