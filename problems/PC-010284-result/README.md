# PC-10284 · Final-only syndrome readout with a Pauli frame and a half-fidelity obstruction without one

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Space–depth tradeoff for quantum Tanner syndrome extraction with final readout](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10284)

**Full solution**. The exact no-frame convention and the separate Pauli-frame variant on the full feasible range of grid sizes. Includes a robustness result for unframed extraction.

Without a frame the minimum depth is $`\Theta(\sqrt n)`$. With a known output Pauli frame it is $`\Theta(\max\{1,n/\sqrt N\})`$, even with product ancillas, no intermediate measurements and no resets. Below a constant times $`\sqrt n`$ the unframed instrument has squared fidelity at most $`1/2`$ on the Bell reference test, including mixtures of fixed circuits.

The upper bounds count all routing and restore data locations. A classical relabeling of syndrome bits is always permitted. Only the framed variant permits pending corrections on the physical output. The fidelity bound uses the syndrome and data together and does not apply to the classically corrected framed instrument.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
