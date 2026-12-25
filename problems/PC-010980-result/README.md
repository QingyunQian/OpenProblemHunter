# PC-10980 · Recursive synthesis of arbitrary unitary processes by extracting matrix factors from the future

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Structural characterization of unitary quantum processes with three or more slots](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10980)

**Full solution**. A generative circuit characterization for arbitrary finite slot dimensions. The circuit language permits feedback selected by a finite algebra decomposition. It does not decide the narrower weak-loop routed-graph conjecture.

Begin with a unitary gate. At each step choose a return wire at the past. From the previous circuit alone compute a maximal future algebra by linear equations. A new laboratory with input dimension $`d`$ can be attached exactly when $`d`$ divides every simple block size of that algebra. Independent block unitaries and a residual output unitary parametrize all such attachments. Every unitary process can be built this way in any specified order of introducing the slots.

The construction is algebraic and exact. The finite frames can grow exponentially. A feedback diagram here is a higher-order circuit with a proved normalization rule, without a claim of a fixed-time implementation of every process.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
