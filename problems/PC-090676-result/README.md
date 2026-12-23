# PC-90676 · A uniform stability constant of 1.19 Hartree and strict hydrogen bounds for every one-minority sector

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Stability of matter with the hydrogen constant: prove that, apart from the atom, electrons and protons are bound by less than one atomic binding energy per particle (hypothesis of Fefferman; inequality (7.33) of Brydges and Martin)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90676)

**Partial result**. The all-particle constant before milestone 2, plus part of the small-system milestone including the molecular ion.

For $`n`$ electrons and $`p`$ protons I get $`H\ge -1.19(n+p-1)`$ in Hartree for all nonempty systems. In fact $`H\ge -1.055(n+p)`$. For $`\min(n,p)=1`$ outside the atom and $`n+p\ge3`$, the target strict inequality holds, including $`E_{1,2}\ge-0.999`$. The bounds allow clamped protons.

The uniform coefficient is still above the conjectured threshold. Neither the full small-system milestone nor the thermodynamic hydrogen bound is claimed.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
