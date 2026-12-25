# PC-13946 · The p-wave Eliashberg logarithm is quadratic in inverse coupling even with the normal self-energy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Survival of weak-coupling retardation-driven p-wave pairing with Eliashberg self-energy](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13946)

**Full solution**. Weak-coupling asymptotics in the circular, constant-DOS, wide-band Fermi-surface equations of the question. I include the normal renormalization from the same acoustic phonon and give its first subleading effect.

The even-frequency instability survives, but $`\lambda^2\log(\Omega_0/T_c)\to(3/4-\log 2)^{-1}=17.589277\ldots`$. In fact the $`1/\lambda`$ correction to the logarithm has coefficient $`(1+(J+P)/I)/I`$ defined in the proof. Dropping the self-energy removes $`(1+J/I)/I`$ from that coefficient. The vanishing static harmonic removes the ordinary first-order Cooper logarithm.

This is an asymptotic for the projected Migdal-Eliashberg equations, taking the wide-band limit as in S28. Vertex corrections or a separate instantaneous p-wave term are outside that approximation. The finite-band qualification is discussed below.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
