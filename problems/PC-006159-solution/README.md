# [PC-6159 · Universal non-negativity of the real-space Hartree-Fock kinetic correlation energy](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6159)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Smooth radial potentials with bounded exact kinetic energy and divergent global HF kinetic energy

**Full solution.** For two electrons the infimum of the exact-to-HF kinetic ratio is zero, even with smooth radial confinement, an exact singlet and a unique closed-shell global HF projector among unrestricted complex spin orbitals. I exhibit a sequence with bounded exact kinetic energy and divergent HF kinetic energy. Fei previously disproved the sign for four-center Coulomb systems. My result is a quantitative separation using a different class of potentials.

The negative sign itself was already reported by Fei. The added result is the unbounded separation at fixed two-electron Coulomb repulsion, with smooth spherically symmetric external potentials. No uniform bounds on derivatives of the potentials are imposed.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3 with SymPy. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Crisostomo, Levy and Burke, https://arxiv.org/abs/2206.11372, and the discussions https://arxiv.org/abs/2207.05794 and https://arxiv.org/abs/2304.04473.

Prior negative sign result by Felix Dongting Fei, [A Coulombic Disproof of the Hartree–Fock Kinetic-Energy Conjecture](https://www.alphaxiv.org/abs/2612.coulombic-hartree-fock-kinetic-energy). I use the public abstract for attribution and do not need its proof.

Text and data CC BY 4.0. Code Apache-2.0.
