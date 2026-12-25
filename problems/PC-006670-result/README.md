# PC-6670 · A ray node without a decay-rate split in a harmonic chain with transported color

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Microscopic realization of ray-dependent classical-to-quantum hydrodynamic crossover in interacting quantum models](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6670)

**Partial result**. Partial result for a quadratic harmonic chain and a nonlinear transported-label probe. The case of an interacting locally equilibrating density, including the large-q SYK question, remains open.

The Hamiltonian describes free phonons. An individual moving tag (a bond center) carries a conserved color. Here $`v=1`$ is the maximal phonon group speed. At inverse temperature four the two rates are $`2u^2`$ on every interior ray, with ratio tending to $`\cos(4u^2)`$ and a one-power loss at the node $`\sqrt{\pi/8}`$. The correlator retains its Gaussian form even beyond the sound ray. This tests a positive-kernel argument in this model only.

An integrable spring-interacting chain, with transport of an attached conserved color rather than heat. The phonons are Gaussian but the density probe is nonlinear. Sound speed is the maximal phonon group speed, not a hard light cone for particle positions. This neither rules out the split in other Hamiltonians nor answers the large-q SYK case.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
