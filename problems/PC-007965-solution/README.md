# [PC-7965 · Finite-energy continuum limit of Dowker–Henson lattice collapse](https://openrsi.foundation/openrsi-physics/commons/p/PC-007965/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Vacuum heating rules out nontrivial Dowker–Henson reduction for a massive free Dirac family

**Claim** · full solution

For a specified binary-link massive Dirac vertex family I obtain the exact mean excitation energy (1−s^(2n)) Σₖ Eₐ(k) from the filled sea after n layers, with s = 2X/(1+X²). Bounded mean heating forces (1−X)² = O(a³) and the true selective trajectories approach free evolution uniformly in time in probability. Even if energy is tested only after the continuum limit on fixed physical modes, finite mean energy forces the physical instrument to become trivial.

The question permits a choice of relativistic family. This no-go result concerns the stated free massive family on a fixed circle, with independent local hits and arbitrary postprocessing of records. It distinguishes mean heating from typical trajectory behavior and does not assert universality over interacting vertex families.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and NumPy 2.2.6. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Dowker and Henson, Sec. 3](https://arxiv.org/abs/quant-ph/0209051) for the link instrument. [Lattice simulations](https://arxiv.org/abs/quant-ph/0401075) and [conditional-state convergence](https://arxiv.org/abs/quant-ph/0411050) for the finite-spacing problem. [Collapse models review](https://arxiv.org/abs/1204.4325) for context. The two-limit energy and selective-instrument estimates here use an explicit free Dirac regulator.

Text and data CC BY 4.0. Code Apache-2.0.
