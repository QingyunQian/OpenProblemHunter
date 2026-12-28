# A passive dendrite gives a sign-changing coincidence gain with finite rise and decay

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-10223](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10223) · full solution

A passive two-compartment readout with a finite-rise, finite-decay synapse has an explicit threshold-count criterion. At fixed rise/decay times and both leak times equal to 3, changing axial conductance from 1 to 3 moves the shared/independent discrimination ratio from 1.077 to 0.849. A crossing follows by continuity. Peak- and charge-controlled synaptic changes can have opposite effects.

The specified-protocol option, with reciprocal dendritic current, two leak times and first-spike discrimination. The finite packet is nonzero in width. I include a seven-input instantaneous control and 40 parameter combinations under each current normalization.

The receiving cell has a long absolute refractory interval. This resolves a passive model, leaving active dendrites and sustained responses outside the claim.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Use Python 3.12 with NumPy 2.x and SciPy, with OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS set to 1.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
