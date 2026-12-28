# Which gate kinetics survive population averaging? An exact small-signal reduction and a channel-level error test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-15921](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15921) · full solution

For balanced type blocks near stable rest the full first-order population voltage transfer identifies the instantaneous conductance and summed gate residues at each distinct visible time constant. I give a necessary and sufficient transfer equivalence, an exact one-gate sensitivity and a multi-gate error bound. In the two-type example a 25% slowing of inhibitory potassium gates changes the 60 Hz inhibitory response by 15.26% but the excitatory one by only 0.0127%.

The specified-observable option, for collective forced oscillations. The proof handles any population size and separates spatial averaging from temporal loss. Independent Jacobian inversion and nonlinear integration check the reduction.

The observable is a complex population voltage, with stable rest and balanced synaptic blocks. The example is a conductance-based model with illustrative synapses, not a fit to a particular animal or a theory of suprathreshold rates.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Use Python 3.12 with NumPy 2.x and SciPy, with OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS set to 1.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
