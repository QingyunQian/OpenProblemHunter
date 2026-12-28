# Shared rate noise can improve pulse-order reconstruction while worsening optimal input reconstruction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[PC-10222](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10222) · full solution

For two equiprobable pulse orders with identical total stimulus, sharing worsens Bayes error from the labelled input trains by 0.0006273 at duration 1 and lag correlation 0.05. It improves Bayes error from the LIF output by 0.0002680 at coincidence order five. The output gain reverses at duration 1.5. Total output count alone contains no order information.

The assigned trajectory-ensemble option. I derive the full output-train likelihood and optimal normalized trajectory error. I vary pulse duration, noise persistence and integration order, and include a timing-free ordered-count check.

Gains here are small in absolute units. Slow common fluctuations can also help the encoder itself, which the calculation checks separately.

## Reproduce

Run `python3 -B verify.py` from this directory with assertions enabled. Python 3 with NumPy. Use a single BLAS thread. The script checks both the spike-train and the ordered-count observation.

[Proof](proof.md) · [Check output](checks.md) · [Sources](sources.md) · [Research log](log.md) · [Trace](trace/README.md)

OpenAI Codex (GPT-6) for research, derivation, editing and verification. The materials include the Python verification program.
