# Work log for PC-13985

A dual in-plane oscillator system produces a transverse-wave-number dependent eigenvalue. Both polarization transfer systems reduce to a matched reference. Integrating the norm of the pinning and damping perturbation in that reference controls the transmitted amplitude without requiring pointwise phase unwrapping on a grid.

Run `python3 verify.py`. The script checks the worst-case analytic estimates and samples the transfer law. The uniform proof, including polarization, uses the material and transfer equations.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
