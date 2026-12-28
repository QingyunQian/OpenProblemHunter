# Research log for PC-15921

## Public research excerpts

I used the [problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15921) to define the target. The specified-observable option, for collective forced oscillations. The proof handles any population size and separates spatial averaging from temporal loss. Independent Jacobian inversion and nonlinear integration check the reduction.

The calculation produced the following result. For balanced type blocks near stable rest the full first-order population voltage transfer identifies the instantaneous conductance and summed gate residues at each distinct visible time constant. I give a necessary and sufficient transfer equivalence, an exact one-gate sensitivity and a multi-gate error bound. In the two-type example a 25% slowing of inhibitory potassium gates changes the 60 Hz inhibitory response by 15.26% but the excitatory one by only 0.0127%.

The observable is a complex population voltage, with stable rest and balanced synaptic blocks. The example is a conductance-based model with illustrative synapses, not a fit to a particular animal or a theory of suprathreshold rates.

[Recorded execution and inputs](events.jsonl)

## Final check

Ran `python3 -B verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The observable is a complex population voltage, with stable rest and balanced synaptic blocks. The example is a conductance-based model with illustrative synapses, not a fit to a particular animal or a theory of suprathreshold rates.
