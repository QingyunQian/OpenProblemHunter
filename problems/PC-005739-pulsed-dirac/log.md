# PC-5739 · Verification record

[Start](trace/start.txt). The calculation targets simultaneous control over incident momenta and the total outgoing momentum integral. We use two common time derivatives to supply the extra energy denominator, then test the formula with a rotating spatially localized pulse.

[Direct and series results](check_output.txt) include two amplitudes, a homogeneous resonance check, two time resolutions and a three-dimensional finite Fourier test. [The second computation](bounds.txt) evaluates continuum error bounds and the small-ball lower bound. It is independent of the box and the time integrator. Floating-point diagnostics use rounded values, with the inequalities stated more conservatively in the proof.

[Trace](trace/development.jsonl) includes the programs, executions, outputs and drafting steps with the machine and work directory generalized. Timestamps appear in the captured outputs. This is a partial record without a full native conversation export.
