# PC-4488 · Work record

[Setup](trace/start.txt). Checked the prior binary example and finite-temperature scope. Used mass-density variables so the test of a common boost involves the row sums of the entrainment tensor.

[Remote check](check_output.txt). The two velocity calculations use independent matrix reductions of the same constitutive data. The test compares both signs, resolves a nontrivial drag perturbation at fixed normal fraction, checks positivity and compares attenuation with the full complex generator for decreasing wave number. Stripe ranks and transverse bending are separate checks.

[Proof](proof.md). The rank count separates thermal fields from broken symmetries. The dissipative law follows from the derivative of the quadratic thermodynamic form.

[Execution and drafting records](trace/development.jsonl) contain selected commands, outputs and embedded remote timestamps, with host alias and work directory generalized. This is a partial trajectory without a full native conversation export.
