# Work log for PC-6938

I reduced circulant stochasticity to one complex Fourier coefficient and closed the three phase differences by a common rotation. Cycling the labels by a right diagonal forces a feasible point. The proof treats zero entries and flattened triangles separately.

Run `python3 verify.py`. The deterministic test reconstructs 400 targets including 50 that need the fifth layer, with maximum Frobenius error below 5e−13 on the tested host. These are floating-point implementation checks. The proof of the minimum and separation is analytic.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
